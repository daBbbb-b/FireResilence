"""METHOD-003 shared regional fire-arrival proxy.

This is an explicitly uncalibrated, minimum-travel-time-inspired surface-fire
surrogate. It is not Rothermel, FlamMap, an incident forecast, or an egress
outcome. A single returned arrival field is shared by every neighbourhood in
one scenario.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra


CELL_M = 30.0
CRS_EPSG = 26910
HORIZON_MIN = 240.0
FUEL_MULTIPLIERS = {
    **{code: 1.40 for code in range(101, 110)},
    **{code: 1.20 for code in range(121, 125)},
    **{code: 1.00 for code in range(141, 150)},
    **{code: 0.85 for code in range(161, 166)},
    **{code: 0.60 for code in range(181, 190)},
    **{code: 0.80 for code in range(201, 205)},
}
NONBURNABLE_CODES = frozenset({91, 92, 93, 98, 99})
KNOWN_CODES = frozenset(FUEL_MULTIPLIERS) | NONBURNABLE_CODES


@dataclass(frozen=True)
class FireArrival:
    """Arrival grid with explicit status: 0 barrier, 1 reached, 2 censored."""

    arrival_minutes: np.ndarray
    status: np.ndarray
    source_row: int
    source_col: int
    wind_bearing_deg: float
    wind_k: float
    reference_rate_m_min: float


def _validate_inputs(
    elevation_m: np.ndarray,
    fuel_code: np.ndarray,
    within_buffer: np.ndarray,
    *,
    first_x_center_m: float,
    first_y_center_m: float,
    cell_size_m: float,
    crs_epsg: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    elevation = np.asarray(elevation_m, dtype=np.float64)
    fuel = np.asarray(fuel_code)
    mask = np.asarray(within_buffer, dtype=bool)
    if elevation.ndim != 2 or elevation.shape != fuel.shape or elevation.shape != mask.shape:
        raise ValueError("Elevation, fuel and buffer arrays must share one 2D grid")
    if not np.issubdtype(fuel.dtype, np.integer):
        raise ValueError("FBFM40 fuel codes must be stored as integer categories")
    if not np.isfinite([first_x_center_m, first_y_center_m, cell_size_m]).all():
        raise ValueError("Grid origin and cell size must be finite")
    if crs_epsg != CRS_EPSG or not math.isclose(cell_size_m, CELL_M, abs_tol=1e-9):
        raise ValueError("METHOD-003 requires EPSG:26910 and 30-m cells")
    if not mask.any() or not np.isfinite(elevation[mask]).all():
        raise ValueError("Every in-buffer cell must have finite DEM elevation")
    codes = set(np.unique(fuel[mask]).astype(int).tolist())
    unknown = codes - KNOWN_CODES
    if unknown:
        raise ValueError(f"Unreviewed FBFM40 codes in routing buffer: {sorted(unknown)}")
    return elevation, fuel.astype(np.int32, copy=False), mask


def traversable_fuel_mask(fuel_code: np.ndarray, within_buffer: np.ndarray) -> np.ndarray:
    """Wildland surface-fire cells; nonburnable categories are not low risk."""
    fuel = np.asarray(fuel_code)
    mask = np.asarray(within_buffer, dtype=bool)
    if fuel.ndim != 2 or fuel.shape != mask.shape:
        raise ValueError("Fuel and buffer arrays must share one 2D grid")
    codes = set(np.unique(fuel[mask]).astype(int).tolist())
    unknown = codes - KNOWN_CODES
    if unknown:
        raise ValueError(f"Unreviewed FBFM40 codes in routing buffer: {sorted(unknown)}")
    return mask & np.isin(fuel, tuple(FUEL_MULTIPLIERS))


def _fuel_factor(fuel: np.ndarray) -> np.ndarray:
    factors = np.zeros(fuel.shape, dtype=np.float64)
    for code, value in FUEL_MULTIPLIERS.items():
        factors[fuel == code] = value
    return factors


def fire_arrival(
    elevation_m: np.ndarray,
    fuel_code: np.ndarray,
    within_buffer: np.ndarray,
    ignition_row: int,
    ignition_col: int,
    *,
    wind_bearing_deg: float,
    wind_k: float,
    reference_rate_m_min: float = 6.0,
    first_x_center_m: float = 0.0,
    first_y_center_m: float = 0.0,
    cell_size_m: float = CELL_M,
    crs_epsg: int = CRS_EPSG,
    horizon_min: float = HORIZON_MIN,
) -> FireArrival:
    """Run directed eight-neighbour Dijkstra from one shared ignition.

    Bearings are clockwise from projected grid north. Diagonal moves require
    both intervening orthogonal cells to be traversable. The output stores
    NaN/status=0 for nontraversable cells and inf/status=2 for traversable
    cells not reached within the requested horizon (right-censored).
    """
    elevation, fuel, inside = _validate_inputs(
        elevation_m, fuel_code, within_buffer,
        first_x_center_m=first_x_center_m,
        first_y_center_m=first_y_center_m,
        cell_size_m=cell_size_m,
        crs_epsg=crs_epsg,
    )
    if not (0 <= ignition_row < fuel.shape[0] and 0 <= ignition_col < fuel.shape[1]):
        raise ValueError("Ignition row/column is outside the raster")
    if not math.isfinite(wind_bearing_deg) or not math.isfinite(wind_k) or wind_k < 0:
        raise ValueError("Wind bearing and nonnegative anisotropy must be finite")
    if not math.isfinite(reference_rate_m_min) or reference_rate_m_min <= 0:
        raise ValueError("Reference spread rate must be positive and finite")
    if not math.isfinite(horizon_min) or not 0 < horizon_min <= HORIZON_MIN:
        raise ValueError("Model horizon must be positive and no greater than 240 minutes")

    burnable = traversable_fuel_mask(fuel, inside) & np.isfinite(elevation)
    if not burnable[ignition_row, ignition_col]:
        raise ValueError("Ignition must be inside the buffer on valid traversable fuel")

    flat_ids = np.flatnonzero(burnable)
    node_index = np.full(fuel.shape, -1, dtype=np.int32)
    node_index.ravel()[flat_ids] = np.arange(len(flat_ids), dtype=np.int32)
    nrows, ncols = fuel.shape
    factor = _fuel_factor(fuel)
    src_parts: list[np.ndarray] = []
    dst_parts: list[np.ndarray] = []
    time_parts: list[np.ndarray] = []
    wind_theta = math.radians(wind_bearing_deg % 360.0)

    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr == 0 and dc == 0:
                continue
            r0 = max(0, -dr)
            r1 = min(nrows, nrows - dr)
            c0 = max(0, -dc)
            c1 = min(ncols, ncols - dc)
            source_slice = (slice(r0, r1), slice(c0, c1))
            target_slice = (slice(r0 + dr, r1 + dr), slice(c0 + dc, c1 + dc))
            valid = burnable[source_slice] & burnable[target_slice]
            if dr and dc:
                valid &= burnable[r0:r1, c0 + dc:c1 + dc]
                valid &= burnable[r0 + dr:r1 + dr, c0:c1]
            local_r, local_c = np.nonzero(valid)
            if not len(local_r):
                continue
            sr, sc = local_r + r0, local_c + c0
            tr, tc = sr + dr, sc + dc
            distance = CELL_M * (math.sqrt(2.0) if dr and dc else 1.0)
            dz = elevation[tr, tc] - elevation[sr, sc]
            slope = np.clip(np.exp(3.0 * dz / distance), 0.50, 2.50)
            theta = math.atan2(float(dc), float(-dr))
            wind = math.exp(wind_k * math.cos(theta - wind_theta))
            fi, fj = factor[sr, sc], factor[tr, tc]
            harmonic_fuel = 2.0 * fi * fj / (fi + fj)
            rate = np.clip(reference_rate_m_min * harmonic_fuel * wind * slope,
                           0.50, 60.0)
            src_parts.append(node_index[sr, sc])
            dst_parts.append(node_index[tr, tc])
            time_parts.append(distance / rate)

    if src_parts:
        graph = coo_matrix(
            (np.concatenate(time_parts),
             (np.concatenate(src_parts), np.concatenate(dst_parts))),
            shape=(len(flat_ids), len(flat_ids)),
        ).tocsr()
    else:
        # A valid isolated ignition is a one-node graph, not an invalid model.
        graph = coo_matrix((len(flat_ids), len(flat_ids))).tocsr()
    source_index = int(node_index[ignition_row, ignition_col])
    distances = dijkstra(graph, directed=True, indices=source_index, return_predecessors=False)

    arrival = np.full(fuel.shape, np.nan, dtype=np.float32)
    status = np.zeros(fuel.shape, dtype=np.uint8)
    within_horizon = np.isfinite(distances) & (distances <= horizon_min)
    censored = ~np.isfinite(distances) | (distances > horizon_min)
    arrival.ravel()[flat_ids[within_horizon]] = distances[within_horizon].astype(np.float32)
    arrival.ravel()[flat_ids[censored]] = np.inf
    status.ravel()[flat_ids[within_horizon]] = 1
    status.ravel()[flat_ids[censored]] = 2
    return FireArrival(
        arrival, status, int(ignition_row), int(ignition_col),
        float(wind_bearing_deg % 360.0), float(wind_k), float(reference_rate_m_min),
    )


def fire_mask(result: FireArrival, elapsed_min: float) -> np.ndarray:
    """Cumulative surface-fire presence; censored and barrier cells stay false."""
    if not math.isfinite(elapsed_min) or not 0 <= elapsed_min <= HORIZON_MIN:
        raise ValueError("Elapsed time must be between zero and 240 minutes")
    return (result.status == 1) & (result.arrival_minutes <= elapsed_min)
