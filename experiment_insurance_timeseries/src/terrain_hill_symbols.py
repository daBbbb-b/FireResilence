"""Derive terrain layers from the project's 30 m USGS DEM."""

from pathlib import Path

import numpy as np
from pyproj import Transformer
from shapely import contains_xy
from shapely.geometry import Point


TERRAIN_GRID = (
    Path(__file__).resolve().parents[1]
    / "inputs/terrain/berkeley_oakland_dem_slope_30m.npz"
)


def local_terrain_grid(path, extent):
    with np.load(path) as grid:
        x0 = grid["first_x_center_m"].item()
        y0 = grid["first_y_center_m"].item()
        cell = grid["cell_size_m"].item()
        epsg = grid["crs_epsg"].item()
        left, bottom, right, top = Transformer.from_crs(
            4326, epsg, always_xy=True
        ).transform_bounds(*extent.bounds)

        radius = round(240 / cell)
        padding = radius + 2
        elevation = grid["elevation_m"]
        row0 = max(0, int(np.floor((y0 - top) / cell)) - padding)
        row1 = min(elevation.shape[0], int(np.ceil((y0 - bottom) / cell)) + padding + 1)
        col0 = max(0, int(np.floor((left - x0) / cell)) - padding)
        col1 = min(elevation.shape[1], int(np.ceil((right - x0) / cell)) + padding + 1)
        window = np.s_[row0:row1, col0:col1]
        heights = elevation[window]
        grades = grid["slope_deg"][window]

    x, y = np.meshgrid(x0 + np.arange(col0, col1) * cell, y0 - np.arange(row0, row1) * cell)
    lon, lat = Transformer.from_crs(epsg, 4326, always_xy=True).transform(x, y)
    return lon, lat, heights, grades, cell


def hill_area_grid(path, extent, land):
    """Return a land-only terrain mask and geographic cell centers for hatching."""
    from scipy.ndimage import label, percentile_filter, uniform_filter

    lon, lat, heights, grades, cell = local_terrain_grid(path, extent)
    radius = round(240 / cell)
    size = 2 * radius + 1
    valid = np.isfinite(heights) & np.isfinite(grades)
    # Percentiles use complete neighborhoods. The high-elevation rule only needs the DEM.
    complete = uniform_filter(valid.astype(float), size, mode="constant") > 0.999
    heights_for_filter = np.where(valid, heights, 0)
    p10, median, p90 = (
        percentile_filter(heights_for_filter, p, size=size, mode="nearest")
        for p in (10, 50, 90)
    )
    steep_fraction = uniform_filter((valid & (grades >= 12)).astype(float), size)
    lower_hills = complete & (median >= 120) & (p90 - p10 >= 60) & (steep_fraction >= 0.30)
    high_ground = heights >= 220

    classified = (high_ground | lower_hills) & contains_xy(land, lon, lat)
    patches, _ = label(classified)
    # Omit isolated patches smaller than five hectares at figure scale.
    area = np.bincount(patches.ravel()) * cell**2
    visible = classified & (area[patches] >= 50_000)
    if not visible.any():
        raise ValueError(f"No hilly terrain found in {path} within the map extent")
    return lon, lat, visible


def shaded_relief(path, extent, land, strength=1.0):
    """Return a transparent, northwest-lit relief layer for the ZIP basemap."""
    from matplotlib.colors import LightSource
    from scipy.ndimage import distance_transform_edt, gaussian_filter

    lon, lat, heights, _, cell = local_terrain_grid(path, extent)
    valid = np.isfinite(heights)
    weights = gaussian_filter(valid.astype(float), sigma=1.3)
    smoothed = gaussian_filter(np.where(valid, heights, 0), sigma=1.3)
    np.divide(smoothed, weights, out=smoothed, where=weights > 0)

    # Rows run southward on the projected grid. Keep the illumination
    # referenced to flat ground so the original ZIP fills show there.
    south, east = np.gradient(smoothed, cell)
    light = LightSource(azdeg=315, altdeg=45).direction
    illumination = (light[2] - east * light[0] + south * light[1]) / np.sqrt(
        1 + east**2 + south**2
    )
    contrast = illumination - light[2]
    rgba = np.empty((*heights.shape, 4), dtype=np.float32)
    rgba[:, :, :3] = np.where(contrast[..., None] >= 0, 1.0, 0.19)
    alpha = np.clip(np.where(contrast >= 0, contrast * 1.35, -contrast * 0.85), 0, 0.33)
    alpha = np.minimum(alpha * strength, 0.50 if strength < 2 else 0.68)
    # Taper at the DEM boundary so its footprint does not read as a landform.
    alpha *= np.clip((distance_transform_edt(valid) * cell - 90) / 450, 0, 1)
    visible = valid & (weights > 0.98) & contains_xy(land, lon, lat)
    rgba[:, :, 3] = np.where(visible, alpha, 0)
    return lon, lat, rgba


def hill_centers(path, extent, land):
    with np.load(path) as grid:
        elevation, slope = grid["elevation_m"], grid["slope_deg"]
        x0 = grid["first_x_center_m"].item()
        y0 = grid["first_y_center_m"].item()
        cell = grid["cell_size_m"].item()
        epsg = grid["crs_epsg"].item()

    transform = Transformer.from_crs(epsg, 4326, always_xy=True)
    radius = round(240 / cell)  # 17 cells, a 510 m footprint on the 30 m grid
    spacing = round(1650 / cell)
    first_center = round(900 / cell)
    interior = extent.buffer(-0.004)
    centers = []
    for row in range(first_center, elevation.shape[0] - radius, spacing):
        for col in range(first_center, elevation.shape[1] - radius, spacing):
            lon, lat = transform.transform(x0 + col * cell, y0 - row * cell)
            point = Point(lon, lat)
            if not interior.contains(point) or not land.contains(point):
                continue

            window = np.s_[row - radius:row + radius + 1, col - radius:col + radius + 1]
            heights, grades = elevation[window], slope[window]
            valid = np.isfinite(heights) & np.isfinite(grades)
            if valid.mean() < 0.90:
                continue

            low, median, high = np.percentile(heights[valid], [10, 50, 90])
            steep_fraction = (grades[valid] >= 12).mean()
            if median >= 120 and high - low >= 60 and steep_fraction >= 0.30:
                centers.append((lon, lat))

    if not centers:
        raise ValueError(f"No hill symbol sites found in {path} within the map extent")
    return centers
