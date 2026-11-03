"""Create the locked 20261029-seed METHOD-006 regional ignition manifest."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import time

import geopandas as gpd

from scripts.build_fire_arrival import _load_inputs
from src.fire_arrival import traversable_fuel_mask
from src.regional_scenarios import build_ignition_manifest, write_ignition_manifest

ROOT = Path(__file__).resolve().parents[1]


def build(data_root: Path, output: Path) -> dict:
    started = time.perf_counter()
    elevation, fuel, inside, grid = _load_inputs(data_root)
    places_path = data_root / "processed/tiger2024/berkeley_oakland_units.gpkg"
    places = gpd.read_file(places_path, layer="places")
    if places.crs is None or places.crs.to_epsg() != 26910:
        raise ValueError("Municipal polygons must use EPSG:26910")
    places = places.set_index("NAME")
    if set(places.index) != {"Berkeley", "Oakland"} or len(places) != 2:
        raise ValueError("Expected exactly Berkeley and Oakland TIGER polygons")
    manifest = build_ignition_manifest(
        elevation, fuel, inside,
        places.loc["Berkeley"].geometry, places.loc["Oakland"].geometry,
        first_x_center_m=grid["first_x_center_m"],
        first_y_center_m=grid["first_y_center_m"],
        cell_size_m=grid["cell_size_m"], crs_epsg=grid["crs_epsg"],
    )
    manifest["source_inputs"] = {
        "dem_receipt": str(data_root / "processed/dem/receipt.json"),
        "fuel_receipt": str(data_root / "processed/landfire/receipt.json"),
        "municipal_geometry": str(places_path),
        "grid": grid,
        "eligible_wildland_cell_centres_in_5km_mask": int(traversable_fuel_mask(fuel, inside).sum()),
    }
    write_ignition_manifest(manifest, output)
    return {
        "output": str(output),
        "candidate_counts": manifest["candidate_counts"],
        "max_nested_seeds_per_city": manifest["max_nested_seeds_per_city"],
        "first_seed_per_city": {
            city: manifest["sampled_ignitions"][city][0]
            for city in ("Berkeley", "Oakland")
        },
        "entropy": manifest["entropy"],
        "spawn_keys": manifest["seed_sequence_spawn_keys"],
        "elapsed_seconds": round(time.perf_counter() - started, 3),
        "interpretation": manifest["weights"]["interpretation"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=ROOT / "data")
    parser.add_argument("--output", type=Path, default=ROOT / "results/regional/ignition_manifest.json")
    args = parser.parse_args()
    print(json.dumps(build(args.data_root, args.output), indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

