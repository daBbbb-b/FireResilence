"""Write the two compact inputs that let the notebook redraw the insurance figures from the repository alone.

    python export_realism_inputs.py --burn OUT/annual/annual_burn.npz --zcta ZCTA.shp \
        --table OUT/annual/insurance_zip_annual_burn.csv --out-burn annual_burn_buildings.npz --out-zones zip_zones.geojson

annual_burn_buildings.npz  yearly burn chance of each 30 m cell, building flag and building count, geotransform
                           (the arrays fig1 of insurance_figures.py reads; the per-wind arrays are left out)
zip_zones.geojson          the 2020 ZIP code tabulation areas of the ZIP table, WGS84
"""
import argparse
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--burn", type=Path, required=True)
    p.add_argument("--zcta", type=Path, required=True)
    p.add_argument("--table", type=Path, required=True)
    p.add_argument("--out-burn", type=Path, required=True)
    p.add_argument("--out-zones", type=Path, required=True)
    args = p.parse_args()
    z = np.load(args.burn)
    np.savez_compressed(args.out_burn, p_annual=z["p_annual"], building=z["building"],
                        building_count=z["building_count"], geotransform=z["geotransform"])
    zips = pd.read_csv(args.table, dtype={"zip": str})["zip"]
    zones = gpd.read_file(args.zcta).rename(columns={"ZCTA5CE20": "zip"})
    zones = zones[zones["zip"].isin(zips)][["zip", "geometry"]].to_crs(4326).sort_values("zip")
    args.out_zones.write_text(zones.to_json(drop_id=True))
    print(f"[OK] {args.out_burn} ({args.out_burn.stat().st_size:,} bytes), {len(zones)} ZIP areas in {args.out_zones}")


if __name__ == "__main__":
    main()
