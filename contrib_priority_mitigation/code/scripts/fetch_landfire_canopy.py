"""Acquire LANDFIRE LF2024 canopy rasters (CC, CH, CBH, CBD) on the 30 m DEM grid.

ELMFIRE input only; no fire or egress result. Same service pattern, grid and
checks as scripts.fetch_landfire_fuels. Units are LANDFIRE's: CC percent,
CH metres x 10, CBH metres x 10, CBD kg/m3 x 100.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import requests

from scripts.fetch_landfire_fuels import USER_AGENT, dem_grid, export_params

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://lfps.usgs.gov/arcgis/rest/services/Landfire_LF2024/"
LAYERS = {"cc": "LF2024_CC_CONUS", "ch": "LF2024_CH_CONUS",
          "cbh": "LF2024_CBH_CONUS", "cbd": "LF2024_CBD_CONUS"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data")
    args = parser.parse_args()
    grid = dem_grid(args.data_dir)
    raw_dir = args.data_dir / "raw/landfire"
    raw_dir.mkdir(parents=True, exist_ok=True)
    out_dir = args.data_dir / "processed/landfire"
    out_dir.mkdir(parents=True, exist_ok=True)
    receipt = {"retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                           "services": {}, "units": {"cc": "percent", "ch": "m x 10",
                                                     "cbh": "m x 10", "cbd": "kg/m3 x 100"}}
    for key, name in LAYERS.items():
        url = f"{BASE}{name}/ImageServer"
        meta = requests.get(url, params={"f": "json"}, timeout=120,
                            headers={"User-Agent": USER_AGENT}).json()
        if (meta.get("pixelType") != "S16" or meta.get("noDataValue") != -9999
                or meta.get("pixelSizeX") != 30 or (meta.get("spatialReference") or {}).get("wkid") != 5070):
            raise ValueError(f"Unexpected service specification: {name}")
        response = requests.get(url + "/exportImage", params=export_params(grid), timeout=600,
                                headers={"User-Agent": USER_AGENT})
        response.raise_for_status()
        raw = raw_dir / f"{name}_berkeley_oakland_30m.tif"
        raw.write_bytes(response.content)
        receipt["services"][key] = {"service": name, "raw_tiff": raw.name,
                                    "bytes": raw.stat().st_size}
        print(f"[OK] {key} {raw.name} {raw.stat().st_size} bytes")
    # Values are read later with GDAL (PIL mis-decodes these TIFFs: byte-swapped pixels).
    (out_dir / "canopy_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
