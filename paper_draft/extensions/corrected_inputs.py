"""Corrections to the ELMFIRE building inputs that the team's ELMFIRE line (elm_pilot.py) writes.

Found on 2026-11-19 by comparing elm_pilot.py and its rasters with the ELMFIRE 1.1 source and with the input
archives of ELMFIRE's own validation cases for the 2017 Tubbs and 2018 Camp fires
(ELMFIRE_VnV_Suite/cases/Validation/3_FIRES/*.rar, prepared by the authors of the building-spread model):

1. Building fuel table. elm_pilot writes 12 columns per row. ELMFIRE 1.1 reads 16 per record with a list-directed
   READ (elmfire_init.f90, READ_BUILDING_FUEL_MODEL_TABLE), so the first record runs into the second line, the
   read fails and the table keeps its initial value of -9999 everywhere. A burning building then releases no heat
   (HRR_TRANSIENT) and never ignites a neighbour: in every fire simulated before this correction buildings acted
   as barriers. TABLE below is the table of the validation archives.
2. Building size. The model takes BLDG_AREA as the average building plan dimension in metres (Hamada's a,
   elmfire_spread_rate.f90, ELLIPSE_UCB). The validation rasters hold the square root of the mean footprint area
   (median 15 m). The team's baa.tif holds the mean footprint area in m2 (median 220).

    python corrected_inputs.py --source ~/wf/work/common --out WORK/common

links the prepared inputs into WORK/common and writes the corrected baa.tif there. run_fires.py --corrected
applies the table. The source folder is not modified.
"""
import argparse
from pathlib import Path

# 16 columns: number, name, T_1MW, T_EARLY, T_FULLDEV, T_DECAY (s), FUEL_LOAD, HRRPUA_PEAK (kW/m2), FTP_CRIT, Q_CRIT,
# ABSORPTIVITY, HEIGHT (m), NONBURNABLE_FRAC, P_IGNITION (%), HARDENING_FACTOR, TAU_IGN (s)
TABLE = "".join(f"{i},ST{i:02d},300,300,360,5400,1000000,150,10500,11,0.89,10,{0.6 if i < 4 else 0.5},100,1.0,0.0\n"
                for i in range(0, 14))
# wind fluctuations as in the validation cases (optional, see run_fires.py --fluctuations)
FLUCTUATIONS = ("WIND_FLUCTUATIONS = .TRUE.\nDT_WIND_FLUCTUATIONS = 30.\nWIND_DIRECTION_FLUCTUATION_INTENSITY = 0.15\n"
                "WIND_SPEED_FLUCTUATION_INTENSITY = 0.1\n")
ANCHOR = "WSMFEFF_LOW_MULT = 0.011364\n"
_original = {}


def apply(elm_pilot, fluctuations=False, seed=None):
    """Patch the imported elm_pilot module. Always starts from the module as it was imported, so repeated calls
    in one worker process do not accumulate."""
    if not _original:
        _original.update(namelist=elm_pilot.NAMELIST, table=elm_pilot.BUILDING_FUEL_MODEL_ROWS)
        assert ANCHOR in elm_pilot.NAMELIST and "{spotting}" in elm_pilot.NAMELIST
        assert len(elm_pilot.BUILDING_FUEL_MODEL_ROWS.split("\n")[0].split(",")) == 12, "elm_pilot table changed"
    namelist = _original["namelist"]
    if fluctuations:
        namelist = namelist.replace(ANCHOR, ANCHOR + FLUCTUATIONS)
        namelist = namelist.replace("{spotting}", "&MONTE_CARLO\nSEED = %d\n/\n{spotting}" % seed)
    elm_pilot.NAMELIST = namelist
    elm_pilot.BUILDING_FUEL_MODEL_ROWS = TABLE


def prepare_common(source, target):
    import numpy as np
    from osgeo import gdal, osr
    target.mkdir(parents=True, exist_ok=True)
    for item in source.iterdir():
        link = target / item.name
        if item.name != "baa.tif" and not link.exists():
            link.symlink_to(item)
    ds = gdal.Open(str(source / "baa.tif"))
    area = ds.GetRasterBand(1).ReadAsArray()
    side = np.where(area > 0, np.sqrt(np.where(area > 0, area, 1.0)), -9999).astype(np.float32)
    out = gdal.GetDriverByName("GTiff").Create(str(target / "baa.tif"), ds.RasterXSize, ds.RasterYSize, 1,
                                               gdal.GDT_Float32, options=["COMPRESS=DEFLATE", "ZLEVEL=6"])
    out.SetGeoTransform(ds.GetGeoTransform())
    srs = osr.SpatialReference()
    srs.ImportFromEPSG(26910)
    out.SetProjection(srs.ExportToWkt())
    band = out.GetRasterBand(1)
    band.WriteArray(side)
    band.SetNoDataValue(-9999)
    out.FlushCache()
    valid = side[side > 0]
    print(f"[OK] {target / 'baa.tif'}: building plan dimension, median {np.median(valid):.1f} m "
          f"(mean footprint area median {np.median(area[area > 0]):.0f} m2), {valid.size} building cells")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    prepare_common(args.source, args.out)
