"""Score a run of ELMFIRE's 2017 Tubbs Fire validation case against VIIRS active-fire detections.

Method of the case report in ELMFIRE_VnV_Suite/cases/Validation/landscape_scale/tubbs_fire: detections up to the
comparison time (12 h after the configured start, 2017-10-09 16:45 UTC) are projected to the model grid and enclosed
by a concave hull (ratio 0.2, no holes); the model footprint is the set of cells that at least half of the ensemble
members burn by the comparison time. Reported: Jaccard, precision, recall, F1 and the ratio of the two areas, plus
the building cells (fuel model 91) inside the model footprint.

    python tubbs_validation_metrics.py CASE_DIR [CASE_DIR ...]      (ELMFIRE python environment: GDAL, shapely)
    python tubbs_validation_metrics.py --table tubbs_validation.csv --suite suite_metrics.json label=CASE_DIR [...]
"""
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys

import numpy as np
from osgeo import gdal, ogr, osr
import shapely

CUTOFF = datetime(2017, 10, 9, 16, 45, tzinfo=timezone.utc)
COMPARISON_S = 43200


def detections(folder):
    ds = ogr.Open(str(next(folder.glob("*.shp"))))
    layer = ds.GetLayer()
    points = []
    for feature in layer:
        date, time = str(feature.GetField("ACQ_DATE")), str(feature.GetField("ACQ_TIME")).zfill(4)
        y, m, d = map(int, re.split(r"[-/]", date)[:3])
        when = datetime(y, m, d, int(time[:2]), int(time[2:4]), tzinfo=timezone.utc)
        geometry = feature.GetGeometryRef()
        points.append((when, geometry.GetX(), geometry.GetY()))
    return points


def score(case):
    case = Path(case)
    members = {}
    for path in sorted((case / "outputs").glob("time_of_arrival_*")):
        m = re.match(r"time_of_arrival_(\d+)_(\d+)\.(tif|bil)$", path.name)
        if m and (int(m[1]) not in members or int(m[2]) > members[int(m[1])][0]):
            members[int(m[1])] = (int(m[2]), path)
    assert members, f"no time-of-arrival rasters in {case / 'outputs'}"
    burned, reference = [], None
    for stamp, path in members.values():
        ds = gdal.Open(str(path))
        toa = ds.GetRasterBand(1).ReadAsArray().astype(float)
        burned.append((toa > 0) & (toa <= COMPARISON_S))
        reference = reference or (ds.GetGeoTransform(), ds.GetProjection(), toa.shape)
    probability = np.mean(burned, axis=0)
    footprint = probability >= 0.5
    gt, wkt, shape = reference
    target = osr.SpatialReference(wkt=wkt)
    source = osr.SpatialReference()
    source.ImportFromEPSG(4326)
    for srs in (source, target):
        srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    transform = osr.CoordinateTransformation(source, target)
    kept = [transform.TransformPoint(x, y)[:2] for when, x, y in detections(case / "data/viirs_observation") if when <= CUTOFF]
    hull = shapely.concave_hull(shapely.MultiPoint(kept), ratio=0.2, allow_holes=False)
    cols, rows = np.meshgrid(np.arange(shape[1]) + 0.5, np.arange(shape[0]) + 0.5)
    observed = shapely.contains_xy(hull, gt[0] + cols * gt[1], gt[3] + rows * gt[5])
    tp, fp, fn = (footprint & observed).sum(), (footprint & ~observed).sum(), (~footprint & observed).sum()
    # building cells of the validation case itself (a variant made by tubbs_input_test.py keeps them in fbfm40b_original.tif)
    fuels = case / "data/archive_payload/fuels_weather"
    fuel_ds = gdal.Open(str(fuels / ("fbfm40b_original.tif" if (fuels / "fbfm40b_original.tif").is_file() else "fbfm40b.tif")))
    building = fuel_ds.GetRasterBand(1).ReadAsArray() == 91
    result = {"case": case.name, "members": len(members), "detections_used": len(kept),
              "observed_cells": int(observed.sum()), "predicted_cells": int(footprint.sum()),
              "jaccard": tp / (tp + fp + fn), "precision": tp / max(tp + fp, 1), "recall": tp / (tp + fn),
              "f1": 2 * tp / (2 * tp + fp + fn), "area_ratio": footprint.sum() / observed.sum(),
              "building_cells_in_observed": int((building & observed).sum()),
              "building_cells_burned_in_footprint": int((building & footprint).sum()),
              "building_cells_burned_in_observed": int((building & footprint & observed).sum()),
              "mean_member_cells": float(np.mean([b.sum() for b in burned])),
              "mean_member_building_cells": float(np.mean([(b & building).sum() for b in burned]))}
    # each ensemble member on its own: what a single run would score
    single = np.array([[(b & observed).sum() / (b | observed).sum(), (b & observed).sum() / max(b.sum(), 1),
                        (b & observed).sum() / observed.sum()] for b in burned])
    for k, name in enumerate(("jaccard", "precision", "recall")):
        result[f"member_{name}_median"] = float(np.median(single[:, k]))
        result[f"member_{name}_min"] = float(single[:, k].min())
        result[f"member_{name}_max"] = float(single[:, k].max())
    (case / "validation_metrics.json").write_text(json.dumps(result, indent=1))
    return result


if __name__ == "__main__":
    import argparse
    import csv

    gdal.UseExceptions()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="+", help="CASE_DIR, or label=CASE_DIR for the table")
    parser.add_argument("--table", type=Path, help="also write one row per case to this CSV")
    parser.add_argument("--suite", type=Path, help="metrics.json stored with the validation suite; added to the table as 'suite_stored'")
    args = parser.parse_args()
    rows = []
    for item in args.cases:
        label, folder = item.split("=", 1) if "=" in item else (Path(item).name, item)
        result = score(folder)
        print(json.dumps(result))
        rows.append({"run": label, **result})
    if args.table:
        if args.suite:
            stored = json.loads(args.suite.read_text())
            rows.append({"run": "suite_stored", "case": "stored with ELMFIRE", "members": stored["output_completeness"]["members_found"],
                         "observed_cells": stored["true_positive_cells"] + stored["false_negative_cells"],
                         "predicted_cells": stored["true_positive_cells"] + stored["false_positive_cells"],
                         **{k: stored[k] for k in ("jaccard", "precision", "recall", "f1", "area_ratio")}})
        with args.table.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
