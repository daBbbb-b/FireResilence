"""Homeowners premiums by ZIP code against the burn probability of the regional fires.

    python insurance_vs_burn.py --burn OUT/burn_probability.npz --zcta ZCTA.shp --sb824 sb824_all.csv \
        --fio fio_pcmi_2018_2022.xlsx --squares squares.csv --out OUT/insurance_zip.csv

Model side, per ZIP code tabulation area: the mean burn probability of its buildings (each building cell weighted
by the number of Overture buildings in it) under each wind, i.e. the chance that a fire started at a random
burnable cell within 1 km of Berkeley or Oakland reaches the building within 240 minutes, and the share of its
buildings that lie inside the 111 study squares.

Insurance side, homeowners policies (policy type HO) of the SB 824 report of the California Department of
Insurance, calendar years 2021-2023 pooled: earned premium per earned exposure (average annual premium),
the same per 1,000 dollars of coverage A, the insurers' own fire risk scores (average score, share of policies
scored high or extreme), and fire and smoke losses per earned exposure 2018-2023. From the FIO/NAIC data, the
premium per policy in 2022.
"""
import argparse
import csv

import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio import features
from rasterio.transform import Affine
from scipy.stats import spearmanr

WINDS = ("onshore", "diablo", "diablo_extreme")
LOSS = [f"{c} Cov{a} {p} Losses" for c in ("NonCat", "Cat") for a in ("A", "C") for p in ("Fire", "Smoke")]


def model_side(burn, zcta, squares):
    z = np.load(burn)
    gt = z["geotransform"]
    shape = z["building"].shape
    transform = Affine(gt[1], gt[2], gt[0], gt[4], gt[5], gt[3])
    zones = gpd.read_file(zcta).to_crs(26910)
    zones = zones[zones["ZCTA5CE20"].str.match(r"^94[67]")]
    bounds = (gt[0], gt[3] + gt[5] * shape[0], gt[0] + gt[1] * shape[1], gt[3])
    zones = zones.cx[bounds[0]:bounds[2], bounds[1]:bounds[3]].reset_index(drop=True)
    ids = features.rasterize(((g, i + 1) for i, g in enumerate(zones.geometry)), out_shape=shape,
                             transform=transform, fill=0, dtype="int32")
    weight = np.where(z["building"], z["building_count"], 0).astype(np.float64)
    if "p_annual" in z.files:       # annual_burn.py
        prob = {k[2:]: z[k].astype(np.float64) for k in ("p_annual", "p_diablo_fire", "p_onshore_fire")}
    else:                           # burn_probability.py
        prob = {w: (z[f"count_{w}_Berkeley"].astype(np.float64) + z[f"count_{w}_Oakland"]) / 4096 for w in WINDS}
    ny, nx = shape
    xs = gt[0] + gt[1] * (np.arange(nx) + 0.5)
    ys = gt[3] + gt[5] * (np.arange(ny) + 0.5)
    inside = np.zeros(shape, bool)
    for gid in squares:
        a, b = (int(v) for v in gid.split("_")[1:])
        inside |= np.outer(np.floor(ys / 1500) == b, np.floor(xs / 1500) == a)
    rows = []
    for i, zip_code in enumerate(zones["ZCTA5CE20"], start=1):
        m = ids == i
        wsum = weight[m].sum()
        if wsum == 0:
            continue
        row = {"zip": zip_code, "buildings": wsum, "share_in_squares": weight[m & inside].sum() / wsum}
        for w in prob:
            row[f"p_{w}"] = float((prob[w][m] * weight[m]).sum() / wsum)
            row[f"p90_{w}"] = float(np.quantile(prob[w][m & (weight > 0)], 0.9))
        rows.append(row)
    return pd.DataFrame(rows)


def insurance_side(sb824, fio):
    d = pd.read_csv(sb824, dtype={"ZIP Code": str})
    d = d[(d["Policy Type"] == "HO") & d["ZIP Code"].str.match(r"^94[67]")]
    d["Calendar Year"] = d["Calendar Year"].astype(int)
    allc = d[d.Source == "All Companies"].copy()
    allc["covA_x_exp"] = allc["Avg Cov A"] * allc["Earned Exp"]
    allc["loss"] = allc[LOSS].fillna(0).sum(axis=1)
    recent = allc[allc["Calendar Year"] >= 21].groupby("ZIP Code")[["Earned Prem", "Earned Exp", "covA_x_exp"]].sum()
    out = pd.DataFrame({"premium": recent["Earned Prem"] / recent["Earned Exp"],
                        "cov_a": recent["covA_x_exp"] / recent["Earned Exp"],
                        "policies": recent["Earned Exp"] / 3})
    out["rate_per_1000"] = out["premium"] / out["cov_a"] * 1000
    hist = allc.groupby("ZIP Code")[["loss", "Earned Exp"]].sum()
    out["fire_loss_per_policy_2018_2023"] = hist["loss"] / hist["Earned Exp"]
    scored = d[(d.Source == "Fire Risk Scores") & (d["Calendar Year"] >= 21)].copy()
    tiers = ["Count N", "Count L", "Count M", "Count H", "Count E"]
    scored[tiers] = scored[tiers].fillna(0)
    t = scored.groupby("ZIP Code")[tiers].sum()
    out["share_high_extreme"] = (t["Count H"] + t["Count E"]) / t.sum(axis=1)
    scored["score_x_n"] = scored["Avg Fire Risk"] * scored[tiers].sum(axis=1)
    s = scored.groupby("ZIP Code")[["score_x_n"]].sum()
    out["insurer_fire_score"] = s["score_x_n"] / t.sum(axis=1)
    if fio:
        f = pd.read_excel(fio, sheet_name="Supporting Underlying Metrics")
        f = f[f["Year"] == 2022]
        f["zip"] = f["ZIP Code"].astype(int).astype(str).str.zfill(5)
        out = out.join(f.set_index("zip")["Premiums Per Policy"].rename("fio_premium_2022"), how="left")
    return out.rename_axis("zip").reset_index()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--burn", required=True)
    p.add_argument("--zcta", required=True)
    p.add_argument("--sb824", required=True)
    p.add_argument("--fio", default=None)
    p.add_argument("--squares", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-share", type=float, default=0.5)
    args = p.parse_args()
    squares = [r["grid_id"] for r in csv.DictReader(open(args.squares))]
    table = model_side(args.burn, args.zcta, squares).merge(insurance_side(args.sb824, args.fio), on="zip", how="inner")
    if "p_annual" in table:
        # expected yearly wildfire loss of an average policy if a building that burns is a total loss of coverage A
        table["wildfire_eal"] = table["p_annual"] * table["cov_a"]
        table["wildfire_eal_share_of_premium"] = table["wildfire_eal"] / table["premium"]
    table.to_csv(args.out, index=False)
    core = table[(table.share_in_squares >= args.min_share) & (table.policies >= 100)]
    print(core.round(5).to_string(index=False))
    layers = [c[2:] for c in table.columns if c.startswith("p_")]
    for w in layers:
        for col in ("premium", "rate_per_1000", "share_high_extreme", "insurer_fire_score", "fire_loss_per_policy_2018_2023"):
            r, pv = spearmanr(core[f"p_{w}"], core[col], nan_policy="omit")
            print(f"[OK] Spearman p_{w} vs {col}: {r:.2f} (p={pv:.3f}, n={core[col].notna().sum()})")


if __name__ == "__main__":
    main()
