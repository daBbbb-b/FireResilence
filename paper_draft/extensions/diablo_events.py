"""Offshore (Diablo) wind events at Oakland airport, 1973-2025, from NOAA's hourly surface observations.

    python diablo_events.py --isd DIR_WITH_KOAK_<year>.csv --out OUT [--top 8]

KOAK (USAF-WBAN 724930-23230) hourly routine reports (SAO / FM-15), files from the noaa-global-hourly-pds bucket.
A Diablo hour has wind from 330-100 degrees at 15 mph or more and relative humidity of 30% or less (on the day of
the 1991 Tunnel Fire KOAK reported NNE-NE 23 mph, 31-33 C, 16-18% from 18 to 21 UTC). Diablo hours less than
6 hours apart form one event. Events are ranked by the largest Fosberg fire weather index of their hours.

Writes OUT/koak_hourly.csv (hourly series with the Diablo flag), OUT/diablo_events.csv (every event) and
OUT/diablo_events_top.json: for the TOP events the hourly weather from one hour before the first Diablo hour to
nine hours after the last (a fire started in the last Diablo hour runs 8 hours) (speed mph, direction from, temperature C, relative humidity %, dead fuel moisture of
1, 10 and 100 h fuels in %), the Diablo hours as offsets from the start of the series, and the event statistics.
The simulated events are evenly spaced in the severity ranking of the fire-season events (September-December, at
least 3 Diablo hours), so each stands for the same share of them; the Tunnel Fire event is added for validation.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

MPS_TO_MPH = 2.23694


def load(path):
    d = pd.read_csv(path, usecols=["DATE", "REPORT_TYPE", "WND", "TMP", "DEW"], dtype=str)
    routine = d[d.REPORT_TYPE.str.strip().isin(["SAO", "FM-15"])]
    d = routine if len(routine) else d
    w, t, td = (d[c].str.split(",", expand=True) for c in ("WND", "TMP", "DEW"))
    out = pd.DataFrame({"time": pd.to_datetime(d.DATE), "dir": pd.to_numeric(w[0], errors="coerce"),
                        "mph": pd.to_numeric(w[3], errors="coerce") / 10 * MPS_TO_MPH,
                        "T": pd.to_numeric(t[0], errors="coerce") / 10, "Td": pd.to_numeric(td[0], errors="coerce") / 10})
    bad = ["3", "7"]                    # ISD quality codes "erroneous"; "suspect" (2, 6) is kept
    out.loc[w[1].str.strip().isin(bad).to_numpy(), "dir"] = np.nan
    out.loc[w[4].str.strip().isin(bad).to_numpy(), "mph"] = np.nan
    out.loc[t[1].str.strip().isin(bad).to_numpy(), "T"] = np.nan
    out.loc[td[1].str.strip().isin(bad).to_numpy(), "Td"] = np.nan
    out.loc[(out.dir == 999) | (out.mph == 0), "dir"] = np.nan
    out.loc[out.mph > 200, "mph"] = np.nan
    out.loc[out["T"] > 90, "T"] = np.nan
    out.loc[out.Td > 90, "Td"] = np.nan
    return out


def rh(T, Td):
    es = lambda x: 6.112 * np.exp(17.67 * x / (x + 243.5))
    return np.clip(100 * es(Td) / es(T), 1, 100)


def emc(T, H):
    """Equilibrium moisture content of dead fuel, % (Simard 1968), T in F, H in %."""
    return np.where(H < 10, 0.03229 + 0.281073 * H - 0.000578 * H * T,
                    np.where(H < 50, 2.22749 + 0.160107 * H - 0.01478 * T,
                             21.0606 + 0.005565 * H ** 2 - 0.00035 * H * T - 0.483199 * H))


def ffwi(T, H, mph):
    m = emc(T, H) / 30.0
    eta = 1 - 2 * m + 1.5 * m ** 2 - 0.5 * m ** 3
    return eta * np.sqrt(1 + mph ** 2) / 0.3002


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--isd", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--top", type=int, default=8, help="events simulated: evenly spaced in the severity ranking of the "
                                                         "fire-season events, so that each stands for an equal share")
    p.add_argument("--months", type=lambda s: [int(m) for m in s.split(",")], default=[9, 10, 11, 12])
    p.add_argument("--include", type=lambda s: s.split(","), default=["E1991102019"],
                   help="events always simulated (the 1991 Tunnel Fire)")
    p.add_argument("--min-mph", type=float, default=15.0)
    p.add_argument("--max-rh", type=float, default=30.0)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    raw = pd.concat([load(f) for f in sorted(args.isd.glob("KOAK_*.csv"))])
    raw["hour"] = raw.time.dt.round("h")
    hourly = raw.sort_values("time").groupby("hour").last()
    full = pd.date_range(hourly.index.min(), hourly.index.max(), freq="h")
    observed = hourly.reindex(full)
    h = observed.copy()
    h["RH"] = rh(h["T"], h["Td"])
    rad = np.radians(h.dir)
    u, v = (np.sin(rad) * h.mph).interpolate(limit=3), (np.cos(rad) * h.mph).interpolate(limit=3)
    h["dir_filled"] = (np.degrees(np.arctan2(u, v)) % 360).ffill(limit=6)
    for c in ("mph", "T", "RH"):
        h[c] = h[c].interpolate(limit=3)
    h["observed"] = observed.mph.notna()
    offshore = (h.dir >= 330) | (h.dir <= 100)
    h["diablo"] = offshore & (h.mph >= args.min_mph) & (h.RH <= args.max_rh) & h.observed
    TF = h["T"] * 9 / 5 + 32
    h["ffwi"] = ffwi(TF, h.RH, h.mph)
    h["m1"] = np.clip(emc(TF, h.RH), 2, 35)
    h["m10"] = h.m1 + 1.0
    h["m100"] = h.m1 + 2.5
    h.index.name = "time_utc"
    h.to_csv(args.out / "koak_hourly.csv", float_format="%.3f")

    hours = h.index[h.diablo]
    events, start, last = [], None, None
    for t in hours:
        if last is None or (t - last) > pd.Timedelta(hours=6):
            if start is not None:
                events.append((start, last))
            start = t
        last = t
    if start is not None:
        events.append((start, last))
    rows = []
    for i, (a, b) in enumerate(events):
        seg = h.loc[a:b]
        d = seg[seg.diablo]
        rows.append({"event": f"E{a:%Y%m%d%H}", "start_utc": a, "end_utc": b, "diablo_hours": int(len(d)),
                     "max_mph": d.mph.max(), "mean_mph": d.mph.mean(), "min_rh": d.RH.min(), "max_T": d["T"].max(),
                     "max_ffwi": d.ffwi.max(), "min_m1": d.m1.min()})
    ev = pd.DataFrame(rows).sort_values("max_ffwi", ascending=False)
    ev.to_csv(args.out / "diablo_events.csv", index=False, float_format="%.2f")
    years = h.groupby(h.index.year).agg(observed_hours=("observed", "sum"), diablo_hours=("diablo", "sum"))
    years.to_csv(args.out / "diablo_hours_by_year.csv")

    season = ev[ev.start_utc.dt.month.isin(args.months) & (ev.diablo_hours >= 3)].reset_index(drop=True)
    picks = sorted(set(np.linspace(0, len(season) - 1, args.top).round().astype(int).tolist()))
    chosen = season.loc[picks]
    for name in args.include:
        if name not in set(chosen.event):
            chosen = pd.concat([chosen, season[season.event == name]])
    season.to_csv(args.out / "diablo_events_season.csv", index=False, float_format="%.2f")
    top = []
    for _, e in chosen.iterrows():
        a, b = e.start_utc - pd.Timedelta(hours=1), e.end_utc + pd.Timedelta(hours=9)
        seg = h.loc[a:b]
        top.append({"event": e.event, "start_utc": str(a), "hours": len(seg),
                    "diablo_offsets_h": [int(k) for k, flag in enumerate(seg.diablo) if flag],
                    "stats": {k: (float(e[k]) if isinstance(e[k], (float, np.floating)) else int(e[k]))
                              for k in ("diablo_hours", "max_mph", "mean_mph", "min_rh", "max_T", "max_ffwi")},
                    "series": {c: [round(float(x), 2) for x in seg[c].fillna(seg[c].median())]
                               for c in ("mph", "dir_filled", "T", "RH", "m1", "m10", "m100")}})
    (args.out / "diablo_events_top.json").write_text(json.dumps(top, indent=1))
    print(ev.head(25).to_string(index=False))
    print(years.tail(12).to_string())
    print(json.dumps({"events": len(ev), "diablo_hours": int(h.diablo.sum()), "observed_hours": int(h.observed.sum())}))


if __name__ == "__main__":
    main()
