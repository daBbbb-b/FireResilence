"""Ignitions for the regional fires (fires that start anywhere in the two cities) and the 1991 Tunnel Fire case,
written in the manifest format of run_fires.py.

    python build_regional_manifest.py --source paper_draft/inputs/regional/ignition_manifest.json \
        --per-city 2048 --out-manifest WORK/regional_manifest.json --out-units WORK/regional_units.csv

Regional ignitions extend the city-stratified design of the earlier regional panel (Line A, research repository,
src/regional_scenarios.py): every traversable fuel cell within 1 km of Berkeley or Oakland is a candidate,
each city gets the same number of ignitions, and the order is one fixed random permutation of each city's
candidates (PCG64, SeedSequence(20261029).spawn(4)[city]). Taking the first N of that permutation for any N
gives the same first 256 ignitions as the stored panel, which is checked.

Tunnel Fire: the proxy ignition cell of the research repository (nearest traversable cell to a geocode of
7151 Buckingham Blvd, results/l3/tunnel1991_summary.json, row 333, col 596) is rank 1; the traversable cells of
its 3 x 3 neighbourhood follow, to show how much the outcome depends on the exact cell.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

NX = 1085
TUNNEL = (333, 596)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--per-city", type=int, default=2048)
    p.add_argument("--out-manifest", type=Path, required=True)
    p.add_argument("--out-units", type=Path, required=True)
    args = p.parse_args()
    source = json.loads(args.source.read_text(encoding="utf-8"))
    children = np.random.SeedSequence(source["entropy"]).spawn(4)
    ignitions = {}
    for city, child in zip(("Berkeley", "Oakland"), children[:2]):
        candidates = np.asarray(source["candidate_row_major_flat_indices"][city], dtype=np.int64)
        order = np.random.Generator(np.random.PCG64(child)).permutation(candidates)[:args.per_city]
        stored = [r["flat_cell_index"] for r in source["sampled_ignitions"][city]]
        assert order[:len(stored)].tolist() == stored, f"{city}: permutation does not reproduce the stored panel"
        ignitions[f"LA_{city}"] = [{"rank": rank, "row": int(f) // NX, "col": int(f) % NX, "flat_cell_index": int(f)}
                                   for rank, f in enumerate(order.tolist(), start=1)]
    traversable = set().union(*(source["candidate_row_major_flat_indices"][c] for c in ("Berkeley", "Oakland")))
    row0, col0 = TUNNEL
    assert row0 * NX + col0 in traversable
    cells = [(row0, col0)] + [(row0 + dr, col0 + dc) for dr in (-1, 0, 1) for dc in (-1, 0, 1)
                              if (dr, dc) != (0, 0) and (row0 + dr) * NX + col0 + dc in traversable]
    ignitions["TUNNEL"] = [{"rank": rank, "row": r, "col": c, "flat_cell_index": r * NX + c}
                           for rank, (r, c) in enumerate(cells, start=1)]
    args.out_manifest.write_text(json.dumps({"ignitions": ignitions, "per_city": args.per_city,
                                             "source_entropy": source["entropy"]}), encoding="utf-8")
    with args.out_units.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["grid_id"])
        for unit in ignitions:
            w.writerow([unit])
    print(json.dumps({unit: len(v) for unit, v in ignitions.items()}))


if __name__ == "__main__":
    main()
