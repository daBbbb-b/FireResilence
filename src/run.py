"""Run from anywhere: python -m src.run [all|data|network|simulate|visualize|validate]."""
from __future__ import annotations

import argparse
import json
import platform
import sys
import traceback

from .common import (ROOT, atomic_json, config, file_sha256, fingerprint,
                     initialize, log, path, utc_now)


def run_signature(cfg):
    import hashlib
    sources = [ROOT / "src" / f for f in ["common.py", "acquire.py", "network.py", "simulate.py", "study_grid.py"]]
    input_files = [path("data/processed/grid1500/units/units.parquet"),
                   path("data/processed/grid1500/units/hazards.parquet"),
                   path("data/processed/networks/master.graphml")]
    # Data identity and model code are part of checkpoint validity, not just config.
    payload = fingerprint(cfg) + "".join(file_sha256(p) for p in sources + input_files if p.exists())
    return hashlib.sha256(payload.encode()).hexdigest()[:24]


def main():
    initialize()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", nargs="?", default="all",
                        choices=["all", "data", "network", "simulate", "visualize", "validate"])
    parser.add_argument("--config", default="configs/default.json")
    parser.add_argument("--limit", type=int, help="Smoke test: first N communities (prefers populated communities)")
    parser.add_argument("--unit-id", "--geoid", dest="geoid", help="Run one exact study-grid ID")
    parser.add_argument("--rebuild-data", action="store_true", help="Rebuild processed static data from raw caches")
    args = parser.parse_args()
    cfg = config(args.config)
    if args.rebuild_data:
        for p in ["data/processed/grid1500/units/units.parquet", "data/processed/grid1500/units/hazards.parquet"]:
            path(p).unlink(missing_ok=True)
    from .acquire import hazards
    from .study_grid import prepare
    communities = prepare(cfg)
    hazard = hazards(cfg, communities)
    if args.stage == "data":
        return
    from .network import master_graph
    if args.stage in ["all", "network", "simulate"]:
        master = master_graph(cfg, communities)
        if args.stage == "network":
            return
    signature = run_signature(cfg)
    manifest = {"config": cfg, "run_fingerprint": signature, "started_utc": utc_now(),
                "python": sys.version, "platform": platform.platform(), "project_root": str(ROOT),
                "selection": {"limit": args.limit, "geoid": args.geoid}}
    if args.stage in ["all", "simulate"]:
        import osmnx as ox
        import shapely
        from .simulate import simulate_community, summarize
        # Prepared geometry accelerates exact center-in-land tests, especially
        # tiny disconnected land fragments in county-wide water block groups.
        # This is an in-memory spatial index; geometry and model are unchanged.
        shapely.prepare(communities.land_geometry.array)
        master_nodes, master_edges = ox.graph_to_gdfs(master)
        selected = communities
        if args.geoid:
            selected = selected.loc[selected.GEOID == args.geoid]
            if not len(selected):
                raise ValueError(f"Unknown GEOID: {args.geoid}")
        elif args.limit:
            selected = selected.sort_values("population_estimate", ascending=False).head(args.limit)
        atomic_json(path("output/grid1500/summaries/run_manifest.json"), manifest)
        errors = []
        for position, (_, community) in enumerate(selected.iterrows(), 1):
            log(f"Community {position}/{len(selected)}: {community.GEOID}")
            try:
                simulate_community(cfg, community, hazard, master_nodes, master_edges, signature)
            except Exception as exc:
                errors.append({"GEOID": str(community.GEOID), "error": str(exc), "traceback": traceback.format_exc()})
                log(f"FAILED {community.GEOID}: {exc}")
            atomic_json(path("output/grid1500/summaries/errors.json"), errors)
        raw, summary, report = summarize(cfg, communities, signature)
        log(f"Summary: {report['completed_communities']}/{report['expected_communities']} completed")
        if errors:
            raise RuntimeError(f"{len(errors)} communities failed; see output/grid1500/summaries/errors.json")
    if args.stage in ["all", "visualize"]:
        from .visualize import render
        render(cfg, communities)
    if args.stage in ["all", "validate"]:
        from .validate import validate
        validate(cfg, communities, require_all=not (args.limit or args.geoid))


if __name__ == "__main__":
    main()
