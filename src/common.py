"""Project-local paths, provenance, atomic files, and configuration."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]


def path(relative: str) -> Path:
    result = (ROOT / relative).resolve()
    if not result.is_relative_to(ROOT):
        raise ValueError(f"Task files must stay inside project: {relative}")
    return result


def initialize() -> None:
    for folder in ["data/raw/census", "data/raw/acs", "data/raw/fhsz", "data/raw/osm",
                   "data/processed/communities", "data/processed/networks", "data/processed/grids",
                   "data/processed/baseline_od", "output/simulations", "output/summaries",
                   "output/figures", "output/maps/assets", "temp/osm", "temp/matplotlib",
                   "temp/jupyter", "temp/python"]:
        path(folder).mkdir(parents=True, exist_ok=True)
    for folder in ["data/processed/grid1500/units", "data/processed/grid1500/networks",
                   "data/processed/grid1500/grids", "data/processed/grid1500/baseline_od",
                   "data/raw/fhsz/grid1500", "output/grid1500/simulations",
                   "output/grid1500/summaries", "output/grid1500/figures",
                   "output/grid1500/maps/assets"]:
        path(folder).mkdir(parents=True, exist_ok=True)
    os.environ["MPLCONFIGDIR"] = str(path("temp/matplotlib"))
    os.environ["IPYTHONDIR"] = str(path("temp/jupyter"))
    os.environ["JUPYTER_RUNTIME_DIR"] = str(path("temp/jupyter"))
    os.environ["TMP"] = os.environ["TEMP"] = str(path("temp"))


def config(filename: str = "configs/default.json") -> dict:
    cfg = json.loads(path(filename).read_text(encoding="utf-8"))
    if cfg["times_min"][0] != 0 or cfg["times_min"] != sorted(set(cfg["times_min"])):
        raise ValueError("times_min must start at zero and increase strictly")
    if cfg["study_grid_m"] != 1500 or cfg["od_scope"] != "strict_internal" or cfg["buffer_m"] != 0:
        raise ValueError("This model uses 1500 m square units and strictly internal routing")
    if cfg["scenarios"] < 2:
        raise ValueError("Need at least two independent ignition scenarios")
    return cfg


def fingerprint(cfg: dict) -> str:
    return hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest()[:16]


def atomic_json(target: Path, value) -> None:
    tmp = target.with_name(target.name + ".part")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    tmp.replace(target)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def file_sha256(target: Path) -> str:
    h = hashlib.sha256()
    with target.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def log(message: str) -> None:
    print(f"[{utc_now()[11:19]} UTC] {message}", flush=True)
