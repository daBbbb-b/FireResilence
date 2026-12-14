"""Refresh and package the offline map: python -B -m src.share_map."""
from __future__ import annotations

import json
from pathlib import PurePosixPath
import zipfile

from .common import atomic_json, config, file_sha256, initialize, log, path, utc_now

README = """Berkeley–Oakland wildfire grid explorer / 网格火灾交互地图

How to open
1. Extract the entire ZIP first. Do not open the HTML inside the ZIP preview.
2. Open explorer.html in a desktop browser (Chrome, Edge or Firefox).
3. Keep the assets folder next to explorer.html; do not send the HTML alone.

No Python, installation, API key, server, or internet connection is required.

Controls
- Study grid, Ignition scenario, Time: select the square, the ignition scenario and the time.
- Fire hazard zones (FHSZ), Census block group boundaries: toggle only the layers of the left overview map.
- Result fill opacity: lower it to see the base map; raise it to emphasize the metric.
- Both maps support scroll zoom and drag pan; click an overview square to select it.

Layers
- The left map background uses only Census boundaries and FHSZ; it has no region-wide road base map.
- The zoomed map on the right does not show the FHSZ or Census base layers; it shows only the simulated fire footprint, internal roads and nodes.
- FHSZ: Moderate yellow, High orange, Very High red, NonWildland light gray; areas not covered are not colored.
- Census boundaries: the real block group boundaries for ACS 2024, thin light gray lines, shown only on the left map.
- 1.5×1.5 km squares: the current study unit; a different layer from the Census boundaries.
- Gray/red roads on the right: roads strictly inside the square that are available/affected in the model.
- The blue area is the simulated fire footprint, shown separately from the static FHSZ classes.
  FHSZ indicates static hazard severity, not the simulated fire footprint.
  OD routes cannot leave their study square.

Interpretation
Each 1.5 km square has 10 independent local ignitions and snapshots at
0, 30, 60, 90 and 120 minutes. Time 0 is the no-fire baseline.
Connectivity and Efficiency use fixed baseline-reachable ordered internal OD
pairs, excluding self-pairs. Efficiency = baseline shortest road distance /
disrupted shortest road distance; disconnected pairs contribute zero.
Each square has its own fire scenarios; the overview is not one shared wildfire.
Population exposure assumes uniform area-weighted density. Missing road metrics
are explicitly marked, not filled with zero. Ten draws are a workflow example,
not a claim of Monte Carlo convergence.

Tables
tables/static_attributes.csv: area-weighted Census attributes for each study grid.
tables/monte_carlo_summary.csv: mean, sample standard deviation, min/max and count.
GEOID is a compatibility alias for grid_id; source Census IDs are different.

Attribution
Roads © OpenStreetMap contributors, Open Database License (ODbL).
https://www.openstreetmap.org/copyright
Census boundaries and ACS data: U.S. Census Bureau, 2024 ACS 5-year geography/data.
FHSZ: CAL FIRE LRA 2025 and SRA effective April 1, 2024.

This is a map/results review package, not a complete computational reproduction bundle.

------------------------------------------------------------
中文说明

网格火灾交互地图

打开方式
1. 先将 ZIP 完整解压到一个文件夹。不要直接在压缩包预览中打开。
2. 双击 explorer.html，用 Chrome、Edge 或 Firefox 打开。
3. 保留 explorer.html 与 assets 文件夹的相对位置。

无需 Python、安装软件、API 密钥或互联网连接。

使用
- Study grid、Ignition scenario、Time：选择方格、起火情景、时间。
- Fire hazard zones (FHSZ)、Census block group boundaries：仅切换左侧概览底图图层。
- Result fill opacity：调低以看清底图；调高以突出指标。
- 两幅地图均可滚轮缩放、拖动平移；左图可点击选择方格。

图层
- 左图背景仅使用 Census 边界和 FHSZ，不包含全区域道路底图。
- 右侧放大图不显示 FHSZ 或 Census 底图，仅显示模拟火场、内部道路和节点。
- FHSZ：Moderate 黄色、High 橙色、Very High 红色，NonWildland 浅灰色；未覆盖区不着色。
- Census 边界：ACS 2024 对应的真实 block group 边界，浅灰色细线，仅在左图显示。
- 1.5×1.5 km 方格：当前研究单元，和 Census 边界不是同一层。
- 右图灰/红道路：模型中可用/受灾的严格方格内部道路。
- 蓝色范围为模拟火场，与静态 FHSZ 等级分开显示。

此包是地图查看与结果讨论包，不包含完整模拟代码和原始数据。
"""


def build_package(refresh=True):
    initialize()
    if refresh:
        from .visualize import refresh_viewer
        refresh_viewer()
    maps = path("output/grid1500/maps")
    share = path("output/grid1500/share")
    share.mkdir(exist_ok=True)
    cfg = config()
    report = json.loads(path("output/grid1500/summaries/run_report.json").read_text(encoding="utf-8"))
    if report["missing_communities"]:
        raise RuntimeError("Cannot label a package complete while study grids are missing")
    assets = sorted((maps / "assets").glob("*.js"))
    unit_assets = [a for a in assets if a.name.startswith("G1500_")]
    if len(unit_assets) != report["expected_communities"] or not (maps / "assets/basemap.js").exists():
        raise RuntimeError("Missing study-grid or basemap asset")
    (maps / "README_SHARE.txt").write_text(README, encoding="utf-8")
    files = {"explorer.html": maps / "explorer.html", "README.txt": maps / "README_SHARE.txt",
             "basemap_metadata.json": maps / "basemap_metadata.json",
             "tables/static_attributes.csv": path("data/processed/grid1500/units/static_attributes.csv"),
             "tables/monte_carlo_summary.csv": path("output/grid1500/summaries/monte_carlo_summary.csv")}
    files.update({"assets/" + a.name: a for a in assets})
    files["README.md"] = path("README.md")
    files["README_DETAILED.md"] = path("README_DETAILED.md")
    manifest = {"created_utc": utc_now(), "study_grid_count": len(unit_assets),
                "valid_road_metric_grids": report["valid_communities"], "scenarios_per_grid": cfg["scenarios"],
                "times_min": cfg["times_min"], "offline": True,
                "entrypoint": "explorer.html", "files": {name: {"bytes": p.stat().st_size,
                     "sha256": file_sha256(p)} for name, p in files.items()}}
    manifest_file = share / "package_manifest.json"
    atomic_json(manifest_file, manifest)
    files["package_manifest.json"] = manifest_file
    archive = share / "wildfire_grid1500_map.zip"
    temporary = share / "wildfire_grid1500_map.zip.part"
    with zipfile.ZipFile(temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for name, source in files.items():
            z.write(source, str(PurePosixPath("wildfire_grid1500_map") / name))
    temporary.replace(archive)
    with zipfile.ZipFile(archive) as z:
        bad = z.testzip()
        if bad:
            raise RuntimeError(f"Archive checksum failed: {bad}")
    atomic_json(share / "package_validation.json", {"passed": True, "archive_bytes": archive.stat().st_size,
                "archive_sha256": file_sha256(archive), "files": len(files), "grid_assets": len(unit_assets)})
    log(f"Share ZIP ready: {archive.name}, {archive.stat().st_size / 1e6:.2f} MB")
    return archive


if __name__ == "__main__":
    build_package()
