# Code: from data downloads to mitigation comparisons

This is the complete code producing all results in the parent README, copied unchanged from our project repository with its original directory structure. Run all commands from this folder (`code/`).

## Preparation

- Python 3.11 or newer: `pip install -r requirements.txt`.
- The ELMFIRE component (`scripts/elmfire/`) runs on Linux. Compile ELMFIRE v1.1 with `-D_SMOKE -D_WUI -D_UMDSPOTTING -D_SUPPRESSION`, then install a Python environment with GDAL. On our 16-core machine, 10,000 fires took about four hours.
- Data: the team's Drive CEE263H folder contains, under `old_versions/`, `rekindle_elmfire_line_data_2026-11-03.zip`. Extract it here so that `data/`, `results/`, and `temp/` sit alongside `scripts/`. Any step below can resume from the package's intermediate results.
- Paths: V2 square files are in the package's `v2_assets/`. Scripts default to our local paths; pass `--assets v2_assets` when running.

## Execution order

| Step | Command | Output |
|---|---|---|
| 1. Download raw data (optional; processed results are in the package) | `python -m scripts.fetch_osm_network`, plus  `fetch_landfire_fuels`, `fetch_landfire_canopy`, `fetch_dem`, `fetch_fhsz`, `fetch_tiger_units`, `fetch_acs2024` | `data/raw/`, `data/processed/` |
| 2. Build 60 m road contact index, exits, and residential origins | `python -m scripts.build_road_exposure`, `python -m scripts.build_regional_access`, `python -m scripts.build_ignition_manifest` | `temp/road_exposure_index.npz`, `results/regional/` |
| 3. Simplified fire (6 m/min), 32 ignitions per square | `python -m scripts.run_line_b --assets v2_assets`, `python -m scripts.analyze_line_b --assets v2_assets` | `results/line_b/` (including ignition manifest and population per square) |
| 4. Prepare ELMFIRE inputs | `python scripts/elmfire/elm_pilot.py prepare --data elmfire_work/elmfire_data --work elmfire_work`, `python scripts/elmfire/build_wui_rasters.py --work elmfire_work`, `python -m scripts.build_allcell_index` | `elmfire_work/common/`, `temp/road_exposure_index_allcells.npz` |
| 5. Run ELMFIRE | `python scripts/elmfire/run_batch.py --work elmfire_work --manifest results/line_b/ignition_manifest.json --units results/line_b/unit_summary.csv --variant W --winds diablo,onshore --ranks 1-32` | `elmfire_work/arrivals/` |
| 6. Convert fires to road failures and loss | `python -m scripts.run_line_c --work elmfire_work --variant W --winds diablo,onshore --ranks 1-32 --assets v2_assets --urban elmfire_work/common/urban_mask.npy --out results/line_c_k32`, `python -m scripts.analyze_line_c --ranks 1-32 --out results/line_c_k32` | `results/line_c_k32/` |
| 7. Risk tiers and population groups | `python -m scripts.analyze_tiers_drivers`, `python -m scripts.analyze_priority_groups --assets v2_assets` | `results/l5_tiers_drivers/`, `results/l5_priority_groups/` |
| 8. Mitigation: select roads | `python -m scripts.mitigation_c select --work elmfire_work --assets v2_assets` | `results/l5_mitigation/selection.json` |
| 9. Mitigation: rerun ELMFIRE after vegetation clearance | `python scripts/elmfire/run_treated.py --work elmfire_work --selection results/l5_mitigation/selection.json --manifest results/line_b/ignition_manifest.json` | `elmfire_work/arrivals/*_W-B30.npz`, `*_W-B60.npz` |
| 10. Mitigation: evaluate and summarize | `python -m scripts.mitigation_c evaluate --work elmfire_work --assets v2_assets`, `python -m scripts.mitigation_c analyze` | `results/l5_mitigation/` |

## Notes

- The final part of step 3's `analyze_line_b` compares against our regional-fire results (Line A), which are absent from the package, so execution stops at that comparison. Earlier outputs and square populations are already in `results/line_b/`.
- Documents referenced by the code, such as `research/DESIGN_DECISIONS.md`, remain in our project repository and were not copied here. They record rules established before each calculation.
- A road is considered closed when a cell burns within 60 m. Loss is the proportion of the square's road nodes burned or disconnected from all exits at 120 minutes.

# 代码：从下载数据到减灾比较

这里是算出上一层 README 里所有结果的完整代码，从我们自己的项目仓库原样复制，保留原来的目录结构。所有命令都在本文件夹（`code/`）里运行。

## 准备

- Python 3.11 或以上，`pip install -r requirements.txt`。
- ELMFIRE 部分（`scripts/elmfire/`）要在 Linux 上运行：先编译 ELMFIRE v1.1（编译选项 `-D_SMOKE -D_WUI -D_UMDSPOTTING -D_SUPPRESSION`），再装带 GDAL 的 Python 环境。我们用的是一台 16 核机器，1 万场火大约 4 小时。
- 数据：小组 Drive 的 CEE263H 文件夹的 `old_versions/` 里有数据包 `rekindle_elmfire_line_data_2026-11-03.zip`。把它解压到本文件夹，`data/`、`results/`、`temp/` 就会和 `scripts/` 在同一层，下面任何一步都可以直接从包里的中间结果接着算，不用从头跑。
- 路径：V2 的方格文件在数据包的 `v2_assets/`。脚本里默认的是我们本机的路径，运行时要加 `--assets v2_assets`。

## 运行顺序

| 步骤 | 命令 | 产出 |
|---|---|---|
| 1. 下载原始数据（数据包里已有处理好的结果，可以跳过） | `python -m scripts.fetch_osm_network`，以及 `fetch_landfire_fuels`、`fetch_landfire_canopy`、`fetch_dem`、`fetch_fhsz`、`fetch_tiger_units`、`fetch_acs2024` | `data/raw/`、`data/processed/` |
| 2. 道路 60 米接触索引、出口和居民点 | `python -m scripts.build_road_exposure`、`python -m scripts.build_regional_access`、`python -m scripts.build_ignition_manifest` | `temp/road_exposure_index.npz`、`results/regional/` |
| 3. 简化火（每分钟 6 米），每格 32 次点火 | `python -m scripts.run_line_b --assets v2_assets`、`python -m scripts.analyze_line_b --assets v2_assets` | `results/line_b/`（含点火清单和每格人口） |
| 4. ELMFIRE 输入 | `python scripts/elmfire/elm_pilot.py prepare --data elmfire_work/elmfire_data --work elmfire_work`、`python scripts/elmfire/build_wui_rasters.py --work elmfire_work`、`python -m scripts.build_allcell_index` | `elmfire_work/common/`、`temp/road_exposure_index_allcells.npz` |
| 5. ELMFIRE 跑火 | `python scripts/elmfire/run_batch.py --work elmfire_work --manifest results/line_b/ignition_manifest.json --units results/line_b/unit_summary.csv --variant W --winds diablo,onshore --ranks 1-32` | `elmfire_work/arrivals/` |
| 6. 火转成道路失效和损失 | `python -m scripts.run_line_c --work elmfire_work --variant W --winds diablo,onshore --ranks 1-32 --assets v2_assets --urban elmfire_work/common/urban_mask.npy --out results/line_c_k32`、`python -m scripts.analyze_line_c --ranks 1-32 --out results/line_c_k32` | `results/line_c_k32/` |
| 7. 分档和人口分组 | `python -m scripts.analyze_tiers_drivers`、`python -m scripts.analyze_priority_groups --assets v2_assets` | `results/l5_tiers_drivers/`、`results/l5_priority_groups/` |
| 8. 减灾：挑路 | `python -m scripts.mitigation_c select --work elmfire_work --assets v2_assets` | `results/l5_mitigation/selection.json` |
| 9. 减灾：清理植被后重跑 ELMFIRE | `python scripts/elmfire/run_treated.py --work elmfire_work --selection results/l5_mitigation/selection.json --manifest results/line_b/ignition_manifest.json` | `elmfire_work/arrivals/*_W-B30.npz`、`*_W-B60.npz` |
| 10. 减灾：评估和汇总 | `python -m scripts.mitigation_c evaluate --work elmfire_work --assets v2_assets`、`python -m scripts.mitigation_c analyze` | `results/l5_mitigation/` |

## 说明

- 步骤 3 的 `analyze_line_b` 最后一部分要和我们的区域火结果（Line A）比较，那部分结果不在数据包里，所以这一步会在比较处停下；它前面的结果和每格人口已经在 `results/line_b/` 里。
- 代码里提到的 `research/DESIGN_DECISIONS.md` 等文档在我们的项目仓库里，没有复制过来；它们记录的是每一步在算之前定下的规则。
- 道路"断了"的判断是：道路 60 米内有格子着火。损失是方格自己的道路节点里被烧到或和所有出口断开的比例，取 120 分钟。

