# Inputs copied into the repository for the paper notebook

| File | Origin | Notes |
|---|---|---|
| `mitigation/heldout_fires_by_radius.csv` | Tianche's ELMFIRE line, `results/l5_contact_sens/heldout_fires.csv` (L5-SENS-016, commit 149c116, 2026-11-03) | 22 target squares, held-out ignitions 17-32, two winds, four fire-road contact distances, baseline plus nine intervention options. Columns: share of road nodes burned (`burn_frac`), cut off from every exit (`cut_frac`) and their sum (`loss_frac`) at 120 minutes. |
| `legacy_clustering/cluster_results.csv` | Adair2299, branch `gcliu/vulnerability-analysis`, `output/grid1500/analysis/cluster_results.csv` (commit 2e9f66b, 2026-11-15) | K-means result on the earlier indicator set (simplified radial fire, 110 squares). Used only to compare with the clustering on the current indicators. |

The folder is named `inputs` because the repository `.gitignore` ignores every folder called `data`.
