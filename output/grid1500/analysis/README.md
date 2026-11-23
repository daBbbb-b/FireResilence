# Community Vulnerability Analysis

## Overview
This module analyzes wildfire-induced road network degradation across 110 valid 1.5 km grids using dynamic indicators, PCA, and K-Means clustering.

## Methods
- **Indicators:** Final Connectivity, Mean Efficiency, Disconnection Time, Fire Exposure.
- **PCA:** The first two components explain 87.9% of the variance.
- **K-Means:** Compared K = 2, 3, and 4 using Silhouette Score.
- **Validation:** Correlation analysis, PCA comparison, random-seed stability, and feature sensitivity.

## Key Results
- **K = 2** achieved the highest Silhouette Score (0.496).
- Identified 85 rapidly degrading and 25 relatively resilient road-network grids.
- PCA-based clustering matched the original classification (ARI = 1.000).
- Clustering was stable across 100 random seeds (ARI = 1.000).

## Limitations
Results are based on simplified wildfire scenarios. Socioeconomic integration, scenario-level robustness testing, and comprehensive vulnerability assessment remain future work.

## Outputs
Results, figures, and CSV files are saved in `output/grid1500/analysis/`. Python scripts are located in `src/`.

## Python Scripts

| Script (`src/`) | Description |
|---|---|
| `vulnerability_analysis.py` | Extracts community-level dynamic indicators from wildfire simulation results. |
| `community_clustering.py` | Performs PCA and K-Means clustering and generates community profiles. |
| `cluster_diagnostics.py` | Analyzes indicator correlations, PCA explained variance, and loadings. |
| `pca_comparison.py` | Compares original-feature and PCA-based clustering using ARI. |
| `clustering_stability.py` | Tests clustering stability across random seeds and feature subsets. |
| `compare_clusters.py` | Compares K=2, 3, and 4 through cluster profiles and visualizations. |

All scripts use existing simulation outputs and do not modify the original wildfire simulation pipeline.