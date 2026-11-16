
# Analyze indicator correlations and PCA feature contributions.

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA

OUT = Path(__file__).resolve().parents[1] / "output/grid1500/analysis"
df = pd.read_csv(OUT / "cluster_results.csv")

features = ["final_connectivity", "mean_efficiency",
            "disconnection_time", "fire_exposure"]
data = df[features].dropna()

# Correlation analysis
corr = data.corr()
corr.to_csv(OUT / "indicator_correlation.csv")

fig, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(corr, vmin=-1, vmax=1, cmap="coolwarm")
ax.set_xticks(range(len(features)), features, rotation=35, ha="right")
ax.set_yticks(range(len(features)), features)
for i in range(len(features)):
    for j in range(len(features)):
        ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center")
fig.colorbar(im, ax=ax)
plt.tight_layout()
plt.savefig(OUT / "correlation_heatmap.png", dpi=300)
plt.show()

# PCA analysis
X = StandardScaler().fit_transform(data)
pca = PCA().fit(X)

loadings = pd.DataFrame(
    pca.components_.T * np.sqrt(pca.explained_variance_),
    index=features,
    columns=[f"PC{i+1}" for i in range(len(features))]
)
loadings.to_csv(OUT / "pca_loadings.csv")

print("\nExplained Variance:")
print(pd.Series(pca.explained_variance_ratio_,
                index=loadings.columns).round(3))

print("\nPCA Loadings:")
print(loadings.round(3))
