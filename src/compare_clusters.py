
# Compare K-Means clustering results for K=2, 3, and 4.

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score

OUT = Path(__file__).resolve().parents[1] / "output/grid1500/analysis"
df = pd.read_csv(OUT / "cluster_results.csv")

features = ["final_connectivity", "mean_efficiency",
            "disconnection_time", "fire_exposure"]

X = StandardScaler().fit_transform(df[features])
X_pca = PCA(n_components=2).fit_transform(X)

fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
results = []

for ax, k in zip(axes, [2, 3, 4]):
    labels = KMeans(n_clusters=k, random_state=42, n_init=20).fit_predict(X)
    score = silhouette_score(X, labels)
    df[f"cluster_k{k}"] = labels

    profile = df.assign(cluster=labels).groupby("cluster")[features].mean()
    profile["count"] = pd.Series(labels).value_counts().sort_index()
    profile["K"] = k
    results.append(profile.reset_index())

    ax.scatter(X_pca[:, 0], X_pca[:, 1], c=labels, cmap="tab10", s=25)
    ax.set_title(f"K={k} | Silhouette={score:.3f}")
    ax.set_xlabel("PC1")
    ax.set_ylabel("PC2")

plt.tight_layout()
plt.savefig(OUT / "compare_clusters.png", dpi=300)
plt.show()

profiles = pd.concat(results, ignore_index=True)
profiles.to_csv(OUT / "compare_cluster_profiles.csv", index=False)
df.to_csv(OUT / "compare_cluster_results.csv", index=False)

print(profiles.round(3).to_string(index=False))
