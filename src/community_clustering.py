
# Analyze community indicators using PCA and K-Means clustering.

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output/grid1500/analysis"
df = pd.read_csv(OUT / "community_features.csv")
df = df[df["valid"] == True].copy()

features = ["final_connectivity", "mean_efficiency",
            "disconnection_time", "fire_exposure"]
df = df.dropna(subset=features)

X = StandardScaler().fit_transform(df[features])

# PCA for visualization
pca = PCA(n_components=2)
X_pca = pca.fit_transform(X)

print("Explained variance:", pca.explained_variance_ratio_.round(3))

# Select the number of clusters using Silhouette Score
scores = {}
for k in range(2, 7):
    labels = KMeans(n_clusters=k, random_state=42, n_init=20).fit_predict(X)
    scores[k] = silhouette_score(X, labels)

best_k = max(scores, key=scores.get)
print("Silhouette scores:", {k: round(v, 3) for k, v in scores.items()})
print("Best K:", best_k)

# Cluster using standardized features
model = KMeans(n_clusters=best_k, random_state=42, n_init=20)
df["cluster"] = model.fit_predict(X)
df["PC1"], df["PC2"] = X_pca[:, 0], X_pca[:, 1]

df.to_csv(OUT / "cluster_results.csv", index=False)
df.groupby("cluster")[features].mean().round(3).to_csv(OUT / "cluster_profiles.csv")

# PCA scatter plot
plt.figure(figsize=(8, 6))
plt.scatter(df["PC1"], df["PC2"], c=df["cluster"], cmap="tab10", s=45)
plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%})")
plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%})")
plt.title(f"Community Clustering (K={best_k})")
plt.colorbar(label="Cluster")
plt.tight_layout()
plt.savefig(OUT / "pca_clusters.png", dpi=300)
plt.show()

print("\nCluster sizes:")
print(df["cluster"].value_counts().sort_index())
print("\nCluster profiles:")
print(df.groupby("cluster")[features].mean().round(3))
