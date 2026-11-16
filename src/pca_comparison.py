
# Compare original-feature and PCA-based K-Means clustering.

from pathlib import Path
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, silhouette_score

OUT = Path(__file__).resolve().parents[1] / "output/grid1500/analysis"
df = pd.read_csv(OUT / "cluster_results.csv")

features = ["final_connectivity", "mean_efficiency",
            "disconnection_time", "fire_exposure"]

X = StandardScaler().fit_transform(df[features])
X_pca = PCA(n_components=2).fit_transform(X)

# Use the same K for a fair comparison
k = df["cluster"].nunique()
original_labels = KMeans(n_clusters=k, random_state=42, n_init=20).fit_predict(X)
pca_labels = KMeans(n_clusters=k, random_state=42, n_init=20).fit_predict(X_pca)

ari = adjusted_rand_score(original_labels, pca_labels)
print(f"Number of clusters: {k}")
print(f"Adjusted Rand Index: {ari:.3f}")
print(f"Original Silhouette: {silhouette_score(X, original_labels):.3f}")
print(f"PCA Silhouette (2D): {silhouette_score(X_pca, pca_labels):.3f}")

df["cluster_original"] = original_labels
df["cluster_pca"] = pca_labels
df.to_csv(OUT / "pca_comparison.csv", index=False)
