
# Evaluate K-Means clustering stability across random seeds and feature subsets.

from pathlib import Path
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import adjusted_rand_score, silhouette_score

OUT = Path(__file__).resolve().parents[1] / "output/grid1500/analysis"
df = pd.read_csv(OUT / "cluster_results.csv")

features = ["final_connectivity", "mean_efficiency",
            "disconnection_time", "fire_exposure"]

X = StandardScaler().fit_transform(df[features])
baseline = KMeans(n_clusters=2, random_state=42, n_init=20).fit_predict(X)

# Random seed stability
seed_scores = []
for seed in range(100):
    labels = KMeans(n_clusters=2, random_state=seed, n_init=20).fit_predict(X)
    seed_scores.append(adjusted_rand_score(baseline, labels))

print(f"Random seed ARI: mean={pd.Series(seed_scores).mean():.3f}, min={min(seed_scores):.3f}")

# Leave-one-feature-out sensitivity
results = []
for removed in features:
    selected = [f for f in features if f != removed]
    X_sub = StandardScaler().fit_transform(df[selected])
    labels = KMeans(n_clusters=2, random_state=42, n_init=20).fit_predict(X_sub)

    results.append({
        "removed_feature": removed,
        "ARI": adjusted_rand_score(baseline, labels),
        "Silhouette": silhouette_score(X_sub, labels)
    })

result = pd.DataFrame(results)
result.to_csv(OUT / "clustering_stability.csv", index=False)

print("\nFeature sensitivity:")
print(result.round(3).to_string(index=False))
