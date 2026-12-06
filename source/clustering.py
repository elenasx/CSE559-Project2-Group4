import os
import random
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import alignment_config as cfg
from step6_jaccard_check import group_of
from alignment_eval import share_matrix, degree_preserving_permutation
from evaluate_methods import METHODS, load_matrices

"""
Extension: hierarchical clustering vs. kNN (taken over from Shivam).
For every available method and region the E3s with a score are clustered by average-linkage
hierarchical clustering on the distance 1 - similarity. The number of clusters is the one with
the highest silhouette score, searched from MIN_CLUSTERS to n / MAX_CLUSTER_FRACTION.
Cluster precision: for each query E3 (>= 1 documented substrate) in a cluster with >= 2
members, the fraction of the other members that share >= 1 substrate; averaged over queries.
It is compared with
  - kNN precision@10 on the same proteins, and
  - size-matched kNN: each query's k = (its cluster size - 1), so both see the same number of
    neighbours and the only difference is how the neighbours are chosen.
Null: the same degree-preserving permutations as the main evaluation (seed 2026).
Output (results/evaluation/): clustering_summary.csv, cluster_assignments.csv, clustering_silhouette.csv,
        fig_clustering_vs_knn.png
Run: python3 clustering.py   (after evaluate_methods.py's inputs exist)
"""

OUT_DIR = "../results/evaluation"
MIN_CLUSTERS = 10           # below this, clusters are whole E3 classes and say nothing about substrates
MAX_CLUSTER_FRACTION = 5    # at most n / 5 clusters (median cluster size of a few proteins)
# Note: on these matrices the silhouette rises almost monotonically with the number of clusters
# (most E3 pairs are unrelated, so there is no natural coarse grouping). The search range is
# therefore bounded, the full silhouette curve is saved, and runs whose optimum is at the upper
# bound are flagged in clustering_summary.csv.
N_PERMUTATIONS = 1000


def choose_clusters(similarity):
    distance = 1.0 - similarity
    np.fill_diagonal(distance, 0.0)
    distance = np.clip((distance + distance.T) / 2, 0, None)
    tree = linkage(squareform(distance, checks=False), method="average")
    best = (-1.0, 2, None)
    scores = []
    for n_clusters in range(MIN_CLUSTERS, len(similarity) // MAX_CLUSTER_FRACTION + 1):
        labels = fcluster(tree, n_clusters, criterion="maxclust")
        if(len(set(labels)) < 2):
            continue
        score = silhouette_score(distance, labels, metric="precomputed")
        scores.append((n_clusters, score))
        if(score > best[0]):
            best = (score, n_clusters, labels)
    return best, scores


def flat_index(queries, neighbour_lists):
    """Flatten (query, neighbours) lists so a precision can be computed for any share matrix at once."""
    rows, cols, starts = [], [], []
    for q, nbs in zip(queries, neighbour_lists):
        starts.append(len(rows))
        rows.extend([q] * len(nbs))
        cols.extend(nbs)
    return np.array(rows, dtype=int), np.array(cols, dtype=int), np.array(starts, dtype=int), \
        np.array([len(x) for x in neighbour_lists])


def mean_precision(index, share_):
    rows, cols, starts, sizes = index
    hits = np.add.reduceat(share_[rows, cols].astype(float), starts)
    return float(np.mean(hits / sizes))


if __name__ == "__main__":
    print("********** Hierarchical clustering vs. kNN **********")
    os.makedirs(OUT_DIR, exist_ok=True)
    rng = random.Random(cfg.SEED)
    windows = pd.read_csv(cfg.WINDOW_TABLE)
    genes = list(windows["Gene Symbol"])
    accessions = list(windows["UniProt accession"])
    groups = np.array([group_of(row) for _, row in windows.iterrows()])
    n = len(genes)
    pairs = pd.read_csv(cfg.PAIR_TABLE)
    edges = sorted({(r["E3 Uniprot Accession"], r["Substrate UniProt Accession"]) for _, r in pairs.iterrows()
                    if r["E3 Uniprot Accession"] != r["Substrate UniProt Accession"]})
    share, degree = share_matrix(edges, accessions)
    matrices = load_matrices(genes)

    runs = []
    silhouette_rows = []
    assignments = pd.DataFrame({"Gene Symbol": genes})
    for (method, region), matrix in matrices.items():
        if(method.endswith("ctx") and region == "whole"):
            continue                         # identical to the plain model's whole-protein matrix
        members = [i for i in range(n) if not np.isnan(matrix[i, i])]
        sub = matrix[np.ix_(members, members)]
        sub = np.nan_to_num(sub, nan=0.0)
        (score, n_clusters, labels_sub), curve = choose_clusters(sub)
        for k_, s_ in curve:
            silhouette_rows.append({"Method": method, "Region": region, "Clusters": k_, "Silhouette": s_})
        labels = np.zeros(n, dtype=int)
        labels[members] = labels_sub
        queries = [i for i in members if degree[i] > 0]
        # full neighbour ranking (ties broken with the fixed seed)
        tie = np.array([rng.random() for _ in range(n)])
        mates, knn, matched, cq = [], [], [], []
        for q in queries:
            keep = np.array([c for c in members if c != q and accessions[c] != accessions[q]])
            order = keep[np.lexsort((tie[keep], -matrix[q, keep]))]
            knn.append(order[:cfg.PRIMARY_K])
            same = [m for m in members if labels[m] == labels[q] and m != q and accessions[m] != accessions[q]]
            if(len(same) > 0):
                cq.append(q)
                mates.append(same)
                matched.append(order[:len(same)])
        index_cluster = flat_index(cq, mates)
        index_knn = flat_index(queries, knn)
        index_matched = flat_index(cq, matched)
        runs.append({"method": method, "region": region, "members": members, "queries": queries,
                     "labels": labels, "silhouette": score, "clusters": n_clusters,
                     "at_limit": n_clusters == len(members) // MAX_CLUSTER_FRACTION, "n_cq": len(cq),
                     "indexes": (index_cluster, index_knn, index_matched)})
        assignments[f"{method}_{region}"] = np.where(np.isin(np.arange(n), members), labels, -1)
        print(f"  {method:<8} {region:<8} {len(members)} proteins -> {n_clusters} clusters (silhouette {score:.3f})")

    def evaluate(run, share_):
        return [mean_precision(ix, share_) for ix in run["indexes"]]

    observed = [evaluate(run, share) for run in runs]
    null = np.zeros((len(runs), 3, N_PERMUTATIONS))
    for p in range(N_PERMUTATIONS):
        perm_share, _ = share_matrix(degree_preserving_permutation(edges, rng, cfg.SWAPS_PER_EDGE), accessions)
        for r, run in enumerate(runs):
            null[r, :, p] = evaluate(run, perm_share)
        if((p + 1) % 50 == 0):
            print(f"\r  [{p + 1}/{N_PERMUTATIONS}] permutations", end="", flush=True)
    print()

    rows = []
    for r, run in enumerate(runs):
        cp, knn10, matched = observed[r]
        nq = run["n_cq"]
        sizes = np.bincount(run["labels"][run["members"]])
        sizes = sizes[sizes > 0]
        class_purity = np.mean([np.mean(groups[[m for m in run["members"] if run["labels"][m] == run["labels"][q] and m != q]]
                                        == groups[q]) for q in run["queries"]
                                if sum(1 for m in run["members"] if run["labels"][m] == run["labels"][q]) > 1])
        row = {"Method": run["method"], "Region": run["region"], "Proteins": len(run["members"]),
               "Clusters": run["clusters"], "Silhouette": run["silhouette"],
               "Chosen at upper limit": run["at_limit"],
               "Median cluster size": float(np.median(sizes)), "Largest cluster": int(sizes.max()),
               "Singletons": int((sizes == 1).sum()), "Queries in clusters >= 2": nq,
               "Cluster class agreement": class_purity}
        for name, value, j in [("Cluster precision", cp, 0), (f"kNN precision@{cfg.PRIMARY_K}", knn10, 1),
                               ("Size-matched kNN precision", matched, 2)]:
            row[name] = value
            row[f"{name} null mean"] = null[r, j].mean()
            row[f"{name} enrichment"] = value / null[r, j].mean() if null[r, j].mean() > 0 else np.nan
            row[f"{name} p"] = (np.sum(null[r, j] >= value) + 1) / (N_PERMUTATIONS + 1)
        rows.append(row)
    summary = pd.DataFrame(rows)
    summary.to_csv(os.path.join(OUT_DIR, "clustering_summary.csv"), index=False, float_format="%.5f")
    assignments.to_csv(os.path.join(OUT_DIR, "cluster_assignments.csv"), index=False)
    pd.DataFrame(silhouette_rows).to_csv(os.path.join(OUT_DIR, "clustering_silhouette.csv"), index=False,
                                         float_format="%.5f")

    fig, ax = plt.subplots(figsize=(11, 4.5))
    x = np.arange(len(summary))
    names = ["Cluster precision", "Size-matched kNN precision", f"kNN precision@{cfg.PRIMARY_K}"]
    for j, (name, colour) in enumerate(zip(names, ["#257de0", "#f47230", "#00b894"])):
        ax.bar(x + (j - 1) * 0.27, summary[name] / summary[f"{name} null mean"], 0.25, color=colour,
               label=name.replace(" precision", ""))
    ax.axhline(1, color="#555555", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{m}\n{r}" for m, r in zip(summary["Method"], summary["Region"])], fontsize=8)
    ax.set_ylabel("Enrichment over permutation null")
    ax.set_title("Hierarchical clustering (silhouette-chosen) vs. kNN")
    ax.grid(axis="y", color="#E5E5E5")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig_clustering_vs_knn.png"), dpi=200)
    print(summary[["Method", "Region", "Proteins", "Clusters", "Silhouette", "Median cluster size",
                   "Cluster precision", "Cluster precision enrichment", "Size-matched kNN precision",
                   f"kNN precision@{cfg.PRIMARY_K}"]].round(3).to_string(index=False))
    print("DONE")
