import os
import random
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import alignment_config as cfg
from step6_jaccard_check import group_of

"""
Evaluation of the alignment matrices: main results (RQ1/RQ2 rows for alignment),
robustness reruns (RQ3) and the global-vs-local extension.
For every alignment mode (local, global), protein set, region and robustness condition:
  - precision@k (k = 5, 10, 20): fraction of the k nearest neighbours (self and same
    accession excluded, ties broken with a fixed seed) that share >= 1 documented substrate,
    averaged over query E3s (E3s with >= 1 substrate; all E3s in the set are candidates)
  - 95% bootstrap interval over query E3s
  - null: 1000 degree-preserving permutations of the pair table (edge swaps, each E3 and
    each substrate keeps its number of partners, no duplicate pairs, seed 2026); the
    matrices stay fixed. Reported: null mean, 95% range, enrichment, p = (b + 1) / (N + 1)
  - class agreement@k: fraction of neighbours with the same receptor family / catalytic class
Whole vs. window is always compared on the same proteins: protein set "catdock" = E3s with a
catalytic/docking window, "recog" = E3s with a recognition window, "all" = every E3 (whole only).
Paired comparison per query (window minus whole): paired bootstrap interval, Wilcoxon
signed-rank, Holm correction across all comparisons.
Robustness conditions:
  base            nothing removed
  paralogs_masked close paralogs (paralog_pairs.csv) removed from each other's neighbour lists
  hubs_removed    RBX1, RNF7, ANAPC11 and the 5 E3s with most pairs removed as queries and candidates
  both            paralogs masked and hubs removed
Inputs: results/alignment/{mode}_{region}_matrix.csv, paralog_pairs.csv (run alignment.py and
        paralogs.py first), e3pair_table.csv, window_table.csv
Output (results/alignment/): alignment_precision_at_k.csv, alignment_whole_vs_window.csv,
        alignment_case_studies.csv, alignment_precision_at_k.png, alignment_robustness.png
Run: python3 alignment_eval.py
"""

WINDOW_REGIONS = ["catdock", "recog"]
CONDITIONS = ["base", "paralogs_masked", "hubs_removed", "both"]
N_BOOTSTRAP = 1000
REGION_LABEL = {"whole": "Whole protein", "catdock": "Catalytic/docking window",
                "recog": "Recognition window"}
REGION_COLOR = {"whole": "#257de0", "catdock": "#f47230", "recog": "#00b894"}


# ---------- data ----------
def load_data():
    windows = pd.read_csv(cfg.WINDOW_TABLE)
    pairs = pd.read_csv(cfg.PAIR_TABLE)
    genes = list(windows["Gene Symbol"])
    accessions = list(windows["UniProt accession"])
    groups = np.array([group_of(row) for _, row in windows.iterrows()])

    # unique E3-substrate edges by accession (self-pairs dropped)
    edges = set()
    for _, row in pairs.iterrows():
        e3 = row["E3 Uniprot Accession"]
        sub = row["Substrate UniProt Accession"]
        if(e3 != sub):
            edges.add((e3, sub))
    edges = sorted(edges)

    matrices = {}
    for mode in cfg.MODES:
        for region in cfg.REGIONS:
            path = os.path.join(cfg.OUT_DIR, f"{mode}_{region}_matrix.csv")
            matrix = pd.read_csv(path, index_col=0)
            assert list(matrix.index) == genes
            matrices[(mode, region)] = matrix.values

    paralog = np.zeros((len(genes), len(genes)), dtype=bool)
    index = {g: i for i, g in enumerate(genes)}
    para = pd.read_csv(os.path.join(cfg.OUT_DIR, "paralog_pairs.csv"))
    for _, row in para[para["Close paralog"]].iterrows():
        i, j = index[row["Gene A"]], index[row["Gene B"]]
        paralog[i, j] = paralog[j, i] = True
    return genes, accessions, groups, edges, matrices, paralog


def share_matrix(edges, accessions):
    """Boolean gene x gene matrix: True if the two E3s share >= 1 substrate."""
    acc_index = {}
    for i, acc in enumerate(accessions):
        acc_index.setdefault(acc, []).append(i)
    substrates = sorted({s for _, s in edges})
    sub_index = {s: j for j, s in enumerate(substrates)}
    incidence = np.zeros((len(accessions), len(substrates)), dtype=np.float32)
    for e3, sub in edges:
        for i in acc_index.get(e3, []):
            incidence[i, sub_index[sub]] = 1
    return (incidence @ incidence.T) > 0, incidence.sum(axis=1)


def degree_preserving_permutation(edges, rng, swaps_per_edge):
    """Maslov-Sneppen edge swaps on the bipartite E3-substrate graph."""
    current = list(edges)
    present = set(current)
    n = len(current)
    for _ in range(swaps_per_edge * n):
        a = rng.randrange(n)
        b = rng.randrange(n)
        e1, s1 = current[a]
        e2, s2 = current[b]
        if(e1 == e2 or s1 == s2):
            continue
        if((e1, s2) in present or (e2, s1) in present or e1 == s2 or e2 == s1):
            continue
        present.discard((e1, s1))
        present.discard((e2, s2))
        present.add((e1, s2))
        present.add((e2, s1))
        current[a] = (e1, s2)
        current[b] = (e2, s1)
    return current


# ---------- neighbours ----------
def ranked_neighbours(matrix, members, queries, accessions, paralog, mask_paralogs, rng):
    """Top max(k) neighbour indices for every query, ties broken with seeded random keys."""
    kmax = max(cfg.K_VALUES)
    members = np.array(members)
    tie = np.array([rng.random() for _ in range(len(accessions))])
    neighbours = np.zeros((len(queries), kmax), dtype=int)
    for qi, q in enumerate(queries):
        keep = members[(members != q)]
        keep = keep[[accessions[c] != accessions[q] for c in keep]]
        if(mask_paralogs):
            keep = keep[~paralog[q, keep]]
        order = np.lexsort((tie[keep], -matrix[q, keep]))
        neighbours[qi] = keep[order[:kmax]]
    return neighbours


def per_query_precision(neighbours, queries, share, k):
    return share[np.array(queries)[:, None], neighbours[:, :k]].mean(axis=1)


def bootstrap_mean(values, rng_np):
    idx = rng_np.integers(0, len(values), size=(N_BOOTSTRAP, len(values)))
    means = values[idx].mean(axis=1)
    return np.percentile(means, 2.5), np.percentile(means, 97.5)


def holm(pvalues):
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        adjusted[i] = running
    return adjusted


# ---------- main ----------
if __name__ == "__main__":
    print("********** Alignment evaluation (RQ1-RQ3) **********")
    rng = random.Random(cfg.SEED)
    rng_np = np.random.default_rng(cfg.SEED)
    genes, accessions, groups, edges, matrices, paralog = load_data()
    n = len(genes)
    share, degree = share_matrix(edges, accessions)

    # hubs: named shared RING subunits + the E3s with the most documented pairs
    hubs = set(cfg.HUB_GENES)
    for i in np.argsort(-degree, kind="stable")[:cfg.N_TOP_HUBS]:
        hubs.add(genes[i])
    hub_idx = {i for i, g in enumerate(genes) if g in hubs}
    print("Hubs removed in robustness runs:", ", ".join(sorted(hubs)))

    has_region = {}
    for (mode, region), matrix in matrices.items():
        has_region[region] = ~np.isnan(np.diag(matrix))

    # protein sets and configurations
    sets = {"all": has_region["whole"]}
    for region in WINDOW_REGIONS:
        sets[region] = has_region["whole"] & has_region[region]
    configs = []   # (condition, set, mode, region, neighbours, queries)
    for condition in CONDITIONS:
        drop_hubs = condition in ("hubs_removed", "both")
        mask = condition in ("paralogs_masked", "both")
        for set_name, in_set in sets.items():
            members = [i for i in range(n) if in_set[i] and not (drop_hubs and i in hub_idx)]
            queries = [i for i in members if degree[i] > 0]
            regions = ["whole"] if set_name == "all" else ["whole", set_name]
            for mode in cfg.MODES:
                for region in regions:
                    nb = ranked_neighbours(matrices[(mode, region)], members, queries,
                                           accessions, paralog, mask, rng)
                    configs.append((condition, set_name, mode, region, nb, queries))
    print(f"{len(configs)} configurations; running {cfg.N_PERMUTATIONS} permutations")

    # null distribution (permutations shared across all configurations)
    null = np.zeros((len(configs), len(cfg.K_VALUES), cfg.N_PERMUTATIONS))
    for p in range(cfg.N_PERMUTATIONS):
        perm_edges = degree_preserving_permutation(edges, rng, cfg.SWAPS_PER_EDGE)
        perm_share, _ = share_matrix(perm_edges, accessions)
        for c, (_, _, _, _, nb, queries) in enumerate(configs):
            for ki, k in enumerate(cfg.K_VALUES):
                null[c, ki, p] = per_query_precision(nb, queries, perm_share, k).mean()
        if((p + 1) % 50 == 0):
            print(f"\r  [{p + 1}/{cfg.N_PERMUTATIONS}] permutations", end="", flush=True)
    print()

    # observed results
    rows = []
    per_query = {}
    for c, (condition, set_name, mode, region, nb, queries) in enumerate(configs):
        for ki, k in enumerate(cfg.K_VALUES):
            values = per_query_precision(nb, queries, share, k)
            per_query[(condition, set_name, mode, region, k)] = values
            observed = values.mean()
            lo, hi = bootstrap_mean(values, rng_np)
            nv = null[c, ki]
            agree = (groups[nb[:, :k]] == groups[np.array(queries)][:, None]).mean()
            rows.append({
                "Condition": condition, "Protein set": set_name, "Mode": mode, "Region": region,
                "k": k, "Queries": len(queries), "Observed precision": observed,
                "CI 2.5%": lo, "CI 97.5%": hi, "Null mean": nv.mean(),
                "Null 2.5%": np.percentile(nv, 2.5), "Null 97.5%": np.percentile(nv, 97.5),
                "Enrichment": observed / nv.mean() if nv.mean() > 0 else np.nan,
                "Empirical p": (np.sum(nv >= observed) + 1) / (len(nv) + 1),
                "Class agreement": agree,
            })
    results = pd.DataFrame(rows)
    results.to_csv(os.path.join(cfg.OUT_DIR, "alignment_precision_at_k.csv"), index=False,
                   float_format="%.5f")

    # paired whole vs window (same queries, same candidates)
    paired = []
    for condition in CONDITIONS:
        for set_name in WINDOW_REGIONS:
            for mode in cfg.MODES:
                for k in cfg.K_VALUES:
                    whole = per_query[(condition, set_name, mode, "whole", k)]
                    window = per_query[(condition, set_name, mode, set_name, k)]
                    diff = window - whole
                    lo, hi = bootstrap_mean(diff, rng_np)
                    if(np.any(diff != 0)):
                        p = wilcoxon(window, whole, zero_method="wilcox").pvalue
                    else:
                        p = 1.0
                    paired.append({"Condition": condition, "Window": set_name, "Mode": mode, "k": k,
                                   "Queries": len(diff), "Whole precision": whole.mean(),
                                   "Window precision": window.mean(), "Mean difference": diff.mean(),
                                   "Diff CI 2.5%": lo, "Diff CI 97.5%": hi, "Wilcoxon p": p})
    paired = pd.DataFrame(paired)
    paired["Holm p"] = holm(paired["Wilcoxon p"])
    paired.to_csv(os.path.join(cfg.OUT_DIR, "alignment_whole_vs_window.csv"), index=False,
                  float_format="%.5f")

    # global vs local on whole proteins (team extension), paired by query
    for condition in CONDITIONS:
        k = cfg.PRIMARY_K
        local = per_query[(condition, "all", "local", "whole", k)]
        glob = per_query[(condition, "all", "global", "whole", k)]
        p = wilcoxon(glob, local).pvalue if np.any(glob != local) else 1.0
        print(f"  global - local, whole, {condition}, P@{k}: {glob.mean() - local.mean():+.4f} (Wilcoxon p = {p:.3g})")

    # case studies (base condition): top-5 neighbours per mode and region
    case_rows = []
    gene_index = {g: i for i, g in enumerate(genes)}
    for condition, set_name, mode, region, nb, queries in configs:
        if(condition != "base" or (region == "whole" and set_name != "all")):
            continue
        for gene in cfg.CASE_GENES:
            q = gene_index[gene]
            if(q not in queries):
                continue
            row_nb = nb[queries.index(q)]
            for rank, other in enumerate(row_nb[:5], start=1):
                case_rows.append({"Query": gene, "Query group": groups[q], "Mode": mode,
                                  "Region": region, "Rank": rank, "Neighbour": genes[other],
                                  "Neighbour group": groups[other],
                                  "Similarity": round(float(matrices[(mode, region)][q, other]), 4),
                                  "Shares substrate": bool(share[q, other]),
                                  "Close paralog": bool(paralog[q, other])})
    pd.DataFrame(case_rows).to_csv(os.path.join(cfg.OUT_DIR, "alignment_case_studies.csv"), index=False)

    # figure 1: precision@k vs k by region, local and global, with null band (base condition)
    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharey=True)
    for r, mode in enumerate(cfg.MODES):
        for c, set_name in enumerate(["all"] + WINDOW_REGIONS):
            ax = axes[r, c]
            sub = results[(results["Condition"] == "base") & (results["Protein set"] == set_name)
                          & (results["Mode"] == mode)]
            for region in sub["Region"].unique():
                d = sub[sub["Region"] == region]
                ax.fill_between(d["k"], d["Null 2.5%"], d["Null 97.5%"], color="#BBBBBB", alpha=0.35,
                                linewidth=0)
                ax.errorbar(d["k"], d["Observed precision"],
                            yerr=[d["Observed precision"] - d["CI 2.5%"], d["CI 97.5%"] - d["Observed precision"]],
                            color=REGION_COLOR[region], linewidth=2, marker="o", markersize=6,
                            capsize=3, label=REGION_LABEL[region])
            ax.set_xticks(cfg.K_VALUES)
            ax.set_title(f"{mode} alignment, {'all E3s' if set_name == 'all' else set_name + ' set'}"
                         f" (n = {int(sub['Queries'].iloc[0])} queries)", fontsize=10)
            ax.grid(axis="y", color="#E5E5E5")
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
            if(c == 0):
                ax.set_ylabel("Precision@k")
            if(r == 1):
                ax.set_xlabel("k")
            ax.legend(fontsize=8, frameon=False)
    fig.suptitle("Alignment neighbours sharing a documented substrate (grey: 95% permutation null)")
    plt.tight_layout()
    plt.savefig(os.path.join(cfg.OUT_DIR, "alignment_precision_at_k.png"), dpi=200)

    # figure 2: robustness at primary k
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    labels = [("all", "whole"), ("catdock", "whole"), ("catdock", "catdock"),
              ("recog", "whole"), ("recog", "recog")]
    width = 0.2
    for ax, mode in zip(axes, cfg.MODES):
        sub = results[(results["Mode"] == mode) & (results["k"] == cfg.PRIMARY_K)]
        x = np.arange(len(labels))
        for ci, condition in enumerate(CONDITIONS):
            vals = []
            for set_name, region in labels:
                d = sub[(sub["Condition"] == condition) & (sub["Protein set"] == set_name)
                        & (sub["Region"] == region)]
                vals.append(d["Observed precision"].iloc[0])
            ax.bar(x + (ci - 1.5) * width, vals, width * 0.9, label=condition,
                   color=["#257de0", "#f47230", "#00b894", "#f2a600"][ci])
        ax.set_xticks(x)
        ax.set_xticklabels([f"{s} set\n{r}" for s, r in labels], fontsize=8)
        ax.set_title(f"{mode} alignment, precision@{cfg.PRIMARY_K}")
        ax.grid(axis="y", color="#E5E5E5")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel(f"Precision@{cfg.PRIMARY_K}")
    axes[1].legend(frameon=False, fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(cfg.OUT_DIR, "alignment_robustness.png"), dpi=200)

    show = results[results["k"] == cfg.PRIMARY_K][["Condition", "Protein set", "Mode", "Region", "Queries",
                                                    "Observed precision", "Null mean", "Enrichment",
                                                    "Empirical p", "Class agreement"]]
    print(show.round(3).to_string(index=False))
    print()
    print(paired[paired["k"] == cfg.PRIMARY_K].round(4).to_string(index=False))
    print("DONE")
