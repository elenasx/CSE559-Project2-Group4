import os
import random
import itertools
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import alignment_config as cfg
from step6_jaccard_check import group_of
from alignment_eval import (share_matrix, degree_preserving_permutation, ranked_neighbours,
                            per_query_precision, bootstrap_mean, holm)

"""
Combined evaluation of every representation (RQ1, RQ2, RQ3 and the extensions).
Methods (a method is skipped if its matrices have not been made yet):
  local, global      Smith-Waterman / Needleman-Wunsch alignment      (alignment.py)
  esm2, esmc         ESM-2 650M / ESM C 600M, window embedded alone    (esm_embed.py + esm_similarity.py)
  esm2ctx, esmcctx   same models, window pooled from the whole protein (extension)
  jaccard            whole-protein InterPro Domain + Repeat Jaccard     (step4_domain_jaccard.py)
Protein sets (whole vs. window always on the same queries and candidates):
  common   E3s that every available method can score (whole protein only; RQ2)
  catdock  E3s with a catalytic/docking window;  recog  E3s with a recognition window
Robustness conditions: base, paralogs_masked, hubs_removed, both (see alignment_eval.py).
Every configuration gets precision@k (k = 5, 10, 20), a 95% bootstrap interval over queries,
the same 1,000 degree-preserving permutations of the pair table (seed 2026; matrices fixed),
class agreement@k (same receptor family / catalytic class) and its chance level.
Output (results/evaluation/):
  precision_at_k.csv        one row per condition x set x method x region x k
  whole_vs_window.csv       paired by query (RQ1): bootstrap CI, Wilcoxon, Holm
  method_comparison.csv     every pair of methods on the same set and region (RQ2 + extensions)
  neighbour_overlap.csv     mean overlap of the top-10 lists between methods (base, common set)
  case_studies.csv          top-5 neighbours of the case-study E3s for every method and region
  fig_rq1_regions.png, fig_rq2_methods.png, fig_rq3_robustness.png, fig_neighbour_overlap.png
Run: python3 evaluate_methods.py
"""

OUT_DIR = "../results/evaluation"
METHODS = {
    # name: (folder, file prefix, regions, label)
    "local": ("../results/alignment", "local", ["whole", "catdock", "recog"], "SW local alignment"),
    "global": ("../results/alignment", "global", ["whole", "catdock", "recog"], "NW global alignment"),
    "esm2": ("../results/embeddings", "esm2", ["whole", "catdock", "recog"], "ESM-2 650M"),
    "esm2ctx": ("../results/embeddings", "esm2ctx", ["whole", "catdock", "recog"], "ESM-2 650M (window in context)"),
    "esmc": ("../results/embeddings", "esmc", ["whole", "catdock", "recog"], "ESM C 600M"),
    "esmcctx": ("../results/embeddings", "esmcctx", ["whole", "catdock", "recog"], "ESM C 600M (window in context)"),
    "jaccard": ("../results/domains", None, ["whole"], "Domain Jaccard"),
}
CONDITIONS = ["base", "paralogs_masked", "hubs_removed", "both"]
WINDOW_REGIONS = ["catdock", "recog"]
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#8a5cd6"]


def load_matrices(genes):
    matrices = {}
    for method, (folder, prefix, regions, _) in METHODS.items():
        for region in regions:
            if(method == "jaccard"):
                path = os.path.join(folder, "domain_jaccard_matrix.csv")
            else:
                path = os.path.join(folder, f"{prefix}_{region}_matrix.csv")
            if(not os.path.exists(path)):
                continue
            matrix = pd.read_csv(path, index_col=0).reindex(index=genes, columns=genes)
            matrices[(method, region)] = matrix.values.astype(float)
    return matrices


def has_rows(matrix):
    return ~np.isnan(np.diag(matrix))


if __name__ == "__main__":
    print("********** Evaluation of all representations **********")
    os.makedirs(OUT_DIR, exist_ok=True)
    rng = random.Random(cfg.SEED)
    rng_np = np.random.default_rng(cfg.SEED)

    windows = pd.read_csv(cfg.WINDOW_TABLE)
    genes = list(windows["Gene Symbol"])
    accessions = list(windows["UniProt accession"])
    groups = np.array([group_of(row) for _, row in windows.iterrows()])
    n = len(genes)
    pairs = pd.read_csv(cfg.PAIR_TABLE)
    edges = sorted({(r["E3 Uniprot Accession"], r["Substrate UniProt Accession"]) for _, r in pairs.iterrows()
                    if r["E3 Uniprot Accession"] != r["Substrate UniProt Accession"]})
    share, degree = share_matrix(edges, accessions)

    paralog = np.zeros((n, n), dtype=bool)
    index = {g: i for i, g in enumerate(genes)}
    para = pd.read_csv(os.path.join(cfg.OUT_DIR, "paralog_pairs.csv"))
    for _, row in para[para["Close paralog"]].iterrows():
        i, j = index[row["Gene A"]], index[row["Gene B"]]
        paralog[i, j] = paralog[j, i] = True
    hubs = set(cfg.HUB_GENES) | {genes[i] for i in np.argsort(-degree, kind="stable")[:cfg.N_TOP_HUBS]}
    hub_idx = {i for i, g in enumerate(genes) if g in hubs}

    matrices = load_matrices(genes)
    methods = [m for m in METHODS if (m, "whole") in matrices]
    print("Methods found:", ", ".join(methods))
    missing = [m for m in METHODS if m not in methods]
    if(missing):
        print("Not found (skipped):", ", ".join(missing))

    # protein sets
    common = np.ones(n, dtype=bool)
    for m in methods:
        common &= has_rows(matrices[(m, "whole")])
    sets = {"common": common}
    for region in WINDOW_REGIONS:
        in_set = np.ones(n, dtype=bool)
        for m in methods:
            if((m, region) in matrices):
                in_set &= has_rows(matrices[(m, "whole")]) & has_rows(matrices[(m, region)])
        sets[region] = in_set
    for name, s in sets.items():
        print(f"  set {name}: {s.sum()} proteins")

    configs = []
    for condition in CONDITIONS:
        drop_hubs = condition in ("hubs_removed", "both")
        mask = condition in ("paralogs_masked", "both")
        for set_name, in_set in sets.items():
            members = [i for i in range(n) if in_set[i] and not (drop_hubs and i in hub_idx)]
            queries = [i for i in members if degree[i] > 0]
            regions = ["whole"] if set_name == "common" else ["whole", set_name]
            for method in methods:
                if(method == "jaccard" and set_name != "common"):
                    continue          # Jaccard has no window version and NA for 12 proteins
                for region in regions:
                    if((method, region) not in matrices):
                        continue
                    nb = ranked_neighbours(matrices[(method, region)], members, queries, accessions,
                                           paralog, mask, rng)
                    # chance level of class agreement: share of candidates in the query's group
                    chance = np.mean([np.mean(groups[[c for c in members if c != q]] == groups[q])
                                      for q in queries])
                    configs.append({"Condition": condition, "Protein set": set_name, "Method": method,
                                    "Region": region, "nb": nb, "queries": queries, "chance": chance})
    print(f"{len(configs)} configurations; running {cfg.N_PERMUTATIONS} permutations")

    null = np.zeros((len(configs), len(cfg.K_VALUES), cfg.N_PERMUTATIONS))
    for p in range(cfg.N_PERMUTATIONS):
        perm_share, _ = share_matrix(degree_preserving_permutation(edges, rng, cfg.SWAPS_PER_EDGE), accessions)
        for c, conf in enumerate(configs):
            for ki, k in enumerate(cfg.K_VALUES):
                null[c, ki, p] = per_query_precision(conf["nb"], conf["queries"], perm_share, k).mean()
        if((p + 1) % 50 == 0):
            print(f"\r  [{p + 1}/{cfg.N_PERMUTATIONS}] permutations", end="", flush=True)
    print()

    rows = []
    per_query = {}
    for c, conf in enumerate(configs):
        key = (conf["Condition"], conf["Protein set"], conf["Method"], conf["Region"])
        q = np.array(conf["queries"])
        for ki, k in enumerate(cfg.K_VALUES):
            values = per_query_precision(conf["nb"], conf["queries"], share, k)
            per_query[key + (k,)] = values
            lo, hi = bootstrap_mean(values, rng_np)
            nv = null[c, ki]
            rows.append({"Condition": key[0], "Protein set": key[1], "Method": key[2], "Region": key[3],
                         "k": k, "Queries": len(q), "Observed precision": values.mean(),
                         "CI 2.5%": lo, "CI 97.5%": hi, "Null mean": nv.mean(),
                         "Null 2.5%": np.percentile(nv, 2.5), "Null 97.5%": np.percentile(nv, 97.5),
                         "Enrichment": values.mean() / nv.mean() if nv.mean() > 0 else np.nan,
                         "Empirical p": (np.sum(nv >= values.mean()) + 1) / (len(nv) + 1),
                         "Class agreement": (groups[conf["nb"][:, :k]] == groups[q][:, None]).mean(),
                         "Class agreement chance": conf["chance"]})
    results = pd.DataFrame(rows)
    results.to_csv(os.path.join(OUT_DIR, "precision_at_k.csv"), index=False, float_format="%.5f")

    def paired_test(a, b):
        diff = a - b
        lo, hi = bootstrap_mean(diff, rng_np)
        p = wilcoxon(a, b).pvalue if np.any(diff != 0) else 1.0
        return diff.mean(), lo, hi, p

    # RQ1: window vs whole within each method
    out = []
    for (cond, set_name, method, region, k), window in per_query.items():
        if(region == "whole"):
            continue
        whole = per_query[(cond, set_name, method, "whole", k)]
        d, lo, hi, p = paired_test(window, whole)
        out.append({"Condition": cond, "Window": region, "Method": method, "k": k, "Queries": len(window),
                    "Whole precision": whole.mean(), "Window precision": window.mean(),
                    "Mean difference": d, "Diff CI 2.5%": lo, "Diff CI 97.5%": hi, "Wilcoxon p": p})
    whole_vs_window = pd.DataFrame(out)
    whole_vs_window["Holm p"] = holm(whole_vs_window["Wilcoxon p"])
    whole_vs_window.to_csv(os.path.join(OUT_DIR, "whole_vs_window.csv"), index=False, float_format="%.5f")

    # RQ2 + extensions: every pair of methods on the same set / region
    out = []
    for (cond, set_name, region, k) in sorted({(a, b, d, e) for (a, b, _, d, e) in per_query}):
        available = [m for m in methods if (cond, set_name, m, region, k) in per_query]
        for m1, m2 in itertools.combinations(available, 2):
            a = per_query[(cond, set_name, m1, region, k)]
            b = per_query[(cond, set_name, m2, region, k)]
            d, lo, hi, p = paired_test(a, b)
            out.append({"Condition": cond, "Protein set": set_name, "Region": region, "k": k,
                        "Method A": m1, "Method B": m2, "Precision A": a.mean(), "Precision B": b.mean(),
                        "A minus B": d, "Diff CI 2.5%": lo, "Diff CI 97.5%": hi, "Wilcoxon p": p})
    comparison = pd.DataFrame(out)
    comparison["Holm p"] = holm(comparison["Wilcoxon p"])
    comparison.to_csv(os.path.join(OUT_DIR, "method_comparison.csv"), index=False, float_format="%.5f")

    # neighbour overlap between methods (base, common set, whole protein, top 10)
    base = {c["Method"]: c["nb"][:, :cfg.PRIMARY_K] for c in configs
            if c["Condition"] == "base" and c["Protein set"] == "common"}
    overlap = pd.DataFrame(index=methods, columns=methods, dtype=float)
    for m1 in methods:
        for m2 in methods:
            overlap.loc[m1, m2] = np.mean([len(set(x) & set(y)) / cfg.PRIMARY_K
                                           for x, y in zip(base[m1], base[m2])])
    overlap.to_csv(os.path.join(OUT_DIR, "neighbour_overlap.csv"), float_format="%.4f")

    # case studies
    case_rows = []
    for conf in configs:
        if(conf["Condition"] != "base" or (conf["Region"] == "whole" and conf["Protein set"] != "common")):
            continue
        matrix = matrices[(conf["Method"], conf["Region"])]
        for gene in cfg.CASE_GENES:
            qi = index[gene]
            if(qi not in conf["queries"]):
                continue
            for rank, other in enumerate(conf["nb"][conf["queries"].index(qi)][:5], start=1):
                case_rows.append({"Query": gene, "Method": conf["Method"], "Region": conf["Region"],
                                  "Rank": rank, "Neighbour": genes[other], "Neighbour group": groups[other],
                                  "Similarity": round(float(matrix[qi, other]), 4),
                                  "Shares substrate": bool(share[qi, other]),
                                  "Close paralog": bool(paralog[qi, other])})
    pd.DataFrame(case_rows).to_csv(os.path.join(OUT_DIR, "case_studies.csv"), index=False)

    # ---------- figures ----------
    color = {m: COLORS[i % len(COLORS)] for i, m in enumerate(METHODS)}
    label = {m: METHODS[m][3] for m in METHODS}
    k0 = cfg.PRIMARY_K
    base_k = results[(results["Condition"] == "base") & (results["k"] == k0)]

    # RQ1: whole vs window per method, with null range
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
    for ax, region in zip(axes, WINDOW_REGIONS):
        sub = base_k[base_k["Protein set"] == region]
        ms = [m for m in methods if (m, region) in matrices]
        for xi, m in enumerate(ms):
            for offset, reg, marker in [(-0.15, "whole", "o"), (0.15, region, "s")]:
                d = sub[(sub["Method"] == m) & (sub["Region"] == reg)].iloc[0]
                ax.plot([xi + offset] * 2, [d["Null 2.5%"], d["Null 97.5%"]], color="#BBBBBB", linewidth=6,
                        solid_capstyle="butt")
                ax.errorbar(xi + offset, d["Observed precision"],
                            yerr=[[d["Observed precision"] - d["CI 2.5%"]], [d["CI 97.5%"] - d["Observed precision"]]],
                            color=color[m], marker=marker, markersize=8, capsize=3,
                            markerfacecolor=color[m] if reg == "whole" else "white", markeredgewidth=2)
        ax.set_xticks(range(len(ms)))
        ax.set_xticklabels([label[m].replace(" (", "\n(") for m in ms], fontsize=8)
        ax.set_title(f"{region} set (n = {int(sub['Queries'].iloc[0])} queries): filled = whole, open = window",
                     fontsize=10)
        ax.grid(axis="y", color="#E5E5E5")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel(f"Precision@{k0} (grey: 95% permutation null)")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig_rq1_regions.png"), dpi=200)

    # RQ2: substrate precision vs class agreement, whole protein, common set
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    sub = base_k[base_k["Protein set"] == "common"].set_index("Method").loc[methods]
    x = np.arange(len(methods))
    axes[0].bar(x, sub["Observed precision"], color=[color[m] for m in methods], width=0.6)
    axes[0].errorbar(x, sub["Observed precision"], yerr=[sub["Observed precision"] - sub["CI 2.5%"],
                     sub["CI 97.5%"] - sub["Observed precision"]], fmt="none", color="#333333", capsize=3)
    axes[0].plot(x, sub["Null mean"], "_", color="#555555", markersize=30, label="Permutation null mean")
    axes[0].set_ylabel(f"Precision@{k0} (shared substrate)")
    axes[1].bar(x, sub["Class agreement"], color=[color[m] for m in methods], width=0.6)
    axes[1].plot(x, sub["Class agreement chance"], "_", color="#555555", markersize=30, label="Chance")
    axes[1].set_ylabel(f"Class agreement@{k0}")
    for ax in axes:
        ax.set_xticks(x)
        ax.set_xticklabels([label[m].replace(" (", "\n(") for m in methods], fontsize=8)
        ax.grid(axis="y", color="#E5E5E5")
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(frameon=False, fontsize=8, markerscale=0.4, loc="upper right")
    fig.suptitle(f"Whole-protein neighbours, {int(sub['Queries'].iloc[0])} queries: substrate vs. class agreement")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig_rq2_methods.png"), dpi=200)

    # RQ3: robustness, whole protein, common set
    fig, ax = plt.subplots(figsize=(10, 4.5))
    sub = results[(results["Protein set"] == "common") & (results["k"] == k0)]
    width = 0.8 / len(CONDITIONS)
    for ci, cond in enumerate(CONDITIONS):
        vals = [sub[(sub["Condition"] == cond) & (sub["Method"] == m)]["Observed precision"].iloc[0] for m in methods]
        nulls = [sub[(sub["Condition"] == cond) & (sub["Method"] == m)]["Null mean"].iloc[0] for m in methods]
        pos = np.arange(len(methods)) + (ci - (len(CONDITIONS) - 1) / 2) * width
        ax.bar(pos, vals, width * 0.9, color=COLORS[ci], label=cond.replace("_", " "))
        ax.plot(pos, nulls, "_", color="#333333", markersize=10)
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([label[m].replace(" (", "\n(") for m in methods], fontsize=8)
    ax.set_ylabel(f"Precision@{k0} (dash: null mean)")
    ax.set_title("Whole-protein precision under the robustness controls")
    ax.grid(axis="y", color="#E5E5E5")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(frameon=False, fontsize=8, ncol=4)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig_rq3_robustness.png"), dpi=200)

    # neighbour overlap heatmap
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    im = ax.imshow(overlap.values.astype(float), cmap="Blues", vmin=0, vmax=1)
    ax.set_xticks(range(len(methods)))
    ax.set_yticks(range(len(methods)))
    ax.set_xticklabels(methods, rotation=45, ha="right")
    ax.set_yticklabels(methods)
    for i in range(len(methods)):
        for j in range(len(methods)):
            v = overlap.values[i, j]
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8,
                    color="white" if v > 0.6 else "#222222")
    fig.colorbar(im, ax=ax, label=f"Mean shared fraction of top-{k0} neighbours")
    ax.set_title("Neighbour overlap between methods (whole protein)")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig_neighbour_overlap.png"), dpi=200)

    show = base_k[["Protein set", "Method", "Region", "Queries", "Observed precision", "Null mean",
                   "Enrichment", "Empirical p", "Class agreement", "Class agreement chance"]]
    print(show.round(3).to_string(index=False))
    print("DONE")
