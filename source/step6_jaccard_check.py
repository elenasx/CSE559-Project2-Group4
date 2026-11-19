import os
import random
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

"""
Step 6: first look at the domain-Jaccard representation (preliminary; the team's full
evaluation code adds degree-preserving permutations and bootstrap intervals).
  - precision@10: fraction of each query's 10 most similar E3s that share >=1 documented substrate
  - simple shuffle baseline: substrate sets are randomly reassigned among E3s that have substrates
  - class agreement@10: fraction of neighbours with the same receptor family / catalytic class
  - case studies: top-5 neighbours of FBXW7, VHL, KEAP1, CRBN, MDM2, NEDD4
Input:  domain_jaccard_matrix.csv, window_table.csv, ../results/e3pair_table.csv
Output: jaccard_precision_at_k.csv, jaccard_case_studies.csv, jaccard_shuffle_null.png
"""

JACCARD = "../results/domains/domain_jaccard_matrix.csv"
WINDOWS = "../results/domains/window_table.csv"
PAIRS = "../results/e3pair_table.csv"
OUT_DIR = "../results/domains"

K_VALUES = [5, 10, 20]
N_SHUFFLES = 1000
SEED = 2026
CASE_GENES = ["FBXW7", "VHL", "KEAP1", "CRBN", "MDM2", "NEDD4"]


def group_of(row):
    if(row["E3-ome role"] == "receptor"):
        return str(row["Receptor family"])
    first = str(row["E3-ome class"]).split(",")[0].strip()
    if(first.startswith("Atypical")):
        return "Atypical"
    if(first.startswith("Degenerate RING")):
        return "Degenerate RING"
    if(first.startswith("RING-between-RING")):
        return "RBR"
    if(first.startswith("HECT")):
        return "HECT"
    return first


def precision(neighbours, substrates, k):
    # mean over queries of (neighbours in top k sharing >=1 substrate) / k
    scores = []
    for query in neighbours:
        query_subs = substrates.get(query, set())
        hits = 0
        for other in neighbours[query][:k]:
            if(len(query_subs & substrates.get(other, set())) > 0):
                hits = hits + 1
        scores.append(hits / k)
    return sum(scores) / len(scores)


if __name__ == "__main__":
    print("********** Step 6: domain-Jaccard first look **********")
    rng = random.Random(SEED)
    jaccard = pd.read_csv(JACCARD, index_col=0)
    windows = pd.read_csv(WINDOWS)
    pairs = pd.read_csv(PAIRS)

    accession_of = {}
    group = {}
    for i, row in windows.iterrows():
        accession_of[row["Gene Symbol"]] = row["UniProt accession"]
        group[row["Gene Symbol"]] = group_of(row)

    # documented substrates per E3 gene (self-pairs are not counted)
    subs_by_accession = {}
    for i, row in pairs.iterrows():
        e3 = row["E3 Uniprot Accession"]
        sub = row["Substrate UniProt Accession"]
        if(e3 == sub):
            continue
        if(e3 not in subs_by_accession):
            subs_by_accession[e3] = set()
        subs_by_accession[e3].add(sub)
    substrates = {}
    for gene in accession_of:
        substrates[gene] = subs_by_accession.get(accession_of[gene], set())

    # proteins with domain annotation (non-NA diagonal)
    annotated = []
    for gene in jaccard.index:
        if(pd.notna(jaccard.loc[gene, gene])):
            annotated.append(gene)
    queries = []
    for gene in annotated:
        if(len(substrates[gene]) > 0):
            queries.append(gene)
    print("Annotated proteins:", len(annotated), "| queries with >=1 substrate:", len(queries))

    # ranked neighbour lists (ties broken randomly with a fixed seed)
    neighbours = {}
    for query in queries:
        candidates = []
        for other in annotated:
            if(other == query or accession_of[other] == accession_of[query]):
                continue
            candidates.append((-jaccard.loc[query, other], rng.random(), other))
        candidates.sort()
        ranked = []
        for item in candidates[:max(K_VALUES)]:
            ranked.append(item[2])
        neighbours[query] = ranked

    # observed precision@k and class agreement@k
    rows = []
    for k in K_VALUES:
        agree = []
        for query in queries:
            same = 0
            for other in neighbours[query][:k]:
                if(group[other] == group[query]):
                    same = same + 1
            agree.append(same / k)
        rows.append({"k": k, "Observed precision": precision(neighbours, substrates, k),
                     "Class agreement": sum(agree) / len(agree)})

    # simple shuffle baseline: reassign substrate sets among E3s that have substrates
    with_subs = []
    for gene in substrates:
        if(len(substrates[gene]) > 0):
            with_subs.append(gene)
    null_values = {}
    for k in K_VALUES:
        null_values[k] = []
    for n in range(N_SHUFFLES):
        sets = []
        for gene in with_subs:
            sets.append(substrates[gene])
        rng.shuffle(sets)
        shuffled = {}
        for j in range(len(with_subs)):
            shuffled[with_subs[j]] = sets[j]
        for k in K_VALUES:
            null_values[k].append(precision(neighbours, shuffled, k))

    for row in rows:
        values = sorted(null_values[row["k"]])
        row["Null mean"] = sum(values) / len(values)
        row["Null 2.5%"] = values[int(0.025 * len(values))]
        row["Null 97.5%"] = values[int(0.975 * len(values)) - 1]
        row["Enrichment"] = row["Observed precision"] / row["Null mean"] if row["Null mean"] > 0 else None
        b = 0
        for value in values:
            if(value >= row["Observed precision"]):
                b = b + 1
        row["Empirical p"] = (b + 1) / (len(values) + 1)
    result = pd.DataFrame(rows)
    result.to_csv(os.path.join(OUT_DIR, "jaccard_precision_at_k.csv"), index=False)
    print(result.round(3).to_string(index=False))

    # case studies
    case_rows = []
    for gene in CASE_GENES:
        if(gene not in neighbours):
            print("Case study", gene, "is not a query (no annotation or no substrate)")
            continue
        for rank, other in enumerate(neighbours[gene][:5], start=1):
            case_rows.append({
                "Query": gene, "Query group": group[gene], "Rank": rank, "Neighbour": other,
                "Neighbour group": group[other],
                "Jaccard": round(jaccard.loc[gene, other], 3),
                "Shares substrate": len(substrates[gene] & substrates[other]) > 0,
            })
    pd.DataFrame(case_rows).to_csv(os.path.join(OUT_DIR, "jaccard_case_studies.csv"), index=False)

    # figure: null distribution vs observed for k = 10
    observed = result[result["k"] == 10]["Observed precision"].iloc[0]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.hist(null_values[10], bins=30, color="#BBBBBB", edgecolor="white", label="Shuffled substrates")
    ax.axvline(observed, color="#C44E52", linewidth=2, label=f"Observed = {observed:.3f}")
    ax.set_xlabel("Precision@10 (domain Jaccard, whole protein)")
    ax.set_ylabel("Number of shuffles")
    ax.set_title(f"Domain Jaccard vs. {N_SHUFFLES} substrate shuffles")
    ax.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "jaccard_shuffle_null.png"), dpi=200)
    print("Saved jaccard_precision_at_k.csv, jaccard_case_studies.csv, jaccard_shuffle_null.png")
