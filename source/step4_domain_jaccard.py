import os
import pandas as pd

"""
Step 4: whole-protein domain Jaccard similarity between every pair of E3 proteins.
Each protein = the SET of InterPro entry IDs it contains (repeats counted once).
Jaccard(A, B) = |A and B| / |A or B|. Proteins with no entries get NA.
Main setting: InterPro Domain + Repeat entries. Sensitivity: also include Family entries.
Input:  ../results/domains/interpro_domains_raw.csv, ../results/e3_table.csv
Output: domain_jaccard_matrix.csv, domain_shared_count_matrix.csv,
        domain_jaccard_matrix_with_family.csv, domain_sets.csv  (in ../results/domains/)
"""

RAW_DOMAINS = "../results/domains/interpro_domains_raw.csv"
E3_TABLE = "../results/e3_table.csv"
OUT_DIR = "../results/domains"


def build_sets(domains, keep_types, e3_table):
    sets_by_accession = {}
    for i, row in domains.iterrows():
        if(row["InterPro type"] not in keep_types):
            continue
        accession = row["UniProt accession"]
        if(accession not in sets_by_accession):
            sets_by_accession[accession] = set()
        sets_by_accession[accession].add(row["InterPro ID"])
    sets_by_gene = {}
    for i, row in e3_table.iterrows():
        sets_by_gene[row["Gene Symbol"]] = sets_by_accession.get(row["UniProt accession"], set())
    return sets_by_gene


def jaccard_matrix(sets_by_gene):
    genes = list(sets_by_gene.keys())
    jaccard_rows = []
    shared_rows = []
    for gene_a in genes:
        set_a = sets_by_gene[gene_a]
        jaccard_row = []
        shared_row = []
        for gene_b in genes:
            set_b = sets_by_gene[gene_b]
            if(len(set_a) == 0 or len(set_b) == 0):
                jaccard_row.append(None)  # NA: no annotation
                shared_row.append(None)
                continue
            n_shared = len(set_a & set_b)
            n_union = len(set_a | set_b)
            jaccard_row.append(n_shared / n_union)
            shared_row.append(n_shared)
        jaccard_rows.append(jaccard_row)
        shared_rows.append(shared_row)
    jaccard = pd.DataFrame(jaccard_rows, index=genes, columns=genes, dtype=float)
    shared = pd.DataFrame(shared_rows, index=genes, columns=genes, dtype=float)
    return jaccard, shared


if __name__ == "__main__":
    print("********** Step 4: domain Jaccard **********")
    domains = pd.read_csv(RAW_DOMAINS)
    e3_table = pd.read_csv(E3_TABLE)

    sets_main = build_sets(domains, ["domain", "repeat"], e3_table)
    jaccard, shared = jaccard_matrix(sets_main)
    jaccard.to_csv(os.path.join(OUT_DIR, "domain_jaccard_matrix.csv"))
    shared.to_csv(os.path.join(OUT_DIR, "domain_shared_count_matrix.csv"))

    sets_family = build_sets(domains, ["domain", "repeat", "family"], e3_table)
    jaccard_family, shared_family = jaccard_matrix(sets_family)
    jaccard_family.to_csv(os.path.join(OUT_DIR, "domain_jaccard_matrix_with_family.csv"))

    rows = []
    for gene in sets_main:
        rows.append({"Gene Symbol": gene,
                     "Number of entries": len(sets_main[gene]),
                     "InterPro IDs": "; ".join(sorted(sets_main[gene]))})
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "domain_sets.csv"), index=False)

    n_empty = 0
    for gene in sets_main:
        if(len(sets_main[gene]) == 0):
            n_empty = n_empty + 1
    print("Proteins:", len(sets_main), "| with no Domain/Repeat entry (NA rows):", n_empty)
    print("Matrix size:", jaccard.shape)
    print("Done.")
