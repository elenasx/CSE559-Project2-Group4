import os
import pandas as pd

"""
Step 2: list every InterPro domain/repeat type found in the E3 proteins and suggest a role for it.
Roles: catalytic, docking, recognition, other.
Input:  ../results/domains/interpro_domains_raw.csv, ../results/e3_table.csv, roster sheet
Output: ../results/domains/domain_rules_draft.csv
Review the "Final role" column by hand and save the reviewed file as domain_rules.csv.
"""

RAW_DOMAINS = "../results/domains/interpro_domains_raw.csv"
E3_TABLE = "../results/e3_table.csv"
ROSTER = "../Datasets/E3_substrate_pairs_and_e3_roster.xlsx"
OUT_FILE = "../results/domains/domain_rules_draft.csv"

KEEP_TYPES = ["domain", "repeat"]

# Checked first, in this order, because their names also contain words from the lists below.
SPECIAL_WORDS = [
    ("f-box associated", "recognition"),
    ("btb/kelch", "docking"),
    ("von hippel-lindau disease tumour suppressor, beta", "recognition"),
    ("von hippel-lindau disease tumour suppressor, alpha", "docking"),
]
CATALYTIC_WORDS = ["ring-type", "ring-ch", "ring-h2", "c3hc4", "u-box", "u box", "hect",
                   "ibr domain", "triad", "rbr", "sp-ring", "a20-type"]
DOCKING_WORDS = ["f-box", "btb", "socs box", "back domain", "potassium channel tetramerisation"]
RECOGNITION_WORDS = ["wd40", "wd repeat", "leucine-rich repeat", "leucine rich repeat", "kelch",
                     "math", "traf", "ankyrin", "spry", "b30.2", "ww domain", "swib/mdm2",
                     "ubr-type", "sh2", "tetratricopeptide", "nhl repeat", "cult"]


def suggest_role(name):
    name = str(name).lower()
    for word, role in SPECIAL_WORDS:
        if(word in name):
            return role
    for word in CATALYTIC_WORDS:
        if(word in name):
            return "catalytic"
    for word in DOCKING_WORDS:
        if(word in name):
            return "docking"
    for word in RECOGNITION_WORDS:
        if(word in name):
            return "recognition"
    return "other"


if __name__ == "__main__":
    print("********** Step 2: domain types and draft rules **********")
    domains = pd.read_csv(RAW_DOMAINS)
    domains = domains[domains["InterPro type"].isin(KEEP_TYPES)]

    # accession -> gene symbol(s) and receptor / non-receptor role
    e3_table = pd.read_csv(E3_TABLE)
    roster = pd.read_excel(ROSTER, sheet_name="E3 roster")
    gene_to_role = {}
    for i, row in roster.iterrows():
        gene_to_role[row["Gene symbol"]] = row["E3-ome role"]
    accession_to_genes = {}
    for i, row in e3_table.iterrows():
        accession = row["UniProt accession"]
        if(pd.isna(accession)):
            continue
        if(accession not in accession_to_genes):
            accession_to_genes[accession] = []
        accession_to_genes[accession].append(row["Gene Symbol"])

    rows = []
    for interpro_id, group in domains.groupby("InterPro ID"):
        genes = []
        for accession in group["UniProt accession"].unique():
            for gene in accession_to_genes.get(accession, []):
                genes.append(gene)
        n_receptor = 0
        for gene in genes:
            if(gene_to_role.get(gene) == "receptor"):
                n_receptor = n_receptor + 1
        name = group["InterPro name"].iloc[0]
        role = suggest_role(name)
        rows.append({
            "InterPro ID": interpro_id,
            "InterPro name": name,
            "InterPro type": group["InterPro type"].iloc[0],
            "Number of proteins": len(genes),
            "Receptors": n_receptor,
            "Non-receptors": len(genes) - n_receptor,
            "Example genes": "; ".join(sorted(genes)[:8]),
            "Suggested role": role,
            "Final role": role,
            "Note": "",
        })

    rules = pd.DataFrame(rows)
    rules = rules.sort_values("Number of proteins", ascending=False)
    rules.to_csv(OUT_FILE, index=False)

    print("Domain/repeat types:", len(rules))
    print(rules["Suggested role"].value_counts())
    print("Saved", OUT_FILE)
    print("Next: review 'Final role', then save the file as ../results/domains/domain_rules.csv")
