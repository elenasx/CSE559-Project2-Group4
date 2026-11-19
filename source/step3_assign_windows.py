import os
import pandas as pd

"""
Step 3: assign two windows to every E3 protein using the domain rules.
  - catalytic/docking window: docking domains for receptors (catalytic if none),
                              catalytic domains for non-receptors (docking if none)
  - candidate recognition window: all domains with role "recognition"
Hits of the same role are merged into one span (first start to last end).
Input:  interpro_domains_raw.csv, domain_rules.csv (or the draft), e3_table.csv, roster sheet
Output: window_table.csv, windows_catalytic_docking.fasta, windows_recognition.fasta,
        proteins_without_windows.csv  (all in ../results/domains/)
"""

RAW_DOMAINS = "../results/domains/interpro_domains_raw.csv"
RULES = "../results/domains/domain_rules.csv"
RULES_DRAFT = "../results/domains/domain_rules_draft.csv"
E3_TABLE = "../results/e3_table.csv"
ROSTER = "../Datasets/E3_substrate_pairs_and_e3_roster.xlsx"
OUT_DIR = "../results/domains"

KEEP_TYPES = ["domain", "repeat"]

# Recognition windows with direct structural/biochemical evidence (gene: reference).
LITERATURE = {
    "FBXW7": "Hao et al. 2007 Mol Cell (WD40 binds phosphodegron)",
    "BTRC": "Wu et al. 2003 Mol Cell (WD40 binds DSGxxS degron)",
    "SKP2": "Hao et al. 2005 Mol Cell (LRR with CKS1 binds p27)",
    "KEAP1": "Lo et al. 2006 EMBO J (Kelch binds NRF2)",
    "SPOP": "Zhuang et al. 2009 Mol Cell (MATH binds SB motif)",
    "VHL": "Stebbins et al. 1999 Science (beta domain binds HIF-1a)",
    "CRBN": "Fischer et al. 2014 Nature (thalidomide-binding domain)",
    "MDM2": "Kussie et al. 1996 Science (N-terminal domain binds p53)",
    "NEDD4": "Staub et al. 1996 EMBO J (WW domains bind PY motifs)",
}


def make_span(hits):
    # hits: list of dicts with Start, End, InterPro ID, InterPro name -> one merged window
    start = hits[0]["Start"]
    end = hits[0]["End"]
    names = []
    ids = []
    for hit in hits:
        if(hit["Start"] < start):
            start = hit["Start"]
        if(hit["End"] > end):
            end = hit["End"]
        if(hit["InterPro name"] not in names):
            names.append(hit["InterPro name"])
        if(hit["InterPro ID"] not in ids):
            ids.append(hit["InterPro ID"])
    return start, end, "; ".join(names), "; ".join(ids)


def write_fasta(table, start_col, end_col, seq_col, label, path):
    with open(path, "w") as f:
        for i, row in table.iterrows():
            if(pd.notna(row[start_col]) and pd.notna(row[seq_col])):
                f.write(f">{row['Gene Symbol']}|{row['UniProt accession']}|{label}|"
                        f"{int(row[start_col])}-{int(row[end_col])}\n")
                f.write(row[seq_col] + "\n")


if __name__ == "__main__":
    print("********** Step 3: assign windows **********")
    if(os.path.exists(RULES)):
        rules = pd.read_csv(RULES)
        print("Using reviewed rules:", RULES)
    else:
        rules = pd.read_csv(RULES_DRAFT)
        print("WARNING: domain_rules.csv not found, using the DRAFT rules")
    role_of = {}
    for i, row in rules.iterrows():
        role_of[row["InterPro ID"]] = str(row["Final role"]).strip().lower()

    domains = pd.read_csv(RAW_DOMAINS)
    domains = domains[domains["InterPro type"].isin(KEEP_TYPES)]
    hits_by_accession = {}
    for i, row in domains.iterrows():
        accession = row["UniProt accession"]
        if(accession not in hits_by_accession):
            hits_by_accession[accession] = []
        hits_by_accession[accession].append(row.to_dict())

    e3_table = pd.read_csv(E3_TABLE)
    roster = pd.read_excel(ROSTER, sheet_name="E3 roster")
    roster_info = {}
    for i, row in roster.iterrows():
        roster_info[row["Gene symbol"]] = row

    rows = []
    for i, row in e3_table.iterrows():
        gene = row["Gene Symbol"]
        accession = row["UniProt accession"]
        sequence = row["Sequence"] if pd.notna(row["Sequence"]) else None
        role = roster_info[gene]["E3-ome role"]
        family = roster_info[gene]["Receptor family"]

        hits = {"catalytic": [], "docking": [], "recognition": []}
        interpro_length = None
        for hit in hits_by_accession.get(accession, []):
            interpro_length = hit["InterPro protein length"]
            hit_role = role_of.get(hit["InterPro ID"], "other")
            if(hit_role in hits):
                hits[hit_role].append(hit)

        if(role == "receptor"):
            order = ["docking", "catalytic"]
        else:
            order = ["catalytic", "docking"]

        out = {
            "Gene Symbol": gene,
            "UniProt accession": accession,
            "E3-ome class": row["E3-ome class"],
            "E3-ome role": role,
            "Receptor family": family,
            "Sequence length": len(sequence) if sequence else None,
            "Has InterPro data": accession in hits_by_accession,
            "CatDock type": None, "CatDock start": None, "CatDock end": None,
            "CatDock domains": None, "CatDock InterPro IDs": None,
            "Recog start": None, "Recog end": None, "Recog domains": None,
            "Recog InterPro IDs": None, "Recog evidence": None, "Recog reference": None,
            "Flags": None, "CatDock sequence": None, "Recog sequence": None,
        }

        # catalytic/docking window
        for window_role in order:
            if(len(hits[window_role]) > 0):
                start, end, names, ids = make_span(hits[window_role])
                out["CatDock type"] = window_role
                out["CatDock start"] = start
                out["CatDock end"] = end
                out["CatDock domains"] = names
                out["CatDock InterPro IDs"] = ids
                break

        # candidate recognition window
        if(len(hits["recognition"]) > 0):
            start, end, names, ids = make_span(hits["recognition"])
            out["Recog start"] = start
            out["Recog end"] = end
            out["Recog domains"] = names
            out["Recog InterPro IDs"] = ids
            if(gene in LITERATURE):
                out["Recog evidence"] = "literature-supported"
                out["Recog reference"] = LITERATURE[gene]
            else:
                out["Recog evidence"] = "inferred from domain type"

        # checks
        flags = []
        if(sequence is None):
            flags.append("no sequence")
        if(interpro_length is not None and sequence is not None and int(interpro_length) != len(sequence)):
            flags.append("InterPro length differs from sequence")
        if(out["CatDock type"] is not None and out["Recog start"] is not None):
            if(out["CatDock start"] <= out["Recog end"] and out["Recog start"] <= out["CatDock end"]):
                flags.append("windows overlap")
        out["Flags"] = "; ".join(flags)

        # window sequences (positions are 1-based and inclusive)
        if(sequence is not None and out["CatDock type"] is not None):
            out["CatDock sequence"] = sequence[out["CatDock start"] - 1:out["CatDock end"]]
        if(sequence is not None and out["Recog start"] is not None):
            out["Recog sequence"] = sequence[out["Recog start"] - 1:out["Recog end"]]
        rows.append(out)

    windows = pd.DataFrame(rows)
    windows.to_csv(os.path.join(OUT_DIR, "window_table.csv"), index=False)
    write_fasta(windows, "CatDock start", "CatDock end", "CatDock sequence", "catdock",
                os.path.join(OUT_DIR, "windows_catalytic_docking.fasta"))
    write_fasta(windows, "Recog start", "Recog end", "Recog sequence", "recognition",
                os.path.join(OUT_DIR, "windows_recognition.fasta"))

    missing = windows[windows["CatDock start"].isna() | windows["Recog start"].isna()]
    missing = missing[["Gene Symbol", "UniProt accession", "E3-ome class", "E3-ome role",
                       "Receptor family", "CatDock type", "Recog domains", "Flags"]]
    missing.to_csv(os.path.join(OUT_DIR, "proteins_without_windows.csv"), index=False)

    print("Proteins:", len(windows))
    print("With catalytic/docking window:", windows["CatDock start"].notna().sum())
    print("With recognition window:", windows["Recog start"].notna().sum())
    print("Flags:", windows["Flags"].value_counts().to_dict())
    print("Done.")
