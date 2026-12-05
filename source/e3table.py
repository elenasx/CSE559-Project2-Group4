import os
import pandas as pd
import numpy as np

"""
E3 dataset: One row per E3 protein with its accession, sequence, isoform, E3-ome class, receptor/catalytic annotations.

E3-substrate pair table. One row per E3-substrate relationship documenting both accessions, the database and record it 
came from, cited PMIDs, and type of evidence (literature, experiment). I will provide raw UbiBrowser and UbiNet data. 
Deduplicate rows and filter out non-human genes. I can give you an E3-substrate pair spreadsheet to crosscheck with; 
please report discrepancies between our results. If you would like to supplement the number of pairs I can give data 
from wet-lab experiments (if you do this, label where pair evidence is coming from). 
"""

# Just defines the paths for each dataset file we will use here.
e3_substrate_pairs_path = "../Datasets/E3_substrate_pairs_and_e3_roster.xlsx"
e3nome_candidate_path = "../Datasets/E3ome_candidate_gene_curation.xlsx"
ubibrowser_chain_path = "../Datasets/UbiBrowser_chain_annotated_records.txt"
ubibrowser_substrate_path = "../Datasets/UbiBrowser_known_E3_substrate_records_raw.txt"
ubinet_substrate_path = "../Datasets/UbiNet_E3_substrate_archive_2024-09-20.txt"

# to load in text files for whatever encoding they use
def load_tsv(path):
    for enc in ("utf-16", "utf-8", "latin1"):
        try:
            return pd.read_csv(path, sep="\t", header=None, dtype=str, encoding=enc)
        except UnicodeError:
            continue
    raise ValueError("Could not open file {path}")

def preprocess_e3():
    """
    E3 Dataset
    - E3 Protein: Gene symbol? e.g. AMFR
    - Accession: UniProt e.g. Q9UKV5
    - Sequence: e.g. MPLLFLERFPWPSLRTYTGLSGLALLGTIISAYRALSQPEAGPGEPDQLTASL...
    - Isoform: e.g. Q9UKV5-1 () # AMFR_HUMAN ? second column in chain annotated records
    - E3-ome Class: e.g. RING
    - Receptor/Catalytic Annotation: ???
    Read "Gene symbol", "UniProt accession", "E3-ome class", "Protein sequence" from e3_substrate_pairs_path
    Find Isoform using UniProt accession:
        Annotated Records, Substrate Records:
        - ID: 2nd column
        Substrate Archive:
        - ID: 3rd column
    """
    # Load excel files
    # Contains 679 human E3-ome gene rows on "E3 roster" sheet.
    # Need to match these to a reference protein accession, isoform, and amino acid sequence.
    # Take all gene symbols from E3 roster as first column?? Already has uniprot accession?
    print("Creating E3 table...")
    # sheets = ['Known pairs', 'E3 roster']
    e3_substrate_pairs = pd.read_excel(e3_substrate_pairs_path, sheet_name="E3 roster") # None reads all sheets
    
    """
    Output (csv file):
    Row Number, E3 Protein Gene Symbol, Uniprot accession, Isoform, E3-ome class, Protein sequence
    """
    output_path = "../results/e3_table.csv"
    
    # Load txt/csv files
    ubibrowser_chain = load_tsv(ubibrowser_chain_path)
    ubibrowser_substrate = load_tsv(ubibrowser_substrate_path)
    ubinet_substrate = load_tsv(ubinet_substrate_path)

    """
    Get Isoform using UniProt accession.
    - Accession + -1 or other value
    """

    # Make final csv with all columns
    output_file = pd.DataFrame({
        "Entry": range(1, len(e3_substrate_pairs) + 1),
        "Gene Symbol": e3_substrate_pairs["Gene symbol"].values,
        "UniProt accession": e3_substrate_pairs["UniProt accession"].values,
        "Isoform": "NA",
        "E3-ome class": e3_substrate_pairs["E3-ome class"].values,
        "Sequence": e3_substrate_pairs["Protein sequence"].values,
    })
    
    # Export csv file
    output_file.to_csv(output_path, index=False)
    # Also make a markdown txt file
    with open("../results/e3_table_readable.txt", "w", encoding="utf-8") as f:
        f.write(output_file.to_markdown(index=False))

    print("Done with E3 table.\n")
    return output_file
    

def preprocess_pairs():
    """
    E3-Substrate Pair Table
    - E3 Accession: O43791
    - Substrate Accession: Q8IV01
    - Origin of Record: e.g. UbiBrowser
    - PubMed ID: e.g. 40640517
    - Type of Evidence: ?
    """
    print("Creating E3-Substrate Pair table...")
    # sheets = ['Known pairs', 'E3 roster']
    e3_substrate_pairs = pd.read_excel(e3_substrate_pairs_path, sheet_name="E3 roster") # None reads all sheets
    output_path = "../results/e3pair_table.csv"
    
    ubibrowser_chain = load_tsv(ubibrowser_chain_path)
    ubibrowser_substrate = load_tsv(ubibrowser_substrate_path)
    ubinet_substrate = load_tsv(ubinet_substrate_path)
    
    """
    E3/Substrate Accessions, Source, and PMID
        Annotated Records, Substrate Records:
        - E3: 4th column [3]
        - Substrate: 5th column [4]
        - Source: 9th + 10th [8-9go]
        - Chain: 8th column [7]
        Substrate Archive:
        - E3: 2nd column [1]
        - Substrate: 7th column [6]
        - PubMed ID: 14th [13]
        UbiNet:
        - SUB_AC [6]
        - SUB_ORGANISM [12]
    """
    # Keep track of E3/Substrate pairs
    pairs = {}
    # File to search, what columns are e3, substrate, source, and pmid at.
    def find_pairs(dataset, e3_col, sub_col, sorg_col=None, org_human=None, chain_col=None, record_col=None, pmid_col=None, default_source=None):
        for i, row in dataset.iterrows():
            # Get E3 and Substrates accessions.
            e3_ac = str(row[e3_col]).strip() if pd.notna(row[e3_col]) else ""
            sub_ac = str(row[sub_col]).strip() if pd.notna(row[sub_col]) else ""

            # Check that the substrate is human
            if(sorg_col is not None and org_human is not None):
                if(pd.notna(row.iloc[sorg_col])):
                    org = str(row.iloc[sorg_col]).strip()
                else:
                    org = ""
                if(not org_human(org)):
                    continue
            
            # If e3 accession is one of 679 and the substrate is not empty.
            if(e3_ac in (e3_substrate_pairs["UniProt accession"].values) and sub_ac and sub_ac.lower() != "nan" and sub_ac != "-"):
                pair = (e3_ac, sub_ac)
                if(pair not in pairs):
                    # define what the pair looks like
                    pairs[pair] = {"chains": set(), "sources": set(), "records": set(), "pmids": set()}
                
                # Get chain if there is one.
                if(chain_col is not None and pd.notna(row[chain_col])):
                    if(str(row[chain_col]).strip() and str(row[chain_col]).strip().lower() != "nan"):
                        pairs[pair]["chains"].add(str(row[chain_col]).strip())

                # Get source if there is one.
                if(default_source):
                    pairs[pair]["sources"].add(default_source)
                
                # Get original record if there is one
                if(record_col is not None):
                    for col in record_col:
                        if(pd.notna(row[col])):
                            if(str(row[col]).strip() and str(row[col]).strip().lower() != "nan"):
                                pairs[pair]["records"].add(str(row[col]).strip())
                
                # Get PMID if there is one.
                if(pmid_col is not None and pd.notna(row[pmid_col])):
                    if(str(row[pmid_col]).strip() and str(row[pmid_col]).strip().lower() != "nan"):
                        pairs[pair]["pmids"].add(str(row[pmid_col]).strip())

    # Look through annotated records (UbiBrowser)
    find_pairs(ubibrowser_chain, e3_col=3, sub_col=4, sorg_col=2, org_human=lambda x: x.upper().endswith("_HUMAN"), chain_col=7, record_col=[8, 9], default_source="UbiBrowser")

    # Look through substrate records (UbiBrowser)
    find_pairs(ubibrowser_substrate, e3_col=3, sub_col=4, sorg_col=2, org_human=lambda x: x.upper().endswith("_HUMAN"), record_col=[7, 8], default_source="UbiBrowser")

    # Look through substrate archive (UbiNet)
    find_pairs(ubinet_substrate, e3_col=1, sub_col=6, sorg_col=12, org_human=lambda x: x == "Homo sapiens (Human)", pmid_col=13, default_source="UbiNet")

    # Make final csv with all columns and entries
    rows = []
    for(e3_ac, sub_ac), info in pairs.items():
        chains = "; ".join(sorted(info["chains"])) if info["chains"] else "NA"
        sources = "; ".join(sorted(info["sources"])) if info["sources"] else "NA"
        pmids = "; ".join(sorted(info["pmids"])) if info["pmids"] else "NA"
        records = "; ".join(sorted(info["records"])) if info["records"] else "NA"
        rows.append({
            "E3 Uniprot Accession": e3_ac,
            "Substrate UniProt Accession": sub_ac,
            "Chain": chains,
            "Source": sources,
            "Original Record": records,
            "PubMed ID(s)": pmids,
        })

    output_file = pd.DataFrame(rows)
    # Add numbers to each entry
    output_file.insert(0, "Entry", range(1, len(output_file) + 1))
    
    # Export csv file
    output_file.to_csv(output_path, index=False)
    # Also make a markdown txt file
    with open("../results/e3pair_table_readable.txt", "w", encoding="utf-8") as f:
        f.write(output_file.to_markdown(index=False))

    print("Done with E3-Substrate Pair table.\n")


if __name__ == "__main__":
    print("**********\U0001F400 Running Data Pre-Processing\U0001F400 **********")
    preprocess_e3()
    preprocess_pairs()
    print("\U0001F400 DONE\U0001F400")
