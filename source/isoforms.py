import time
import pandas as pd

import urllib.request
import urllib.error

"""
For API calls:
    - https://www.uniprot.org/api-documentation/:definition
    - /uniprotkb/{accession}
"""
input_csv = "../results/e3_table.csv"
input_txt = "../results/e3_table_readable.txt"

output_csv = "../results/e3_table.csv"
output_txt = "../results/e3_table_readable.txt"


def find_isoforms(accession):
    """
    Use API calls to UniProt to store all the isoforms.
    Example:
    >sp|Q9UKV5|AMFR_HUMAN E3 ubiquitin-protein ligase AMFR OS=Homo sapiens OX=9606 GN=AMFR PE=1 SV=2
    MPLLFLERFPWPSLRTYTGLSGLALLGTIISAYRALSQPEAGPGEPDQLTASLQPEPPAP....
    """
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta?includeIsoform=true"
    isoforms = {}

    try:
        with urllib.request.urlopen(url, timeout=10) as response:
            fasta = response.read().decode("utf-8")
        uni_id = None
        sequence = []

        for line in fasta.splitlines():
            if(line.startswith(">")):
                if(uni_id):
                    isoforms[uni_id] = "".join(sequence)
                # Header stuff
                columns = line.split("|")
                isoform = columns[1] if len(columns) > 1 else line[1:].split()[0]
                
                # Add -1 if it is the canonical sequence
                uni_id = isoform if "-" in isoform else f"{isoform}-1"
                sequence = []
            else:
                sequence.append(line.strip())
        
        # Add the entry
        if(uni_id):
            isoforms[uni_id] = "".join(sequence)

    except urllib.error.URLError as e:
        print(f"Couldn't find {accession}: {e}")

    return isoforms

def add_isoforms(input_file, output_file):
    """
    Find correct isoform for each accession and its sequence.
    Use the E3 table created before and add the isoforms in to each entry.
    """
    print("Adding isoforms to table...")

    df = pd.read_csv(input_file)
    isoforms = []

    for i, row in df.iterrows():
        # Get accession and sequence for each entry.
        accession = str(row["UniProt accession"]).strip()
        sequence = str(row["Sequence"]).strip()

        print(f"\r[{i + 1}/{len(df)}]", end="", flush=True)

        if(not accession or accession.lower() == "nan" or not sequence or sequence.lower() == "nan"):
            isoforms.append("NA")
            continue
        # Get the isoforms from the API call using the accession
        found_isoforms = find_isoforms(accession)

        # Check which isoform matches the sequence
        isoform = "NA"
        for i, s in found_isoforms.items():
            if(s == sequence):
                isoform = i
                break
        # Add the isoform
        isoforms.append(isoform)

    # Update the table with the isoforms that were found.
    df["Isoform"] = isoforms
    df.to_csv(output_file, index=False)

    # Save the markdown
    with open(output_txt, "w", encoding="utf-8") as f:
        f.write(df.to_markdown(index=False))

    print("\nDone adding isoforms.\n")


if __name__ == "__main__":
    print("**********\U0001F40E Isoform Finder\U0001FACF  **********")
    
    # Add to csv file.
    add_isoforms(input_csv, output_csv)
    # Add to txt/md file.
    # add_isoforms(input_txt, output_txt)

    print("\U0001F40E DONE\U0001FACF")