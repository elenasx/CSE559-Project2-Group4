import os
import json
import time
import requests
import pandas as pd

"""
Step 1: download InterPro domain annotations (with start/end positions) for every E3 protein.
Input:  ../results/e3_table.csv
Output: ../results/domains/interpro_domains_raw.csv  (one row per domain hit)
        ../results/domains/interpro_failed.txt       (accessions that could not be downloaded)
        ../results/domains/interpro_release.json     (InterPro version used)
        ../results/domains/interpro_cache/<accession>.json  (raw API answers, reused on reruns)
"""

E3_TABLE = "../results/e3_table.csv"
OUT_DIR = "../results/domains"
CACHE_DIR = "../results/domains/interpro_cache"
API_URL = "https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/"


def get_page(url):
    # Returns the JSON answer for one page, an empty answer if InterPro has no match (204), or None on failure.
    for attempt in range(3):
        try:
            response = requests.get(url, timeout=60)
        except requests.exceptions.RequestException as err:
            print("  connection problem, retrying:", err)
            time.sleep(5)
            continue
        if(response.status_code == 200):
            return response.json()
        if(response.status_code == 204):
            return {"results": [], "next": None}
        if(response.status_code == 404):
            return None
        print("  HTTP", response.status_code, "retrying...")
        time.sleep(5)
    return None


def download_one(accession):
    # Download all InterPro entries for one protein (all pages). Uses the cache if it exists.
    cache_file = os.path.join(CACHE_DIR, accession + ".json")
    if(os.path.exists(cache_file)):
        with open(cache_file, "r", encoding="utf-8") as f:
            return json.load(f)

    url = API_URL + accession + "/?page_size=200"
    all_results = []
    while(url):
        data = get_page(url)
        if(data is None):
            return None
        all_results.extend(data["results"])
        url = data.get("next")
        time.sleep(0.3)

    with open(cache_file, "w", encoding="utf-8") as f:
        json.dump(all_results, f)
    return all_results


def results_to_rows(accession, results):
    # Turn the API answer into simple rows: one row per domain location.
    rows = []
    for entry in results:
        meta = entry["metadata"]
        name = meta["name"]
        if(isinstance(name, dict)):
            name = name.get("name")
        for protein in entry.get("proteins", []):
            locations = protein.get("entry_protein_locations")
            if(locations is None):
                locations = protein.get("protein_locations", [])
            for location in locations:
                starts = []
                ends = []
                for fragment in location.get("fragments", []):
                    starts.append(int(fragment["start"]))
                    ends.append(int(fragment["end"]))
                if(len(starts) == 0):
                    continue
                rows.append({
                    "UniProt accession": accession,
                    "InterPro ID": meta["accession"],
                    "InterPro name": name,
                    "InterPro type": meta["type"],
                    "Start": min(starts),
                    "End": max(ends),
                    "InterPro protein length": protein.get("protein_length"),
                })
    return rows


def save_release_info():
    # Save the InterPro version so the report can cite it.
    try:
        response = requests.get("https://www.ebi.ac.uk/interpro/api/", timeout=60)
        with open(os.path.join(OUT_DIR, "interpro_release.json"), "w", encoding="utf-8") as f:
            json.dump(response.json(), f, indent=2)
    except Exception as err:
        print("Could not save InterPro release info:", err)


if __name__ == "__main__":
    print("********** Step 1: download InterPro domains **********")
    os.makedirs(CACHE_DIR, exist_ok=True)

    e3_table = pd.read_csv(E3_TABLE)
    accessions = []
    for accession in e3_table["UniProt accession"]:
        if(pd.notna(accession) and accession not in accessions):
            accessions.append(str(accession).strip())
    print("Unique accessions:", len(accessions))

    all_rows = []
    failed = []
    for i, accession in enumerate(accessions):
        print(f"\r[{i + 1}/{len(accessions)}] {accession}   ", end="", flush=True)
        results = download_one(accession)
        if(results is None):
            failed.append(accession)
            continue
        all_rows.extend(results_to_rows(accession, results))
    print()

    domains = pd.DataFrame(all_rows)
    domains.to_csv(os.path.join(OUT_DIR, "interpro_domains_raw.csv"), index=False)
    with open(os.path.join(OUT_DIR, "interpro_failed.txt"), "w") as f:
        for accession in failed:
            f.write(accession + "\n")
    save_release_info()

    print("Domain rows:", len(domains))
    if(len(domains) > 0):
        print("Proteins with at least one InterPro entry:", domains["UniProt accession"].nunique())
    print("Failed accessions:", len(failed), failed)
    print("Done.")
