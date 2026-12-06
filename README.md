# CSE559-Project2-Group4
## Project 2 - E3 Ubiquitin-Ligase Substrate Recognition: What Do Different Representations Capture? 

### results Folder
**E3 Table**
- Entry | Gene Symbol | UniProt accession | Isoform | E3-ome class | Sequence
- Contains both csv file and txt/markdown file for better readability.

**E3-Substrate Pair Table**
- Entry | E3 Uniprot Accession | Substrate UniProt Accession | Chain | Source | OriginalRecord | PubMed ID(s)
- Contains both csv file and txt/markdown file for better readability.
- Got rid of type of evidence column. Zan said type of evidence was only if we requested the additional data (we can add later if we have time). Added in chain column; said the chains would be interesting to compare.

**Domain Tables (`results/domains/`)**
- `interpro_domains_raw.csv`: UniProt accession | InterPro ID | InterPro name | InterPro type | Start | End | InterPro protein length
- One row per InterPro match on the canonical sequence (InterPro 111.0, UniProtKB 2026_04; see `interpro_release.json`).
- `domain_rules.csv`: role of each InterPro Domain/Repeat type (catalytic, docking, recognition, other), reviewed by hand from the automatic draft `domain_rules_draft.csv`; reasons are in the Note column.

**Window Table (`results/domains/`)**
- `window_table.csv`: Gene Symbol | UniProt accession | E3-ome role | Receptor family | CatDock type/start/end/domains | Recog start/end/domains | Recog evidence | Flags | window sequences
- Positions are 1-based and inclusive on the sequence in `e3_table.csv`. Receptors use docking domains (F-box, BTB, SOCS box) and non-receptors use catalytic domains (RING, HECT, RBR) for the catalytic/docking window.
- `windows_catalytic_docking.fasta` and `windows_recognition.fasta` contain the window sequences; `proteins_without_windows.csv` lists E3s missing at least one window.

**Domain Jaccard Matrix (`results/domains/`)**
- `domain_jaccard_matrix.csv`: 679 x 679 whole-protein Jaccard similarity of InterPro Domain + Repeat entry sets (NA = no annotation).
- `domain_jaccard_matrix_with_family.csv` also uses Family entries; `domain_shared_count_matrix.csv` gives the number of shared entries; `domain_sets.csv` lists each E3's entries.

**Window Coverage and Jaccard Check (`results/domains/`)**
- `window_coverage.csv/.png`: window coverage by receptor family / catalytic class (RQ4).
- `jaccard_precision_at_k.csv`, `jaccard_case_studies.csv`, `jaccard_shuffle_null.png`: precision@k of domain-Jaccard neighbours vs. 1,000 substrate shuffles, and top-5 neighbours of case-study E3s.

### source Folder
**e3table.py**
- Contains python program to generate standard E3 table and E3-Substrate pair table.
- Running this table generates data for every column except the Isoforms which will be filled as "NA". Need to run isoforms.py in order to run API calls to get the correct Isoform and update the Isoform column with the correct data.
```bash
cd /CSE559-Project2-Group4/source/
python3 e3table.py
```

**isoforms.py**
- Uses the accessions and sequences from E3 table to perform API calls to UniProt and get the correct Isoform to update the Isoform column. Replaces the default "NA" with the correct isoform if it was able to find it. If no Isoform was found, it will be left as "NA".
```bash
cd /CSE559-Project2-Group4/source/
python3 isoforms.py
```

**knn.py**
- Contains python program to calculate kNN using tables generated in e3table.py.
```bash
cd /CSE559-Project2-Group4/source/
python3 knn.py
```

**knn_shuffle.py**
- Contains python program to shuffle the kNN results. Results showed a permutation p-value of 0.0010 for each calculation, meaning that there is a real relationship in the data not due to any randomness or bias.
```bash
cd /CSE559-Project2-Group4/source/
python3 knn_shuffle.py
```

**evaluate.py**
- Contains python program to run evaluation on kNN results without rerunning entire kNN program. Give the name of the desired csv file (do not include path as it is already included in the code).
```bash
cd /CSE559-Project2-Group4/source/
python3 evaluate.py knn20_results.csv
```

**step1_download_interpro.py - step6_jaccard_check.py**
- Run in order from inside `source/`; step1 needs internet access. Requires `pandas`, `requests`, `matplotlib`, `openpyxl`.
- step1: Downloads InterPro domain positions for every E3 accession (raw answers cached in `results/domains/interpro_cache/`, not uploaded).
- step2: Lists every InterPro Domain/Repeat type and suggests a role from its name (`domain_rules_draft.csv`). The reviewed copy is saved by hand as `domain_rules.csv`.
- step3: Assigns the catalytic/docking window and the candidate recognition window using `domain_rules.csv` (falls back to the draft if it is missing).
- step4: Computes the whole-protein domain Jaccard matrices.
- step5: Summarizes window coverage by receptor family / catalytic class.
- step6: Precision@k (k = 5, 10, 20) of domain-Jaccard neighbours vs. 1,000 substrate shuffles (seed 2026), and case-study neighbours.
```bash
cd /CSE559-Project2-Group4/source/
python3 step1_download_interpro.py
python3 step2_domain_types.py
python3 step3_assign_windows.py
python3 step4_domain_jaccard.py
python3 step5_window_coverage.py
python3 step6_jaccard_check.py
```

### Dependencies
| Dependency | Reason |
| --- | --- |
| pandas | Needed to read/create datasets that were given as csv and excel files. |
| numpy | Used for performing calculations on the data. |
| blosum | Used for getting scores from BLOSUM62 matrix. |
| requests | Used for InterPro API calls to download domain positions. |
| matplotlib | Used for making figures. |
| openpyxl | Needed by pandas to read the Excel roster. |
