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

**Alignment Tables (`results/alignment/`)** (Haoming)
- `{mode}_{region}_matrix.csv`: 679 x 679 alignment similarity, normalised by self-scores S(x,y) / sqrt(S(x,x) S(y,y)); mode = `local` (Smith-Waterman) or `global` (Needleman-Wunsch), region = `whole`, `catdock` or `recog`. BLOSUM62, gap open 11 / extend 1 (parasail). NA = no sequence for that region. `{mode}_{region}_raw.csv` holds the raw scores (diagonal = self-scores).
- `paralog_pairs.csv`: whole-protein pairs with >= 30% identity and >= 30% coverage of the shorter protein; `Close paralog` = identity >= 40% over >= 50% of the shorter sequence. `identity_matrix.csv`: % identity of the best local alignment for every pair.
- `alignment_precision_at_k.csv`: precision@k (k = 5, 10, 20) with 95% bootstrap interval, 1,000 degree-preserving permutations (null mean, 95% range, enrichment, empirical p) and class agreement, for every mode x region x protein set x robustness condition (`base`, `paralogs_masked`, `hubs_removed`, `both`; hubs = RBX1, RNF7, ANAPC11 + the 5 E3s with most pairs).
- `alignment_whole_vs_window.csv`: whole vs. window on the same queries and candidates (paired bootstrap, Wilcoxon signed-rank, Holm correction).
- `alignment_case_studies.csv`: top-5 neighbours of FBXW7, VHL, KEAP1, CRBN, MDM2, NEDD4 for each mode and region.
- Figures for RQ1/RQ3 (`alignment_precision_at_k.png`, `alignment_robustness.png`) are not committed; `python3 alignment_eval.py` writes them here.

**Embedding Tables (`results/embeddings/`)** (Haoming, taken over from Shivam)
- `{model}_embeddings.npz`: mean-pooled last-layer embeddings for every E3 (`whole`, `catdock_alone`, `recog_alone`, `catdock_context`, `recog_context`); model = `esm2` (ESM-2 650M) or `esmc` (ESM C 600M). Computed on a Colab T4 GPU (~7 min for ESM-2, ~10 min for ESM C).
- `{model}_{region}_matrix.csv`: 679 x 679 cosine similarity (window embedded alone); `{model}ctx_{region}_matrix.csv`: window pooled from the whole-protein embedding.

**Evaluation of All Methods (`results/evaluation/`)** (Haoming)
- `precision_at_k.csv`: precision@k (k = 5, 10, 20), 95% bootstrap interval, 1,000 degree-preserving permutations, class agreement and its chance level for every condition x protein set x method x region. Protein sets: `common` (whole protein, E3s every method can score; RQ2), `catdock`, `recog` (whole vs. window on the same E3s; RQ1).
- `whole_vs_window.csv` (RQ1), `method_comparison.csv` (RQ2 and the extensions: ESM C vs. ESM-2, context vs. alone, global vs. local), `neighbour_overlap.csv`, `case_studies.csv`.
- `clustering_summary.csv`, `cluster_assignments.csv`, `clustering_silhouette.csv`: hierarchical clustering (silhouette-chosen) vs. kNN.
- Figures (`fig_rq1_regions.png`, `fig_rq2_methods.png`, `fig_rq3_robustness.png`, `fig_neighbour_overlap.png`, `fig_clustering_vs_knn.png`) are not committed; `python3 evaluate_methods.py` and `python3 clustering.py` write them here.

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

**step1_download_interpro.py - step7_class_overlap.py**
- Run in order from inside `source/`; step1 needs internet access. Requires `pandas`, `requests`, `matplotlib`, `openpyxl`.
- step1: Downloads InterPro domain positions for every E3 accession (raw answers cached in `results/domains/interpro_cache/`, not uploaded).
- step2: Lists every InterPro Domain/Repeat type and suggests a role from its name (`domain_rules_draft.csv`). The reviewed copy is saved by hand as `domain_rules.csv`.
- step3: Assigns the catalytic/docking window and the candidate recognition window using `domain_rules.csv` (falls back to the draft if it is missing).
- step4: Computes the whole-protein domain Jaccard matrices.
- step5: Summarizes window coverage by receptor family / catalytic class.
- step6: Precision@k (k = 5, 10, 20) of domain-Jaccard neighbours vs. 1,000 substrate shuffles (seed 2026), and case-study neighbours.
- step7: Share of E3 pairs with at least one shared InterPro entry, within vs. between receptor families / catalytic classes (`jaccard_class_overlap.csv`; explains the class agreement of domain Jaccard).
```bash
cd /CSE559-Project2-Group4/source/
python3 step1_download_interpro.py
python3 step2_domain_types.py
python3 step3_assign_windows.py
python3 step4_domain_jaccard.py
python3 step5_window_coverage.py
python3 step6_jaccard_check.py
python3 step7_class_overlap.py
```

**alignment_config.py, alignment.py, paralogs.py, alignment_eval.py** (Haoming)
- `alignment_config.py` keeps all alignment settings, seeds and k values in one place.
- `alignment.py` computes the local and global alignment matrices for all three regions (~30 s on 4 cores; `--region`, `--mode`, `--workers` to run a subset).
- `paralogs.py` computes % identity / coverage for every whole-protein pair and flags close paralogs.
- `alignment_eval.py` runs precision@k, the permutation null, bootstrap intervals, whole-vs-window tests, robustness reruns and case studies (~1 min). Run the three in order:
```bash
cd /CSE559-Project2-Group4/source/
pip install parasail scipy
python3 alignment.py
python3 paralogs.py
python3 alignment_eval.py
```

**embedding_config.py, esm_embed.py, esm_similarity.py** (Haoming, taken over from Shivam)
- `esm_embed.py` embeds every E3 with ESM-2 650M or ESM C 600M (frozen, mean-pooled; sequences > 1,022 aa in overlapping chunks). It picks CUDA, Apple-silicon (MPS) or CPU automatically, saves a checkpoint every 25 proteins and resumes if interrupted. The first run downloads the weights (~2.5 GB).
- `esm_similarity.py` turns the embeddings into cosine similarity matrices.
```bash
cd /CSE559-Project2-Group4/source/
pip install torch transformers esm scikit-learn
python3 esm_embed.py --model esm2
python3 esm_embed.py --model esmc
python3 esm_similarity.py
```

**evaluate_methods.py, clustering.py** (Haoming)
- `evaluate_methods.py` evaluates every available method (alignment, ESM-2, ESM C, domain Jaccard) with the same queries, permutations, bootstrap and robustness conditions as `alignment_eval.py`, and makes the RQ1-RQ3 tables and figures (~1-3 min).
- `clustering.py` compares average-linkage hierarchical clustering (number of clusters chosen by silhouette, 10 to n/5) with kNN, including a size-matched kNN (~5 min).
```bash
cd /CSE559-Project2-Group4/source/
python3 evaluate_methods.py
python3 clustering.py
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
| parasail | Fast SIMD Smith-Waterman / Needleman-Wunsch alignment (alignment module). |
| scipy | Wilcoxon signed-rank tests in alignment_eval.py. |
| torch, transformers | ESM-2 650M embeddings. |
| esm | ESM C 600M embeddings (EvolutionaryScale). |
| scikit-learn | Silhouette scores for the clustering extension. |
