import os
import sys
import time
import argparse
from multiprocessing import Pool
import numpy as np
import pandas as pd
import parasail
import alignment_config as cfg

"""
Alignment similarity matrices (RQ1, RQ2 and the global-alignment extension).
For every region (whole protein, catalytic/docking window, recognition window) and every
mode (local = Smith-Waterman, global = Needleman-Wunsch) this computes all pairwise
BLOSUM62 scores (gap open 11 / extend 1) with parasail and normalises them by the
self-scores:  S(x, y) / sqrt(S(x, x) * S(y, y)).
Rows/columns are the 679 E3 genes in e3_table.csv order (same layout as the domain
Jaccard matrix). Proteins without a sequence for the region get NA.
Output (results/alignment/):
  {mode}_{region}_matrix.csv   normalised 679 x 679 similarity matrix
  {mode}_{region}_raw.csv      raw alignment scores (diagonal = self-scores)
Needs: pip install parasail pandas numpy
Run:   python3 alignment.py               (all regions, both modes)
       python3 alignment.py --region whole --mode local --workers 8
"""

SCORING = getattr(parasail, cfg.MATRIX_NAME)


def align_score(seq1, seq2, mode):
    if(mode == "local"):
        result = parasail.sw_striped_32(seq1, seq2, cfg.GAP_OPEN, cfg.GAP_EXTEND, SCORING)
    else:
        result = parasail.nw_striped_32(seq1, seq2, cfg.GAP_OPEN, cfg.GAP_EXTEND, SCORING)
    return result.score


def load_region(region):
    """Return gene symbols, accessions and the sequence for the region ('' if missing)."""
    e3 = pd.read_csv(cfg.E3_TABLE)
    windows = pd.read_csv(cfg.WINDOW_TABLE)
    if(list(e3["Gene Symbol"]) != list(windows["Gene Symbol"])):
        sys.exit("e3_table.csv and window_table.csv list genes in a different order")
    table_name, column = cfg.REGIONS[region]
    table = e3 if table_name == "e3" else windows
    sequences = []
    for value in table[column]:
        if(pd.isna(value)):
            sequences.append("")
        else:
            sequences.append(str(value).strip().upper())
    return list(e3["Gene Symbol"]), list(e3["UniProt accession"]), sequences


# worker globals (set once per process so the sequences are not re-sent for every row)
_sequences = None
_mode = None


def _init(sequences, mode):
    global _sequences, _mode
    _sequences = sequences
    _mode = mode


def _row(i):
    # scores of sequence i against sequences i..n-1 (upper triangle incl. diagonal)
    scores = np.full(len(_sequences), np.nan)
    if(_sequences[i] == ""):
        return i, scores
    for j in range(i, len(_sequences)):
        if(_sequences[j] != ""):
            scores[j] = align_score(_sequences[i], _sequences[j], _mode)
    return i, scores


def score_matrix(sequences, mode, workers):
    n = len(sequences)
    raw = np.full((n, n), np.nan)
    done = 0
    with Pool(workers, initializer=_init, initargs=(sequences, mode)) as pool:
        for i, scores in pool.imap_unordered(_row, range(n), chunksize=4):
            raw[i, i:] = scores[i:]
            raw[i:, i] = scores[i:]
            done += 1
            print(f"\r  [{done}/{n}] rows", end="", flush=True)
    print()
    return raw


def normalise(raw):
    self_scores = np.diag(raw).copy()
    denominator = np.sqrt(np.outer(self_scores, self_scores))
    with np.errstate(invalid="ignore", divide="ignore"):
        normalised = raw / denominator
    normalised[~(denominator > 0)] = np.nan
    return normalised


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--region", default="all", choices=["all"] + list(cfg.REGIONS))
    parser.add_argument("--mode", default="all", choices=["all"] + cfg.MODES)
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    args = parser.parse_args()
    regions = list(cfg.REGIONS) if args.region == "all" else [args.region]
    modes = cfg.MODES if args.mode == "all" else [args.mode]
    os.makedirs(cfg.OUT_DIR, exist_ok=True)

    print("********** Alignment matrices **********")
    print(f"parasail {parasail.version()}, {cfg.MATRIX_NAME}, gap open {cfg.GAP_OPEN} / extend {cfg.GAP_EXTEND}")
    for region in regions:
        genes, accessions, sequences = load_region(region)
        present = sum(1 for s in sequences if s != "")
        for mode in modes:
            print(f"{mode} / {region}: {present} of {len(genes)} proteins have a sequence")
            start = time.time()
            raw = score_matrix(sequences, mode, args.workers)
            normalised = normalise(raw)
            pd.DataFrame(raw, index=genes, columns=genes).to_csv(
                os.path.join(cfg.OUT_DIR, f"{mode}_{region}_raw.csv"), float_format="%.0f")
            pd.DataFrame(normalised, index=genes, columns=genes).to_csv(
                os.path.join(cfg.OUT_DIR, f"{mode}_{region}_matrix.csv"), float_format="%.5f")
            print(f"  saved {mode}_{region}_matrix.csv ({time.time() - start:.0f} s)")
    print("DONE")
