import os
import argparse
from multiprocessing import Pool
import numpy as np
import pandas as pd
import parasail
import alignment_config as cfg
from alignment import load_region, SCORING

"""
Close-paralog table for the RQ3 robustness control.
Every pair of whole proteins is aligned locally (Smith-Waterman, BLOSUM62, gaps 11/1) with
traceback. For the best local alignment:
  identity = identical columns / alignment columns (gaps included)
  coverage = residues of the shorter protein inside the alignment / length of the shorter protein
A pair is a close paralog if identity >= 40% and coverage >= 50% (alignment_config.py).
Output (results/alignment/):
  paralog_pairs.csv        every pair with identity >= 30% and coverage >= 30% (paralog flag column)
  identity_matrix.csv      679 x 679 % identity (NA where a sequence is missing)
Run: python3 paralogs.py --workers 8
"""

_sequences = None


def _init(sequences):
    global _sequences
    _sequences = sequences


def identity_and_coverage(seq1, seq2):
    result = parasail.sw_trace_striped_32(seq1, seq2, cfg.GAP_OPEN, cfg.GAP_EXTEND, SCORING)
    trace = result.traceback
    columns = len(trace.comp)
    if(columns == 0):
        return 0.0, 0.0
    identical = trace.comp.count("|")
    aligned1 = columns - trace.query.count("-")
    aligned2 = columns - trace.ref.count("-")
    if(len(seq1) <= len(seq2)):
        coverage = aligned1 / len(seq1)
    else:
        coverage = aligned2 / len(seq2)
    return identical / columns, coverage


def _row(i):
    n = len(_sequences)
    identity = np.full(n, np.nan)
    coverage = np.full(n, np.nan)
    if(_sequences[i] == ""):
        return i, identity, coverage
    for j in range(i + 1, n):
        if(_sequences[j] != ""):
            identity[j], coverage[j] = identity_and_coverage(_sequences[i], _sequences[j])
    return i, identity, coverage


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    args = parser.parse_args()
    os.makedirs(cfg.OUT_DIR, exist_ok=True)
    print("********** Close paralogs (whole-protein % identity) **********")
    genes, accessions, sequences = load_region("whole")
    n = len(genes)
    identity = np.full((n, n), np.nan)
    coverage = np.full((n, n), np.nan)
    done = 0
    with Pool(args.workers, initializer=_init, initargs=(sequences,)) as pool:
        for i, ident, cov in pool.imap_unordered(_row, range(n), chunksize=4):
            identity[i, i + 1:] = ident[i + 1:]
            identity[i + 1:, i] = ident[i + 1:]
            coverage[i, i + 1:] = cov[i + 1:]
            coverage[i + 1:, i] = cov[i + 1:]
            done += 1
            print(f"\r  [{done}/{n}] rows", end="", flush=True)
    print()
    for i in range(n):
        if(sequences[i] != ""):
            identity[i, i] = 1.0
            coverage[i, i] = 1.0

    rows = []
    for i in range(n):
        for j in range(i + 1, n):
            if(np.isnan(identity[i, j])):
                continue
            if(identity[i, j] >= 0.30 and coverage[i, j] >= 0.30):
                rows.append({
                    "Gene A": genes[i], "Accession A": accessions[i],
                    "Gene B": genes[j], "Accession B": accessions[j],
                    "Identity": round(identity[i, j], 4), "Coverage of shorter": round(coverage[i, j], 4),
                    "Close paralog": bool(identity[i, j] >= cfg.PARALOG_MIN_IDENTITY
                                          and coverage[i, j] >= cfg.PARALOG_MIN_COVERAGE),
                })
    pairs = pd.DataFrame(rows).sort_values(["Close paralog", "Identity"], ascending=False)
    pairs.to_csv(os.path.join(cfg.OUT_DIR, "paralog_pairs.csv"), index=False)
    pd.DataFrame(identity * 100, index=genes, columns=genes).to_csv(
        os.path.join(cfg.OUT_DIR, "identity_matrix.csv"), float_format="%.1f")

    flagged = pairs[pairs["Close paralog"]]
    genes_with_paralog = set(flagged["Gene A"]) | set(flagged["Gene B"])
    print(f"Close-paralog pairs: {len(flagged)}; E3s with >=1 close paralog: {len(genes_with_paralog)}")
    print("Saved paralog_pairs.csv and identity_matrix.csv")
