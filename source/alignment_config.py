"""
Settings for the alignment module (Haoming). Fixed in Milestone 1; later changes
are reported as sensitivity analyses. Other scripts import these values so that
seeds, versions and parameters live in one place.
"""

# Input tables (paths relative to source/)
E3_TABLE = "../results/e3_table.csv"
PAIR_TABLE = "../results/e3pair_table.csv"
WINDOW_TABLE = "../results/domains/window_table.csv"
OUT_DIR = "../results/alignment"

# Scoring: BLOSUM62 with affine gaps, open 11 / extend 1.
# parasail convention: a gap of length L costs GAP_OPEN + (L - 1) * GAP_EXTEND.
MATRIX_NAME = "blosum62"
GAP_OPEN = 11
GAP_EXTEND = 1

# Regions: column in the table that holds the sequence for each region
REGIONS = {
    "whole": ("e3", "Sequence"),
    "catdock": ("window", "CatDock sequence"),
    "recog": ("window", "Recog sequence"),
}
# local = Smith-Waterman (main method), global = Needleman-Wunsch (team extension)
MODES = ["local", "global"]

# Close paralogs: >= 40% identity over >= 50% of the shorter whole sequence
PARALOG_MIN_IDENTITY = 0.40
PARALOG_MIN_COVERAGE = 0.50

# Evaluation
K_VALUES = [5, 10, 20]
PRIMARY_K = 10
N_PERMUTATIONS = 1000
SWAPS_PER_EDGE = 10      # edge swaps per permutation = SWAPS_PER_EDGE * number of pairs
SEED = 2026
HUB_GENES = ["RBX1", "RNF7", "ANAPC11"]   # shared RING subunits of CRLs / APC
N_TOP_HUBS = 5                            # plus the 5 E3s with the most documented pairs
CASE_GENES = ["FBXW7", "VHL", "KEAP1", "CRBN", "MDM2", "NEDD4"]
