"""
Step 7: How strongly does domain Jaccard follow E3 class? (answers the TA comment on RQ2)

For every pair of E3s that both have InterPro Domain/Repeat entries, this script checks
whether the two E3s are in the same receptor family / catalytic class (same grouping as the
class agreement in step6 and evaluate_methods.py) and whether they share at least one entry
(Jaccard > 0).

Input:  ../results/domains/domain_jaccard_matrix.csv, ../results/domains/window_table.csv
Output: ../results/domains/jaccard_class_overlap.csv

Run from inside source/:
    python3 step7_class_overlap.py
"""
import os
import numpy as np
import pandas as pd
from step6_jaccard_check import group_of

DOMAIN_DIR = "../results/domains"

if __name__ == "__main__":
    windows = pd.read_csv(os.path.join(DOMAIN_DIR, "window_table.csv"))
    genes = list(windows["Gene Symbol"])
    groups = np.array([group_of(row) for _, row in windows.iterrows()])

    jaccard = pd.read_csv(os.path.join(DOMAIN_DIR, "domain_jaccard_matrix.csv"), index_col=0)
    jaccard = jaccard.reindex(index=genes, columns=genes).values.astype(float)

    # every pair once (upper triangle), skipping E3s without Domain/Repeat entries (NA)
    rows, cols = np.triu_indices(len(genes), 1)
    values = jaccard[rows, cols]
    same_group = groups[rows] == groups[cols]
    has_value = ~np.isnan(values)

    result = []
    for name, mask in [("Same family or class", has_value & same_group),
                       ("Different family or class", has_value & ~same_group),
                       ("All pairs", has_value)]:
        result.append({"Pair type": name,
                       "Pairs": int(mask.sum()),
                       "Share with Jaccard > 0": round(float(np.mean(values[mask] > 0)), 4),
                       "Mean Jaccard": round(float(np.mean(values[mask])), 4)})
    result = pd.DataFrame(result)
    result.to_csv(os.path.join(DOMAIN_DIR, "jaccard_class_overlap.csv"), index=False)
    print(result.to_string(index=False))
    print("Saved jaccard_class_overlap.csv")
