import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

"""
Step 5 (RQ4): how many proteins get defensible windows?
Input:  ../results/domains/window_table.csv
Output: window_coverage.csv, window_coverage.png  (in ../results/domains/)
"""

WINDOWS = "../results/domains/window_table.csv"
OUT_DIR = "../results/domains"


def simple_class(e3_class):
    first = str(e3_class).split(",")[0].strip()
    if(first.startswith("Atypical")):
        return "Atypical"
    if(first.startswith("Degenerate RING")):
        return "Degenerate RING"
    if(first.startswith("RING-between-RING")):
        return "RBR"
    if(first.startswith("HECT")):
        return "HECT"
    return first


def count_group(table, group_type, group_name):
    n = len(table)
    has_catdock = table["CatDock start"].notna()
    has_recog = table["Recog start"].notna()
    literature = (table["Recog evidence"] == "literature-supported")
    return {
        "Group type": group_type,
        "Group": group_name,
        "Proteins": n,
        "With catalytic/docking window": int(has_catdock.sum()),
        "With recognition window": int(has_recog.sum()),
        "With both windows": int((has_catdock & has_recog).sum()),
        "With neither": int((~has_catdock & ~has_recog).sum()),
        "Recognition literature-supported": int(literature.sum()),
        "% catalytic/docking": round(100 * has_catdock.sum() / n, 1) if n > 0 else None,
        "% recognition": round(100 * has_recog.sum() / n, 1) if n > 0 else None,
    }


if __name__ == "__main__":
    print("********** Step 5: window coverage (RQ4) **********")
    windows = pd.read_csv(WINDOWS)
    windows["Group"] = windows["Receptor family"]
    for i, row in windows.iterrows():
        if(row["E3-ome role"] != "receptor"):
            windows.loc[i, "Group"] = simple_class(row["E3-ome class"])

    rows = []
    rows.append(count_group(windows, "All", "All proteins"))
    for role in ["receptor", "non-receptor"]:
        part = windows[windows["E3-ome role"] == role]
        rows.append(count_group(part, "Role", role))
        for group in sorted(part["Group"].dropna().unique()):
            label = "Receptor family" if role == "receptor" else "Non-receptor class"
            rows.append(count_group(part[part["Group"] == group], label, group))
    coverage = pd.DataFrame(rows)
    coverage.to_csv(os.path.join(OUT_DIR, "window_coverage.csv"), index=False)
    print(coverage[["Group", "Proteins", "% catalytic/docking", "% recognition"]].to_string(index=False))

    print("\nCatalytic/docking window type by role:")
    print(pd.crosstab(windows["E3-ome role"], windows["CatDock type"].fillna("none")))

    # Figure: % of proteins with each window, per group
    plot_data = coverage[coverage["Group type"].isin(["Receptor family", "Non-receptor class"])]
    labels = []
    for i, row in plot_data.iterrows():
        labels.append(f"{row['Group']} (n={row['Proteins']})")
    positions = list(range(len(labels)))
    fig, ax = plt.subplots(figsize=(8, 0.45 * len(labels) + 2))
    ax.barh([p - 0.2 for p in positions], plot_data["% catalytic/docking"], height=0.4,
            color="#4C72B0", label="Catalytic/docking window")
    ax.barh([p + 0.2 for p in positions], plot_data["% recognition"], height=0.4,
            color="#DD8452", label="Candidate recognition window")
    ax.set_yticks(positions)
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("Proteins with a window (%)")
    ax.set_title("Window coverage by receptor family / catalytic class", pad=28)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "window_coverage.png"), dpi=200)
    print("Saved window_coverage.csv and window_coverage.png")
