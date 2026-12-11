import os
import sys
import pandas as pd
import numpy as np
import blosum as bl
import matplotlib.pyplot as plt

"""
While knn.py runs the evaluation, to avoid recalculting the kNN and to 
only see the evalution results run this program.

Takes in the knn results from a csv file and evaluates them.
"""

e3_table = "../results/e3_table.csv"
e3pair_table = "../results/e3pair_table.csv"

def get_knn(name):
    """
    Read in and return the results of the chosen knn results csv.
    """
    path = "../results/knn/" + name
    knn_df = pd.read_csv(path)
    knn = {}
    for e3, group in knn_df.sort_values("Rank").groupby("E3 UniProt Accession"):
        e3 = str(e3).strip()
        neighbors = list(zip(group["Neighbor Accession"].astype(str).str.strip(), group["Similarity"]))
        knn[e3] = neighbors
    return knn

def plot(pair_rate, class_rate, matching_pair_rate, k):
    """
    Creates a bar chart of the the results from the evaluate function and saves
    it to ../results/knn.
    """
    labels = [f"Hit Rate@{k}", f"Class Precision@{k}", f"Precision@{k}"]
    rates = [pair_rate * 100, class_rate * 100, matching_pair_rate * 100]
    colors = ["#ff004c", "#ffa200", "#91ff00"]

    plt.figure(figsize=(8, 6))
    bars = plt.bar(labels, rates, color=colors, width=0.5, edgecolor="black")

    plt.title(f"Results of kNN Evaluation k={k} \n(Excluding Self-Pairs)", fontsize=16, fontweight="bold", pad=15)
    plt.ylabel("Match Score %", fontsize=10, fontweight="bold")
    plt.xlabel("Evaluation Type", fontsize=10, fontweight="bold")
    plt.ylim(0, 105)
    plt.grid(axis="y", linestyle="--", alpha=0.6)

    plt.legend([bars[0]], ["Real"], loc="upper right", frameon=True)

    for bar in bars:
        h = bar.get_height()
        plt.text(bar.get_x() + bar.get_width() / 2.0, h + 1.5, f"{h:.2f}%", ha="center", va="bottom", fontweight="bold")

    # save to ../results/knn
    path = "../results/knn/evaluate_knn.png"
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()
    

def evaluate(knn_output):
    """
    After getting results from kNN, evaluate the kNN predictions with the 
    E3-Substrate pairs and E3-ome classes (not including self-pairs).
    """
    e3_data = pd.read_csv(e3_table)
    e3_pairs = pd.read_csv(e3pair_table)
    # Remove self-pairs in the e3_pairs
    e3_pairs = e3_pairs[e3_pairs["E3 Uniprot Accession"].str.strip() != e3_pairs["Substrate UniProt Accession"].str.strip()]

    # counters for loop
    total_pairs = 0
    pairs_found = 0
    matching_class = 0
    matching_pairs = 0
    k = 0

    for e3, knn in knn_output.items():
        pairs = set(e3_pairs[e3_pairs["E3 Uniprot Accession"] == e3]["Substrate UniProt Accession"])
        # if there is no e3 with a substrate pair, just skip
        if(len(pairs) == 0):
            continue 
        total_pairs += 1
        k = len(knn)
        # Keep track of which ones have pairs
        found_pair = False
        # get the class the protein belongs to
        e3_class = e3_data[e3_data["UniProt accession"] == e3]["E3-ome class"].values[0]

        for substrates, i in knn:
            substrate = set(e3_pairs[e3_pairs["E3 Uniprot Accession"] == substrates]["Substrate UniProt Accession"])
            # if it shares at least one substrate, set to true
            if(len(pairs & substrate) > 0):
                found_pair = True
                matching_pairs += 1
            # check if neighbor has same class
            neighbor_class = e3_data[e3_data["UniProt accession"] == substrates]["E3-ome class"].values[0]
            if(neighbor_class == e3_class):
                matching_class += 1
        # Add to pairs found
        if(found_pair):
            pairs_found += 1
    
    # Calculate the results
    if(total_pairs > 0):
        pair_rate = pairs_found / total_pairs
        class_rate = matching_class / (total_pairs * k)
        matching_pair_rate = matching_pairs / (total_pairs * k)
    else:
        pair_rate = 0.0
        class_rate = 0.0
        matching_pair_rate = 0.0

    # Plot the data on the graph and save it
    plot(pair_rate, class_rate, matching_pair_rate, k)

    # Print the results
    print("+" * 60)
    print(f"{'+':<1}{'Results of kNN Evaluation':^58}{'+'}")
    print(f"{'+':<1}{'(Excluding Self-Pairs)':^58}{'+'}")
    print("-" * 60)
    print(f"{'Total Pairs found:':<36}{total_pairs:>24}")
    print("-" * 60)
    print(f"{f'Found Pairs / Total Pairs (k={k}):':<36}{pair_rate:>24}")
    print(f"{f'Matching Classes (k={k}):':<36}{class_rate:>24}")
    print(f"{f'Matching Pairs (k={k}):':<36}{matching_pair_rate:>24}")
    print("-" * 60)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 evaluate.py <knn_results.csv>")
        sys.exit(1)

    name = sys.argv[1]
    knn = get_knn(name)
    evaluate(knn)

# python3 evaluate.py knn20_results.csv