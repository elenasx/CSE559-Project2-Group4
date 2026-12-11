import os
import pandas as pd
import numpy as np
import blosum as bl
import matplotlib.pyplot as plt

"""
KNN Shuffle
Take the results from the KNN program with k=20 and shuffle to get baseline results.
Compare these results to the actual results and make sure they differ enough that 
the real results did not happen from random or biases in the datasets.
"""

e3_table = "../results/e3_table.csv"
e3pair_table = "../results/e3pair_table.csv"
knn_results = "../results/knn/knn20_results.csv"

def get_knn(k=20):
    """
    Load in the previous results of KNN.
    """
    knn_df = pd.read_csv(knn_results)
    knn = {}
    for accession, group in knn_df.sort_values("Rank").groupby("E3 UniProt Accession"):
        neighbors = list(zip(group["Neighbor Accession"], group["Similarity"]))
        knn[str(accession).strip()] = neighbors[:k]
    return knn

def get_e3():
    """
    Load in the data from the E3 table and E3-pair table.
    """
    e3_data = pd.read_csv(e3_table)
    e3_pairs = pd.read_csv(e3pair_table)
    # Remove self-pairs in the e3_pairs
    e3_pairs = e3_pairs[e3_pairs["E3 Uniprot Accession"].str.strip() != e3_pairs["Substrate UniProt Accession"].str.strip()]

    e3 = e3_data["UniProt accession"].astype(str).str.strip().tolist()
    e3class = dict(zip(e3, e3_data["E3-ome class"].astype(str).str.strip()))

    e3substrate = {}
    for accession in e3:
        e3substrate[accession] = set()

    for accession, group in e3_pairs.groupby("E3 Uniprot Accession"):
        if accession in e3substrate:
            e3substrate[accession] = set(group["Substrate UniProt Accession"])
    
    # Return the E3, substrate, and class.
    return e3, e3substrate, e3class

def plot(real, shuffled, difs, k, n):
    """
    Creates a bar chart of the the results from the evaluate function and saves
    it to ../results/knn.
    """
    labels = [f"Hit Rate@{k}", f"Class Precision@{k}", f"Precision@{k}"]
    real_rates = [rate * 100 for rate in real]
    shuffled_rates = [rate * 100 for rate in shuffled]
    
    real_colors = ["#ff004c", "#ffa200", "#91ff00"]
    shuffled_colors = ["#5a001b", "#6e4600", "#345c00"]

    x = np.arange(len(labels))
    width = 0.35

    plt.figure(figsize=(9, 6))
    real_bars = plt.bar(x - width/2, real_rates, width, color=real_colors, edgecolor="black", linewidth=0.7)
    shuffled_bars = plt.bar(x + width/2, shuffled_rates, width, color=shuffled_colors, edgecolor="white", hatch="//", linewidth=0.7)

    plt.title(f"Results of Shuffled kNN Evaluation k={k} \n(Excluding Self-Pairs)", fontsize=16, fontweight="bold", pad=15)
    plt.ylabel("Match Score %", fontsize=10, fontweight="bold")
    plt.xlabel("Evaluation Type", fontsize=10, fontweight="bold")
    plt.ylim(0, 105)
    plt.grid(axis="y", linestyle="--", alpha=0.6)

    plt.legend([real_bars[0], shuffled_bars[0]], ["Real", f"Shuffled Mean n={n}"], loc="upper right", frameon=True)

    for bar in real_bars:
        h = bar.get_height()
        plt.text(bar.get_x() + bar.get_width() / 2.0, h + 1.5, f"{h:.2f}%", ha="center", va="bottom", fontweight="bold")

    for bar in shuffled_bars:
        h = bar.get_height()
        plt.text(bar.get_x() + bar.get_width() / 2.0, h + 1.5, f"{h:.2f}%", ha="center", va="bottom", fontweight="bold")

    for i, dif in enumerate(difs):
        max_h = max(real_rates[i], shuffled_rates[i])
        plt.text(x[i], max_h + 7.5, f"p={dif:.4f}", ha="center", va="bottom", fontsize=10, fontweight="bold")

    # add labels
    labels = [f"Hit Rate@{k}", f"Class Precision@{k}", f"Precision@{k}"]
    plt.xticks(x, labels)
    
    # save to ../results/knn
    path = "../results/knn/evaluate_shuffle.png"
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()

def evaluate(knn, e3substrate, e3class):
    # counters for loop
    total_pairs = 0
    pairs_found = 0
    matching_class = 0
    matching_pairs = 0
    k = 0

    for e3, knn in knn.items():
        pairs = e3substrate.get(e3, set())
        # if there is no e3 with a substrate pair, just skip
        if(len(pairs) == 0):
            continue 
        total_pairs += 1
        k = len(knn)
        # Keep track of which ones have pairs
        found_pair = False
        # get the class the protein belongs to
        e3_class = e3class[e3]

        for substrates, i in knn:
            substrate = e3substrate.get(substrates, set())
            # if it shares at least one substrate, set to true
            if(len(pairs & substrate) > 0):
                found_pair = True
                matching_pairs += 1
            # check if neighbor has same class
            neighbor_class = e3class[substrates]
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

    # Return the results
    return total_pairs, pair_rate, class_rate, matching_pair_rate

def shuffle(knn, e3, e3substrate, e3class, n=1000, k=20):
    """
    Take in knn, e3, e3substrate, e3class, and shuffle n times.
    """
    # Get total pairs and rates of each from evaluate.
    total_pairs, pair_rate, class_rate, matching_pair_rate = evaluate(knn, e3substrate, e3class)

    # Keep track of shuffled pair rates, class rates, and matching pair rates.
    pair_rate_shuffle = []
    class_rate_shuffle = []
    matching_pair_rate_shuffle = []

    # Random number to shuffle data with
    rand = np.random.default_rng()

    # Loop through number of shuffles n
    for i in range(n):
        print(f"\rShuffling [{i + 1}/{n}]", end="", flush=True)

        # Create shuffled copies
        e3_shuffle = rand.permutation(e3)
        # Map shuffled copy to original E3s
        shuffle_map = dict(zip(e3, e3_shuffle))

        # Shuffle the substrates and the classes
        substrate_shuffle = {}
        class_shuffle = {}
        for accession in e3:
            substrate_shuffle[accession] = e3substrate[shuffle_map[accession]]
            class_shuffle[accession] = e3class[shuffle_map[accession]]

        # Call evaluate on the shuffled data
        total_pairs_shuffle, shuffle_pair_rate, shuffle_class_rate, shuffle_matching_pair_rate = evaluate(knn, substrate_shuffle, class_shuffle)
        pair_rate_shuffle.append(shuffle_pair_rate)
        class_rate_shuffle.append(shuffle_class_rate)
        matching_pair_rate_shuffle.append(shuffle_matching_pair_rate)

    pair_rate_shuffle = np.array(pair_rate_shuffle)
    class_rate_shuffle = np.array(class_rate_shuffle)
    matching_pair_rate_shuffle = np.array(matching_pair_rate_shuffle)

    # Calculate the mean for the shuffled rates
    pair_rate_mean = pair_rate_shuffle.mean()
    class_rate_mean = class_rate_shuffle.mean()
    matching_pair_rate_mean = matching_pair_rate_shuffle.mean()

    # Calculate the difference between the real pair rates and the shuffled pairs rates
    # Using permutation p value as the formula: counts the number of times shuffled version is greater than/equal to real version and divides it by the amount of shuffles n.
    pair_rate_dif = (np.sum(pair_rate_shuffle >= pair_rate) + 1) / (n + 1)
    class_rate_dif = (np.sum(class_rate_shuffle >= class_rate) + 1) / (n + 1)
    matching_pair_rate_dif = (np.sum(matching_pair_rate_shuffle >= matching_pair_rate) + 1) / (n + 1)

    # Group the real and shuffled results and call the plot function to make a bar graph comparing the two.
    real = [pair_rate, class_rate, matching_pair_rate]
    shuffled = [pair_rate_mean, class_rate_mean, matching_pair_rate_mean]
    difs = [pair_rate_dif, class_rate_dif, matching_pair_rate_dif]
    plot(real, shuffled, difs, k, n)

    # Print the results
    print("\n")
    print("+" * 60)
    title = "\U0001F0CF Results of Shuffled kNN Evaluation\U0001F0CF"
    print(f"{'+':<1}{title:^56}{'+'}")
    print(f"{'+':<1}{'(Excluding Self-Pairs)':^58}{'+'}")
    print("-" * 60)
    print(f"{'Total Pairs found:':<24}{total_pairs:>36}")
    print("-" * 60)
    print(f"{f'Result (Mean and p-value)':<26}{f'Real':>10}{f'Shuffled':>12}{f'Difference':>12}")
    print("-" * 60)
    print(f"{f'Found Pairs / Total Pairs:':<24}{pair_rate:>10.4f}{pair_rate_mean:>12.4f}{pair_rate_dif:>12.4f}")
    print(f"{f'Matching Classes:':<26}{class_rate:>10.4f}{class_rate_mean:>12.4f}{class_rate_dif:>12.4f}")
    print(f"{f'Matching Pairs:':<26}{matching_pair_rate:>10.4f}{matching_pair_rate_mean:>12.4f}{matching_pair_rate_dif:>12.4f}")
    print("-" * 60)


if __name__ == "__main__":
    print("**********\U0001F9A1 Running KNN Shuffling\U0001F9A1 **********")
    # Since using knn20_results, k can be any value 20 or less.
    knn = get_knn(k=20)
    e3, e3substrate, e3class = get_e3()
    # Shuffle the results and do the evaluation.
    shuffle(knn, e3, e3substrate, e3class, n=1000, k=20)

    print("\U0001F9A1 DONE\U0001F9A1")


# For p-value: https://www.ovid.com/journals/sgmbio/abstract/10.2202/1544-6115.1585~permutationp-values-should-never-be-zero-calculating-exact?redirectionsource=fulltextview