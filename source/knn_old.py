import os
import pandas as pd
import numpy as np
import blosum as bl

"""
k-Nearest-Neighbor 
"""

e3_table = "../results/e3_table.csv"
e3pair_table = "../results/e3pair_table.csv"
blosum_matrix = bl.BLOSUM(62)

def score(sequence1, sequence2):
    """
    Use local alignment and blosum62 matrix for scoring the sequences.
    """
    gap = 8 # Can change later if another number will work better
    n = len(sequence1)
    m = len(sequence2)

    # if either sequences are blank just return 0 as the score
    if(n == 0 or m == 0):
        return 0.0

    # loop through each sequence
    scores = np.zeros((n + 1, m + 1), dtype=np.int32)
    # sequence 1 outer loop
    for i in range(1, n + 1):
        amino1 = sequence1[i - 1]
        # sequence 2 inner loop
        for j in range(1, m + 1):
            amino2 = sequence2[j - 1]
            # look up the score in the blosum matrix
            blosum_score = blosum_matrix[amino1][amino2]
            # calculate diagonal, left, and up scores
            diagonal = scores[i - 1, j - 1] + blosum_score # add match
            left = scores[i - 1, j] - gap
            up = scores[i, j - 1] - gap
            # choose the highest to save as the score (all negatives -> 0)
            scores[i, j] = max(diagonal, left, up, 0)
    
    # return the scores
    return(float((scores.max())))


def knn(k):
    """
    Use the sequences in the E3 table to calculate kNN.
    """
    # Save all the accessions/sequences from the E3 table (uppercase for sequences)
    e3 = pd.read_csv(e3_table)
    accessions = e3["UniProt accession"].astype(str).str.strip().tolist()
    sequences = e3["Sequence"].astype(str).str.strip().str.upper().tolist()
    n = len(sequences)
    
    # For the progress bar
    total = n + (n * (n - 1)) // 2
    current = 0

    # Get the scores for self alignment to use later
    self_alignment_scores = []
    for sequence in sequences:
        # progress bar
        current += 1
        print(f"\r[{current}/{total}]", end="", flush=True)

        s = score(sequence, sequence)
        self_alignment_scores.append(s)
    # convert to array
    self_alignment_scores = np.array(self_alignment_scores)

    # calculate similarity scores for every sequence pair
    matrix = np.zeros((n, n), dtype=np.float32)
    for i in range(n):
        matrix[i, i] = 1.0
        for j in range(i + 1, n):
            # progress bar
            current += 1
            print(f"\r[{current}/{total}]", end="", flush=True)
            
            s = score(sequences[i], sequences[j])
            # use cosine normalization: K(x, y) / sqrt(K(x, x) * K(y, y))
            sqroot = np.sqrt(self_alignment_scores[i] * self_alignment_scores[j])
            if(sqroot > 0):
                normalized_score = s / sqroot
            else:
                normalized_score = 0.0
            # save the score in the matrix (both positions)
            matrix[i, j] = normalized_score
            matrix[j, i] = normalized_score
    
    # rank results for each protein
    results = {}
    for i in range(n):
        scores = matrix[i].copy()
        # To make sure it doesn't select itself
        scores[i] = -np.inf
        # sort the k scores and add to results
        k_sorted = np.argsort(scores)[-k:][::-1]
        results[accessions[i]] = []
        for j in k_sorted:
            results[accessions[i]].append((accessions[j], float(scores[j])))

    return results

def evaluate(knn_output):
    """
    After getting results from kNN, evaluate the E3 pair table.
    """
    e3_data = pd.read_csv(e3_table)
    e3_pairs = pd.read_csv(e3pair_table)

    # counters for loop
    total_pairs = 0
    pairs_found = 0
    matching_class = 0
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
            # check if neighbor has same class
            neighbor_class = e3_data[e3_data["UniProt accession"] == substrates]["E3-ome class"].values[0]
            if(neighbor_class == e3_class):
                matching_class += 1
        # Add to pairs found
        if(found_pair):
            pairs_found += 1
    #
    if(total_pairs > 0):
        pair_rate = pairs_found / total_pairs
        class_rate = matching_class / (total_pairs * k)
    else:
        pair_rate = 0.0
        class_rate = 0.0
    # Print the results
    print(f"Total Pairs found: {total_pairs}")
    print(f"Found Pairs / Total Pairs (k={k}): {pair_rate}")
    print(f"Matching Classes (k={k}): {class_rate}")


if __name__ == "__main__":
    print("**********\U0001F411 Running KNN\U0001F411 **********")
    # call knn/evaluate functions
    knn_output = knn(5)
    print()
    print(knn_output)
    evaluate(knn_output)
    print("\U0001F411 DONE\U0001F411")

# https://ojs.aaai.org/index.php/AAAI/article/view/27753