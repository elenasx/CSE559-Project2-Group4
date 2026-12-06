import os
import pandas as pd
import numpy as np
import blosum as bl

"""
k-Nearest-Neighbor
Modified the BLOSUM62 matrix to be a 2D numpy array to improve speed of the program.
The old version contained nested for loops that resulted in each character comparison 
taking the length of the sequence n steps to complete. This made the old version
extremely slow and would take hours to complete. By modifying the blosum matrix to be a
2D numpy array, precomputing the gap offsets, and using np.maximum.accumulate, this was
able to reduced to only taking the length of the longest sequence for each sequence
comparison (rather than each character).
For every single E3 protein, it gives the k (5 in this case) most similar sequences and
ranks the 5 from most similar 1, to 5 being the least similar of the bunch.
"""

e3_table = "../results/e3_table.csv"
e3pair_table = "../results/e3pair_table.csv"
blosum_matrix = bl.BLOSUM(62)

# Modifying the BLOSUM62 matrix here:
def modify_blosum():
    alphabet = "ARNDCQEGHILKMFPSTWYVBJZX*"
    alphabet_len = len(alphabet)
    alphabet_idx = {}
    for i, char in enumerate(alphabet):
        alphabet_idx[char] = i
    
    blosum62 = np.full((alphabet_len, alphabet_len), -4, dtype=np.int32)
    for i, amino1 in enumerate(alphabet):
        for j, amino2 in enumerate(alphabet):
            if(amino1 in blosum_matrix and amino2 in blosum_matrix[amino1]):
                blosum62[i, j] = int(blosum_matrix[amino1][amino2])

    return blosum62, alphabet_idx

def encode(sequence):
    # Convert sequence string to array of integer indices
    default = alphabet_idx["X"]
    encoded = []
    for amino in sequence:
        encoded.append(alphabet_idx.get(amino, default))
    
    encoded_result = np.array(encoded, dtype=np.int32)
    return encoded_result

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

    # Switch them around if sequence1 is shorter so inner loop will run less times
    if(n < m):
        sequence1, sequence2 = sequence2, sequence1
        n, m = m, n

    # Precompute gap offsets
    gap_offset = np.arange(m + 1, dtype=np.int32) * gap

    # loop through each sequence
    previous = np.zeros(m + 1, dtype=np.int32)
    max_score = 0

    # sequence 1 outer loop
    for i in range(1, n + 1):
        current = np.zeros(m + 1, dtype=np.int32)
        amino1 = sequence1[i - 1]
        # get blosum score from modified blosum62
        blosum_score = blosum62[amino1, sequence2]
        
        # calculate diagonal and up score
        diagonal = previous[:-1] + blosum_score
        up = previous[1:] - gap
        current[1:] = np.maximum(0, np.maximum(diagonal, up))
        # calculate left score using precomputed gap offset
        current = np.maximum.accumulate(current + gap_offset) - gap_offset
        # get the max score for the current row
        current_max = current.max()
        if(current_max > max_score):
            max_score = current_max
        previous = current
    # return the biggest score
    return float(max_score)


def knn(k):
    """
    Use the sequences in the E3 table to calculate kNN.
    """
    # Save all the accessions/sequences from the E3 table (uppercase for sequences)
    e3 = pd.read_csv(e3_table)
    accessions = e3["UniProt accession"].astype(str).str.strip().tolist()
    sequences = []
    for seq in e3["Sequence"].astype(str).str.strip().str.upper():
        sequences.append(encode(seq))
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
    
    # Print the results
    print("+" * 60)
    print(f"{'+':<1}{'Results of kNN Evaluation':^58}{'+'}")
    print("-" * 60)
    print(f"{'Total Pairs found:':<36}{total_pairs:>24}")
    print(f"{f'Found Pairs / Total Pairs (k={k}):':<36}{pair_rate:>24}")
    print(f"{f'Matching Classes (k={k}):':<36}{class_rate:>24}")
    print(f"{f'Matching Pairs (k={k}):':<36}{matching_pair_rate:>24}")
    print("-" * 60)


if __name__ == "__main__":
    print("**********\U0001F411 Running KNN\U0001F411 **********")
    # Create the modified blosum62 and get the indexed alphabet
    blosum62, alphabet_idx = modify_blosum()
    
    # Call knn function and save results to a file
    knn_output = knn(10)
    print()
    knn_rows = []
    for e3, k in knn_output.items():
        rank = 1
        for neighbor, i in k:
            knn_rows.append({"E3 UniProt Accession": e3,
                             "Rank": rank,
                             "Neighbor Accession": neighbor,
                             "Similarity": i})
            rank += 1
    pd.DataFrame(knn_rows).to_csv("../results/knn/knn_results.csv", index=False)

    print(knn_output)
    evaluate(knn_output)
    print("\U0001F411 DONE\U0001F411")

# https://numpy.org/doc/stable/reference/generated/numpy.ufunc.accumulate.html
# https://www.ncbi.nlm.nih.gov/IEB/ToolBox/C_DOC/lxr/source/data/BLOSUM62
# https://pmc.ncbi.nlm.nih.gov/articles/PMC3120707/
# https://ojs.aaai.org/index.php/AAAI/article/view/27753