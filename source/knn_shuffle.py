import os
import pandas as pd
import numpy as np
import blosum as bl

"""
KNN Shuffle
Take the results from the KNN program with k=20 and shuffle to get baseline results.
Compare these results to the actual results and make sure they differ enough that 
the real results did not happen from random or biases in the datasets.
"""

e3_table = "../results/e3_table.csv"
e3pair_table = "../results/e3pair_table.csv"
knn_results = "../results/knn20_results.csv"

def get_knn():
    pass

def shuffle():
    pass

if __name__ == "__main__":
    print("**********\U0001F9A1 Running KNN Shuffling\U0001F9A1 **********")

    print("\U0001F9A1 DONE\U0001F9A1")