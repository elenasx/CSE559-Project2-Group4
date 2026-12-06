"""
Settings for the embedding module (ESM-2 / ESM C; taken over from Shivam).
Fixed in Milestone 1: frozen models, mean pooling over residues (BOS/EOS excluded),
cosine similarity, sequences longer than 1,022 residues embedded in overlapping chunks.
"""

E3_TABLE = "../results/e3_table.csv"
WINDOW_TABLE = "../results/domains/window_table.csv"
OUT_DIR = "../results/embeddings"

MODELS = {
    # name: (library, checkpoint, embedding size)
    "esm2": ("transformers", "facebook/esm2_t33_650M_UR50D", 1280),
    "esmc": ("esm", "esmc_600m", 1152),
}

# ESM-2 was trained on crops of 1,022 residues (+ BOS/EOS = 1,024 tokens); the same
# chunking is used for ESM C so that both models see identical inputs.
CHUNK_LENGTH = 1022
CHUNK_STRIDE = 511       # 50% overlap; per-residue embeddings are averaged where chunks overlap

# Window variants
#   alone   : the window sequence is embedded by itself (main RQ1 setting)
#   context : the whole protein is embedded and only the window residues are pooled (extension)
WINDOW_REGIONS = ["catdock", "recog"]
SAVE_EVERY = 25          # proteins between checkpoint saves (the run can be resumed)
