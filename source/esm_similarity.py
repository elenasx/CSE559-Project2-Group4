import os
import argparse
import numpy as np
import pandas as pd
import embedding_config as cfg

"""
Cosine similarity matrices from the pooled embeddings (run esm_embed.py first).
Output (results/embeddings/), 679 x 679, NA where a protein has no embedding:
  {model}_whole_matrix.csv                     whole protein
  {model}_catdock_matrix.csv / _recog_matrix   window embedded alone (main RQ1 setting)
  {model}ctx_catdock_matrix.csv / _recog_      window pooled from the whole-protein embedding
  {model}ctx_whole_matrix.csv                  copy of the whole-protein matrix, so that every
                                               method has a whole + window set for the evaluation
Run: python3 esm_similarity.py --model esm2
"""


def cosine(vectors):
    norms = np.linalg.norm(vectors, axis=1, keepdims=True)
    unit = vectors / norms
    return unit @ unit.T          # NaN rows stay NaN


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", default="all", choices=["all"] + list(cfg.MODELS))
    args = parser.parse_args()
    models = list(cfg.MODELS) if args.model == "all" else [args.model]
    for model in models:
        path = os.path.join(cfg.OUT_DIR, f"{model}_embeddings.npz")
        if(not os.path.exists(path)):
            print(f"{path} not found; run esm_embed.py --model {model} first")
            continue
        data = np.load(path)
        genes = list(data["genes"])
        outputs = {
            f"{model}_whole": data["whole"],
            f"{model}ctx_whole": data["whole"],
        }
        for region in cfg.WINDOW_REGIONS:
            outputs[f"{model}_{region}"] = data[f"{region}_alone"]
            outputs[f"{model}ctx_{region}"] = data[f"{region}_context"]
        for name, vectors in outputs.items():
            matrix = cosine(vectors.astype(np.float64))
            pd.DataFrame(matrix, index=genes, columns=genes).to_csv(
                os.path.join(cfg.OUT_DIR, f"{name}_matrix.csv"), float_format="%.5f")
            print(f"Saved {name}_matrix.csv ({int((~np.isnan(np.diag(matrix))).sum())} proteins)")
