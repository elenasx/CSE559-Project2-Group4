import os
import sys
import time
import argparse
import numpy as np
import pandas as pd
import torch
import embedding_config as cfg

"""
Protein language model embeddings for every E3 (whole protein and both windows).
Model: ESM-2 650M (--model esm2, Hugging Face transformers) or ESM C 600M (--model esmc,
EvolutionaryScale `esm` package). Weights are frozen; the last layer's per-residue
embeddings are mean-pooled (BOS/EOS excluded).
Sequences longer than 1,022 residues are cut into overlapping chunks (stride 511) and the
per-residue embeddings are averaged where chunks overlap before pooling.
For every E3 this stores:
  whole            mean over the whole protein
  catdock_alone    catalytic/docking window embedded by itself
  recog_alone      recognition window embedded by itself
  catdock_context  mean over the window residues of the whole-protein embedding
  recog_context    same for the recognition window
Rows are NaN when the protein has no sequence / no window.
Output: results/embeddings/{model}_embeddings.npz  (+ a partial file while running; rerun
        the same command to resume after an interruption)
Needs:  pip install torch transformers    (ESM-2)
        pip install esm                   (ESM C; weights download on first use)
Run:    python3 esm_embed.py --model esm2            # ~1 h on a T4 / Apple-silicon GPU
        python3 esm_embed.py --model esmc
Use a login node (or any machine with internet) once to download the weights (~2.5 GB).
"""


def pick_device(name):
    if(name != "auto"):
        return torch.device(name)
    if(torch.cuda.is_available()):
        return torch.device("cuda")
    if(getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available()):
        return torch.device("mps")
    return torch.device("cpu")


class ESM2:
    def __init__(self, checkpoint, device):
        from transformers import AutoTokenizer, EsmModel
        self.tokenizer = AutoTokenizer.from_pretrained(checkpoint)
        self.model = EsmModel.from_pretrained(checkpoint, add_pooling_layer=False).to(device).eval()
        self.device = device

    @torch.no_grad()
    def residues(self, sequence):
        """Per-residue embeddings (L x d) of a sequence of at most CHUNK_LENGTH residues."""
        tokens = self.tokenizer(sequence, return_tensors="pt").to(self.device)
        hidden = self.model(**tokens).last_hidden_state[0]
        return hidden[1:-1].float().cpu().numpy()          # drop BOS and EOS


class ESMC:
    def __init__(self, checkpoint, device):
        from esm.models.esmc import ESMC as Model
        from esm.sdk.api import ESMProtein, LogitsConfig
        self.ESMProtein = ESMProtein
        self.config = LogitsConfig(sequence=True, return_embeddings=True)
        self.model = Model.from_pretrained(checkpoint, device=device).eval()

    @torch.no_grad()
    def residues(self, sequence):
        encoded = self.model.encode(self.ESMProtein(sequence=sequence))
        hidden = self.model.logits(encoded, self.config).embeddings[0]
        return hidden[1:-1].float().cpu().numpy()


def chunk_starts(length):
    if(length <= cfg.CHUNK_LENGTH):
        return [0]
    starts = list(range(0, length - cfg.CHUNK_LENGTH + 1, cfg.CHUNK_STRIDE))
    if(starts[-1] + cfg.CHUNK_LENGTH < length):
        starts.append(length - cfg.CHUNK_LENGTH)       # last chunk ends at the C-terminus
    return starts


def embed_residues(model, sequence):
    """Per-residue embeddings of any length, averaging overlapping chunks."""
    total = None
    counts = np.zeros(len(sequence))
    for start in chunk_starts(len(sequence)):
        part = model.residues(sequence[start:start + cfg.CHUNK_LENGTH])
        if(total is None):
            total = np.zeros((len(sequence), part.shape[1]))
        total[start:start + len(part)] += part
        counts[start:start + len(part)] += 1
    return total / counts[:, None]


def load_inputs():
    e3 = pd.read_csv(cfg.E3_TABLE)
    windows = pd.read_csv(cfg.WINDOW_TABLE)
    if(list(e3["Gene Symbol"]) != list(windows["Gene Symbol"])):
        sys.exit("e3_table.csv and window_table.csv list genes in a different order")
    proteins = []
    for (_, row), (_, win) in zip(e3.iterrows(), windows.iterrows()):
        sequence = "" if pd.isna(row["Sequence"]) else str(row["Sequence"]).strip().upper()
        item = {"gene": row["Gene Symbol"], "sequence": sequence}
        for region, prefix in [("catdock", "CatDock"), ("recog", "Recog")]:
            if(sequence != "" and pd.notna(win[f"{prefix} start"]) and pd.notna(win[f"{prefix} sequence"])):
                start = int(win[f"{prefix} start"])
                end = int(win[f"{prefix} end"])
                window_seq = str(win[f"{prefix} sequence"]).strip().upper()
                if(sequence[start - 1:end] != window_seq):
                    sys.exit(f"{item['gene']}: {region} window does not match the sequence")
                item[region] = (start, end, window_seq)
            else:
                item[region] = None
        proteins.append(item)
    return proteins


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", default="esm2", choices=list(cfg.MODELS))
    parser.add_argument("--checkpoint", default=None, help="override the model name / local path")
    parser.add_argument("--device", default="auto", help="auto, cuda, mps or cpu")
    args = parser.parse_args()
    library, checkpoint, dim = cfg.MODELS[args.model]
    checkpoint = args.checkpoint or checkpoint
    device = pick_device(args.device)
    os.makedirs(cfg.OUT_DIR, exist_ok=True)
    out_path = os.path.join(cfg.OUT_DIR, f"{args.model}_embeddings.npz")
    partial_path = os.path.join(cfg.OUT_DIR, f"{args.model}_embeddings.partial.npz")

    print(f"********** {args.model} embeddings ({checkpoint}) on {device} **********")
    model = ESM2(checkpoint, device) if library == "transformers" else ESMC(checkpoint, device)
    proteins = load_inputs()
    n = len(proteins)
    keys = ["whole"] + [f"{r}_alone" for r in cfg.WINDOW_REGIONS] + [f"{r}_context" for r in cfg.WINDOW_REGIONS]

    arrays = None
    done = np.zeros(n, dtype=bool)
    if(os.path.exists(partial_path)):
        saved = np.load(partial_path, allow_pickle=False)
        if(list(saved["genes"]) == [p["gene"] for p in proteins]):
            arrays = {k: saved[k] for k in keys}
            done = saved["done"]
            print(f"Resuming: {done.sum()} of {n} proteins already embedded")

    start_time = time.time()
    since_save = 0
    for i, protein in enumerate(proteins):
        if(done[i]):
            continue
        if(protein["sequence"] != ""):
            residues = embed_residues(model, protein["sequence"])
            if(arrays is None):
                arrays = {k: np.full((n, residues.shape[1]), np.nan, dtype=np.float32) for k in keys}
            arrays["whole"][i] = residues.mean(axis=0)
            for region in cfg.WINDOW_REGIONS:
                if(protein[region] is None):
                    continue
                start, end, window_seq = protein[region]
                arrays[f"{region}_context"][i] = residues[start - 1:end].mean(axis=0)
                arrays[f"{region}_alone"][i] = embed_residues(model, window_seq).mean(axis=0)
        done[i] = True
        since_save += 1
        elapsed = time.time() - start_time
        print(f"\r  [{done.sum()}/{n}] {protein['gene']:<14} {elapsed / 60:.1f} min", end="", flush=True)
        if(since_save >= cfg.SAVE_EVERY and arrays is not None):
            np.savez(partial_path, genes=np.array([p["gene"] for p in proteins]), done=done, **arrays)
            since_save = 0
    print()
    np.savez(out_path, genes=np.array([p["gene"] for p in proteins]), model=checkpoint, **arrays)
    if(os.path.exists(partial_path)):
        os.remove(partial_path)
    for k in keys:
        print(f"  {k:<16} {int((~np.isnan(arrays[k][:, 0])).sum())} proteins")
    print(f"Saved {out_path}")
