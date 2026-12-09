"""Adapter for rna_fm

Everything specific to this model happens here and nowhere else: converting U/T
to the model's alphabet, handling sequences longer than its context window
(truncation or chunking), tokenization, and mapping tokens back to nucleotides.

The adapter runs in this folder's environment and imports nothing from the rest
of the repository. It reads the sequences in ADAPTER_INPUT and writes
embeddings.npz to ADAPTER_OUT, as the contract in models/README.md says.
"""
import argparse
import os
import sys
from pathlib import Path

import fm
import numpy as np
import pandas as pd
import torch
from huggingface_hub import hf_hub_download

def compute_embeddings(sequences: list[str]) -> list[np.ndarray]:
    # 1. Download the pinned weights and load the model with the authors' code
    path = hf_hub_download(repo_id="cuhkaih/rnafm",
                       filename="RNA-FM_pretrained.pth",
                       revision="91d4a46d28d8054a7b429955e8fc0c253ba0afd6")

    # The checkpoint stores its training args as an argparse.Namespace;
    # allow only that type when loading (torch.load uses weights_only=True).
    with torch.serialization.safe_globals([argparse.Namespace]):
        model, alphabet = fm.pretrained.rna_fm_t12(model_location=path)

    device = os.environ["ADAPTER_DEVICE"]
    model.eval()
    model.to(device)

    batch_converter = alphabet.get_batch_converter()

    # 2. Embed the sequences in small batches  
    batch_size = int(os.environ.get("RNA_FM_BATCH_SIZE", "8"))
    level = os.environ["ADAPTER_LEVEL"]
    per_sequence = [] # per sequence: its mean (640,) or its nucleotide rows (L, 640)

    for start in range(0, len(sequences), batch_size):
        batch = sequences[start : start + batch_size]
        data = [(str(i), seq) for i, seq in enumerate(batch)]
        _, _, tokens = batch_converter(data)
        tokens = tokens.to(device)

        with torch.no_grad():
            results = model(tokens, repr_layers=[12])

        emb = results["representations"][12].cpu().numpy()
        for i, seq in enumerate(batch):
            rows = emb[i, 1 : len(seq) + 1]          # nucleotide rows of sequence i
            if level == "sequence":
                per_sequence.append(rows.mean(axis=0))            # (640,)
            else:
                per_sequence.append(rows.astype(np.float16))      # (L, 640)

    return per_sequence


def main() -> None:
    if os.environ["ADAPTER_LEVEL"] not in ["sequence", "nucleotide"]:
        sys.exit(f"Level {os.environ['ADAPTER_LEVEL']} is not supported: Only sequence and nucleotide")

    if os.environ["ADAPTER_VARIANT"] != "default":
        sys.exit(f"Unknown variant {os.environ['ADAPTER_VARIANT']}: only default")

    # Read the input file
    df = pd.read_csv(os.environ["ADAPTER_INPUT"], sep="\t", header=0, dtype={"id": "string", "sequence": "string"})

    # Convert nucleotides to upper case letters
    df["sequence"] = df["sequence"].str.upper()
    # RNA-FM has no T token (T would become <unk>), so convert T to U
    df["sequence"] = df["sequence"].map(lambda sequence: sequence.replace("T", "U"))
    sequences = df["sequence"].tolist()

    # Check if the correct alphabet was used for the sequences
    # RNA-FM's vocabulary: A, C, G, U, IUPAC ambiguity codes and "-".
    # Any other letter would silently become <unk>, so we stop instead.
    allowed = set("ACGURYKMSWBDHVN-")
    letters = set("".join(sequences))
    if not letters <= allowed:
        sys.exit(f"Unknown letters {letters - allowed}: RNA-FM accepts only {''.join(sorted(allowed))}")


    sequence_lengths = df["sequence"].str.len().to_numpy()
    if sequence_lengths.min() == 0:
        sys.exit("Empty sequences can't be embedded.")
    if sequence_lengths.max() > 1022:
        sys.exit("RNA-FM accepts sequences up to 1022 nt (1024 positions incl. <cls> and <eos>).")

    # Compute the embeddings with RNA-FM
    per_sequence = compute_embeddings(sequences)

    # Write the embeddings to the output file
    out_file = Path(os.environ["ADAPTER_OUT"]) / "embeddings.npz"
    ids = df["id"].to_numpy(dtype=str)

    if os.environ["ADAPTER_LEVEL"] == "sequence":
        # one row per sequence: (n_sequences, 640), float32
        embedding = np.stack(per_sequence).astype(np.float32)
        np.savez(out_file, id=ids, embedding=embedding)
    else:
        # all nucleotide rows, sequences one after the other: (total_nt, 640), float16
        embedding = np.concatenate(per_sequence)
        offset = np.zeros(len(sequences) + 1, dtype=np.int64)
        offset[1:] = np.cumsum(sequence_lengths)
        np.savez(out_file, id=ids, embedding=embedding, offset=offset)


if __name__ == "__main__":
    main()
