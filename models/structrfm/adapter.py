"""Adapter for structRFM.

Everything specific to this model happens here and nowhere else: converting U/T
to the model's alphabet, handling sequences longer than its context window
(truncation or chunking), tokenization, and mapping tokens back to nucleotides.

It reads the sequences in ADAPTER_INPUT and writes embeddings.npz to ADAPTER_OUT,
as the contract in models/README.md says.
"""

import os
import sys
import torch
import numpy as np
import numpy.ma as ma
import pandas as pd

from pathlib import Path
from torch.utils.data import DataLoader, StackDataset
from transformers import AutoModel, AutoTokenizer


def compute_embeddings(sequences: list[str]) -> np.ndarray:
    model_path = "heqin-zhu/structRFM"
    revision = "5fca714bd82815c65a83d12d008a7b217ae57224"

    model = AutoModel.from_pretrained(model_path, revision=revision)
    tokenizer = AutoTokenizer.from_pretrained(model_path, revision=revision)

    model.eval()
    model.to(os.environ["ADAPTER_DEVICE"])

    sequences = list(map(lambda sequence: f'[CLS]{sequence}[SEP]', sequences))

    inputs = tokenizer(sequences, add_special_tokens=True, max_length=514,
                       padding="max_length", truncation=True, return_tensors="pt")

    dataset = StackDataset(**inputs)

    data_loader = DataLoader(dataset, batch_size=96, shuffle=False)

    embeddings = []

    with torch.no_grad():
        for data in data_loader:
            data = {k: v.to(os.environ["ADAPTER_DEVICE"]) for k, v in data.items()}

            outputs = model(**data)

            # Shape: (batch_size, 514, 768)
            emb = outputs["last_hidden_state"].cpu().numpy()

            if os.environ["ADAPTER_LEVEL"] == "sequence":
                if os.environ["ADAPTER_VARIANT"] == "default":
                    # CLS token, shape: (batch_size, 768)
                    embeddings.append(emb[:, 0])
                elif os.environ["ADAPTER_VARIANT"] == "mean":
                    mask = np.isin(data['input_ids'].cpu().numpy(),
                                   [tokenizer.vocab['[CLS]'], tokenizer.vocab['[SEP]'], tokenizer.vocab['[PAD]']])

                    values = ma.masked_where(np.repeat(mask[:, :, None], 768, axis=2), emb).mean(axis=1)

                    assert not values.mask.any()

                    # CLS token, shape: (batch_size, 768)
                    embeddings.append(values.data)
            elif os.environ["ADAPTER_LEVEL"] == "nucleotide":
                # Sequence tokens, shape: (batch_size, 512, 768)
                embeddings.append(emb[:, 1:-1].astype(np.float16))

    # Shape: (num_sequences, 768) if ADAPTER_LEVEL == sequence or (num_sequences, 512, 768) if ADAPTER_LEVEL == nucleotide
    embeddings = np.concatenate(embeddings, axis=0)

    return embeddings


def main() -> None:
    if os.environ["ADAPTER_LEVEL"] not in ["sequence", "nucleotide"]:
        sys.exit(f"Level {os.environ['ADAPTER_LEVEL']} is not supported: Only sequence and nucleotide")

    if os.environ["ADAPTER_LEVEL"] == "sequence" and os.environ["ADAPTER_VARIANT"] not in ["default", "mean"]:
        sys.exit(f"Unknown variant {os.environ['ADAPTER_VARIANT']} for sequence level: Only default and mean")
    elif os.environ["ADAPTER_LEVEL"] == "nucleotide" and os.environ["ADAPTER_VARIANT"] != "default":
        sys.exit(f"Unknown variant {os.environ['ADAPTER_VARIANT']} for nucleotide level: Only default")

    # Read the input file
    df = pd.read_csv(os.environ["ADAPTER_INPUT"], sep="\t", header=0, dtype={"id": "string", "sequence": "string"})

    # Convert nucleotides to upper case letters
    df["sequence"] = df["sequence"].str.upper()

    # Replace T with U
    df["sequence"] = df["sequence"].map(lambda sequence: sequence.replace("T", "U"))

    # Check input sequences for the correct tokens
    sequences = df["sequence"].tolist()

    # Check if the correct alphabet was used for the sequences
    # Note: The tokenizer maps unknown letters to the [UNK] token, but we enforce using only valid letters here
    if not (set(''.join(sequences)) <= {"A", "C", "G", "U", "N"}):
        sys.exit(f"Unknown nucleotide letters {set(''.join(sequences))} in the sequences: Only A, C, G, U and N")

    sequence_lengths = df["sequence"].str.len().to_numpy()

    if sequence_lengths.max() > 512:
        sys.exit("Please provide sequences of length <= 512 nt.")

    # Compute the embeddings with structRFM
    embedding = compute_embeddings(sequences)

    # Write the embeddings to the output file
    if os.environ["ADAPTER_LEVEL"] == "sequence":
        np.savez(Path(os.environ["ADAPTER_OUT"]) / "embeddings.npz",
                 id=df["id"].to_numpy(dtype=str), embedding=embedding)
    elif os.environ["ADAPTER_LEVEL"] == "nucleotide":
        offset = np.zeros(df.shape[0] + 1, dtype=np.int64)
        offset[1:] = np.cumsum(sequence_lengths)

        nucleotide_embeddings = np.zeros((sequence_lengths.sum(), 768), dtype=np.float16)

        for i in range(df.shape[0]):
            nucleotide_embeddings[offset[i]:offset[i + 1]] = embedding[i, :sequence_lengths[i]]

        np.savez(Path(os.environ["ADAPTER_OUT"]) / "embeddings.npz",
                 id=df["id"].to_numpy(dtype=str), embedding=nucleotide_embeddings, offset=offset)


if __name__ == "__main__":
    main()
