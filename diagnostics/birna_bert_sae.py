"""Sparse autoencoder (SAE) features of BiRNA-BERT's BPE token embeddings.

Runs an SAE on the cached nucleotide-level embeddings of birna_bert, variant
default, and writes each RNA's SAE activations per token, per sequence, and a
per-sequence summary:

    uv run python -m diagnostics.birna_bert_sae birna_bert <collection> <dataset> [--embed --device cuda]

Only birna_bert's default variant: the SAE was trained on the last
transformer layer of BiRNA-BERT with byte-pair encoding (BPE) tokens, and is
meaningless on any other model, layer or tokenization. The run stops for any
other model or variant, and for an SAE whose recorded model, tokenization or
layer differs from the cache's.

The cache holds one vector per nucleotide; the nucleotides of one BPE token
share its vector, byte for byte. The token boundaries are where the vector
changes from one nucleotide to the next, within each RNA, so every token is
encoded once. --embed fills the cache first through
shared.embed, which runs the adapter in its own environment.

The default SAE, birna_bert_sae_layer11, is the best checkpoint of a training
run on layer 12, published on Hugging Face. The first run downloads it, pinned
to one commit and checked against its SHA-256, into
sae/birna_bert/birna_bert_sae_layer11/ under the data root. --sae names another SAE in the same format (see section 20 of
diagnostics/USER_GUIDE.md).

For a dataset with a numeric label (the dataset's, or --label-column), the run
then finds the SAE features most enriched in the label's lowest and highest
--frac of sequences, chosen on train and val, and checks on test whether
their strongest tokens hold --motif (diagnostics/sae_label_features.py). It
writes label_enrichment.tsv, label_motif_check.tsv and label_top_sequences.tsv,
and with --plot (the default) their plots. It needs the max_act matrix and
the token activations of test.
"""

import hashlib
import json
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

from diagnostics.common import arguments, identity, save, start_record
from diagnostics.sae_label_features import LabelFeatures, add_arguments as add_label_arguments, check_options
from shared.cache import entry_path, load_nucleotide_embeddings, resolve_layer
from shared.data import data_root, get_dataset_info
from shared.probe import RESAMPLES, SEED
from shared.split_hash import split_hash

MODEL = "birna_bert"
VARIANT = "default"  # BPE tokens; the nuc variant tokenizes single nucleotides
HF_MODEL = "buetnlpbio/birna-bert"  # the adapter's weights, on which the SAE was trained
MATRICES = ("max_act", "mean_act", "frac_active")

# The published SAEs: name -> Hugging Face repository, commit, and each file
# as it is saved locally -> (its name in the repository, its SHA-256).
PUBLISHED = {
    "birna_bert_sae_layer11": {
        "repository": "julhays/birna-bert-sae",
        "revision": "4a33cee69336889ad03192b8fe6e2e0ad7693f90",
        "files": {
            "sae.npz": ("birna_bert_spiral_sae_layer11.npz",
                        "eb6402d1de3418c9607c459e28321972c3f1cdaec3f781d727446ab818249b1c"),
            "sae.json": ("birna_bert_spiral_sae_layer11.json",
                         "1949bc4a5becd557bd6143fbc82fe838fcd1804eee919e94db03ce52a44f1932"),
        },
    },
}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(name, folder):
    """Downloads the published SAE name into folder, unless it is there
    already, and checks every file's SHA-256 either way."""
    source = PUBLISHED[name]
    folder.mkdir(parents=True, exist_ok=True)
    for local, (remote, expected) in source["files"].items():
        path = folder / local
        if not path.is_file():
            url = (f"https://huggingface.co/{source['repository']}/resolve/"
                   f"{source['revision']}/{remote}")
            print(f"downloading {url}")
            partial = path.with_name(path.name + ".part")
            with urllib.request.urlopen(url, timeout=60) as response, open(partial, "wb") as out:
                while block := response.read(1 << 20):
                    out.write(block)
            if sha256(partial) != expected:
                partial.unlink()
                raise ValueError(f"{url}: the download's SHA-256 differs from the pinned one")
            partial.replace(path)
        elif sha256(path) != expected:
            raise ValueError(f"{path}: its SHA-256 differs from the published {name}'s. "
                             "Delete the folder to download it again")


def sae_folder(sae):
    """The SAE's folder, with its files: sae itself if it is a folder, else
    sae/birna_bert/<sae>/ under the data root. A published SAE is downloaded
    there on first use."""
    path = Path(sae).expanduser()
    if path.is_dir():
        return path.resolve()
    folder = data_root() / "sae" / MODEL / sae
    if sae in PUBLISHED:
        fetch(sae, folder)
    return folder


class SAE:
    """The SAE in NumPy: f = ReLU(x W_enc + b_enc), x' = f W_dec + b_dec, where
    x is the layer's activation, standardized with the training statistics
    when the SAE was trained on standardized activations."""

    def __init__(self, folder):
        folder = Path(folder)
        if not (folder / "sae.npz").is_file():
            raise FileNotFoundError(
                f"{folder}: no sae.npz. Use the published {', '.join(PUBLISHED)}, or a folder "
                "in the format of section 20.2 of diagnostics/USER_GUIDE.md")
        self.meta = json.loads((folder / "sae.json").read_text())
        with np.load(folder / "sae.npz", allow_pickle=False) as z:
            arrays = {name: z[name].astype(np.float32) for name in z.files}
        self.W_enc, self.b_enc = arrays["W_enc"], arrays["b_enc"]
        self.W_dec, self.b_dec = arrays["W_dec"], arrays["b_dec"]
        self.d_in, self.d_hidden = self.W_enc.shape
        if self.W_dec.shape != (self.d_hidden, self.d_in) or self.b_enc.shape != (self.d_hidden,) \
                or self.b_dec.shape != (self.d_in,):
            raise ValueError(f"{folder}: the SAE's weight shapes don't fit together")
        self.standardize = bool(self.meta["standardize_activations"])
        if self.standardize:
            self.mean, self.std = arrays["act_mean"], arrays["act_std"]
        self.subtract_b_dec = bool(self.meta.get("subtract_b_dec", False))

    def encode(self, hidden):
        x = (hidden - self.mean) / self.std if self.standardize else hidden
        if self.subtract_b_dec:
            x = x - self.b_dec
        return np.maximum(x @ self.W_enc + self.b_enc, 0, dtype=np.float32)

    def decode(self, acts):
        """The reconstruction, in the scale of the layer's activations."""
        x = acts @ self.W_dec + self.b_dec
        return x * self.std + self.mean if self.standardize else x


def check_compatible(args, sae):
    """Stops unless the SAE was trained on exactly what the cache holds."""
    if args.model != MODEL:
        raise ValueError(f"the SAE was trained on BiRNA-BERT: the model must be {MODEL}, not {args.model}")
    if args.variant != VARIANT:
        raise ValueError(f"the SAE was trained on BPE tokens: the variant must be {VARIANT} "
                         f"(BPE), not {args.variant}")
    meta = sae.meta
    if meta["model"] != HF_MODEL:
        raise ValueError(f"the SAE was trained on {meta['model']}, the adapter embeds with {HF_MODEL}")
    if not meta["use_bpe"]:
        raise ValueError("the SAE was trained on single-nucleotide tokens, the default variant uses BPE")
    cache_layer = resolve_layer(MODEL, VARIANT, -1)
    if meta["layer"] != cache_layer:
        raise ValueError(f"the SAE was trained on layer {meta['layer']}, the adapter caches "
                         f"layer {cache_layer} only")
    if args.demo_root or args.checkpoint or args.layer or args.task:
        raise ValueError("the SAE reads the native nucleotide cache only, not teaching files")


def token_starts(vectors, offset, block=1 << 16):
    """The row of each BPE token's first nucleotide: a row whose vector differs
    from the row before it, or the first row of an RNA. Two neighbouring
    tokens with byte-identical vectors would merge into one; contextual
    embeddings make that practically impossible."""
    start = np.zeros(len(vectors), dtype=bool)
    start[offset[:-1]] = True
    for i in range(1, len(vectors), block):
        j = min(i + block, len(vectors))
        start[i:j] |= (vectors[i:j] != vectors[i - 1:j - 1]).any(axis=1)
    return np.flatnonzero(start)


def encode_split(sae, vectors, offset, *, threshold, top_k, chunk_tokens, matrices, keep_tokens):
    """The SAE activations of one split. vectors and offset are as
    load_nucleotide_embeddings returns them. Returns per-sequence columns,
    per-sequence x feature matrices, per-feature counts and, with keep_tokens,
    the token activations as a sparse (CSR) matrix."""
    starts = token_starts(vectors, offset)
    token_offset = np.searchsorted(starts, offset)  # each RNA's first token, and the total at the end
    n, n_tokens = len(offset) - 1, len(starts)
    lengths = np.diff(token_offset)
    d = sae.d_hidden
    mats = {name: np.zeros((n, d), dtype=np.float16) for name in matrices}
    seq = {"n_tokens": lengths, "mean_l0": np.zeros(n), "n_features_used": np.zeros(n, dtype=np.int64),
           "fve": np.full(n, np.nan), "top_features": [""] * n, "top_max_acts": [""] * n}
    per_feature = {"sequences_active": np.zeros(d, dtype=np.int64),
                   "tokens_active": np.zeros(d, dtype=np.int64),
                   "sum_max_act": np.zeros(d), "max_act": np.zeros(d)}
    indptr, features, values = [np.zeros(1, dtype=np.int64)], [], []

    first = 0
    while first < n:
        # Whole RNAs, up to chunk_tokens tokens, and at least one RNA.
        last = np.searchsorted(token_offset, token_offset[first] + chunk_tokens, side="right") - 1
        last = min(max(last, first + 1), n)
        t0, t1 = token_offset[first], token_offset[last]
        hidden = vectors[starts[t0:t1]].astype(np.float32)
        acts = sae.encode(hidden)
        bounds = token_offset[first:last] - t0
        size = lengths[first:last]
        rows = slice(first, last)

        active = acts > threshold
        max_act = np.maximum.reduceat(acts, bounds, axis=0)
        frac = np.add.reduceat(active, bounds, axis=0, dtype=np.int64)
        if "max_act" in mats:
            mats["max_act"][rows] = max_act
        if "mean_act" in mats:
            mats["mean_act"][rows] = np.add.reduceat(acts, bounds, axis=0) / size[:, None]
        if "frac_active" in mats:
            mats["frac_active"][rows] = frac / size[:, None]
        seq["mean_l0"][rows] = np.add.reduceat(active.sum(axis=1), bounds) / size
        seq["n_features_used"][rows] = (frac > 0).sum(axis=1)

        # Fraction of variance explained, in the layer's own scale: 1 - |h - h'|^2 / |h - mean of h over the RNA's tokens|^2.
        # Undefined (NaN) for an RNA of one token.
        error = np.add.reduceat(((hidden - sae.decode(acts)) ** 2).sum(axis=1), bounds)
        centre = np.repeat(np.add.reduceat(hidden, bounds, axis=0) / size[:, None], size, axis=0)
        total = np.add.reduceat(((hidden - centre) ** 2).sum(axis=1), bounds)
        seq["fve"][rows] = np.where(size > 1, 1 - error / np.maximum(total, 1e-8), np.nan)

        k = min(top_k, d)
        top = np.argsort(-max_act, axis=1, kind="stable")[:, :k]
        for r, (index, value) in enumerate(zip(top, np.take_along_axis(max_act, top, axis=1))):
            keep = value > threshold  # only features active somewhere in the RNA
            seq["top_features"][first + r] = ";".join(map(str, index[keep]))
            seq["top_max_acts"][first + r] = ";".join(f"{v:.3f}" for v in value[keep])

        per_feature["sequences_active"] += (max_act > threshold).sum(axis=0)
        per_feature["tokens_active"] += active.sum(axis=0)
        per_feature["sum_max_act"] += max_act.sum(axis=0)
        per_feature["max_act"] = np.maximum(per_feature["max_act"], max_act.max(axis=0))

        if keep_tokens:
            token, feature = np.nonzero(acts)  # row-major: already in CSR order
            indptr.append(indptr[-1][-1] + np.cumsum(np.bincount(token, minlength=len(acts))))
            features.append(feature.astype(np.int16 if d <= np.iinfo(np.int16).max else np.int32))
            values.append(acts[token, feature].astype(np.float16))
        first = last

    tokens = None
    if keep_tokens:
        rna = np.repeat(np.arange(n), lengths)
        tokens = {"token_offset": token_offset.astype(np.int64),
                  # each token's nucleotides, [start, end), within its RNA
                  "token_start": (starts - offset[rna]).astype(np.int64),
                  "token_end": (np.append(starts[1:], len(vectors)) - offset[rna]).astype(np.int64),
                  "indptr": np.concatenate(indptr), "feature": np.concatenate(features),
                  "activation": np.concatenate(values), "shape": np.array([n_tokens, d])}
    return seq, mats, per_feature, tokens


def sample(rows, vectors, offset, max_rows):
    """The same deterministic sample of RNAs as diagnostics.common.sample_splits."""
    if max_rows is None or len(rows) <= max_rows:
        return rows, vectors, offset
    chosen = np.sort(np.random.default_rng(0).choice(len(rows), max_rows, replace=False))
    lengths = np.diff(offset)[chosen]
    index = np.concatenate([np.arange(offset[i], offset[i + 1]) for i in chosen])
    return (rows.iloc[chosen].reset_index(drop=True), vectors[index],
            np.concatenate([[0], np.cumsum(lengths)]).astype(np.int64))


def bootstrap_mean(values):
    """The mean and its 95% percentile bootstrap interval over the RNAs, with
    the resamples and seed of PROBE.md."""
    values = values[np.isfinite(values)]
    if len(values) < 2:
        return (float(values.mean()) if len(values) else np.nan), np.nan, np.nan
    rng = np.random.default_rng(SEED)
    means = [values[rng.integers(len(values), size=len(values))].mean() for _ in range(RESAMPLES)]
    return float(values.mean()), *np.percentile(means, [2.5, 97.5])


def main():
    parser = arguments(__doc__)
    parser.add_argument("--sae", default="birna_bert_sae_layer11",
                        help="a published SAE, or a folder (or its name under sae/birna_bert/ in the data root)")
    parser.add_argument("--seq-col", help="the sequence column, for a dataset with several")
    parser.add_argument("--split", action="append", dest="splits",
                        help="a split to encode; repeatable. Default: every split")
    parser.add_argument("--embed", action="store_true",
                        help="first embed the dataset at nucleotide level with shared.embed (skips up-to-date entries)")
    parser.add_argument("--device", default="cpu", help="the adapter's device, with --embed")
    parser.add_argument("--active-threshold", type=float, default=0.0,
                        help="activation above which a feature counts as active")
    parser.add_argument("--top-k", type=int, default=10,
                        help="the strongest features listed per sequence in summary.tsv")
    parser.add_argument("--matrices", nargs="*", choices=MATRICES, default=list(MATRICES),
                        help="the sequence x feature matrices to write; each takes sequences x features x 2 bytes")
    parser.add_argument("--no-token-acts", action="store_true",
                        help="don't write the per-token activations")
    parser.add_argument("--chunk-tokens", type=int, default=4096,
                        help="tokens encoded at once; memory is about 3 x this x features x 4 bytes")
    parser.add_argument("--max-embedding-bytes", type=int, default=4 * 1024**3,
                        help="refuse a float16 cache array above this many bytes before loading it")
    add_label_arguments(parser)
    args = parser.parse_args()
    if args.top_k < 1 or args.chunk_tokens < 1:
        raise ValueError("--top-k and --chunk-tokens must be positive")
    if args.max_rows is not None and args.max_rows < 2:
        raise ValueError("--max-rows must be at least 2")

    folder = sae_folder(args.sae)
    sae = SAE(folder)
    check_compatible(args, sae)
    info = get_dataset_info(args.collection, args.dataset)
    columns = [info["seq_col"]] if isinstance(info["seq_col"], str) else list(info["seq_col"])
    seq_col = args.seq_col or columns[0]
    if len(columns) > 1 and args.seq_col is None:
        raise ValueError(f"choose --seq-col from {columns}")
    splits = args.splits or list(info["splits"])
    if set(splits) - set(info["splits"]):
        raise ValueError(f"unknown split: the dataset has {info['splits']}")

    label_column = args.label_column or info["label_col"]
    label_inputs, label_skip = {}, None
    check_options(args.frac, args.n_features, args.motif, args.motif_match, args.n_top)
    if "test" not in splits or not {"train", "val"} & set(splits):
        label_skip = "it needs the test split and train or val"
    elif "max_act" not in args.matrices:
        label_skip = "the max_act matrix isn't written (--matrices)"
    elif args.no_token_acts:
        label_skip = "the token activations aren't kept (--no-token-acts)"
    if args.plot and label_skip is None and (args.label_column or info["task_type"] == "Regression"):
        try:  # fail now, not after hours of embedding and encoding
            import logomaker  # noqa: F401
            import matplotlib  # noqa: F401
        except ImportError:
            raise SystemExit("the label plots need the visualization extra: "
                             "uv run --extra visualization python -m diagnostics.birna_bert_sae ..., "
                             "or --no-plot for the tables only")
    if args.embed:
        from shared.embed import embed
        embed(MODEL, args.collection, args.dataset, VARIANT, "nucleotide", -1, args.device)

    started = start_record()
    tables, summaries, feature_rows, records = {}, [], [], {}
    original_hashes, used_hashes, token_counts, long_rnas = {}, {}, {}, {}
    context = sae.meta["max_seq_length"] - 2  # the training limit, without [CLS] and [SEP]
    with tempfile.TemporaryDirectory(prefix=".sae-", dir=data_root()) as temp:
        artifacts = {}
        for split in splits:
            rows, vectors, offset = load_nucleotide_embeddings(
                MODEL, VARIANT, args.collection, args.dataset, split,
                seq_col=seq_col, max_bytes=args.max_embedding_bytes)
            if vectors.shape[1] != sae.d_in:
                raise ValueError(f"{split}: the cache has {vectors.shape[1]} dimensions, the SAE {sae.d_in}")
            original_hashes[split] = split_hash(rows, columns)
            rows, vectors, offset = sample(rows, vectors, offset, args.max_rows)
            used_hashes[split] = split_hash(rows, columns)
            tables[split] = rows
            path = entry_path(MODEL, VARIANT, "nucleotide", resolve_layer(MODEL, VARIANT, -1),
                              args.collection, args.dataset, info["major_version"], split, seq_col)
            records[split] = json.loads((path / "run.json").read_text())

            print(f"{split}: encoding {len(rows)} RNAs, {len(vectors)} nucleotides")
            seq, mats, per_feature, tokens = encode_split(
                sae, vectors, offset, threshold=args.active_threshold, top_k=args.top_k,
                chunk_tokens=args.chunk_tokens, matrices=args.matrices,
                keep_tokens=not args.no_token_acts)
            token_counts[split] = int(seq["n_tokens"].sum())
            long = seq["n_tokens"] > context
            long_rnas[split] = int(long.sum())
            summaries.append(pd.DataFrame({
                "split": split, "id": rows["id"].to_numpy(), "length_nt": np.diff(offset),
                "n_tokens": seq["n_tokens"], "exceeds_sae_context": long,
                **{k: seq[k] for k in ("mean_l0", "n_features_used", "fve", "top_features", "top_max_acts")}}))
            n = len(rows)
            feature_rows.append(pd.DataFrame({
                "split": split, "feature": np.arange(sae.d_hidden),
                "frac_sequences_active": per_feature["sequences_active"] / n,
                "frac_tokens_active": per_feature["tokens_active"] / token_counts[split],
                "mean_max_act": per_feature["sum_max_act"] / n,
                "max_act": per_feature["max_act"]}))

            ids = np.asarray(rows["id"], dtype=str)  # a string array: loads without pickle
            if label_skip is None:
                if (label_column not in rows or not pd.api.types.is_numeric_dtype(rows[label_column])
                        or rows[label_column].nunique() < 3):
                    label_skip = f"no numeric label column {label_column!r} with at least three values"
                else:
                    label_inputs[split] = {"id": ids, "sequence": rows[seq_col].to_numpy(str),
                                           "label": rows[label_column].to_numpy(float),
                                           "max_act": mats["max_act"]}
                    if split == "test":
                        label_inputs[split].update(tokens)
            name = f"features_{split}.npz"
            np.savez_compressed(Path(temp) / name, id=ids, **mats)
            artifacts[name] = Path(temp) / name
            if tokens is not None:
                name = f"tokens_{split}.npz"
                np.savez_compressed(Path(temp) / name, id=ids, **tokens)
                artifacts[name] = Path(temp) / name
            del vectors, mats, tokens

        summary = pd.concat(summaries, ignore_index=True)
        bundle = {"tables": tables, "info": {**info, "seq_col": columns},
                  "provenance": {"source": "native_nucleotide_cache", "source_runs": records,
                                 "sequence_column": seq_col,
                                 "original_split_hashes": original_hashes,
                                 "used_split_hashes": used_hashes,
                                 "sampled": args.max_rows is not None,
                                 "max_rows_per_split": args.max_rows},
                  **started}

        # results.tsv: the SAE's reconstruction and sparsity on the test split,
        # in PROBE.md's format, so that shared.report can join them.
        results = []
        if "test" in tables:
            test = summary[summary.split == "test"]
            base = identity(args, bundle, "birna_bert_sae", target=folder.name)
            for quantity, metric, column in (("reconstruction", "fve", "fve"),
                                             ("sparsity", "l0", "mean_l0")):
                value, low, high = bootstrap_mean(test[column].to_numpy(dtype=float))
                results.append({**base, "quantity": quantity, "metric": metric, "value": value,
                                "ci_low": low, "ci_high": high, "alpha": "", "n_train": "",
                                "n_test": len(test)})

        label_record = {"skipped": label_skip}
        if label_skip is None:
            analysis = LabelFeatures(label_inputs, frac=args.frac, n_features=args.n_features,
                                     motif=args.motif, match=args.motif_match, n_top=args.n_top,
                                     label_name=label_column)
            for name, table in analysis.run().items():
                artifacts[f"label_{name}.tsv"] = table
            if args.plot:
                artifacts.update(analysis.plot(temp))
            label_record = analysis.record()
        if label_record.get("skipped"):
            print(f"label features skipped: {label_record['skipped']}")
        del label_inputs

        artifacts = {"summary.tsv": summary, "features.tsv": pd.concat(feature_rows, ignore_index=True),
                     "sae.json": folder / "sae.json", **artifacts}
        save(args, bundle, "birna_bert_sae", results, extra={
            "sae": {**sae.meta, "folder": str(folder), "published": PUBLISHED.get(args.sae)},
            "token_boundaries": "runs of byte-identical consecutive nucleotide vectors within each RNA",
            "tokens": token_counts,
            "rnas_beyond_sae_context": {"tokens": context, "counts": long_rnas,
                                        "note": "the SAE's training RNAs were truncated to this many tokens; "
                                                "the cache embeds whole RNAs"},
            "matrices": args.matrices, "token_acts": not args.no_token_acts,
            "label_features": label_record},
            artifacts=artifacts)
    for split in splits:
        print(f"{split}: {len(tables[split])} RNAs, {token_counts[split]} tokens, "
              f"mean L0 {summary[summary.split == split].mean_l0.mean():.1f}, "
              f"mean FVE {summary[summary.split == split].fve.mean():.3f}"
              + (f", {long_rnas[split]} RNAs beyond {context} tokens" if long_rnas[split] else ""))


if __name__ == "__main__":
    main()
