"""SAE features enriched at the two tails of a numeric label, and whether
their strongest tokens contain a sequence motif.

For a regression dataset, for example mean ribosome load (MRL) of 5'UTR
reporters, LabelFeatures asks which SAE features fire more strongly in the
sequences with the lowest and highest labels, and what those features detect:

1. Tails. The cutoffs are the frac and 1 - frac quantiles of the label on the
   selection splits (train and val). The same cutoffs define the tails of the
   check split (test).
2. Enrichment. For each feature and tail, the mean over sequences of the
   feature's per-sequence maximum activation (max_act) in the tail, minus the
   same mean over all other sequences. The n_features most enriched features
   of each tail are chosen on the selection splits only.
3. Replication. The enrichment of every feature on the check split, with the
   selection cutoffs, so the choice can be checked on sequences it never saw.
4. Motif check, on the check split. For each chosen feature, its n_top
   sequences with the highest max_act, and in each the token where the
   feature peaks. The share of peak tokens that match the motif, against two
   chance levels computed with the same match rule: the share of all tokens
   of the check split that match, and the share of tokens that match within
   those same n_top sequences (a peak token drawn at random from its own
   sequence).

   A token matches when it contains a whole occurrence of the motif
   (match="contains"), or, with match="overlaps", when it shares at least one
   nucleotide with an occurrence. T and U are the same letter here.
5. Logos. For each chosen feature, its top check sequence within the tail,
   every nucleotide drawn as tall as its token's activation.

diagnostics.birna_bert_sae runs this after encoding when the dataset has a
numeric label (see its --label-column, --frac, --n-features, --motif,
--motif-match, --n-top and --plot). LabelFeatures.from_run reads a finished
birna_bert_sae run instead, for a notebook:

    from diagnostics.sae_label_features import LabelFeatures
    lf = LabelFeatures.from_run("<data root>/results/birna_bert_sae/.../<dataset>")
    tables = lf.run()
    figures = lf.figures()

The plots need the visualization extra (matplotlib and logomaker):
uv run --extra visualization ...
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

TAILS = ("low", "high")
MATCHES = ("contains", "overlaps")
LETTER_COLOURS = {"A": "#008000", "C": "#0000ff", "G": "#ffa500", "T": "#ff0000", "U": "#ff0000"}  # logomaker's "classic"
TAIL_COLOURS = {"low": "#e0601f", "high": "#257de0"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e4e4e4"


def add_arguments(parser):
    """The options of the label analysis, for a diagnostic's parser."""
    group = parser.add_argument_group("label features (see diagnostics/sae_label_features.py)")
    group.add_argument("--label-column",
                       help="the numeric label whose tails are compared. Default: the dataset's label")
    group.add_argument("--frac", type=float, default=0.1,
                       help="each tail's share of the selection sequences (default 0.1)")
    group.add_argument("--n-features", type=int, default=10,
                       help="features chosen per tail (default 10)")
    group.add_argument("--motif", default="ATG",
                       help="the motif the peak tokens are checked for; T and U are the same (default ATG)")
    group.add_argument("--motif-match", choices=MATCHES, default="contains",
                       help="contains: the token holds a whole occurrence; overlaps: it shares a nucleotide "
                            "with one (default contains)")
    group.add_argument("--n-top", type=int, default=100,
                       help="each feature's strongest check sequences in the motif check (default 100)")
    group.add_argument("--plot", action=argparse.BooleanOptionalAction,
                       default=True, help="also write the plots (default: yes; --no-plot for tables only)")
    return group


def check_options(frac, n_features, motif, match, n_top):
    """Stops on settings the analysis can't use, before any work is done."""
    if not 0 < frac < 0.5:
        raise ValueError("frac must be between 0 and 0.5")
    if n_features < 1 or n_top < 1:
        raise ValueError("n_features and n_top must be positive")
    if match not in MATCHES:
        raise ValueError(f"match must be one of {MATCHES}")
    if not motif or not set(normalise(motif)) <= set("ACGT"):
        raise ValueError(f"the motif {motif!r} must be nucleotide letters A, C, G, T or U")


def normalise(sequence):
    return sequence.upper().replace("U", "T")


def motif_tokens(sequences, token_offset, token_start, token_end, motif, match):
    """For every token, whether it matches the motif, and each sequence's number
    of motif occurrences (overlapping occurrences count)."""
    motif = normalise(motif)
    pattern = re.compile(f"(?={re.escape(motif)})")
    hit = np.zeros(len(token_start), dtype=bool)
    counts = np.zeros(len(sequences), dtype=np.int64)
    for i, sequence in enumerate(sequences):
        found = np.array([m.start() for m in pattern.finditer(normalise(sequence))], dtype=np.int64)
        counts[i] = len(found)
        if not len(found):
            continue
        t0, t1 = token_offset[i], token_offset[i + 1]
        start, end = token_start[t0:t1, None], token_end[t0:t1, None]
        if match == "contains":
            inside = (start <= found) & (found + len(motif) <= end)
        else:
            inside = (start < found + len(motif)) & (found < end)
        hit[t0:t1] = inside.any(axis=1)
    return hit, counts


def column_means(matrix, mask, block=16384):
    """The mean of each column over the rows in mask, in float64, a block of
    rows at a time, so a float16 matrix is never copied whole."""
    total = np.zeros(matrix.shape[1])
    for i in range(0, len(matrix), block):
        rows = mask[i:i + block]
        if rows.any():
            total += matrix[i:i + block][rows].sum(axis=0, dtype=np.float64)
    return total / max(int(mask.sum()), 1)


class LabelFeatures:
    """The label analysis of one dataset's SAE activations.

    splits maps each split name to a dict with
      id:        the sequence identifiers, in row order
      sequence:  the sequences
      label:     the numeric label (NaN rows are left out)
      max_act:   sequences x features, each feature's maximum over the sequence's tokens
    and, for the check split only, the token activations as birna_bert_sae
    writes them (tokens_<split>.npz): token_offset, token_start, token_end,
    indptr, feature, activation.
    """

    def __init__(self, splits, *, select=("train", "val"), check="test", frac=0.1, n_features=10,
                 motif="ATG", match="contains", n_top=100, label_name="label"):
        check_options(frac, n_features, motif, match, n_top)
        self.select = [s for s in select if s in splits and s != check]
        if not self.select:
            raise ValueError(f"no selection split: need one of {list(select)} besides {check}")
        if check not in splits:
            raise ValueError(f"no check split {check}")
        for name in ("token_offset", "token_start", "token_end", "indptr", "feature", "activation"):
            if name not in splits[check]:
                raise ValueError(f"the check split needs the token activations ({name} is missing)")
        self.splits, self.check = splits, check
        self.frac, self.n_features, self.motif, self.match, self.n_top = frac, n_features, motif, match, n_top
        self.label_name = label_name
        self.result = None

    # -- loading -------------------------------------------------------------------------------
    @classmethod
    def from_run(cls, run, *, label_column=None, check="test", **options):
        """A finished diagnostics.birna_bert_sae run (its folder, or the experiment
        folder for the newest run): reads features_<split>.npz of every split,
        tokens_<check>.npz, and the labels and sequences from the dataset."""
        import json
        from diagnostics.common import resolve_run
        from shared.data import get_dataset_info, load_dataset
        folder = resolve_run(run)
        record = json.loads((folder / "run.json").read_text())
        collection, dataset = record["collection"], record["dataset"]
        info = get_dataset_info(collection, dataset)
        label_column = label_column or info["label_col"]
        seq_col = record["provenance"]["sequence_column"]
        splits = {}
        for split in record["rows_used"]:
            with np.load(folder / f"features_{split}.npz", allow_pickle=False) as z:
                if "max_act" not in z.files:
                    raise ValueError(f"{folder}: the run didn't write the max_act matrix")
                ids, max_act = z["id"].astype(str), z["max_act"]
            rows = load_dataset(collection, dataset, split).set_index("id").loc[ids]
            splits[split] = {"id": ids, "sequence": rows[seq_col].to_numpy(str),
                             "label": pd.to_numeric(rows[label_column]).to_numpy(float),
                             "max_act": max_act}
            if split == check:
                with np.load(folder / f"tokens_{split}.npz", allow_pickle=False) as z:
                    if not np.array_equal(z["id"].astype(str), ids):
                        raise ValueError(f"{folder}: tokens_{split}.npz and features_{split}.npz differ in ids")
                    splits[split].update({k: z[k] for k in ("token_offset", "token_start", "token_end",
                                                            "indptr", "feature", "activation")})
        return cls(splits, check=check, label_name=label_column, **options)

    # -- analysis ------------------------------------------------------------------------------
    def run(self):
        """Computes the tables: enrichment (every feature, both tails),
        motif_check (the chosen features) and top_sequences (their logos'
        sequences). Returns them as a dict of DataFrames."""
        labels = np.concatenate([self.splits[s]["label"] for s in self.select])
        finite = np.isfinite(labels)
        if len(np.unique(labels[finite])) < 3:
            raise ValueError(f"{self.label_name} needs at least three distinct values for tails")
        self.cutoffs = {"low": float(np.quantile(labels[finite], self.frac)),
                        "high": float(np.quantile(labels[finite], 1 - self.frac))}

        enrichment = []
        for tail in TAILS:
            sel = self._enrichment(self.select, tail)
            test = self._enrichment([self.check], tail)
            frame = pd.DataFrame({"tail": tail, "feature": np.arange(len(sel["diff"])),
                                  "mean_max_act_tail": sel["tail"], "mean_max_act_rest": sel["rest"],
                                  "enrichment": sel["diff"], "enrichment_check": test["diff"]})
            frame["rank"] = frame.enrichment.rank(ascending=False, method="first").astype(int)
            frame["chosen"] = frame["rank"] <= self.n_features
            enrichment.append(frame.sort_values("rank"))
        enrichment = pd.concat(enrichment, ignore_index=True)
        chosen = enrichment[enrichment.chosen]
        self.chosen = {tail: chosen[chosen["tail"] == tail].feature.tolist() for tail in TAILS}

        motif_check, top_sequences = self._check(chosen)
        self.result = {"enrichment": enrichment, "motif_check": motif_check, "top_sequences": top_sequences}
        return self.result

    def _enrichment(self, splits, tail):
        """Mean max_act in the tail and in the rest, per feature, over splits."""
        tail_sum, rest_sum, n_tail, n_rest = 0, 0, 0, 0
        for split in splits:
            label, matrix = self.splits[split]["label"], self.splits[split]["max_act"]
            finite = np.isfinite(label)
            in_tail = finite & ((label <= self.cutoffs["low"]) if tail == "low" else (label >= self.cutoffs["high"]))
            rest = finite & ~in_tail
            tail_sum = tail_sum + column_means(matrix, in_tail) * in_tail.sum()
            rest_sum = rest_sum + column_means(matrix, rest) * rest.sum()
            n_tail, n_rest = n_tail + in_tail.sum(), n_rest + rest.sum()
        tail_mean, rest_mean = tail_sum / max(n_tail, 1), rest_sum / max(n_rest, 1)
        return {"tail": tail_mean, "rest": rest_mean, "diff": tail_mean - rest_mean}

    def _token_matrix(self, features):
        """Dense activations of the given features on every check token: features x tokens."""
        c = self.splits[self.check]
        n_tokens = len(c["token_start"])
        lookup = np.full(int(c["feature"].max()) + 1, -1, dtype=np.int64)
        lookup[features] = np.arange(len(features))
        row = lookup[c["feature"]]
        keep = row >= 0
        token = np.repeat(np.arange(n_tokens), np.diff(c["indptr"]))[keep]
        dense = np.zeros((len(features), n_tokens), dtype=np.float32)
        dense[row[keep], token] = c["activation"][keep]
        return dense

    def _check(self, chosen):
        c = self.splits[self.check]
        offset = c["token_offset"]
        if np.any(np.diff(offset) < 1):
            raise ValueError("every check sequence needs at least one token")
        self.hit, n_motif = motif_tokens(c["sequence"], offset, c["token_start"], c["token_end"],
                                         self.motif, self.match)
        chance_all = float(self.hit.mean())
        features = sorted(set(chosen.feature))
        dense = self._token_matrix(features)
        per_sequence = np.maximum.reduceat(dense, offset[:-1], axis=1)       # features x sequences
        hit_share = np.add.reduceat(self.hit.astype(float), offset[:-1]) / np.diff(offset)
        label = c["label"]
        finite = np.isfinite(label)
        in_tail = {"low": finite & (label <= self.cutoffs["low"]), "high": finite & (label >= self.cutoffs["high"])}

        def peak(row, i):
            t0, t1 = offset[i], offset[i + 1]
            t = t0 + int(np.argmax(dense[row, t0:t1]))
            return t, c["token_start"][t], c["token_end"][t]

        checks, tops = [], []
        self.dense, self.features_index = dense, {f: i for i, f in enumerate(features)}
        for _, r in chosen.iterrows():
            row = self.features_index[r.feature]
            strength = per_sequence[row]
            order = np.argsort(-strength, kind="stable")
            top = order[:self.n_top][strength[order[:self.n_top]] > 0]
            peaks = [peak(row, i)[0] for i in top]
            checks.append({"tail": r["tail"], "rank": r["rank"], "feature": r.feature, "n_top": len(top),
                           "n_peak_match": int(self.hit[peaks].sum()) if len(top) else 0,
                           "pct_peak_match": 100 * self.hit[peaks].mean() if len(top) else np.nan,
                           "pct_chance_same_sequences": 100 * hit_share[top].mean() if len(top) else np.nan,
                           "pct_chance_all_tokens": 100 * chance_all,
                           "mean_label_top": float(np.nanmean(label[top])) if len(top) else np.nan})
            candidates = np.flatnonzero(in_tail[r["tail"]] & (strength > 0))
            if not len(candidates):
                continue
            i = candidates[np.argmax(strength[candidates])]
            t, start, end = peak(row, i)
            t0, t1 = offset[i], offset[i + 1]
            sequence = c["sequence"][i]
            tops.append({"tail": r["tail"], "rank": r["rank"], "feature": r.feature, "id": c["id"][i],
                         self.label_name: label[i], "max_act": float(strength[i]),
                         "peak_token": sequence[start:end], "peak_start": int(start), "peak_end": int(end),
                         "peak_match": bool(self.hit[t]), "n_motif": int(n_motif[i]), "sequence": sequence,
                         "token_starts": ";".join(map(str, c["token_start"][t0:t1])),
                         "token_activations": ";".join(f"{v:.4g}" for v in dense[row, t0:t1])})
        return pd.DataFrame(checks), pd.DataFrame(tops)

    def record(self):
        """The settings and cutoffs, for run.json."""
        return {"label": self.label_name, "selection_splits": self.select, "check_split": self.check,
                "frac": self.frac, "cutoffs": getattr(self, "cutoffs", None), "n_features": self.n_features,
                "motif": self.motif, "motif_match": self.match, "n_top": self.n_top,
                "chosen": getattr(self, "chosen", None),
                "enrichment": "mean over sequences of max_act in the tail minus in all other sequences",
                "chance_levels": {"all_tokens": "share of all check tokens that match the motif",
                                  "same_sequences": "mean share of matching tokens within the n_top sequences"}}

    # -- plots ---------------------------------------------------------------------------------
    def figures(self):
        """The plots as matplotlib figures: {file name: figure}. run() first."""
        if self.result is None:
            self.run()
        out = {f"label_logos_{tail}.png": self.logo_figure(tail) for tail in TAILS}
        out["label_motif_check.png"] = self.motif_figure()
        out["label_enrichment.png"] = self.enrichment_figure()
        return {name: fig for name, fig in out.items() if fig is not None}

    def plot(self, folder):
        """Writes the plots into folder; returns {file name: path}."""
        import matplotlib.pyplot as plt
        folder = Path(folder)
        paths = {}
        for name, fig in self.figures().items():
            paths[name] = folder / name
            fig.savefig(paths[name], dpi=160)
            plt.close(fig)
        return paths

    def logo_figure(self, tail):
        import matplotlib.pyplot as plt
        tops = self.result["top_sequences"]
        tops = tops[tops["tail"] == tail].sort_values("rank")
        if tops.empty:
            return None
        checks = self.result["motif_check"].set_index(["tail", "feature"])
        width = max(len(s) for s in tops.sequence)
        fig, axes = plt.subplots(len(tops), 1, figsize=(max(6.0, 0.17 * width + 1), 1.05 * len(tops) + 0.9),
                                 squeeze=False)
        for ax, (_, r) in zip(axes[:, 0], tops.iterrows()):
            starts = np.array(r.token_starts.split(";"), dtype=int)
            acts = np.array(r.token_activations.split(";"), dtype=float)
            ends = np.append(starts[1:], len(r.sequence))
            draw_logo(ax, r.sequence, starts, ends, acts, self.motif, width)
            pct = checks.loc[(tail, r.feature), "pct_peak_match"]   # a feature can be chosen in both tails
            ax.set_title(f"f{r.feature}   {r.id}   {self.label_name} {r[self.label_name]:.2f}   "
                         f"peak '{r.peak_token}'   top-{self.n_top}: {pct:.0f}% peak on {self.motif}",
                         loc="left", fontsize=8, color=TEXT, pad=2)
        fig.suptitle(f"Features enriched in the {tail}est {self.frac:.0%} of {self.label_name} "
                     f"(chosen on {'+'.join(self.select)}; logos from {self.check})\n"
                     "letter height = activation of its token; grey lines = token boundaries; "
                     f"black bars = {self.motif}", x=0.01, ha="left", fontsize=9, color=TEXT)
        fig.tight_layout()   # keeps room for the suptitle itself
        return fig

    def motif_figure(self):
        import matplotlib.pyplot as plt
        checks = self.result["motif_check"]
        if checks.empty:
            return None
        fig, ax = plt.subplots(figsize=(0.32 * len(checks) + 2.2, 3.2))
        x, i = [], 0
        for tail in TAILS:
            n = int((checks["tail"] == tail).sum())
            x.extend(range(i, i + n))
            ax.text(i + (n - 1) / 2, 104, f"{tail} {self.label_name}", ha="center", fontsize=8, color=TEXT)
            i += n + 1
        colours = [TAIL_COLOURS[t] for t in checks["tail"]]
        ax.bar(x, checks.pct_peak_match, color=colours, width=0.75, label=f"peak token matches {self.motif}")
        ax.scatter(x, checks.pct_chance_same_sequences, marker="_", s=120, color=TEXT, zorder=3,
                   label="chance within the same sequences")
        ax.axhline(checks.pct_chance_all_tokens.iat[0], color=TEXT2, lw=0.8, ls="--",
                   label="chance over all tokens")
        ax.set_xticks(x, [f"f{f}" for f in checks.feature], rotation=90, fontsize=7)
        ax.set_ylim(0, 112)
        ax.set_ylabel(f"% of top-{self.n_top} {self.check} sequences", fontsize=8)
        ax.tick_params(axis="y", labelsize=7)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.legend(fontsize=7, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        ax.set_title(f"Does each feature peak on a token that {self.match} {self.motif}?", fontsize=9,
                     loc="left", color=TEXT)
        fig.tight_layout()
        return fig

    def enrichment_figure(self):
        import matplotlib.pyplot as plt
        enrichment = self.result["enrichment"]
        fig, axes = plt.subplots(1, 2, figsize=(8, 3.6))
        for ax, tail in zip(axes, TAILS):
            e = enrichment[enrichment["tail"] == tail]
            ax.scatter(e.enrichment, e.enrichment_check, s=3, color="#c8c8c8", lw=0, rasterized=True,
                       label="all features")
            c = e[e.chosen]
            ax.scatter(c.enrichment, c.enrichment_check, s=14, color=TAIL_COLOURS[tail], lw=0,
                       label=f"chosen (top {self.n_features})")
            r = np.corrcoef(e.enrichment, e.enrichment_check)[0, 1]
            lim = [min(e.enrichment.min(), e.enrichment_check.min()), max(e.enrichment.max(), e.enrichment_check.max())]
            ax.plot(lim, lim, color=TEXT2, lw=0.6, ls="--")
            ax.set_xlabel(f"enrichment on {'+'.join(self.select)}", fontsize=8)
            ax.set_ylabel(f"enrichment on {self.check}", fontsize=8)
            ax.set_title(f"{tail} {self.label_name} tail   r = {r:.3f}", fontsize=9, loc="left", color=TEXT)
            ax.tick_params(labelsize=7)
            ax.legend(fontsize=7, frameon=False)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
        fig.tight_layout()
        return fig


def draw_logo(ax, sequence, starts, ends, activations, motif, width):
    """A logomaker logo of the sequence, each nucleotide as tall as its token's
    activation; token boundaries as grey lines; motif occurrences as black bars
    below the axis."""
    import logomaker
    letters = [c.upper() for c in sequence]
    heights = np.repeat(activations, np.asarray(ends) - np.asarray(starts))
    alphabet = sorted(set(letters))
    values = np.zeros((len(letters), len(alphabet)))
    values[np.arange(len(letters)), [alphabet.index(c) for c in letters]] = heights
    matrix = pd.DataFrame(values, columns=alphabet)   # positions x letters, one letter per row
    logomaker.Logo(matrix, ax=ax, color_scheme={c: LETTER_COLOURS.get(c, TEXT2) for c in matrix.columns},
                   width=0.86, vpad=0.02, baseline_width=0)
    top = max(float(activations.max()), 1e-6)
    for s in starts[1:]:
        ax.axvline(s - 0.5, color=GRID, lw=0.6, zorder=0)
    normalised, m = normalise(sequence), normalise(motif)
    for p in (k.start() for k in re.finditer(f"(?={re.escape(m)})", normalised)):
        ax.plot([p - 0.45, p + len(m) - 0.55], [-0.08 * top] * 2, color=TEXT, lw=2.2, solid_capstyle="butt")
    ax.axhline(0, color=TEXT2, lw=0.6)
    ax.set_xlim(-0.6, width - 0.4)
    ax.set_ylim(-0.15 * top, top * 1.05)
    ax.set_xticks([])
    ax.tick_params(axis="y", labelsize=6)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
