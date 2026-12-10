"""Recipe for rnagym_splicing_fitness: splicing efficiency of exon variants.

One row per variant of the two splicing assays of RNAGym's fitness benchmark:
Julien_2016_mRNA (FAS/CD95 exon 6, 63 nt, every single substitution) and
Ke_2017_mRNA (a 51-nt exon, one to seven substitutions). `sequence` is the
variant's whole exon, written with U as upstream writes it, and `DMS_score` is
the splicing efficiency that RNAGym gives for it. The two assays use different
scales, so they are scored apart (`assay`).

The assay files give no wild type. It comes from `RAW_CONSTRUCT_SEQ` in
RNAGym's assay table, and the recipe checks every row against it: applying the
substitutions in `mutant` to the wild type must give `sequence`.

The rows stay as RNAGym has them, in its order, with Julien_2016_mRNA first,
so that a score on this dataset is comparable with RNAGym's. That keeps the 26
rows of Ke_2017_mRNA that upstream lists twice, as issue #75 asks: each pair
is the same `mutant`, sequence and score.

There is one split, test. RNAGym scores models without training, and the
variants of an assay share almost their whole sequence, so no split within an
assay is free of near copies.
"""

import re
import zipfile
from pathlib import Path

import pandas as pd

ARCHIVE = "fitness_processed_assays.zip"
ASSAY_TABLE = "reference_sheet_final.csv"
# In this order in the table.
ASSAYS = ("Julien_2016_mRNA", "Ke_2017_mRNA")
SUBSTITUTION = re.compile(r"([ACGU])([0-9]+)([ACGU])")


def substitute(wild_type, mutant):
    """The wild type with the substitutions of `mutant` applied, for example
    `G2A,U3C`: positions count from 1, and each names the base it replaces."""
    bases = list(wild_type)
    for change in mutant.split(","):
        match = SUBSTITUTION.fullmatch(change)
        if not match:
            raise ValueError(f"{change!r} is not a substitution such as G17A")
        old, position, new = match[1], int(match[2]), match[3]
        if position > len(bases) or bases[position - 1] != old:
            raise ValueError(f"{change}: the wild type has no {old} at position {position}")
        bases[position - 1] = new
    return "".join(bases)


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    table = pd.read_csv(raw_dir / ASSAY_TABLE, encoding="utf-8-sig").set_index("DMS_ID")
    assays = []
    with zipfile.ZipFile(raw_dir / ARCHIVE) as archive:
        for assay in ASSAYS:
            with archive.open(f"assays/{assay}.csv") as file:
                rows = pd.read_csv(file)
            if rows[["mutant", "DMS_score", "sequence"]].isna().any().any():
                raise ValueError(f"{assay}: a row lacks its mutant, score or sequence")
            wild_type = table.loc[assay, "RAW_CONSTRUCT_SEQ"]
            rebuilt = rows["mutant"].map(lambda mutant: substitute(wild_type, mutant))
            if not (rebuilt == rows["sequence"]).all():
                raise ValueError(f"{assay}: a sequence is not the wild type with its "
                                 f"mutant's substitutions")
            # A sequence listed twice has to be one variant with one score.
            if (rows.groupby("sequence")[["mutant", "DMS_score"]].nunique() != 1).any().any():
                raise ValueError(f"{assay}: one sequence has two mutants or two scores")
            rows["assay"] = assay
            rows["n_mutations"] = rows["mutant"].str.count(",") + 1
            rows["wt_sequence"] = wild_type
            assays.append(rows)
            print(f"{assay}: {len(rows)} variants, "
                  f"{int(rows['sequence'].duplicated().sum())} listed twice")
    columns = ["sequence", "DMS_score", "assay", "mutant", "n_mutations", "wt_sequence"]
    return {"test": pd.concat(assays, ignore_index=True)[columns]}
