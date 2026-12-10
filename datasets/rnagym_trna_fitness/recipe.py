"""Recipe for rnagym_trna_fitness."""

from pathlib import Path
import zipfile
import pandas as pd

ASSAYS = (
    "Domingo_2018_tRNA",
    "Guy_2014_tRNA",
    "Li_2016_tRNA",
)


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    ref_df = pd.read_csv(raw_dir / "reference_sheet_final.csv")
    wt_map = dict(zip(ref_df["DMS_ID"], ref_df["RAW_CONSTRUCT_SEQ"]))

    frames = []
    with zipfile.ZipFile(raw_dir / "fitness_processed_assays.zip") as zf:
        for assay in ASSAYS:
            with zf.open(f"assays/{assay}.csv") as handle:
                df = pd.read_csv(handle)
            df["assay"] = assay
            df["wt_sequence"] = wt_map[assay]
            frames.append(df[["sequence", "DMS_score", "mutant", "assay", "wt_sequence"]])

    test_df = pd.concat(frames, ignore_index=True)
    return {"test": test_df}
