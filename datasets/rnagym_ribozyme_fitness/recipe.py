"""Recipe for rnagym_ribozyme_fitness."""

from __future__ import annotations

import csv
import io
import zipfile
from pathlib import Path

import pandas as pd

# Exclude duplicate sequence set shared with Beck_2022_ribozyme, and exclude
# Kobori_2018_ribozyme which is noted under ACS AuthorChoice rather than CC BY 4.0.
EXCLUDED_ASSAYS = {
    "Roberts_2023_cepeb3_ribozyme",
    "Kobori_2018_ribozyme",
}


def build(raw_dir: Path) -> dict[str, pd.DataFrame]:
    """Build the test split for RNAGym ribozyme fitness assays from raw_dir."""
    zip_path = Path(raw_dir) / "fitness_processed_assays.zip"
    ref_path = Path(raw_dir) / "reference_sheet_final.csv"

    wt_by_assay: dict[str, str] = {}
    assay_order: list[str] = []

    with ref_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle):
            dms_id = (row.get("DMS_ID") or "").strip()
            rna_type = (row.get("RNA_TYPE") or "").strip().lower()
            rna_granular = (row.get("RNA_TYPE_GRANULAR") or "").strip().lower()
            if "ribozyme" not in f"{rna_type} {rna_granular} {dms_id.lower()}":
                continue
            if dms_id in EXCLUDED_ASSAYS:
                continue
            assay_order.append(dms_id)
            wt_by_assay[dms_id] = (row.get("RAW_CONSTRUCT_SEQ") or "").strip()

    rows: list[dict[str, object]] = []
    with zipfile.ZipFile(zip_path) as zf:
        for dms_id in assay_order:
            member = f"assays/{dms_id}.csv"
            with zf.open(member) as raw_member:
                text_stream = io.TextIOWrapper(raw_member, encoding="utf-8", newline="")
                for row in csv.DictReader(text_stream):
                    seq = (row.get("sequence") or "").strip()
                    score_raw = (row.get("DMS_score") or "").strip()
                    mutant = (row.get("mutant") or "").strip()
                    if not seq or not score_raw:
                        continue
                    rows.append(
                        {
                            "sequence": seq,
                            "DMS_score": float(score_raw),
                            "assay_id": dms_id,
                            "mutant": mutant,
                            "wt_seq": wt_by_assay.get(dms_id, ""),
                        }
                    )

    test_df = pd.DataFrame(rows, columns=["sequence", "DMS_score", "assay_id", "mutant", "wt_seq"])
    return {"test": test_df}
