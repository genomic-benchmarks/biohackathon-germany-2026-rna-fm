"""Recipe for castillohair_randomend_N50_mrl"""

import pandas as pd

FILE = "GSE232927_processed_random_end_hek293t_N50_r1.csv.gz"
MIN_UMIS = 100


def build(raw_dir):
    df = pd.read_csv(raw_dir / FILE, usecols=["UTR", "total", "rl"])
    df = df[df["total"] >= MIN_UMIS].rename(columns={"UTR": "sequence", "rl": "label"})
    df = df[["sequence", "label"]].sample(frac=1, random_state=42).reset_index(drop=True)
    n = len(df)
    return {"train": df[: int(0.8 * n)],
            "val": df[int(0.8 * n): int(0.9 * n)].reset_index(drop=True),
            "test": df[int(0.9 * n):].reset_index(drop=True)}
