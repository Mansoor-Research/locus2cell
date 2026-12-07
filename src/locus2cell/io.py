"""Reading tables (CSV, TSV or Parquet) and checking their columns."""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def read_table(path: str | Path, columns: list[str] | None = None) -> pd.DataFrame:
    """Read a table; the format follows the extension (.parquet; .tsv, .txt, optionally gzipped; otherwise CSV)."""
    p = Path(path)
    suf = "".join(p.suffixes).lower()
    if suf.endswith(".parquet"):
        df = pd.read_parquet(p, columns=columns)
    elif suf.endswith((".tsv", ".tsv.gz", ".txt", ".txt.gz")):
        df = pd.read_csv(p, sep="\t", usecols=columns)
    else:
        df = pd.read_csv(p, usecols=columns)
    return df


def require(df: pd.DataFrame, cols: list[str], name: str) -> None:
    """Raise ValueError naming every column of `cols` that `df` lacks."""
    miss = [c for c in cols if c not in df.columns]
    if miss:
        raise ValueError(f"{name}: missing column(s) {', '.join(miss)}")


def write_table(df: pd.DataFrame, path: str | Path) -> None:
    """Write a table without its index, creating the folder; Parquet, TSV or CSV by extension."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.suffix.lower() == ".parquet":
        df.to_parquet(p, index=False)
    else:
        df.to_csv(p, index=False, sep="\t" if p.suffix.lower() == ".tsv" else ",")
