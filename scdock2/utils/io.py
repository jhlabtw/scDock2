"""Shared I/O helpers, so module0~3 don't each reimplement "make dirs and
write a table" / "write JSON" with slightly different edge cases.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def write_table(df: pd.DataFrame, path: Path) -> None:
    """Write a DataFrame to CSV/Parquet based on the file extension."""
    ensure_dir(path.parent)
    if path.suffix == ".parquet":
        df.to_parquet(path, index=False)
    else:
        df.to_csv(path, index=False)


def read_table(path: Path) -> pd.DataFrame:
    if path.suffix == ".parquet":
        return pd.read_parquet(path)
    return pd.read_csv(path)


def write_json(obj: Any, path: Path) -> None:
    ensure_dir(path.parent)
    with path.open("w") as f:
        json.dump(obj, f, indent=2, default=str)


def read_json(path: Path) -> Any:
    with path.open("r") as f:
        return json.load(f)
