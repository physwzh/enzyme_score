import json
import os
import tempfile
from pathlib import Path

import pandas as pd


def _atomic_write(path, writer):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            writer(handle)
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def atomic_write_text(path, text):
    _atomic_write(path, lambda handle: handle.write(text))


def atomic_write_json(path, obj):
    atomic_write_text(path, json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def atomic_write_csv(path, df):
    _atomic_write(path, lambda handle: df.to_csv(handle, index=False))


def read_csv(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"CSV file not found: {path}")
    try:
        return pd.read_csv(path, encoding="utf-8", dtype=str, keep_default_na=False)
    except (OSError, ValueError) as exc:
        raise ValueError(f"Cannot read CSV {path}: {exc}") from exc


def resolve_path(path_str, base_dir):
    path = Path(os.path.expandvars(os.path.expanduser(str(path_str))))
    return (path if path.is_absolute() else Path(base_dir) / path).resolve()
