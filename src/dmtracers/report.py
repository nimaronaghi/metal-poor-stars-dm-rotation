"""Small helpers for writing machine-readable results."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


def _clean(obj):
    """Recursively convert numpy scalars and non-finite floats into JSON-safe values (NaN -> null)."""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [_clean(v) for v in obj.tolist()]
    if isinstance(obj, (np.floating, float)):
        f = float(obj)
        return f if math.isfinite(f) else None
    if isinstance(obj, np.integer):
        return int(obj)
    return obj


def dump_json(path: str | Path, obj, indent: int = 1) -> None:
    """Write ``obj`` as strict JSON (no NaN/Infinity tokens)."""
    Path(path).write_text(json.dumps(_clean(obj), indent=indent, allow_nan=False), encoding="utf-8")
