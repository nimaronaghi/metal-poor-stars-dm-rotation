"""Compare a fresh run of scripts/03_calibration.py with the committed results.

Every deterministic output of the calibration step is compared: the LOGO errors and predictions of
all models, the fitted relations and structure diagnostics, permutation statistics (observed values),
interval coverage, per-galaxy errors, sensitivity, robustness, the configuration matrix, the exact
learning curve and the 20 000-draw slope bootstrap. Seeded resampling is checked through prefixes:
the first draws of the permutation nulls and of the ordinary bootstrap must equal those of the short
run. Not compared: resampling percentiles (they depend on the number of draws), warning counts and
timings (platform-dependent), the matched ML grid and the nested bootstrap (skipped by the fast run),
and the steps that need particle data (replication, direct detection, mixture). Tables must have the
same columns and rows on both sides. Exits with status 1 on any difference beyond the tolerance.

    python scripts/03_calibration.py --fast --n-boot 50 --n-perm 50 --out ci_results
    python tools/check_results.py results ci_results
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import pandas as pd

# loose enough for BLAS and library-version noise, tight enough to catch stale results
RTOL = 2e-3
#: Models whose fits depend on numerical optimisation or multi-threaded histogram sums (GP marginal
#: likelihood, gradient-boosted and random-forest trees) can move slightly between BLAS builds, thread
#: counts and platforms; their outputs are compared more loosely.
LOOSE_MODELS = ("GP", "Gradient boosting", "Random forest")
RTOL_OPTIMISED = 2e-2
ABS_OPTIMISED = 0.05  # km/s


def _loose(name: str) -> bool:
    return any(m in name for m in LOOSE_MODELS)


#: deterministic blocks of summary.json, per velocity convention (warning counts and timings are
#: platform-dependent and not compared)
SUMMARY_KEYS = (
    "n_hosts",
    "n_rows",
    "slope_bootstrap",
    "slope",
    "intercept",
    "pearson_r_rows",
    "host_mean_r",
    "median_n_star",
    "particle_noise_floor_approx",
    "rms_after_quadrature_noise_subtraction_approx",
    "attenuation",
    "between_galaxy_r",
    "between_galaxy_slope",
    "within_galaxy_r",
    "within_galaxy_slope",
    "target_var_between",
    "target_var_within",
    "galaxy_mean_logo_rms_ols",
    "galaxy_mean_logo_rms_constant",
    "partial_r_given_vc",
    "r_vc_dm",
    "offplane",
    "jackknife_se_ols",
    "jackknife_se_constant",
    "harmonic_decomposition",
    "intervals",
    "hosts_improved_by_stars",
    "hosts_improved_vs_disc_baseline",
    "spearman_rms_ols_vs_diagnostics",
    "calm_vs_perturbed_by_threshold",
    "share_of_squared_error_au7_19_30",
)


def _close(a, b, rtol: float = RTOL, atol: float = 1e-9) -> bool:
    if a is None or b is None:
        return a is None and b is None
    return math.isclose(float(a), float(b), rel_tol=rtol, abs_tol=atol)


def compare_values(path: str, a, b) -> list[str]:
    """Recursive numeric comparison of two JSON values."""
    if isinstance(a, dict):
        if not isinstance(b, dict) or set(a) != set(b):
            return [f"{path}: keys differ"]
        return [m for k in a for m in compare_values(f"{path}.{k}", a[k], b[k])]
    if isinstance(a, list):
        if not isinstance(b, list) or len(a) != len(b):
            return [f"{path}: lengths differ"]
        return [m for i, (x, y) in enumerate(zip(a, b, strict=True)) for m in compare_values(f"{path}[{i}]", x, y)]
    if isinstance(a, bool) or isinstance(a, str) or a is None:
        return [] if a == b else [f"{path}: {a!r} != {b!r}"]
    return [] if _close(a, b) else [f"{path}: {a} != {b}"]


def compare_json(ref: dict, new: dict) -> list[str]:
    bad = []
    for conv in ("scaled_220", "raw"):
        r, n = ref[conv], new[conv]
        for model, v in r["models"].items():
            if model not in n["models"]:
                bad.append(f"{conv}.models[{model}] missing")
                continue
            loose = _loose(model)
            for k in ("logo_rms", "logo_bias"):
                x, y = v[k], n["models"][model][k]
                if not _close(x, y, RTOL_OPTIMISED if loose else RTOL, ABS_OPTIMISED if loose else 1e-9):
                    bad.append(f"{conv}.models[{model}].{k}: {x} != {y}")
        for key in SUMMARY_KEYS:
            if key in r:
                bad += compare_values(f"{conv}.{key}", r[key], n.get(key))
        for test, v in r["permutation"].items():
            if not _close(v["observed"], n["permutation"][test]["observed"]):
                bad.append(f"{conv}.permutation.{test}.observed differs")
    for key in ("epoch_transfer", "velocity_zero_offsets_raw_kms"):
        bad += compare_values(key, ref[key], new.get(key))
    return bad


def compare_table(ref: Path, new: Path, keys: list[str], skip: tuple[str, ...] = ()) -> list[str]:
    """Same columns and rows; key and text columns equal; numbers within tolerance.

    Tolerances are loose for columns (or, in per-model tables, rows) of optimisation-dependent models.
    """
    a, b = pd.read_csv(ref), pd.read_csv(new)
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return [f"{ref.name}: columns or number of rows differ"]
    bad = []
    row_loose = a.model.map(_loose).to_numpy() if "model" in a.columns else None
    for col in a.columns:
        if col in skip or col.startswith("boot_"):
            continue
        if col in keys or not pd.api.types.is_numeric_dtype(a[col]):  # text columns (object or pandas "str")
            if not a[col].astype(str).equals(b[col].astype(str)):
                bad.append(f"{ref.name}: column {col} differs")
            continue
        for i, (x, y) in enumerate(zip(a[col], b[col], strict=True)):
            loose = row_loose[i] if row_loose is not None else _loose(col)
            rtol, atol = (RTOL_OPTIMISED, ABS_OPTIMISED) if loose else (RTOL, 1e-6)
            if pd.isna(x) != pd.isna(y) or (not pd.isna(x) and not math.isclose(x, y, rel_tol=rtol, abs_tol=atol)):
                bad.append(f"{ref.name}: column {col}, row {i} differs ({x} vs {y})")
                break
    return bad


def compare_prefixes(ref: Path, new: Path) -> list[str]:
    """Seeded resampling arrays: a short run must reproduce the first draws of the long run."""
    import numpy as np

    a, b = np.load(ref), np.load(new)
    bad = []
    for key in b.files:
        if key not in a.files:
            continue  # e.g. nested-bootstrap arrays, which the fast run does not compute
        x, y = np.asarray(a[key]), np.asarray(b[key])
        n = min(len(x), len(y))
        if n == 0 or not np.allclose(x[:n], y[:n], rtol=RTOL, atol=1e-9):
            bad.append(f"{ref.name}: first {n} values of {key} differ")
    return bad


def main() -> None:
    ref, new = Path(sys.argv[1]), Path(sys.argv[2])
    bad = compare_json(json.loads((ref / "summary.json").read_text()), json.loads((new / "summary.json").read_text()))
    bad += compare_table(ref / "sensitivity.csv", new / "sensitivity.csv", ["dropped", "convention"])
    bad += compare_table(
        ref / "robustness.csv", new / "robustness.csv", ["kind", "selection", "frame", "epochs", "target"]
    )
    bad += compare_table(ref / "learning_curve.csv", new / "learning_curve.csv", ["n_train"])
    bad += compare_table(ref / "logo_predictions.csv", new / "logo_predictions.csv", ["halo", "snap", "obs"])
    bad += compare_table(ref / "per_host.csv", new / "per_host.csv", ["halo", "snap", "role"], skip=("seconds",))
    bad += compare_table(ref / "configuration_matrix.csv", new / "configuration_matrix.csv", ["analysis"])
    bad += compare_table(ref / "model_comparison.csv", new / "model_comparison.csv", ["model", "features"])
    for name in ("permutation_nulls_scaled_220.npz", "permutation_nulls_raw.npz", "bootstrap_draws.npz"):
        bad += compare_prefixes(ref / name, new / name)
    if bad:
        print("Results differ from the committed ones:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print("All deterministic results match the committed ones.")


if __name__ == "__main__":
    main()
