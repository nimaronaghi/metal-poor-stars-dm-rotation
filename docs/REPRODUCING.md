# Reproducing the analysis

[Project overview](../README.md) · [Results](RESULTS.md) · [Methods](METHODS.md) · [Data dictionary](DATA.md)

The [README example](../README.md#refit-the-two-main-models) fits two models from the rounded
inputs in the saved predictions table. For a check that starts earlier, use the derived tables
below. Only the particle-level calculations need a separate Auriga download.

## Environment

Run commands from the repository root with Python 3.12 or newer. Create a virtual environment
with `python -m venv .venv`. Activate it with `source .venv/bin/activate` in Bash or
`.\.venv\Scripts\Activate.ps1` in PowerShell.

For development, install with `python -m pip install -e ".[dev]"` as in the README. To match
the versions used for the saved results, use the following commands in a fresh Python 3.14
environment instead. [requirements-lock.txt](../requirements-lock.txt) records the package
versions from the original run on Python 3.14.6.

```sh
python -m pip install -r requirements-lock.txt
python -m pip install -e . --no-deps
```

## Check a fresh checkout

```sh
python tools/manifest.py --check
python -m pytest
python -m ruff check src scripts tests tools
```

The [manifest](../MANIFEST.sha256) covers the 27 files under [data/derived](../data/derived)
and [results](../results). The first command only needs the Python standard library. Run it
before regenerating any tables. Running the manifest script without `--check` replaces the
recorded hashes.

## Recompute the calibration in a separate directory

```sh
python scripts/03_calibration.py --fast --n-boot 50 --n-perm 50 --out cache/check
python tools/check_results.py results cache/check
```

The [calibration script](../scripts/03_calibration.py) selects the primary snapshots in
[hosts.json](../config/hosts.json) and fits the models from the derived tables. Leave the
original `results/` in place. The configuration comparison also reads the saved
[mixture fits](../results/dilution_fits.csv). The new files go to `cache/check/`, which Git ignores.

This run still fits all 16 models, including the nested random forest search. `--fast` skips
the matched model grid and the nested ridge bootstrap. The two counts reduce the ordinary
bootstrap and permutation tests to 50 draws each.

The [comparison script](../tools/check_results.py) checks predictions, scores, diagnostics
and the first draws of the seeded resampling arrays against the saved run. It allows numerical
tolerances and skips percentiles that depend on the number of draws. A successful comparison prints

```text
All deterministic results match the committed ones.
```

With Make installed, `make check` runs the same comparison in `ci_results/`. The
[CI workflow](../.github/workflows/tests.yml) runs that comparison and redraws figures 2–10 on
Python 3.14. It also runs lint and unit tests on Python 3.12, 3.13 and 3.14.

## Rebuild results and figures

These commands **replace tracked outputs**. Use a separate checkout if you want to preserve the
reference files for comparison. Run [Makefile](../Makefile) targets serially so each step can
read the previous step’s outputs.

| Command | Inputs and outputs |
|---|---|
| `make results` | Runs the full calibration, including the matched grid and nested bootstrap, then redraws figures 2–10. Uses the shipped tables and saved particle-level results. |
| `make figures-data` | Redraws figures 2–10 from the existing tables and results, writing PNG and PDF files in [figures](../figures). |
| `make full AURIGA=/path/to/auriga_level4` | Starts from the snapshots and group catalogues described below. Rebuilds the derived tables, results and all ten figures. |

To run the equivalent of `make results` without Make, run both commands below.

```sh
python scripts/03_calibration.py
python scripts/05_figures.py --only fig02 fig03 fig04 fig05 fig06 fig07 fig08 fig09 fig10
```

Run just the second command to redraw the figures. It always reads `results/`. Figures 3, 4
and 10 can be drawn from saved outputs even though repeating the underlying distribution tests,
mixture fits and xenon calculations requires particle data. Figure 1 needs the Au-6 catalogue.

## Start from Auriga snapshots

The full run uses the [Auriga public release](https://wwwmpa.mpa-garching.mpg.de/auriga/data.html)
(`Original/4`). Supply every snapshot and Subfind group catalogue chunk for the 70 galaxy and
snapshot pairs in [hosts.json](../config/hosts.json). The original inputs occupied about 250 GB
and the compact catalogues about 7 GB.

For a directory, set `AURIGA` to the parent of the `halo_*` folders. For example, the first
chunks for Au-6 at snapshot 121 have these relative paths.

```text
halo_6/snapdir_121/snapshot_121.0.hdf5
halo_6/groups_121/fof_subhalo_tab_121.0.hdf5
```

The [reader](../src/dmtracers/io.py) also accepts a ZIP file with entries under `Auriga/`.
Use a path without spaces because the Makefile passes it to Python without quoting.

```sh
make full AURIGA=/path/to/auriga_level4
```

The Makefile runs the scripts in dependency order.

| Step | What it produces |
|---|---|
| [01](../scripts/01_extract_catalogues.py) and [01b](../scripts/01b_host_membership.py) | Particle catalogues within 25 kpc and IDs of host-bound stars at the primary epochs |
| [02](../scripts/02_build_tables.py) and [02b](../scripts/02b_replicate_bozorgnia2019.py) | Observer and galaxy tables, velocity histograms and the comparison with Bozorgnia et al. (2019) |
| [06](../scripts/06_dilution_model.py) and [04](../scripts/04_direct_detection.py) | Distribution fits and idealised xenon rates |
| [03](../scripts/03_calibration.py) and [05](../scripts/05_figures.py) | Predictions, model comparisons, sensitivity checks and figures |

Step 06 precedes step 03 because the [configuration table](../results/configuration_matrix.csv)
includes the sample used for the mixture fits.
