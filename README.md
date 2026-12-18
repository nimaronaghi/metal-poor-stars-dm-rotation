# Can metal-poor stars predict how dark matter rotates?

Dark matter detectors are sensitive to how fast dark matter moves past Earth. One clue to
that motion may come from nearby stars with low iron content. This Python analysis tests
whether their mean rotation predicts the mean rotation of local dark matter in **17 simulated
galaxies** from Auriga.

Each fit used 16 galaxies to predict the seventeenth. A linear model using just the stars’
mean rotation gave a **root mean square error of 14.3 km/s**, compared with **28.2 km/s** for
the average dark matter rotation of the training galaxies. The stellar model improved the
estimate in [14 of 17 galaxies](results/per_host.csv).

![Errors fall in 14 galaxies and rise in Au-12, Au-17 and Au-18. The right panel compares the remaining error with the variation around each galaxy.](figures/fig07_per_galaxy.png)

*Each row in the left panel shows one galaxy. A filled dot to the left of the open circle means
the stellar model helped. Au-7 had the largest drop in error, from 75.0 to 32.9 km/s, and
remained the hardest galaxy to predict.*

## What the stars tell us

The stars rotate faster on average than the dark matter at [121 of the 136 positions](results/logo_predictions.csv).
Their [velocity distributions differ](docs/RESULTS.md#velocity-distributions), but their mean rotations
rise together. A [fitted line](docs/RESULTS.md#local-rotation) accounts for the difference.

| Prediction method | Root mean square error (km/s) |
|---|---:|
| Mean dark matter rotation in the training galaxies | 28.2 |
| Stellar rotation used directly | 25.7 |
| Linear fit using circular speed and disc rotation | 25.5 |
| Linear fit using a control sample of stars with more iron | 22.8 |
| Linear fit using metal-poor stars | **14.3** |
| Ridge regression using 11 properties of the metal-poor sample | 13.2 |

[All 16 models](results/model_comparison.csv) use the same splits, equal weight per galaxy and
velocities scaled to a common circular speed of 220 km/s. With [mean stellar rotation as the
only input](results/matched_grid.csv), gradient-boosted trees and a random forest each gave
20.6 km/s, compared with 14.3 km/s for linear regression. Ridge regression’s small lead
[varied when galaxies were resampled](docs/RESULTS.md#model-comparison).

Au-7 and Au-19 account for 90% of the within-galaxy variance in dark matter rotation.
[Removing both and refitting](results/sensitivity.csv) gave 10.3 km/s for the stellar model and
19.9 km/s for the training mean. This is a calibration for one simulation suite. Applying it to
the Milky Way would require validation with realistic survey data.

## How the analysis works

1. The [Python pipeline](src/dmtracers/catalogue.py) reads HDF5 snapshots in chunks and keeps
   particles within 25 kpc of each galaxy’s centre. The main fit uses one snapshot per galaxy.
   Sensitivity tests cover [70 snapshots](config/hosts.json).
2. [Eight mock Suns](src/dmtracers/observers.py) per galaxy sample nearby stars with simulated
   errors in iron abundance and velocity. The input is the luminosity-weighted mean rotation
   of metal-poor stars (observed [Fe/H] < −1) within 4 kpc. The target is the mean rotation of
   dark matter within 2.5 kpc.
3. The 136 positions share 17 galaxy histories, so [grouped cross-validation](src/dmtracers/validation.py)
   holds out one whole galaxy at a time. Within the training galaxies, [nested cross-validation](src/dmtracers/models.py)
   selects the ridge penalty and tunes the scikit-learn tree models.
   The [tests](tests/test_validation.py) check that changing a held-out galaxy’s target values
   leaves its predictions unchanged.

[Results and figures](docs/RESULTS.md) · [Methods](docs/METHODS.md) · [Data dictionary](docs/DATA.md) · [Xenon detector example](docs/RESULTS.md#implications-for-a-xenon-detector)

## Refit the two main models

Use Python 3.12 or newer in a [virtual environment](docs/REPRODUCING.md#environment).
The example runs with the included data.

```sh
git clone https://github.com/nimaronaghi/metal-poor-stars-dm-rotation.git
cd metal-poor-stars-dm-rotation
python -m pip install -e ".[dev]"
python -m pytest
```

Start Python in the repository root. This example reads the [inputs and targets](results/logo_predictions.csv)
and refits both models for each held-out galaxy.

```python
import pandas as pd
from dmtracers import models
from dmtracers.validation import host_rms, logo_predict

data = pd.read_csv("results/logo_predictions.csv", usecols=["halo", "x_star", "y_true"])
X, y, galaxy = data[["x_star"]], data["y_true"], data["halo"]

for name, model in [("Training mean", models.constant()), ("Stellar fit", models.ols())]:
    prediction = logo_predict(model, X, y, galaxy)
    print(f"{name}  {host_rms(y - prediction, galaxy):.1f} km/s")
```

```text
Training mean  28.2 km/s
Stellar fit  14.3 km/s
```

See the [reproduction guide](docs/REPRODUCING.md) to check the saved results, rerun the
calibration from the derived tables or start from the original snapshots.

## Citation and data

Please cite [this software](CITATION.cff) and the Auriga papers by Grand et al. (2017, 2024)
when using the code or tables. The [MIT licence](LICENSE) covers the code. The derived tables
are subject to the Auriga data release terms.

We have used simulations from the Auriga Project public data release (Grand et al. 2024)
available at <https://wwwmpa.mpa-garching.mpg.de/auriga/data.html>.
