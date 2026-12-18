# What the stellar motions predict

[Project overview](../README.md) · [Methods](METHODS.md) · [Data dictionary](DATA.md) · [Reproduction guide](REPRODUCING.md)

At one position in galaxy Au-6, the metal-poor stars rotate at **55.3 km/s** on average.
The surrounding dark matter rotates at **34.7 km/s**. A line fitted to the other 16 galaxies
predicts **33.6 km/s** there. The mean of those galaxies alone predicts **25.5 km/s**.
This is [observer 0 at snapshot 121](../results/logo_predictions.csv). All four velocities use
the same scaling to a circular speed of 220 km/s.

That example illustrates why it helps to calibrate the relationship. Two tests give it context.
The [distribution tests](#velocity-distributions) ask how closely stars follow the motions of
dark matter inside each galaxy. The [prediction tests](#local-rotation) ask how much information
one average carries about another in a galaxy held out of training.

## Observer positions

The main sample uses one snapshot from each of 17 Auriga level-4 galaxies. Twelve snapshots
show a massive satellite near its closest approach and five are quiescent controls. The
[host list](../config/hosts.json) also identifies 53 additional snapshots for sensitivity tests.
These are repeated views of the same galaxies.

<p align="center"><img src="../figures/fig01_geometry.png" width="440" alt="Stellar density in Au-6 seen face-on and edge-on, with eight observer positions marked around the disc"></p>

*Figure 1. The eight mock Suns sit 8 kpc from the centre of Au-6. Dashed circles mark the
4 kpc radius used to select stars. Solid circles mark the 2.5 kpc radius used to measure dark
matter. The edge-on view shows the two observers on the x axis.*

The [observer model](../src/dmtracers/observers.py) adds Gaussian errors of 0.2 dex to iron
abundance and 5 km/s to each velocity component. It selects star particles with observed
[Fe/H] below −1, weights them by V-band luminosity and averages the features over three noise
realisations. The median sample contains 1,111 star particles. A particle represents many stars,
and the mock observations omit extinction, distance errors and survey selection effects.

## Velocity distributions

[Bozorgnia et al. (2019)](https://arxiv.org/abs/1811.11763) compared stellar and dark matter
velocities in six higher-resolution Auriga galaxies. Here the comparison uses a ring spanning
7–9 kpc from the galactic centre and up to 2 kpc above or below the disc. It uses true iron
abundances and counts each particle equally. The [configuration table](../results/configuration_matrix.csv)
tracks changes in volume, rest frame, weighting and selection across the figures.

![Radial, rotational and vertical velocities and speeds for stars and dark matter in Au-6, Au-25 and Au-7](../figures/fig02_velocity_distributions.png)

*Figure 2. Each row shows a galaxy. The triangles in the rotation panels mark the means. These examples include all
star particles passing the abundance cuts and use the inner dark matter to set the velocity zero.*

For the closer comparison with the 2019 study, [step 02b](../scripts/02b_replicate_bozorgnia2019.py)
restricts the stars to those bound to the host and uses a shrinking sphere of dark matter to set
the velocity zero. For [Fe/H] below −1, the two-sample Kolmogorov–Smirnov (KS) test rejects equal
rotational velocity distributions in all 17 galaxies. Yet the correlation between the stellar and
dark matter means across these same galaxies is **0.96**. The stars rotate faster on average
in 16 of them.

![KS test results by sample size, rejection frequencies after subsampling stars, and the correlation of galaxy means](../figures/fig03_reconciliation.png)

*Figure 3. The left panel includes the published level-3 results in black. The middle panel
shows how often a difference is detected as the number of stars changes. The right panel
compares the means in the same ring.*

| Host-bound stellar selection | Median particle count | KS rejections | Correlation of means | Slope |
|---|---:|---:|---:|---:|
| [Fe/H] < −1 | 1,239 | 17/17 | 0.96 | 0.65 |
| [Fe/H] < −1, [α/Fe] > 0.2 | 128 | 9/17 | 0.89 | 0.67 |
| [Fe/H] < −2, [α/Fe] > 0.2 | 20 | 2/17 | 0.68 | 0.36 |
| [Fe/H] < −2 | 81 | 3/17 | 0.94 | 0.51 |
| Formed in the first billion years | 139 | 12/17 | 0.90 | 0.53 |

The [rejection counts](../results/replication_2019_summary.json) use an unadjusted particle-level
threshold of *p* < 0.05. Correlated debris can make these *p*-values too small. Small stellar
samples also make differences harder to detect. When the [subsampling test](../data/derived/replication_2019_power.csv)
draws only 20 particles from the [Fe/H] < −1 population, the median rejection rate across galaxies
is 7%. With 160 particles it is 52%.

For the α-rich [Fe/H] < −2 cut, the earlier study rejected equality in six of six galaxies.
Four of those galaxies appear here at different epochs and resolution, with zero rejections
among those four. The subsampling test uses a different stellar population, so it cannot establish
how much of the discrepancy is due to resolution. See the [paper comparison](literature/bozorgnia2019_deep_read.md)
and [literature review](literature/literature_review.md) for context.

### Can a mixture describe the difference?

![Distribution fits in Au-6 and Wasserstein distances for all 17 galaxies](../figures/fig04_dilution.png)

*Figure 4. The mixture combines the stellar velocity distribution with a Gaussian centred on
zero. The comparison Gaussian has a free mean and width. Both models fit two parameters.*

The [mixture fits](../results/dilution_summary.json) give a median weight of 0.54 for the stellar distribution.
The median Wasserstein distance to the dark matter distribution is 5.5 km/s for the mixture,
6.5 km/s for the single Gaussian and 20.4 km/s for the stars alone. The mixture has higher
held-out likelihood in 14 galaxies, with a median gain of 0.002 nats per particle. Interpreting
the fitted weight as the fraction of dark matter accreted alongside stars would require knowing
where the particles came from.

## Local rotation

For the local prediction task, the inner stars define the rest frame and spin axis. Each
particle contributes its velocity around the galactic centre, *v*<sub>φ</sub>. Both the stellar
input and the dark matter target are multiplied by 220 km/s divided by the galaxy’s circular
speed at 8 kpc. The [raw-velocity check](#sensitivity-to-the-sample-and-measurement) removes
this shared factor.

<p align="center"><img src="../figures/fig05_rotation_relation.png" width="500" alt="Mean local dark matter rotation rises with stellar rotation. The fitted slope is 0.64, below the line of equal rotation."></p>

*Figure 5. Small points show observer positions and open circles show galaxy means. Triangles
mark the three galaxies with the greatest variation around the disc. The orange line fits all
136 positions. The dashed line fits the 17 galaxy means. The shaded band uses the average
width of the 68% residual interval around the full-sample line.*

The [pooled fit](../results/summary.json) gives a dark matter mean of −1.9 km/s plus 0.64 times
the stellar mean. A galaxy bootstrap gives a central 95% range of 0.48–0.76 for the slope.
The slope is 0.59 across galaxy means and 0.73 for differences from each galaxy’s own mean.

For **leave-one-galaxy-out (LOGO)** prediction, the line is fitted again for each test galaxy.
All eight positions in that galaxy stay together. The score is the square root of the average
of the 17 galaxy mean squared errors. The [saved predictions](../results/logo_predictions.csv)
contain one row per position. In 121 of those rows, `x_star` exceeds `y_true`. The identity
model uses `x_star` directly. Its 25.7 km/s error shows the cost of assuming equal rotation.

## Model comparison

![Errors of all 16 models and a matched comparison of five model families with and without Au-7 and Au-19](../figures/fig06_model_comparison.png)

*Figure 6. Bars show the central 68% and 95% of the galaxy bootstrap where available. The dotted
line estimates a particle-sampling floor of 4.8 km/s under an independence assumption. The
right panel uses identical feature sets across model families.*

The [model table](../results/model_comparison.csv) puts ordinary least squares (OLS) with one
stellar feature at **14.3 km/s**. A useful control is the same fit using stars with
−1 ≤ [Fe/H]<sub>obs</sub> < −0.5, with the same observational errors and weighting. Its error is
22.8 km/s. Across paired galaxy bootstrap draws, the central 95% range for the improvement over
this control is 2.1–18.3 km/s. Against the disc model it is 3.9–22.1 km/s.

Ridge regression with 11 stellar features scores 13.2 km/s. In 200 paired bootstrap draws,
the difference in error (ridge minus OLS) ranges from −2.5 to +3.6 km/s between the 2.5th and
97.5th percentiles. Ridge wins 40% of those draws. The sample gives little reason to prefer
one of these fits on predictive accuracy alone.

The [matched comparison](../results/matched_grid.csv) shows why the choice of model matters
more in some galaxies. With only the stellar mean, a Gaussian process with a linear term and
a radial basis function scores 14.6 km/s. Removing the linear term raises the error to 22.1 km/s.
After excluding Au-7 and Au-19, those scores are 11.2 and 11.0 km/s. Search budgets differ by
model family, and the same 17 galaxies informed the modelling choices.

## Sensitivity to the sample and measurement

![Errors by galaxy and their relation to the scatter of dark matter rotation around the disc](../figures/fig07_per_galaxy.png)

*Figure 7. The stellar estimate improves on the training mean in 14 galaxies and on the disc
model in 13. Au-12, Au-17 and Au-18 have smaller errors with the training mean.*

[Au-7 and Au-19](../results/per_host.csv) contribute 90% of the variation in dark matter
rotation around individual galaxies. Together with Au-30 they account for 58% of the squared
OLS error. The association between scatter and prediction error is weak across the full sample
(Spearman ρ = 0.47, *p* = 0.06) and nearly disappears without these three galaxies (ρ = 0.05).

| Check | Stellar OLS (km/s) | Training mean (km/s) |
|---|---:|---:|
| [Primary sample](../results/model_comparison.csv) | 14.3 | 28.2 |
| [Unscaled velocities](../results/sensitivity.csv) | 13.8 | 26.4 |
| [Refit without Au-7 and Au-19](../results/sensitivity.csv) | 10.3 | 19.9 |
| [One mean per galaxy](../results/summary.json) | 9.8 | 21.0 |
| [All 70 snapshots, equal weight per galaxy](../results/robustness.csv) | 12.6 | 25.6 |
| [Train on primary snapshots, test on additional snapshots of held-out galaxies](../results/summary.json) | 12.6 | 23.9 |

The last row covers 424 positions at the 53 additional snapshots. Each row changes the sample,
the target or the units, so comparisons are most informative **within** a row.

<p align="center"><img src="../figures/fig08_robustness.png" width="660" alt="Errors after varying the stellar selection, reference frame, target volume and snapshots"></p>

*Figure 8. Filled points use the stellar mean and open points use the training mean. The right
column gives the fitted slope for each variant.*

- **Reference frame.** With the geometry fixed, shifting both populations to the inner dark
  matter velocity zero gives 13.3 km/s. Shifting only the stars gives 18.0 km/s. The calibration
  depends on a consistent frame. The [selection variants](../results/robustness.csv) also use
  separate noise draws, so differences below about 1 km/s deserve caution.
- **Position around the disc.** Circularly shifting each galaxy’s eight stellar measurements
  preserves its average but changes which measurements line up with the dark matter. None of
  5,000 shifts drawn independently across galaxies matched the observed improvement. The
  [four permutation tests](METHODS.md#5-validation-statistics-validationpy-scripts03_calibrationpy)
  probe different assumptions. The test that holds the disc fixed also breaks its association
  with the stars.
- **Prediction intervals.** The nominal 68% residual interval averages ±11.3 km/s and covers
  68% of held-out positions. It covers every position in eight galaxies and none in Au-12 and
  Au-17. The nominal 90% interval covers 89% of positions. Figure 5 shows typical width around
  the pooled fit. Coverage comes from the held-out predictions.

<p align="center"><img src="../figures/fig09_learning_curve.png" width="460" alt="Stellar model error declines from 21.5 to 14.3 km/s as the training sample grows from two to sixteen galaxies"></p>

*Figure 9. The [learning curve](../results/learning_curve.csv) uses every possible training
subset at each size. The band spans the 16th to 84th percentiles of the per-galaxy errors.
The available sample only supports training sets of two to sixteen galaxies.*

## Implications for a xenon detector

The [rate calculation](../scripts/04_direct_detection.py) asks how errors in rotation affect
the predicted recoil rate in a 5–40 keV xenon window. It uses velocities in each observer’s
own coordinate system. The reference rate comes from simulated dark matter particles.

![Halo integral for Au-6 observer 0, followed by fractional xenon rate errors when the velocity distribution is known or modelled](../figures/fig10_direct_detection.png)

*Figure 10. The middle panel keeps the true distribution shape and changes only its mean rotation.
The right panel includes models that also have to estimate the shape. G denotes a rotating
Gaussian with three velocity dispersions and a speed cutoff of 544 km/s.*

At a dark matter mass of 10 GeV, keeping the true shape and predicting only the rotation
reduces the root mean square fractional error from 80.1% with the training mean to 27.3% with
the stars. That calculation requires information available only in the simulation.

When the shape also has to be estimated, the outcome depends on particle mass. These are
[selected errors](../results/rate_summary.json) for the Gaussian model.

| Quantities predicted from stars | 10 GeV | 20 GeV | 50 GeV | 1,000 GeV |
|---|---:|---:|---:|---:|
| None, all four set to training means | 77.6% | 15.8% | 6.1% | 5.8% |
| Mean rotation only | 104.7% | 14.9% | 4.3% | 5.3% |
| Three dispersions only | 65.7% | 16.0% | 5.7% | 5.4% |
| Rotation and all three dispersions | 79.9% | 11.9% | 3.8% | 4.0% |

Predicting all four quantities improves on the training means at 20, 30, 50, 200, 500 and
1,000 GeV according to pointwise 95% intervals. The intervals include zero improvement at
10 and 100 GeV. The analysis resamples galaxies with predictions fixed, so the intervals omit
uncertainty from refitting.

At 10 GeV a median of only 75 dark matter particles per observer exceed the threshold speed.
Changing the assumed escape speed from 500 to 600 km/s moves the joint model’s error from
63% to 97%. At 50 GeV the same change moves it from 3.7% to 3.9%. These are idealised rate
estimates for this simulation suite and detector window.

All 17 galaxies come from one simulation suite at one resolution. The sample favours systems
with massive satellites. Testing the calibration in other simulations and applying the same
selection to real and mock surveys would help establish how well it transfers to the Milky Way.

The [methods](METHODS.md) describe the assumptions behind each test.
