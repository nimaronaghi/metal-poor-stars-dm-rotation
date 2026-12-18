# Data dictionary

[Project overview](../README.md) · [Results](RESULTS.md) · [Methods](METHODS.md) · [Reproduction guide](REPRODUCING.md)

The [derived tables](../data/derived) contain measurements from the simulations. The
[results](../results) contain model predictions, comparisons and diagnostics.

To trace a prediction back to the simulation, match `halo`, `snap` and `obs` in
[logo_predictions.csv](../results/logo_predictions.csv) to [observer_table.csv](../data/derived/observer_table.csv).
Use `frame = stars10`, `selection = standard` and each galaxy’s `primary_snap` in
[hosts.json](../config/hosts.json). This leaves 136 rows, eight for each of 17 galaxies.
Multiply `st_vphi` and `dm_vphi` by `220 / vc8` to recover `x_star` and `y_true` up to CSV rounding.
Each `pred::` column corresponds to one of the 16 models. Fitted models exclude the entire test
galaxy during training.

**Conventions.** Velocities are in km s⁻¹, positions in physical kpc and masses in M☉.
Cylindrical components (v_R, v_φ, v_z) use each particle’s position in the galaxy frame
(v_φ > 0 is prograde), except where a column specifies the observer basis. Tables in
`data/derived/` hold raw velocities. The [calibration script](../scripts/03_calibration.py)
rescales the velocity measurements by 220 km s⁻¹ / v_c(8 kpc) and keeps `vc8` in physical
units. The abundance ratios `[Fe/H]` and `[α/Fe]` use Asplund et al. (2009) solar abundances.
The latter is the mean of [O/Fe], [Mg/Fe] and [Si/Fe].

**Provenance and reuse.** The data come from the Auriga public release (Grand et al. 2017, 2024).
See the [citation and acknowledgement](../README.md#citation-and-data) for reuse. The MIT
licence covers the software only.

## `data/derived/observer_table.csv`

Each of the 16,376 rows identifies a galaxy, snapshot, frame, observer and stellar selection.
All 70 snapshots have eight observers, 15 selections in the default frame and two selections
in each of seven alternative frames. The 17 primary snapshots also have a `host_bound` selection.

| Column | Meaning |
|---|---|
| `halo`, `snap`, `a` | Auriga halo number, snapshot number, scale factor |
| `obs` | observer index *k* = 0…7 at azimuth 45° × *k*, R = 8 kpc, z = 0 |
| `frame` | galaxy frame: `stars10` (default: velocity zero and spin axis from stars within 10 kpc); `dm10` (velocity zero from DM within 10 kpc); `subhalo` (Subfind bulk velocity); `stars10_axis5` (spin axis from stars within 5 kpc); `vzero_{dm10,subhalo}_{both,stars_only}` (default positions and axis, velocity zero of `dm10`/`subhalo` applied to both populations, or to the stars only) |
| `selection` | stellar selection, see [`METHODS.md`](METHODS.md) §4 and `observers.SELECTIONS`; `control_feh_-1_-0.5` is the metal-intermediate control; `host_bound` keeps Subfind members of the host only |
| `vc8` | circular speed √(GM(<8 kpc)/8 kpc) from all particle types (physical km s⁻¹ in every convention; it defines the 220/v_c scaling) |
| `disc_vphi` | V-weighted mean v_φ of metal-rich ([Fe/H] > −0.5), thin-disc (\|z\| < 0.5 kpc) stars within 2 kpc of the observer, without observational errors |
| `dm_n` | DM particles in the 2.5 kpc ball |
| `dm_vphi`, `dm_vphi_median`, `dm_vphi_sem` | mean, median and standard error of the mean of DM v_φ in the ball (the **target**) |
| `dm_vR`, `dm_vz`, `dm_sigR`, `dm_sigphi`, `dm_sigz` | other DM moments in the ball |
| `dm_vphi_r15`, `dm_vphi_r40` | mean DM v_φ in 1.5 and 4 kpc balls (default frame only) |
| `st_n` | selected star particles (mean over the noise realisations) |
| `st_vphi`, `st_vphi_median` | weighted mean and median v_φ of the selected stars (the **headline feature**) |
| `st_vphi_sem`, `st_neff` | mean over the noise realisations of the single-realisation Kish-effective standard error of `st_vphi` (approximate: the realisations share particles, and correlated particles such as streams are ignored), and the Kish effective number of particles |
| `st_sigphi`, `st_vR`, `st_sigR`, `st_vz`, `st_sigz` | weighted moments of the other components |
| `st_fprograde`, `st_feh_mean` | weighted fraction with v_φ > 0; weighted mean observed [Fe/H] |
| `st_vphi_b1`, `st_vphi_b2`, `st_vphi_b3` (+ `st_n_b*`) | mean v_φ in observed-[Fe/H] bins [−1.5, −1), [−2, −1.5), < −2 (NaN with fewer than 5 particles) |
| `st_vphi_highz` | mean v_φ of selected stars with \|z\| > 1 kpc |

## `data/derived/host_table.csv`

One row per (galaxy, snapshot), default frame.

| Column | Meaning |
|---|---|
| `host_subhalo` | Subfind index of the host (central of FoF group 0 unless overridden in `config/hosts.json`) |
| `m200c`, `r200c` | FoF-group M₂₀₀,c [M☉] and R₂₀₀,c [kpc] |
| `host_mstar` | stellar mass of the host subhalo [M☉] |
| `vc8` | circular speed at 8 kpc |
| `dm_torus_vphi`, `dm_torus_bulk_inplane` | mean DM v_φ and magnitude of the in-plane mean Cartesian DM velocity in a **6 < R < 10 kpc**, \|z\| < 2 kpc diagnostic torus (not the 7–9 kpc torus of the distribution tests) |
| `dm_ball_vphi_azstd`, `dm_ball_vphi_azrange` | standard deviation and range over the 8 observers of the 2.5 kpc-ball mean DM v_φ (raw here; `per_host.csv` holds the scaled values) |
| `axis_tilt_5_vs_10kpc_deg` | angle between the spin axes of stars within 5 and within 10 kpc |
| `vel_offset_dm10`, `vel_offset_subhalo` | \|Δv\| between the default velocity zero and the inner-DM / Subfind velocity zero |
| `offplane_dm_vphi`, `offplane_mp_vphi`, `offplane_mp_n` | mean v_φ of DM and of V-weighted true-[Fe/H] < −1 stars in the off-plane shell 10 < r < 25 kpc, \|z\| > 4 kpc, and the star count |
| `sat_tidal`, `sat_mass`, `sat_dist`, `sat_mstar` | subhalo with the largest instantaneous tidal acceleration at R₀ = 8 kpc relative to the disc's centripetal acceleration, among subhaloes at 5 < d < 300 kpc with current bound mass between 10⁹ M☉ and half the host's M₂₀₀,c (more massive subhaloes are companion haloes, e.g. another group's central under a host override; distant-tide approximation; current bound mass, not infall mass) |
| `nearest_massive_sat_dist`, `nearest_massive_sat_mass` | nearest subhalo between 10¹⁰ M☉ and half the host's M₂₀₀,c (current bound mass) |
| `seconds` | processing time; not deterministic, excluded from comparisons |

## `data/derived/torus_tests.csv` and `torus_histograms.npz`

Distribution tests in the torus 7 < R < 9 kpc, \|z\| < `z_max` (1 or 2 kpc), in the `stars10` and
`dm10` frames, for every epoch. All star particles (no membership cut), unweighted, true [Fe/H].

| Column | Meaning |
|---|---|
| `population` | `feh_lt_-1`, `feh_lt_-2`, `feh_lt_-3` (true [Fe/H]); `feh_lt_-2_alpha` (also [α/Fe] > 0.2); `old_zform_gt_1.8` (formed before z = 1.8); see `distributions.POPULATIONS` |
| `n_dm`, `n_star` | particles in the torus |
| `{c}_ks_D`, `{c}_ks_p` | two-sample KS statistic and p-value, DM versus stars, for c ∈ {`v_R`, `v_phi`, `v_z`, `speed`} |
| `{c}_dm_mean`, `{c}_st_mean`, `{c}_dm_sd`, `{c}_st_sd`, `{c}_w1` | means, dispersions and Wasserstein-1 distance |

`torus_histograms.npz`: normalised histograms (per km s⁻¹) on `edges` (−600 to 600 km s⁻¹, 10 km s⁻¹
bins), key `{frame}_au{HH}_s{SSS}_{population}_{dm|st}_{component}`.

## `data/derived/replication_2019*.csv`

Bozorgnia et al. (2019) configuration on the 17 primary epochs (`scripts/02b_replicate_bozorgnia2019.py`).

* `replication_2019.csv`: one row per (galaxy, star membership, population). `stars` is `host_bound`
  (Subfind members of the host) or `all`; `population` uses true [Fe/H], `[a/Fe]` meaning [α/Fe];
  `{v_R,v_phi,v_z}_ks_{p,D}` are KS tests; `dm_vphi_mean`, `st_vphi_mean`, `st_vphi_sem` are torus
  means; `v_phi_rejection_rate_mp_alternative` is the fraction of 200 draws of `n_star` stars from the
  host-bound [Fe/H] < −1 population (for `stars == "all"`, from all [Fe/H] < −1 stars) whose KS test
  against the DM rejects at p < 0.05; `st_vphi_sem` here is the standard error of the torus mean.
* `replication_2019_power.csv`: the same rejection rate on a grid of sample sizes `n` (`pool_size` =
  host-bound [Fe/H] < −1 stars available; sizes at or above the pool are skipped, so only 15 galaxies
  contribute at n = 640).
* `replication_2019_frames.csv`: offset of the shrinking-sphere centre from the potential minimum,
  final sphere radius and particle count, and the host-bound fraction of the torus star particles.

## `results/` (outputs)

| File | Content |
|---|---|
| [`summary.json`](../results/summary.json) | Calibration settings, fits and scores in `scaled_220` and `raw` units, resampling tests and diagnostics. The scaled run also includes prediction intervals. |
| [`model_comparison.csv`](../results/model_comparison.csv) | Galaxy-weighted root mean square error and mean bias of each model in scaled units, with galaxy bootstrap percentiles where available |
| [`matched_grid.csv`](../results/matched_grid.csv) | five model families × three feature sets, with and without Au-7 and Au-19 |
| [`logo_predictions.csv`](../results/logo_predictions.csv) | Scaled dark matter target `y_true`, stellar input `x_star` and leave-one-galaxy-out (LOGO) predictions `pred::<model>` for each observer |
| [`per_host.csv`](../results/per_host.csv) | Per-galaxy errors for the stellar fit (`rms_ols`), training mean (`rms_const`), disc (`rms_disc`) and ridge models, joined to the host diagnostics. Velocities are scaled except for `vc8`. |
| [`sensitivity.csv`](../results/sensitivity.csv) | slope, within-galaxy r and LOGO errors after deleting Au-7, Au-19, Au-30 and combinations, both conventions |
| [`robustness.csv`](../results/robustness.csv) | one row per selection, frame, target or epoch variant: slope, r, LOGO RMS with stars (`logo_rms_ols`) and without (`logo_rms_constant`), equal total weight per galaxy |
| [`configuration_matrix.csv`](../results/configuration_matrix.csv) | Selection, weighting, frame and mean relation for figures 2–5, with KS outcomes where tested |
| [`learning_curve.csv`](../results/learning_curve.csv) | exact error versus number of training galaxies (all subsets enumerated) and the 16–84% range over held-out galaxies |
| [`bootstrap_draws.npz`](../results/bootstrap_draws.npz) | galaxy draws and per-replicate LOGO RMS of every bootstrapped model |
| [Scaled draws](../results/permutation_nulls_scaled_220.npz), [raw draws](../results/permutation_nulls_raw.npz) | Null distributions from the four permutation tests |
| [`detection_targets.csv`](../results/detection_targets.csv) | per observer: observer-basis DM moments `t_*` (scaled), DM particles above v_min(5 keV, 10 GeV), largest observer-frame speed, stellar moments |
| [`rate_errors.csv`](../results/rate_errors.csv) | R_model/R_true − 1 per observer, column `<model>\|<mass in GeV>` |
| [`eta_curves.npz`](../results/eta_curves.npz) | η(v_min) on `vmin` for the SHM and, per observer `auHH_oK`, every model |
| [`rate_summary.json`](../results/rate_summary.json) | per model and mass: RMS, median absolute error, zero-rate count, worst-observer share, RMS without Au-7; `_moment_logo_rms` (LOGO errors of the moment predictors); `_paired_score_resampling_percentage_points` (galaxy resampling of fixed out-of-fold errors, no refitting, pointwise per mass); `_escape_speed_sensitivity_rms` (two Gaussian models with 500, 544 and 600 km s⁻¹ cuts); `_contributing_dm_particles_10gev` (min, median, max) |
| [Mixture fits](../results/dilution_fits.csv), [curves](../results/dilution_curves.npz) and [summary](../results/dilution_summary.json) | Two-parameter mixture and single-Gaussian fits per galaxy |
| [`replication_2019_summary.json`](../results/replication_2019_summary.json) | KS counts for galaxies with at least five star particles, rejections in the shared haloes, torus correlations and slopes, estimated reliability and subsampling summaries by population. The sample-size grid is in [replication_2019_power.csv](../data/derived/replication_2019_power.csv). |

## Random number streams

Observer-level noise is seeded by (halo, snapshot, observer, selection) and shared by the features and
the "stars as DM" halo integrals; the bootstrap (seeds 20261212, 20261213, slope 11), permutation tests
(7), Gaussian halo models (20261212, one standard-normal draw per observer shared by all Gaussian
variants; 99 for the detection score resampling) and the replication draws (seeded by galaxy, membership
and population) use fixed seeds in their scripts; the mixture fit is deterministic. The Gaussian stream is drawn sequentially over
observers, in a fixed order.
