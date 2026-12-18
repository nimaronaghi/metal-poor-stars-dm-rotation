# Methods

[Project overview](../README.md) · [Results](RESULTS.md) · [Data dictionary](DATA.md) · [Reproduction guide](REPRODUCING.md)

For the rotation estimate, follow the [observer measurements](../src/dmtracers/observers.py)
through [model fitting](../src/dmtracers/models.py) and [galaxy-level validation](../src/dmtracers/validation.py).
[Step 03](../scripts/03_calibration.py) selects the samples and runs the comparisons.
Sections 7–9 describe the separate distribution tests, mixture fits and detector calculations.

## 1. Simulations and sample

* **Suite.** Auriga cosmological magneto-hydrodynamical zoom-in simulations of Milky-Way-mass haloes
  (Grand et al. 2017), public data release (Grand et al. 2024), resolution level 4 (dark-matter
  particle mass ≈ 3–4 × 10⁵ M☉, baryonic resolution ≈ 5 × 10⁴ M☉), Planck-2013 cosmology
  (Ω_m = 0.307, h = 0.6777).
* **Hosts and epochs** ([configuration](../config/hosts.json)). Seventeen haloes (Au-1, 6, 7, 9, 12, 13, 14, 17, 18, 19,
  21, 22, 23, 25, 26, 27, 30), Milky-Way-mass at z = 0. At the analysed epochs they are still growing:
  M₂₀₀,c = 4.1 × 10¹¹–1.7 × 10¹² M☉, stellar mass 1.2 × 10¹⁰–1.1 × 10¹¹ M☉ and v_c(8 kpc) = 140–296 km s⁻¹,
  while the observers sit at a fixed physical R₀ = 8 kpc (the 220/v_c convention rescales velocities, not
  radii). The *primary* epoch of each host (scale factors 0.56–0.95, z = 0.06–0.79) was chosen in the
  author's earlier work on Large-Magellanic-Cloud analogues in Auriga (related publication: Smith-Orlik
  et al. 2023, JCAP 10, 070): twelve epochs at which a massive satellite is near pericentre
  ("satellite-analogue") and five quiescent "control" epochs (Au-6, 9, 18, 22, 26 at z = 0.07). The selection rules of that study (satellite identifiers, infall
  masses, pericentre times) are outside the scope of this repository. The diagnostics in
  [host_table.csv](../data/derived/host_table.csv) use instantaneous Subfind quantities. They exclude
  subhaloes more massive than half the host’s M₂₀₀,c as companion haloes because under a host
  override another group’s central carries that group’s smooth background halo. All 70 locally
  available epochs (z ≤ 1.47) are used for the multi-epoch tests. Four hosts (Au-6, 21, 23, 27) are
  also among the six level-3 haloes of Bozorgnia et al. (2019); at level 4 and at these epochs they
  are not the same simulation outputs.
* **Host identification** (`catalogue.choose_host`). The central subhalo of FoF group 0, except where
  the Auriga merger trees used by the author's group place the main progenitor elsewhere (all Au-1
  epochs: central of FoF group 1; Au-30 at snapshot 88: subhalo 1). These overrides are taken from that
  earlier work and were not re-derived from merger trees here.

## 2. Particle data reduction (`scripts/01_extract_catalogues.py`, `catalogue.py`)

Snapshots are read chunk by chunk (inflated from the release ZIP in memory when necessary); the
number of snapshot and group-catalogue chunks and the group/subhalo totals are checked against the
headers. Units: positions `Coordinates × 1000 a / h` → physical kpc; velocities `Velocities × √a` →
peculiar km s⁻¹; masses `× 10¹⁰ / h` → M☉; potential `× 1/a` → (km s⁻¹)². Positions are centred on the
host's potential minimum (`SubhaloPos`, minimum-image convention). Dark-matter (type 1) and star
(type 4) particles within 25 kpc are kept; wind particles (formation time ≤ 0) are removed later.
Enclosed masses of all particle types are accumulated at fixed radii for the circular speed. Before
any analysis, `catalogue.check_catalogues` refuses missing epochs and catalogues built with a host or
aperture other than the configured ones.

**Host membership** (`scripts/01b_host_membership.py`, `membership.py`). The public release does not
include the Subfind `IDs` block, but snapshots are stored in Subfind order, so the star particles bound
to the host occupy a contiguous range of the type-4 particle order given by `GroupLenType` and
`SubhaloLenType`; their IDs are stored for the primary epochs. (Verified: the first block lies within
the host and the next block clusters around subhalo 1.)

## 3. Galaxy frame (`frames.py`)

* **Velocity zero:** mass-weighted mean velocity of star particles within 10 kpc of the potential minimum.
  This is a definition of the galaxy rest frame from the inner stellar body; it has not been validated
  as equivalent to the Sgr A* rest frame used for the Milky Way.
* **z axis:** total angular momentum of the same stars, so that disc rotation has v_φ > 0.
* **Circular speed:** v_c(8 kpc) = [G M(<8 kpc)/8 kpc]^{1/2} from all particle types.
* **Alternatives (robustness):** velocity zero from dark matter within 10 kpc (`dm10`), from the Subfind
  bulk velocity (`subhalo`), and a spin axis from stars within 5 kpc (`stars10_axis5`). Changing the frame
  also changes the azimuths and particle memberships of the observer spheres. The DM-based frames use
  the target population and are not observationally available.
* **Fixed-geometry velocity-zero tests** (`vzero_*` frames): positions and spin axis of the default frame,
  velocities measured from the inner-DM or Subfind origin, applied either to both populations or, as a
  deliberately one-sided change, to the stars only (`HostKinematics.with_velocity_shift`). The noise
  realisations are the same as in the default frame, so the comparison is paired.

## 4. Mock observers, targets and stellar features (`observers.py`)

* **Observers:** eight mock Suns per galaxy on the R = 8 kpc circle in the disc mid-plane, at azimuths
  0°, 45°, …, 315° (an arbitrary azimuth zero).
* **Target:** mean azimuthal velocity ⟨v_φ⟩_DM of *all* dark-matter particles inside a 2.5 kpc ball around
  the observer, each particle's own cylindrical component (786–6274 particles per ball, median 2402).
  Variants: 1.5 and 4 kpc balls, median instead of mean.
* **Stellar sample ("standard" selection).** A *luminosity-weighted stellar-particle proxy with idealised
  Gaussian errors*, not a forward model of a survey: star particles within a heliocentric distance of
  4 kpc whose *observed* metallicity [Fe/H]_obs = [Fe/H] + N(0, 0.2 dex) (one draw per particle) is below
  −1; each velocity component receives an N(0, 5 km s⁻¹) error; particles are weighted by their V-band
  luminosity (`GFM_StellarPhotometrics`). Each particle represents ~10⁴ stars, so neither the stellar
  sampling noise nor the error model of a real catalogue is reproduced. Features are averaged over three
  noise realisations (an ensemble expectation). With the 0.2 dex errors, a median 33% of the selected
  V-band weight comes from particles with true [Fe/H] ≥ −1 (21–52% across observers). At the primary
  epochs an observer's sample holds a median of 1111 star particles (263–4336; Kish effective number
  of luminosity-weighted particles: median 1023, minimum 100).
* **Random streams.** Observer-level noise is seeded by (halo, snapshot, observer, selection); the
  same stream (`observers.selection_draws`) supplies the stellar features and the "stars as DM" halo
  integrals. Because every selection has its own stream, a comparison between two selections also
  compares two noise draws, so small differences between variants should not be over-interpreted.
  Adjacent observed-metallicity samples can share particles in a given draw. The [data dictionary](DATA.md#random-number-streams)
  lists the seeds for resampling and Gaussian draws. The mixture fit is deterministic.
* **[Fe/H] and [α/Fe]:** number ratios from the `GFM_Metals` mass fractions relative to Asplund et al.
  (2009); **[α/Fe] is the mean of [O/Fe], [Mg/Fe] and [Si/Fe]** (Bozorgnia et al. 2019, Eq. 3.1).
* **Features:** weighted mean, median and dispersion of v_φ; means and dispersions of v_R and v_z;
  prograde fraction; mean v_φ in [Fe/H]_obs bins [−1.5, −1), [−2, −1.5); mean v_φ of stars more than
  1 kpc from the plane. *Disc observables* that need no metal-poor stars: v_c(8 kpc) and the mean v_φ of
  metal-rich ([Fe/H] > −0.5), thin-disc (|z| < 0.5 kpc) stars within 2 kpc. Both are evaluated *without*
  observational errors (true metallicities and velocities, exact enclosed mass), which favours the
  baseline they define.
* **Selection variants (one change at a time):** no errors; 0.3 dex errors; cuts at −1.5 and −2;
  [α/Fe] > 0.2; formed before z = 1.8 (older than ~10 Gyr at z = 0 but only 3.2–9.4 Gyr at the primary
  epochs); |z| > 1 kpc; a kinematic cut |v_obs − v_LSR| > 180 km s⁻¹ applied to the *observed* velocities
  (220/v_c units); 2.5 and 1.5 kpc spheres; mass weighting; particle-number weighting (with the standard
  errors, and separately without errors); host-bound star particles only (`host_bound`: Subfind members
  of the host; primary epochs only). Only Au-7 observers 2 and 3 contain a measurable share of
  satellite stars: a 2 × 10⁹ M☉ satellite lies 2.9 kpc from observer 2.
* **Control population:** stars with −1 ≤ [Fe/H]_obs < −0.5 observed with the same errors and weighting
  (`control_feh_-1_-0.5`), used as a baseline without metal-poor stars: OLS on its mean v_φ and nested
  ridge on its nine moments (the metallicity-bin means are undefined for it).
* **Velocity convention.** Headline numbers use the 220/v_c convention (all velocities of a host multiplied
  by 220 km s⁻¹ / v_c(8 kpc)); every key number is also given in raw km s⁻¹, because a common factor on
  both variables can by itself induce a correlation.

## 5. Validation statistics (`validation.py`, `scripts/03_calibration.py`)

The eight observers of a galaxy share its assembly history. The [validation tests](../tests/test_validation.py)
check that the outer test galaxy stays out of model selection and training, including when
bootstrap samples contain multiple copies of a galaxy.

* **Leave-one-galaxy-out (LOGO) prediction.** Each fit uses sixteen galaxies to predict the
  seventeenth. All observers and epochs of the test galaxy stay out of training.
* **Error metric:** galaxy-weighted RMS (equal to the pooled RMS when all galaxies have eight observers).
  In the multi-epoch fits each galaxy has equal total training weight.
* **Hyper-parameters** (ridge penalty; boosting iterations and minimum leaf size; random-forest minimum
  leaf size) are chosen by an *inner* LOGO loop on the training galaxies only; a unit test asserts that the
  outer test galaxy never appears in any inner fit.
* **Galaxy bootstrap:** galaxies are resampled with replacement (1000 replicates for the SHM, training
  mean, identity, disc, control and metal-poor OLS models; 200 for the nested ridge models on the
  metal-poor and on the control moments); copies keep
  their identity so that no copy of the test galaxy enters training; all models in one call see the same
  draws (paired differences); draws and replicate errors are saved in `results/bootstrap_draws.npz`.
  Inside a replicate, nested hyper-parameter searches score the *distinct* training galaxies (a
  duplicated copy carries no new information about a new galaxy), while the outer score weights each
  held-out galaxy by its multiplicity. A replicate contains ≈ 10.9 distinct galaxies, so the percentiles
  describe the sensitivity of this 17-galaxy sample, not population uncertainty. A separate 20 000-draw galaxy
  bootstrap gives percentiles of the pooled slope.
* **Permutation tests** (5000 permutations each; minimum attainable p = 1/5001):
  (a) whole-galaxy: stellar feature blocks reassigned between galaxies;
  (b) stratified: the same within the control and satellite-analogue strata;
  (c) phase: the stellar observer sequence of every galaxy circularly shifted by an independent, uniform
  0–7 positions (the full group of rotations; keeps each galaxy's stellar mean and azimuthal pattern,
  breaks the observer-by-observer correspondence); its null comes closest to the observed statistic
  (2.5% point −12.5 against −13.9 km s⁻¹);
  (d) disc-kept block shuffle: metal-poor feature blocks permuted while the disc observables stay with
  their galaxy, statistic = RMS of OLS(MP + disc) − RMS of OLS(disc). Because the shuffle also breaks
  the association between the stellar feature and the disc observables, this is a sensitivity test of
  the incremental value, not an exact conditional-independence test.
  The whole-galaxy and stratified nulls assume galaxies (or galaxies within a stratum) are exchangeable;
  the shared velocity scaling, epoch choice and host selection are not part of any null.
* **Cross-validated residual intervals** (`cv_residual_intervals`): for each held-out galaxy, the (1 − α)
  quantile of the LOGO absolute residuals of all observers of the remaining galaxies (each galaxy weighted
  equally, no finite-sample inflation) is attached to the prediction. This is a grouped jackknife-residual
  interval, *not* a conformal interval; no guarantee is claimed and coverage is measured per observer and
  per galaxy. The band drawn in Figure 5 is the mean half-width around the full-sample fit and therefore
  encloses more points in-sample than the held-out coverage.
* **Sensitivity.** The analysis [excludes selected galaxies](../results/sensitivity.csv) (Au-7, Au-19,
  Au-30 and combinations) and recomputes the slope, within-galaxy correlation and LOGO errors
  of OLS, the disc model and the training mean.
* **Azimuthal harmonic decomposition:** in every galaxy the first azimuthal harmonic (onto which a common
  bulk velocity projects) is removed from both the stellar feature and the DM target before refitting.
* **Learning curve:** for every training-set size, all subsets of the other galaxies are enumerated
  (closed-form OLS); the band is the 16–84% range of the per-galaxy RMS over held-out galaxies.
* **Particle-noise floor (approximate):** √⟨b² σ²_⋆ + σ²_DM⟩ with Kish-effective standard errors of the means;
  an approximation that ignores correlated particles (streams), membership uncertainty and resolution.

## 6. Models (`models.py`)

| Family | Models |
|---|---|
| Baselines without metal-poor stars | SHM (⟨v_φ⟩_DM = 0); training-galaxy mean; OLS on (v_c, disc v_φ); OLS on the mean v_φ and nested ridge on the nine moments of the metal-intermediate control sample |
| Identity hypothesis | ⟨v_φ⟩_DM = ⟨v_φ⟩_MP (stars *are* the tracer) |
| Linear calibrations | OLS and Huber on ⟨v_φ⟩_MP; OLS on ⟨v_φ⟩_MP + disc observables; nested ridge on 11 metal-poor moments (± disc) |
| Non-linear ML | Gaussian processes with a linear (dot-product) + RBF + white-noise kernel, and with RBF + white noise only; gradient-boosted trees (depth 2, learning rate 0.1, nested over 50/150 iterations and minimum leaf size 2/8); random forest (200 trees, nested over minimum leaf size 1/4/8) |

Ridge penalties are searched over 10⁻⁴–10². A matched grid fits every family to the same three feature
sets (⟨v_φ⟩_MP only, 11 MP moments, MP moments + disc), with and without Au-7 and Au-19. Learners impute
missing bin means with the training median and standardise features inside the training fold. GP
hyper-parameters maximise a row-level marginal likelihood (observers treated as independent); when a
kernel parameter reaches a bound scikit-learn emits a `ConvergenceWarning`, and the number of these
warnings is recorded in `summary.json`, not suppressed.

## 7. Distribution-level comparison (`scripts/02b_replicate_bozorgnia2019.py`, `distributions.py`)

Configuration of Bozorgnia et al. (2019) and how it is followed: torus 7 ≤ R ≤ 9 kpc, |z| ≤ 2 kpc for
stars and DM; velocity zero from a dark-matter shrinking sphere (5% steps down to 1000 particles; started
at 25 kpc around the potential minimum because the catalogues stop at 25 kpc — the converged centres lie
0.01–0.34 kpc from the potential minimum); disc axis from the host-bound stars within 10 kpc; host-bound
stars only, all DM; populations [Fe/H] < −1, −2, −3 with and without [α/Fe] > 0.2, and stars formed within
1 and 3 Gyr of the Big Bang; two-sample KS tests of v_R, v_φ, v_z at the particle level with an unadjusted
threshold p < 0.05 (correlated debris can make particle-level p-values optimistic; a Bonferroni threshold
over the 17 galaxies, p < 0.05/17, leaves 15, 3 and 0 rejections for the three headline selections). This is a reapplication of their tests to other haloes, epochs and resolution, so the comparison
with their numbers is qualitative. A sample-size sensitivity study draws
stars, in smaller numbers, from the [Fe/H] < −1 population (rejected in every galaxy at full size) and
records how often KS rejects. [distributions.py](../src/dmtracers/distributions.py) provides the same tests in the stellar and inner-DM frames
for all stars (Figure 2).

## 8. Two-parameter mixture (`scripts/06_dilution_model.py`)

In the torus of every galaxy, p_DM(v_φ) = f p_MP(v_φ) + (1 − f) N(v_φ | 0, σ₀), with p_MP a weighted
Gaussian KDE (Silverman's normal-reference bandwidth) of the metal-poor stars and (f, σ₀) fitted by
maximum likelihood to the true DM; it is compared with a single Gaussian with fitted mean and dispersion
(also two parameters) using held-out DM particles (fit on even, score on odd indices) and Wasserstein-1
distances computed from the fitted CDFs (the KDE CDF by cumulative summation on a 0.5 km s⁻¹ grid).
Uncertainties on f use the joint Hessian and are conditional on the estimated stellar KDE and its
bandwidth. The fit is deterministic.

## 9. Direct-detection consequence (`halo_integral.py`, `scripts/04_direct_detection.py`)

DM particles in each 2.5 kpc ball are rotated into the observer's own Cartesian basis; all targets of this
step (mean v_φ and the three dispersions) are defined in that basis, so shifted distributions have exactly
the intended mean. η(v_min) = ⟨Θ(|u| − v_min)/|u|⟩ with u = v − v_⊙, v_⊙ = (−11.1, 220 + 12.24, 7.25) km s⁻¹
in (v_R, v_φ, v_z) (220/v_c units, v_R outward-positive), tabulated to v_min = 1800 km s⁻¹ (the largest
observer-frame speed is ≈ 1000 km s⁻¹). The spin-independent rate on xenon (A = 131, Helm form factor,
5–40 keV) is integrated for m_χ = 10, 20, 30, 50, 100, 200, 500 and 1000 GeV; at 10 GeV only
10–(median) 75 particles per ball contribute. Models: (i) an oracle-shape experiment keeping the true
local distribution and replacing only its mean v_φ (zero, LOGO training mean, LOGO stellar prediction);
(ii) deployable model distributions: the SHM (v₀ = 220, v_esc = 544 km s⁻¹); the observed metal-poor
sample itself, with the same errors as the stellar features (and, as an ablation, without errors); and
an anisotropic rotating Gaussian truncated at 544 km s⁻¹ with zero mean v_R and v_z, whose mean v_φ and
three dispersions (pre-truncation parameters, dispersions floored at 20 km s⁻¹) are LOGO predictions: all
four from the training mean; all four from the disc observables; the mean from the metal-poor stars with
training-mean dispersions; the dispersions from the stars with the training-mean rotation; all four from
the stellar moments; all four from stellar moments plus disc observables. The stellar inputs are the
mean and median v_φ and the three dispersions of the observed sample; the rotation uses the headline OLS
calibration, the dispersions nested ridge. Rotation and dispersions interact: neither alone reproduces
the gain of both. The 10 GeV results depend strongly on the imposed escape speed ([rate_summary.json](../results/rate_summary.json)
gives 500 and 600 km s⁻¹ alternatives). References use the true moments and the true mean vector and covariance. All Gaussian
variants of an observer share the same standard-normal draws. Metrics: galaxy-weighted RMS of
R_model/R_true − 1, median |R_model/R_true − 1|, zero-rate counts, the share of the squared error from
the worst observer and results without Au-7. Paired intervals of model differences resample galaxies
with the out-of-fold predictions held fixed (score resampling); unlike the calibration bootstrap they do
not refit the moment models, so they omit that estimation variance, and they are pointwise per mass
(no simultaneous coverage over the mass grid). All rates are idealised proxies conditional on the fixed
escape speed, Solar motion, 220/v_c scaling, target and energy window.
