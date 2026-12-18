# Deep read: Bozorgnia et al. 2019, "On the correlation between the local dark matter and stellar velocities"

arXiv:1811.11763 (v1 28 Nov 2018; v2 11 Jun 2019, the JCAP-accepted version) -- JCAP 06 (2019) 045, doi:10.1088/1475-7516/2019/06/045

Prepared 2026-12-12. I used only public arXiv and INSPIRE pages. I extracted the full text of v2 and v1 from the arXiv PDFs with `pdftotext`. I also rendered the v_phi panels of Figs. 2, 3, 7 and 9 at 300 dpi and looked at them. The LJMU mirror was not needed.

Legend:
- **[V]**: verified in the primary text I read.
- **[NS]**: not stated in the paper.
- **[I]**: my own inference or visual reading, not a claim of the paper.
- **[S]**: read only through an automated summary of the arXiv HTML. This is a second-hand check, so verify it before quoting.

---

## (a) Bottom line

**The new result does not contradict the 2019 paper. It complements it, and the 2019 paper did not already show it.** The two papers make different statements.

**What the 2019 paper tested.** Bozorgnia et al. tested whether stars and dark matter have *the same full velocity distributions*, one halo at a time:
- Six **level-3** Auriga hosts (Au6, 16, 21, 23, 24, 27), presumably at z = 0.
- One Galactocentric torus: 7 <= R <= 9 kpc, |z| <= 2 kpc, same volume for stars and DM. This is the v2 main analysis; v1 let the stars extend to |z| ~ 12 kpc.
- Stars: old stars, or α-enhanced metal-poor stars.
- DM: **all** local DM.
- Comparisons: two-sided Kolmogorov-Smirnov (KS) tests on the normalised 1D distributions of v_R, v_phi and v_z. Also speed distributions, detector-frame halo integrals, and density slopes.

**What it found.**
- The distributions differ.
- **v_phi is the most discrepant component**: p < 0.05 in all six haloes for [Fe/H] < -2 with [α/Fe] > 0.2 (Table 1).
- Only the tiny [Fe/H] < -3 samples (~50-130 star particles) are statistically consistent with the DM.

**What it did not do.**
- It never computes a first moment. No mean v_phi, mean velocity, dispersion or anisotropy is reported for stars or DM.
- It does no cross-halo analysis (n = 6).
- It mentions DM rotation once: a small shift in the peak of the DM v_phi distribution, tentatively attributed to merger debris (Sec. 4, footnote 3).

**Why the two results are compatible.** A cross-host regression of mean v_phi with slope ~0.65 is a statement about how first moments co-vary across hosts. A slope below 1 itself implies that, within each host, the stellar and DM v_phi distributions differ. That is exactly the kind of mismatch that produces the 2019 KS rejections in v_phi. So "the distributions are not equal" (2019) and "stellar mean rotation predicts a damped fraction of the DM mean rotation across hosts" (new) are mutually consistent.

**The sign agrees.** My visual reading of the 2019 v_phi panels **[I]** shows metal-poor stars more prograde than the DM in the |z| <= 2 kpc torus in most haloes. The offset is smaller when stars up to |z| ~ 12 kpc are included (Fig. 9). This matches "DM rotates slower than metal-poor stars".

**Precedents, none of which is the same test.**
- Eris (Herzog-Arbeitman et al. 2018): halo stars are more prograde than the DM; about 9% of the local DM is in a dark disc.
- ARTEMIS (Poole-McKenzie et al. 2020): peak v_phi of DM and of *all* stars tabulated for 42 hosts.
- TNG50 (Shpigel et al. 2026): star-minus-DM mean v_phi per merger is -15 (+16/-34) km/s **[S]**.
- I found **no** paper that regresses local DM mean v_phi on metal-poor-star mean v_phi across hosts, in Auriga or anywhere else.

**How the Lisanti-Necib comment fits.** The comment, and the later FIRE and TNG50 work, say stars should trace only DM brought in by luminous mergers, not DM from smooth or dark accretion. On that picture a slope below 1 for *total* DM is expected **[I]**: the untraced DM dilutes the rotation.

**Suggested framing.** "Metal-poor stars do not reproduce the local DM velocity distribution (2019), but their mean rotation predicts a damped fraction of the local DM's mean rotation across hosts (new)."

**Caveats before claiming novelty.** The new setup differs from 2019 in:
- resolution (level 4, not 3);
- host sample;
- volume geometry (a 4 kpc stellar sphere and a 2.5 kpc DM ball at mock Suns, versus a full torus);
- metallicity selection ([Fe/H] < -1, apparently with no α cut, which admits prograde in-situ metal-poor stars);
- statistic.

These are detailed in (f).

---

## (b) Methods of the 2019 paper (v2 unless noted)

| Item | 2019 paper | Where |
|---|---|---|
| Suite | Auriga cosmological magneto-hydrodynamical zoom-ins run with Arepo, using the Grand et al. 2017 model. No other suite and no dark-matter-only comparison. | Sec. 2 [V] |
| Haloes | Six: Au6, Au16, Au21, Au23, Au24, Au27. In the 2024 public release these are exactly the six haloes available at level 3. | Sec. 2 [V]; release [S] |
| Resolution | **Level 3**: m_DM = 4x10^4 Msun; typical baryonic element 6x10^3 Msun; maximum softening 184 pc. | Sec. 2 [V] |
| Level-4 figure (possible error) | The paper says level 4 has "5x10^4 Msun per DM particle". That appears to be the level-4 *baryonic* mass. The same group's 2020 paper gives ~3x10^5 Msun and the release paper gives 4x10^5 Msun for level-4 DM. | Sec. 2 [V]; flagged |
| Redshift | Not stated explicitly. Haloes were chosen as isolated at z = 0, so the analysis is presumably the z = 0 snapshot. | [NS] |
| Host and structure membership | Haloes found with FoF and substructures with SUBFIND. The MW analogue is the central bound structure of the main FoF group. **Stars**: only those bound to the MW analogue; satellite stars are excluded. **DM**: all particles, whether bound to the host or to subhaloes. The torus contains no luminous satellites. | Sec. 2 [V] |
| Centre and velocity origin | Shrinking sphere on **DM particles**: start from the centre of mass inside the virial radius (R200c), shrink by 5% per step until 1000 particles remain. This gives both the centre position and the centre velocity, so velocities are in the "Galactic reference frame", the rest frame of the DM centre. | Sec. 2 [V] |
| Disc axis | z-axis along the net angular momentum of bound star particles within 10 kpc. | Sec. 2 [V] |
| Coordinates | Cylindrical (ρ, φ, z) with components v_ρ, v_φ, v_z. The positive v_φ direction is the disc rotation: all-star v_φ peaks near +200 km/s. | Sec. 4 [V]; sign from Fig. 2 [I] |
| Solar neighbourhood (v2 main) | Cylindrical shell 7 <= ρ <= 9 kpc, \|z\| <= 2 kpc. Same volume for DM and stars. Full 360 degrees in azimuth; no mock-Sun positions. | Sec. 4 [V] |
| Alternative region (App. B; v1 main) | Stars: 7 <= ρ <= 9 kpc with r <= 15 kpc, so \|z\| up to ~12 kpc. DM still \|z\| <= 2 kpc. | App. B [V] |
| Density profiles | Spherical shells 0.5 kpc wide, out to 30 kpc. Power law ρ ∝ r^-a fitted over 6 <= r <= 10 kpc. | Sec. 6 [V] |
| Rescaling | None: no scaling by v_c, R200 or disc scale length. | [V: absent] |
| Sun and Earth velocity | Halo integrals are "time-averaged" in the detector frame (Eqs. 5.1-5.3), but the Sun's velocity, v_c and the Earth's velocity used for the boost are **not given**. The 2020 paper by the same group uses each halo's own v_c(8 kpc) from the enclosed mass, plus v_pec = (11.10, 12.24, 7.25) km/s. Whether the 2019 paper did the same is unverified. | Sec. 5 [NS] |
| Stellar populations | (i) all stars; (ii) formed T < 3 Gyr or T < 1 Gyr after the Big Bang; (iii) [Fe/H] < -1, -2, -3, each with [α/Fe] > 0.2; (iv) App. A: [Fe/H] < -1, -2, -3 with no α cut. An [α/Fe] > 0.4 cut was tried but left too few stars. | Sec. 4, App. A [V] |
| α and solar scale | [α/Fe] is the mean of [O/Fe], [Mg/Fe] and [Si/Fe] (Eq. 3.1). Solar values from Asplund et al. 2009: A_Fe = 7.50, A_O = 8.69, A_Mg = 7.60, A_Si = 7.51. | Sec. 3 [V] |
| Accreted vs in-situ | **Not used.** No accreted or in-situ labels, no merger tracking, and the DM is never split by origin; it is always total local DM. One unexplained check: removing disc stars "does not change the main results" of Fig. 3. | [V: absent]; Sec. 4 |
| Sample sizes (torus) | All stars 0.87-1.76x10^6; T<3 Gyr 3.2-7.6x10^4; T<1 Gyr 1.5-2.9x10^3; [Fe/H] < -1 / -2 / -3 (with α > 0.2): 1.0-2.2x10^3 / 2.0-4.2x10^2 / 48-130; DM 1.2-1.6x10^5. | Sec. 4 [V] |
| Sample sizes (App. B region) | All stars 1.1-2.2x10^6; T<3 Gyr 7.8-17x10^4; T<1 Gyr 3.6-6.6x10^3; [Fe/H] < -1 / -2 / -3 (with α > 0.2): 2.7-5.4x10^3 / 5.4-10.3x10^2 / 1.4-3.2x10^2. | App. B [V] |
| Distributions | 1D histograms of each component, each normalised to unit area, with 1σ Poisson bands. Bin width not stated (about 50 km/s judging from the figures [I]). Number versus mass weighting not stated. | Sec. 4 [V]/[NS] |
| Statistic | Two-sided KS test, DM versus stars, separately for v_ρ, v_φ and v_z. Equality is rejected at 95% CL if p < 0.05. p-values are reported **only for [Fe/H] < -2 and < -3** (Tables 1, 3, 4). There are **no p-values for [Fe/H] < -1 or for the age-selected samples**; those claims rest on the figures. Whether the test used binned or unbinned data is not stated. | Sec. 4, Apps. A-B [V] |
| Other comparisons | Galactic-frame speed distributions (Fig. 4); time-averaged halo integrals η(v_min) (Fig. 5); density-profile slopes (Fig. 6, Table 2). | Secs. 4-6 [V] |
| First moments and cross-host analysis | **None.** No mean velocities, dispersions, anisotropy or net-rotation numbers for DM or stars. No regression or correlation coefficient across haloes. In Sec. 5, "mean velocity distribution" means the central histogram values, not a mean velocity. | Whole paper [V: absent] |

### What changed between v1 (Nov 2018) and v2 (Jun 2019) [V]

- **The main region changed.**
  - In v1, the stars came from the torus with r <= 15 kpc and no |z| cut, while the DM had |z| <= 2 kpc.
  - In v2, both stars and DM are restricted to |z| <= 2 kpc, and the v1 setup became App. B.
  - **v1's Table 1 is numerically identical to v2's Table 4.** Anyone quoting "Table 1" may therefore be quoting different setups.
- **Additions in v2**:
  - Sec. 5 (halo integrals, Fig. 5) and App. B (Figs. 8-11, Table 4).
  - Wording noting that Eris had a quiet merger history.
  - Footnote 1 on the FIRE-2 correlation for DM accreted from luminous satellites.
  - A longer FIRE paragraph in the conclusions, describing relaxed DM plus debris flow.
  - The 32-54% density-slope excess and the halo-integral bullet in the conclusions.
- **Unchanged.** The abstract is identical in v1 and v2.
- **v2 does not cite the Lisanti-Necib comment.**
- v1's App. A table (no α cut, stars not restricted in |z|) differs from v2's Table 3 (no α cut, |z| <= 2 kpc). Both are reproduced in (c).

---

## (c) Results, figure by figure

### Fig. 1 (Sec. 3): age-metallicity relation, Au6

- Shows [Fe/H] and [α/Fe] against formation time, and [α/Fe] against [Fe/H], for Au6 stars at 7 <= ρ <= 9 kpc. Observed solar-neighbourhood abundances (Venn et al. 2004) are overplotted.
- Stars formed in the first Gyr span [Fe/H] -3.35 to -0.93 (5-95%), with median -1.72.
- The simulation has many more low-α stars at -3 < [Fe/H] < -1 than the data. The authors blame data incompleteness and subgrid metal modelling.
- The authors later argue that [Fe/H] < -3 samples are not consistent with what is observed in the Milky Way.

### Fig. 2 (Sec. 4): DM versus all stars, T < 3 Gyr and T < 1 Gyr, in v_ρ, v_φ, v_z for all six haloes

- **Old stars.** The T < 1 Gyr and T < 3 Gyr distributions are similar to each other. Both differ significantly from the DM and have smaller dispersions. The paper concludes there is no correlation between old stars and DM. No KS numbers are given for these samples.
- **All stars.** v_φ peaks near 200 km/s (the disc). Old stars do not show strong disc kinematics.
- **DM.** No disc signature, but a small shift in the peak of the DM v_φ distribution. The paper suggests a disrupted substructure, a merger remnant, or a transient.
- **Footnote 3.** Co-planar mergers build ex-situ stellar discs in some Auriga haloes (Gómez et al. 2017), and their remnants may also shift the DM v_φ distribution.
- **This is the paper's only statement about DM rotation.** The words "dark disc" and "co-rotation" do not appear.
- **My visual reading [I].**
  - The DM v_φ distributions are broad and mildly skewed to positive v_φ, with peak bins at roughly 0 to +75 km/s.
  - The old stars are narrower and peak at about +25 to +125 km/s, which is more prograde than the DM. Au16 shows this most clearly.
  - In Au24 the old stars have a second bump near +200 km/s.

### Fig. 3 (Sec. 4): [Fe/H] < -1, -2, -3, each with [α/Fe] > 0.2

- The apparent DM-like behaviour of the [Fe/H] < -3 samples is attributed to their large Poisson errors.
- **My visual reading [I].**
  - The [Fe/H] < -1 and < -2 v_φ distributions are narrower than the DM's and have fewer stars at v_φ < -100 km/s.
  - They peak at about +25 to +100 km/s, so in most haloes the metal-poor stars are more prograde than the DM. This is clearest in Au6, Au16 and Au21.
  - Au24 and Au27 show a disc-like excess near +200 km/s in the metal-poor samples.

### Table 1: KS p-values, \|z\| <= 2 kpc for both, [α/Fe] > 0.2 [V]

Row order was checked against the raw-text extraction and the text, which says the largest p is 0.14 for v_z in Au16.

| Halo | [Fe/H]<-2: v_ρ | v_φ | v_z | [Fe/H]<-3: v_ρ | v_φ | v_z |
|---|---|---|---|---|---|---|
| Au6 | 0.11 | **3.8e-3** | 0.12 | 0.32 | 0.14 | 0.53 |
| Au16 | 0.13 | **1.4e-2** | 0.14 | 0.99 | 0.92 | 0.40 |
| Au21 | 0.10 | **1.6e-2** | 0.051 | 0.76 | 0.92 | 0.070 |
| Au23 | 0.056 | **1.4e-3** | **8.4e-3** | 0.23 | 0.11 | 0.13 |
| Au24 | **0.043** | **0.045** | **4.9e-3** | 0.23 | 0.40 | 0.32 |
| Au27 | 0.068 | **1.6e-5** | **7.0e-3** | 0.64 | **0.020** | 0.12 |

Bold marks p < 0.05.
- **[Fe/H] < -2**: v_φ is rejected in all six haloes. v_ρ passes in 5 of 6 and v_z in 3 of 6. Au24 fails all three components.
- **[Fe/H] < -3**: everything passes except v_φ in Au27.

### Fig. 4: Galactic-frame speed distributions (DM, all stars, [Fe/H] < -1 and < -2 with α > 0.2)

- The DM peak speed is always higher than the metal-poor stars' peak speed.
- The high-speed tails differ substantially, which matters for low-mass DM searches.
- [Fe/H] < -3 is not shown.

### Fig. 5 (Sec. 5): time-averaged halo integrals η(v_min)

- The DM η does not follow the stellar η, especially at large v_min.
- The [Fe/H] < -2 curve is usually even further from the DM than the [Fe/H] < -1 curve. The authors therefore do not expect a [Fe/H] < -3 cut to agree better even with more stars.
- The bands are ±1σ of the histograms.
- The boost parameters are not stated [NS].

### Fig. 6 and Table 2 (Sec. 6): density profiles

- Metal-poor stellar densities fall faster with radius than the DM density.
- Power-law slopes a over 6-10 kpc:

| Halo | All stars | [Fe/H]<-2 | [Fe/H]<-3 | DM |
|---|---|---|---|---|
| Au6 | 2.52 | 2.75±0.18 | 2.53±0.34 | 1.85 |
| Au16 | 2.01 | 2.55±0.17 | 2.24±0.33 | 1.75 |
| Au21 | 2.29 | 3.01±0.20 | 3.33±0.37 | 1.95 |
| Au23 | 2.45 | 2.84±0.15 | 2.69±0.27 | 1.85 |
| Au24 | 2.08 | 2.38±0.20 | 2.29±0.38 | 1.73 |
| Au27 | 2.43 | 2.44±0.17 | 2.45±0.37 | 1.85 |

- The [Fe/H] < -2 slopes are 32-54% steeper than the DM slopes.
- The paper links this to the DM peak speed being higher than the stellar one, citing Evans et al. 2019 (SHM++).

### Fig. 7 and Table 3 (App. A): [Fe/H]-only cuts, \|z\| <= 2 kpc [V]

| Halo | [Fe/H]<-2: v_ρ | v_φ | v_z | [Fe/H]<-3: v_ρ | v_φ | v_z |
|---|---|---|---|---|---|---|
| Au6 | 0.041 | 2.8e-3 | 1.7e-3 | 0.30 | 0.16 | 0.16 |
| Au16 | 0.092 | 7.1e-5 | 0.015 | 0.52 | 0.47 | 0.28 |
| Au21 | 0.041 | 1.7e-4 | 9.3e-3 | 0.49 | 0.54 | 0.28 |
| Au23 | 0.041 | 2.0e-4 | 6.4e-4 | 0.19 | 0.087 | 0.087 |
| Au24 | 5.2e-3 | 1.0e-3 | 0.055 | 0.36 | 0.19 | 0.13 |
| Au27 | 4.0e-3 | 2.4e-4 | 2.3e-3 | 0.36 | 0.014 | 0.40 |

- Without the α cut the p-values are generally smaller. For [Fe/H] < -2 the only passes are v_ρ in Au16 and v_z in Au24.
- Fig. 7 is the closest the paper comes to a [Fe/H] < -1, no-α-cut selection, but it gives no p-values for that cut. Visually [I], the [Fe/H] < -1 v_φ histograms are slightly more prograde than the DM, with disc-like excesses near +200 km/s in some haloes.

### Figs. 8-11 and Table 4 (App. B): stars not confined to the disc (\|z\| up to ~12 kpc); DM \|z\| <= 2 kpc; [α/Fe] > 0.2

This is the same table as v1's Table 1.

| Halo | [Fe/H]<-2: v_ρ | v_φ | v_z | [Fe/H]<-3: v_ρ | v_φ | v_z |
|---|---|---|---|---|---|---|
| Au6 | 5.2e-3 | 1.1e-4 | 0.022 | 0.042 | 0.046 | 0.23 |
| Au16 | 0.016 | 6.6e-6 | 9.3e-3 | 0.36 | 0.28 | 0.22 |
| Au21 | 0.016 | 1.2e-3 | 8.6e-3 | 0.31 | 0.20 | 0.055 |
| Au23 | 2.0e-3 | 4.9e-7 | 7.1e-5 | 0.030 | 1.1e-3 | 0.14 |
| Au24 | 0.028 | 4.4e-3 | 0.063 | 0.11 | 0.51 | 0.045 |
| Au27 | 3.6e-4 | 3.4e-6 | 4.5e-5 | 0.60 | 0.16 | 7.6e-3 |

- With more stars the error bars shrink and the agreement gets weaker: every [Fe/H] < -2 p-value is below 0.05 except v_z in Au24.
- **My visual reading of Fig. 9 [I].** With high-|z| stars included, the metal-poor v_φ distributions centre near 0 to +50 km/s, and their prograde offset relative to the DM is smaller than in Fig. 3. In Au24 the stars look, if anything, less prograde than the DM.

**v1 App. A table (no α cut, stars not restricted in |z|), not in v2 [V]:**
- [Fe/H] < -2: every p <= 9.5e-3; the v_φ values are 1e-9 to 9e-7.
- [Fe/H] < -3 (v_ρ, v_φ, v_z):

| Halo | v_ρ | v_φ | v_z |
|---|---|---|---|
| Au6 | 0.043 | 8.1e-3 | 9.9e-3 |
| Au16 | 0.65 | 0.19 | 0.17 |
| Au21 | 0.41 | 0.014 | 0.048 |
| Au23 | 0.046 | 4.5e-4 | 0.028 |
| Au24 | 0.17 | 0.054 | 0.13 |
| Au27 | 0.60 | 0.34 | 0.090 |

### Exact claims (close paraphrase)

**Abstract.**
- It has been suggested that the local DM velocity distribution can be inferred from old or metal-poor stars. The authors test this in six high-resolution MHD Auriga MW-like galaxies.
- They find no correlation between the velocity distributions of DM and old stars in the Solar neighbourhood.
- Metal-poor stars selected with reasonable metallicity cuts show "no strong correlations" with the DM.
- In some galaxies, extremely metal-poor stars are statistically consistent with the DM, but the samples are too small for strong conclusions.

**Conclusions (Sec. 7).**
- Old stars (T < 1 or T < 3 Gyr) show no correlation with the local DM.
- [Fe/H] < -1 and < -2 stars show no strong correlation: KS p < 0.05 for most haloes. With the α cut, at least one component has p < 0.05 in every halo.
- [Fe/H] < -3 is too noisy to distinguish from the DM.
- The DM peak speeds are systematically higher than those of metal-poor stars.
- The halo integrals do not correlate, especially in their high-speed tails.
- The metal-poor density slopes are steeper than the DM slopes, by 32-54% for [Fe/H] < -2.
- These results do not confirm the Eris conclusion, which came from one galaxy with an especially quiet merger history.
- The mismatch is "not surprising": DM is also built by smooth accretion and dark substructures (Wang et al. 2011; Sawala et al. 2015).
- Direct detection is sensitive to *all* local DM, which is what both this paper and the Eris paper compared against.
- The FIRE-2 correlation for DM accreted from luminous satellites is expected from their common origin, but needs testing in several simulations. The authors leave that, and other tracers in Auriga, for future work.
- Poor statistics of metal-poor stars, in both simulations and data, is the main limitation.

### What "correlation" means here

The paper uses "correlation" loosely, to mean statistical consistency of the per-halo 1D distributions (KS non-rejection) or visual similarity.
- No correlation coefficient is computed anywhere.
- "Some correlations" for [Fe/H] < -3 means p > 0.05, which the authors attribute to large Poisson errors.
- No stars from specific mergers are isolated, and no accreted-only populations are used.

---

## (d) The comment by Lisanti & Necib and any replies

**Lisanti & Necib, arXiv:1812.04114** (10 Dec 2018; one page; no journal reference on arXiv or INSPIRE), paraphrased [V]:

1. Bozorgnia et al. do not represent the earlier papers' conclusions accurately.
2. **The Eris word "virialized" was deliberate.** The Eris paper did compare metal-poor stars with the *total* DM distribution, not the virialized component specifically. But they expected Eris's DM to be mostly virialized, because Eris had no major mergers after z ~ 3 (Guedes et al. 2011).
3. **They accept the Auriga result.** They do not dispute that Auriga shows no correlation between metal-poor stars and *total* local DM. They largely expect this for galaxies with more active merger histories, and saw the same thing in FIRE at first.
4. **Possible causes.** A relevant fraction of the local DM may be non-virialized, or may come from non-luminous subhaloes or smooth accretion. This would need direct testing before drawing conclusions about their papers.
5. **Their FIRE analysis, which split DM by origin, concluded:**
   - (i) the most metal-poor stars ([Fe/H] ≲ -2) trace DM from the oldest mergers (z ≳ 3), which is relaxed;
   - (ii) intermediate-metallicity stars (-2 ≲ [Fe/H] ≲ -1) trace DM from younger mergers (z ≲ 3), robustly for debris flow but less so for streams;
   - (iii) DM from non-luminous satellites or smooth accretion need not be traced by stars.
6. Neither paper claimed that metal-poor stars trace the *total* local DM.
7. They invite a similar by-origin analysis of Auriga.
8. **The comment does not mention rotation or mean v_φ.**

**Reply by Bozorgnia et al.: none found.**
- I found no formal reply on arXiv or INSPIRE. INSPIRE lists only two records citing the comment: arXiv:2007.13750 (PRD 102, 083010, 2020) and Shpigel et al. 2026.
- **v2 (June 2019)** does not cite the comment. It does add wording about Eris's quiet merger history and a longer description of the FIRE luminous-satellite result. Reading these as a response is my inference [I]; the paper does not say so.
- **Bozorgnia et al. 2020** (arXiv:1910.07536):
  - It restates the 2019 result as showing no correlation between the **total** local DM and old or metal-poor stars.
  - It partly does the by-origin test the comment asked for. In Auriga **level 4**, it compares stars and DM from the same Gaia-Sausage/Enceladus-like progenitor (the GRASP) in the same 7-9 kpc, |z| <= 2 kpc torus.
  - The GRASP DM is **less radially anisotropic than its stars** (β_DM 0.32-0.82 versus β_star ~0.9 in Gaia).
  - The DM fraction κ and β are anti-correlated across hosts (Pearson -0.87).
  - The local DM speed distributions are shifted to *higher* speeds than the SHM. The paper says this is "at odds" with the Necib et al. 2019 empirical distribution, which is shifted lower.
  - This paper also reports nothing on mean v_φ or rotation (keyword search) [V].

**Later revisits by others.**
- **Shpigel et al. 2026** (TNG50, ApJ 1003, 102) [S]: a footnote attributes the 2019 null result to not separating out DM from recent mergers, and cites the comment.
- **Zhang et al. 2026** (arXiv:2603.25783, FIRE-2) [S] and **Huang et al. 2026** (arXiv:2607.12008) [S] revisit stellar tracing of the local DM, including rotation, but do not cite the 2019 paper in the parts I read.
- **Zhu & Shen 2026** (arXiv:2612.02341): idealised N-body mergers, about radial velocities only. I read the abstract only.

**Each side's position, in one line.**
- **Lisanti & Necib**: stars trace only relaxed DM from luminous mergers, plus debris flow; total DM includes untraced parts, so the Auriga total-DM null is expected and not in conflict.
- **Bozorgnia et al.**: direct detection needs *total* DM, which both Eris and Auriga compared against; that comparison fails in Auriga; even stars and DM from the same progenitor differ in anisotropy.
- **Neither side addressed first moments or rotation.**

---

## (e) What the tracer papers claim about rotation, and which DM they trace

**1. Herzog-Arbeitman, Lisanti, Madau & Necib, PRL 120, 041102 (2018), arXiv:1704.04499 v2 (Eris)** [V]
- **Setup.**
  - Region: |r - r_sun| <= 2 kpc with r_sun = 8 kpc (a spherical shell). DM is also restricted to |z| <= 2 kpc; stars have no |z| cut because of statistics. Results said to be robust for |r - r_sun| <= 1 kpc and for varied α cuts.
  - Galactocentric frame, with z along the stellar angular momentum.
  - Stars: [α/Fe] > 0.2 with [Fe/H] < -1, -2, -3. The match is best for [Fe/H] < -3.
- **KS test**: p = 0.9 for v_ρ and 0.1 for v_z at [Fe/H] < -3. No v_φ p-value is given.
- **Rotation (the key point for us).**
  - In Eris both the DM and the halo stars are skewed to positive v_φ.
  - The DM's prograde rotation is attributed to a dark disc holding about 9% of the local DM.
  - The stars' prograde rotation is stronger, which the paper attributes to dissipative interactions with the disc.
  - So the stars **under-predict the DM at negative v_φ**; that is, the stars rotate faster than the DM.
  - The Fig. 2 caption attributes the v_φ mismatch to preferential disruption of subhaloes on prograde orbits.
  - Because the Milky Way halo shows little prograde rotation, they *assume* that in the Milky Way the stars and DM match in v_φ as well as they do in v_ρ and v_z.
- **Component traced**: the abstract says "local, virialized" DM, but in practice they compared against total DM.
- **Observational step**: SDSS stars within 4 kpc of the Sun at 7 < r < 10 kpc, in the bins [Fe/H] in [-2.2, -2] and < -2.2. The resulting speed peak is ~160-180 km/s.
- **Note**: the Context's "within 4 kpc of mock Suns" mirrors this observational selection, not the 2019 torus.

**2. Herzog-Arbeitman, Lisanti & Necib, JCAP 04 (2018) 052, arXiv:1708.03635 v2 (RAVE-TGAS)** [V]
- **Sample**: |z| > 1.5 kpc; [Fe/H] < -1.5 (141 stars) and < -1.8 (69 stars); 1.9-7 kpc from the Sun.
- **Model**: Gaussian mixture of a halo component plus kinematic outliers.
- **Rotation**: the halo component is centred on zero, with mean v_φ = 1.5 (+5.2/-3.8) km/s and 0.0 (+3.6/-4.5) km/s for the two samples. No net rotation is detected.
- **Component traced**: they *assume* the halo traces "virialized DM". Their empirical DM model therefore has essentially zero mean rotation.
- **Result**: the SHM is ~6σ discrepant, mainly because of anisotropy. The outliers are left out of the DM model.

**3. Necib, Lisanti, Garrison-Kimmel et al., ApJ 883, 27 (2019), arXiv:1810.12301 v1 (FIRE-2 m12i and m12f)** [V for v1; ApJ version not read]
- **Setup.**
  - "Solar circle": |r - r_sun| < 2 kpc and |z| <= 1.5 kpc. Spherical Galactocentric velocities, with φ aligned with the disc rotation.
  - DM is split by origin: from luminous subhaloes (M_peak > 10^9 Msun) versus "Dark/Unresolved" (dark subhaloes, unresolved subhaloes, or smooth accretion).
  - Accreted stars are only 1.5% (m12i) and 2.2% (m12f) of the stars in the solar circle.
  - The fraction of stars that are accreted is 66% / 89% for [Fe/H] < -2 and 95% / 99% for [Fe/H] < -3 (m12i / m12f).
- **Findings.**
  - **Relaxed component** (accreted at z_acc > 3): stars and DM agree within 0.5-17% per bin, and to about 50% in the tails.
  - **All stars with [Fe/H] < -2** trace the relaxed DM almost exactly in m12i. In m12f the match is very good except in v_r, where Merger II contaminates. A [Fe/H] < -3 cut improves the match.
  - **Debris flow**: well traced. **Streams**: not reliably traced.
  - **Dark/Unresolved DM** arrives late (z ≲ 2) and is faster on average.
- **Rotation**: the v1 text does not discuss net rotation, dark discs or v_φ offsets. A keyword search found only the axis convention.

**4. Necib, Lisanti & Belokurov, ApJ 874, 3 (2019), arXiv:1807.02519 v2 (SDSS-Gaia DR2; the v1 title was "Dark Matter in Disequilibrium")** [V]
- **Setup.**
  - Region: 7.5 <= r <= 10 kpc and |z| > 2.5 kpc.
  - Mixture of disc, "halo" and "substructure" components.
  - The halo is nearly isotropic with median [Fe/H] -1.82. The substructure has median [Fe/H] -1.39 and radial-velocity lobes at about ±148 km/s.
- **Rotation.**
  - Halo mean v_φ = 24.9 (+4.6/-5.6) km/s. Substructure mean v_φ = 27.9 (+2.8/-2.9) km/s. Both are for r in [7.5, 8.5] kpc.
  - In the heliocentric (d < 4 kpc) fit, the substructure means are (v_θ, v_φ) = (-3.1, 35.5) km/s.
  - The substructure's small rotation is attributed to its progenitor's orbit.
- **Component traced.**
  - Explicitly only DM from *luminous* mergers: the halo stars stand for DM from the oldest mergers, and the substructure stars for debris-flow DM.
  - DM from non-luminous satellites and diffuse accretion is excluded.
  - The DM model is built directly from the stellar velocity posteriors, means included, boosted with v_c = 235 km/s.
  - So DM from luminous mergers implicitly gets the stellar mean v_φ, a 1:1 mapping of the means [I].

**5. Bozorgnia et al., JCAP 07 (2020) 036, arXiv:1910.07536 v2 (Auriga level 4)** [V]
- **Simulation**: m_DM ≈ 3x10^5 Msun, baryons 5x10^4 Msun, softening 370 pc.
- **Haloes**: Au11 and Au20 discarded as merging. Ten MW-like hosts, four of them with a GRASP (Au5, Au9, Au22, Au24).
- **Conventions**: same 7-9 kpc, |z| <= 2 kpc torus. Shrinking-sphere centre on DM in 2.5% steps. z-axis from the stellar angular momentum within 10 kpc. Dark-matter-only twins used. Boost uses each halo's own v_c plus the Schönrich peculiar velocity. Speed bins of 25 km/s.
- **Results**:
  - GRASP DM fraction in the torus: 0.6-33% over all hosts with a GRASP; 0.6-17% for MW-like hosts.
  - β_DM < β_star for stars and DM from the same progenitor.
  - The halo integrals are fitted well by a generalised Maxwellian.
- **Rotation**: no mean v_φ or rotation results [V: keyword search].
- **Relevance**: same group and same resolution level (level 4) as the Context study. Same frame and axis conventions as 2019.

**Later work on star-DM rotation** (not "tracer" papers in the original sense, but directly relevant):

- **ARTEMIS** (Poole-McKenzie et al. 2020, JCAP 11 (2020) 016, arXiv:2006.15159) [V]
  - 42 hosts. Solar radius scaled per host, R0 = 0.04 R200c, in a cylindrical shell 1 kpc wide and 1.5 kpc tall.
  - In the hydro runs the DM mean v_φ is "occasionally" positive.
  - 15 of 42 hosts have a local DM peak v_φ > 50 km/s. All dark discs co-rotate with the stellar disc. Prograde DM is essentially absent in the dark-matter-only twins.
  - In example halo G38, the DM peak v_φ is ≈75 km/s, about half that of the stellar disc.
  - Their Table 1 lists the peak v_φ of DM and of stars for every host. This is a cross-host dataset, but for all stars, not metal-poor stars, and no regression is reported.
- **Shpigel, Folsom, Lisanti, Necib et al. 2026** (TNG50, 98 hosts, ApJ 1003, 102, arXiv:2510.21914 v2) [S]
  - Region: cylindrical shell at 6-10 kpc, |z| <= 2 kpc.
  - Merger debris (DM and stars) "frequently corotates" with the stellar disc.
  - Per merger, the mean difference (stars minus DM) is -15 (+16/-34) km/s in v_φ and about 0 in v_r and v_θ.
  - Stars under-predict the DM dispersion by about 34 km/s.
  - DM from old mergers and non-luminous accretion is close to the SHM.
- **Zhang, Thoyas, Necib, Wetzel & Arora 2026** (FIRE-2, arXiv:2603.25783) [S]
  - Mergers can drive coherent co-rotation of both stars and DM.
  - In m12w, late prograde accretion spins up the dark halo.
  - Stars of lower-mass, early mergers trace DM best.
  - 40-80% of the local DM has no stellar counterpart.
- **Huang, Buckley, Read & Shih 2026** (arXiv:2607.12008; N-body Shop, VINTERGATAN-GM and FIRE-2) [S]
  - [Fe/H] < -2 stars have means negligibly different from the DM relative to the dispersion.
  - Typical DM v_φ is ~20 km/s.
  - FIRE m12m has a dark disc at v_φ ~ 150 km/s, and its metal-poor stars also rotate strongly.

---

## (f) Methodological differences: 2019 setup versus the Context setup

The direction notes are my assessment [I] unless a paper is cited.

> **Status note (added after the analysis).** The "Context study" column was written before the analysis was final. The open items are now settled (see `docs/METHODS.md`): hosts Au-1, 6, 7, 9, 12, 13, 14, 17, 18, 19, 21, 22, 23, 25, 26, 27, 30, of which Au-6, 21, 23 and 27 are among the 2019 six (item 5); eight mock Suns per galaxy (item 9); velocity zero from stars within 10 kpc, with inner-DM, Subfind and fixed-geometry alternatives (item 10); spin axis from stars within 10 kpc, with a 5 kpc alternative (item 11); V-band-luminosity weighting and wind particles removed (item 16); epochs at z = 0.06–0.79, not z = 0 (item 17); every result in both raw units and the 220/v_c convention, plus a partial correlation at fixed v_c (item 18). The replication of the 2019 tests (`scripts/02b_replicate_bozorgnia2019.py`) uses their torus, a DM shrinking-sphere velocity zero, host-bound stars and their [α/Fe] definition.

| # | Aspect | 2019 (v2) | Context study | Plausible effect |
|---|---|---|---|---|
| 1 | Hypothesis and statistic | Per-halo equality of full 1D distributions (two-sided KS at 95% CL), plus speed distributions, halo integrals and density slopes. | Cross-host linear regression of mean v_φ, with leave-one-host-out prediction error. | KS rejects any difference in location, width or shape. A regression of means can succeed even when every host fails KS: slope ≠ 1, intercepts and dispersion mismatches are invisible to it. **The results can coexist; there is no contradiction.** |
| 2 | Moment | No first moments. The failures are dominated by dispersion and tails (speed peaks, η tails). | First moment of v_φ only. | Means ignore the tail and dispersion mismatches that drove 2019's direct-detection conclusions. A good mean predictor does **not** imply a good η(v_min) predictor. |
| 3 | Number of hosts and design | 6 hosts, no cross-host analysis. | 17 hosts, leave-one-host-out. | 2019 could not have detected a cross-host relation. With 17 points, check that no single host has outsized leverage (e.g., a merging host). |
| 4 | Resolution | Level 3: m_DM ~4-5x10^4, m_b ~6x10^3 Msun, softening 184 pc. | Level 4: m_DM ~3-4x10^5, m_b ~5x10^4 Msun, softening ~370 pc. | About 8x fewer star particles per unit mass, so stellar means are noisier. Noise in the predictor *attenuates* an ordinary-least-squares slope toward 0, so the true slope may be somewhat above 0.65; consider a Deming or orthogonal-distance fit. The very-metal-poor tail and disc heating may also depend on resolution. **Direct check**: level-3 versions of the same six haloes are in the public release. |
| 5 | Host sample | Au6, 16, 21, 23, 24, 27 (Au24 has a GRASP, per the 2020 paper). | 17 hosts (identities to confirm). | Including merging or disturbed hosts (Au11 and Au20 were dropped in 2020; Au30 had a recent major merger) raises the variance of both quantities and can inflate the correlation. Report the overlap with the 2019 six. |
| 6 | Star volume | Torus 7-9 kpc with \|z\| <= 2 kpc (App. B: \|z\| up to ~12 kpc). | 4 kpc sphere around mock Suns, so R ~4-12 kpc and \|z\| <= 4 kpc. | Including higher \|z\| lowers the stellar mean v_φ (compare Fig. 9 with Fig. 3 [I]). Inner radii add bar and bulge-region stars. The net sign is unclear, and the slope scales inversely with any systematic change in the stellar means. |
| 7 | DM volume | Same torus: 1.2-1.6x10^5 DM particles at level 3. | 2.5 kpc ball, about 16% of the torus volume; roughly 2-3x10^3 particles at level 4 by my estimate. | More shot noise and more sensitivity to local streams and subhaloes. Noise in the response does not bias the slope but raises the leave-one-host-out RMS. |
| 8 | Matched vs unmatched volumes | v2: identical volumes for stars and DM (App. B and Eris used mismatched volumes). | Stars 4 kpc, DM 2.5 kpc. | If v_φ gradients in R or \|z\| differ between stars and DM, the mismatch produces offsets that the intercept or slope can absorb. Test with matched volumes. |
| 9 | Azimuthal sampling | Full 360-degree ring, so bulk-frame offsets cancel in the mean v_φ. | Mock Suns at R = 8 kpc (how many azimuths?). | At a single azimuth, a frame-velocity offset ΔV projects identically (ΔV·φ̂) onto stars and DM. That adds correlated scatter along a 1:1 line, which can inflate the correlation and pull the slope toward 1. Bars, spiral arms and streams also vary with azimuth. Average over many azimuths, or compare with the full torus. |
| 10 | Velocity origin | DM shrinking sphere (5% steps down to 1000 particles); the 2020 paper uses 2.5% steps. | Unknown (SUBFIND potential minimum or group velocity?). | Same as item 9. A few km/s matters only at fixed azimuth. |
| 11 | Disc axis | Stellar angular momentum within 10 kpc (same in 2020). | Unknown. | A tilt reduces both v_φ by cos(tilt). If metal-poor stars rotate about a different axis than the disc (common for accreted debris), the axis choice changes the stellar mean more than the DM mean. |
| 12 | Metallicity cut | KS only for [Fe/H] < -2 and < -3, with or without α > 0.2. [Fe/H] < -1 appears only in figures. | [Fe/H] < -1, and apparently no α cut. | [Fe/H] < -1 without an α cut admits in-situ, thick-disc-like metal-poor stars. Auriga has many low-α stars at -3 < [Fe/H] < -1 (Sec. 3), and Figs. 3 and 7 show disc-like bumps near +200 km/s. This **raises the stellar mean v_φ, lowering the DM/star slope**, and lets the correlation partly reflect disc properties. Also check the solar normalisation of [Fe/H]: 2019 used Asplund et al. 2009 with A_Fe = 7.50. |
| 13 | α and age cuts | α > 0.2 in the main analysis; age cuts of T < 1 and < 3 Gyr. | None, apparently. | An α cut favours early-formed and accreted stars and lowers in-situ contamination. Expect a higher slope and fewer stars with it. A useful robustness test. |
| 14 | Origin split | None: total DM and all metal-poor stars. | None, apparently. | The tracer papers predict correspondence only between accreted stars and luminous-merger DM. If a fraction f of local DM co-rotates with the stars and the rest is not rotating, the total-DM slope is about f below 1. The 2019 footnote 3 points the same way. The level-4 release includes accreted-particle lists (the release paper says these are not provided for level 3 [S]), so the comment's by-origin test is feasible. |
| 15 | Satellite and subhalo membership | Stars bound to the host only; all DM, including subhaloes. | Unknown. | Subhalo DM in a 2.5 kpc ball can create outliers in the DM mean. Satellite stars are rare at 8 kpc. |
| 16 | Weighting | Number-weighted histograms, presumably [NS]. | "Mean": number- or mass-weighted? | Small effect, except that Auriga stores wind particles alongside star particles (formation time <= 0). They must be excluded. This is a general Auriga data caveat, not discussed in the 2019 paper. |
| 17 | Snapshot | Presumably z = 0 [NS]. | Presumably z = 0. | None if both are at z = 0. Transients (Fig. 2 text) affect both studies alike. |
| 18 | Rescaling | None. | None, apparently. | A cross-host correlation of means can partly come from a common cause: deeper potentials and larger v_c mean faster rotation for both stars and DM. Check the partial correlation at fixed v_c(8 kpc), or regress v_φ/v_c. ARTEMIS scaled R0 with R200. |
| 19 | Detector-frame boost | Halo integrals boosted; parameters not stated. | Galactic-frame means. | Irrelevant to Galactic-frame means. For direct detection, a DM mean v_φ shifts the Sun's relative velocity, and that shift is the quantity to propagate into η(v_min). |
| 20 | Paper version | v2 main region is \|z\| <= 2 kpc. | -- | Citations of v1's Table 1 actually describe the App. B setup (stars up to \|z\| ~ 12 kpc). |

**A consistency check worth running:** compute the mean v_φ of the DM and of [Fe/H] < -1 stars for the six level-3 haloes in the 2019 torus, then see whether they fall on the level-4 regression.

---

## (g) References and the URLs actually read

1. **Bozorgnia N., Fattahi A., Cerdeño D. G., Frenk C. S., Gómez F. A., Grand R. J. J., Marinacci F., Pakmor R.**, "On the correlation between the local dark matter and stellar velocities". arXiv:1811.11763 (v1 28 Nov 2018; v2 11 Jun 2019). JCAP 06 (2019) 045, doi:10.1088/1475-7516/2019/06/045. INSPIRE record 1705837, 20 citing records as of 2026-12-12.
   - Read: https://arxiv.org/abs/1811.11763v2 ; https://arxiv.org/pdf/1811.11763v2 (full text; figure pages rendered) ; https://arxiv.org/pdf/1811.11763v1 (full text).
2. **Lisanti M., Necib L.**, "Comment on the paper 'On the correlation between the local dark matter and stellar velocities'". arXiv:1812.04114 (v1 10 Dec 2018); no journal reference. INSPIRE record 1708545, 2 citing records.
   - Read: https://arxiv.org/abs/1812.04114 ; https://arxiv.org/pdf/1812.04114v1
3. **Herzog-Arbeitman J., Lisanti M., Madau P., Necib L.**, "Empirical Determination of Dark Matter Velocities using Metal-Poor Stars". arXiv:1704.04499 (v2). PRL 120, 041102 (2018), doi:10.1103/PhysRevLett.120.041102.
   - Read: https://arxiv.org/abs/1704.04499 ; https://arxiv.org/pdf/1704.04499
4. **Herzog-Arbeitman J., Lisanti M., Necib L.**, "The Metal-Poor Stellar Halo in RAVE-TGAS and its Implications for the Velocity Distribution of Dark Matter". arXiv:1708.03635 (v2). JCAP 04 (2018) 052, doi:10.1088/1475-7516/2018/04/052.
   - Read: https://arxiv.org/abs/1708.03635 ; https://arxiv.org/pdf/1708.03635
5. **Necib L., Lisanti M., Garrison-Kimmel S., Wetzel A., Sanderson R., Hopkins P. F., Faucher-Giguère C.-A., Kereš D.**, "Under the Firelight: Stellar Tracers of the Local Dark Matter Velocity Distribution in the Milky Way". arXiv:1810.12301 (v1, the only arXiv version). ApJ 883, 27 (2019), doi:10.3847/1538-4357/ab3afc. The ApJ version was not read.
   - Read: https://arxiv.org/abs/1810.12301 ; https://arxiv.org/pdf/1810.12301
6. **Necib L., Lisanti M., Belokurov V.**, "Inferred Evidence for Dark Matter Kinematic Substructure with SDSS-Gaia" (v1 title: "Dark Matter in Disequilibrium: The Local Velocity Distribution from SDSS-Gaia"). arXiv:1807.02519 (v2). ApJ 874, 3 (2019), doi:10.3847/1538-4357/ab095b.
   - Read: https://arxiv.org/abs/1807.02519 ; https://arxiv.org/pdf/1807.02519
7. **Bozorgnia N., Fattahi A., Frenk C. S., Cheek A., Cerdeño D. G., Gómez F. A., Grand R. J. J., Marinacci F.**, "The dark matter component of the Gaia radially anisotropic substructure". arXiv:1910.07536 (v2). JCAP 07 (2020) 036, doi:10.1088/1475-7516/2020/07/036.
   - Read: https://arxiv.org/abs/1910.07536 ; https://arxiv.org/pdf/1910.07536
8. **Poole-McKenzie R., Font A. S., Boxer B., McCarthy I. G., Burdin S., Stafford S. G., Brown S. T.**, "Informing dark matter direct detection limits with the ARTEMIS simulations". arXiv:2006.15159 (v2). JCAP 11 (2020) 016, doi:10.1088/1475-7516/2020/11/016.
   - Read: https://arxiv.org/abs/2006.15159 ; https://arxiv.org/pdf/2006.15159v2
9. **Shpigel T., Folsom D., Lisanti M., Necib L., Vogelsberger M., Hernquist L.**, "How to Build an Empirical Speed Distribution for Dark Matter in the Solar Neighborhood". arXiv:2510.21914 (v2). ApJ 1003, 102 (2026), doi:10.3847/1538-4357/ae60fd. [S]
   - Read: https://arxiv.org/abs/2510.21914 ; https://arxiv.org/html/2510.21914v2
10. **Zhang X., Thoyas A., Necib L., Wetzel A., Arora A.**, "Set the Night on FIRE: Building an Empirical Local Dark Matter Velocity Distribution". arXiv:2603.25783 (v1; to be submitted to ApJ). [S]
    - Read: https://arxiv.org/abs/2603.25783 ; https://arxiv.org/html/2603.25783
11. **Huang S. C.-T., Buckley M. R., Read J. I., Shih D.**, "A Universal Distribution of Dark Matter in Milky Way-like galaxies and How to Infer It". arXiv:2607.12008 (v1). [S]
    - Read: https://arxiv.org/abs/2607.12008 ; https://arxiv.org/html/2607.12008
12. **Grand R. J. J., Fragkoudi F., Gómez F. A., Jenkins A., Marinacci F., Pakmor R., Springel V.**, "Overview and public data release of the augmented Auriga Project". arXiv:2401.08750 (v3). MNRAS 2024; volume and page not verified. [S]
    - Read: https://arxiv.org/abs/2401.08750 ; https://arxiv.org/html/2401.08750v3
    - Gives level 4 as m_DM 4x10^5, m_b 5x10^4 Msun; level 3 (haloes 6, 16, 21, 23, 24, 27) as m_DM 5x10^4, m_b 6x10^3 Msun.
13. **Zhu H., Shen J.**, "The merger mass ratio shapes the local radial velocity distributions of accreted stars and dark matter". arXiv:2612.02341 (v1, 1 Dec 2026). Abstract only.
    - Read: https://arxiv.org/abs/2612.02341
14. **INSPIRE citation queries**:
    - https://inspirehep.net/api/literature?q=refersto%3Arecid%3A1705837
    - https://inspirehep.net/api/literature?q=refersto%3Arecid%3A1708545

**Cited but not read**:
- Grand et al. 2017, MNRAS 467, 179 (arXiv:1610.01159).
- Gómez et al. 2017, MNRAS 472, 3722 (arXiv:1704.08261).
- Guedes et al. 2011, ApJ 742, 76.
- arXiv:2007.13750 (PRD 102, 083010), which cites the comment.
- The Eris dark-disc reference behind the "~9%" figure.

**Not verifiable from the primary text**:
- The 2019 snapshot redshift.
- The 2019 boost parameters for the halo integrals.
- The histogram bin width.
- Whether the KS tests were binned or unbinned.
- Number versus mass weighting.
- The method used to remove disc stars in the Sec. 4 robustness check.
