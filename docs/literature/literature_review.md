# Literature review: can local metal-poor stellar kinematics predict the local dark-matter mean azimuthal velocity?

Compiled 12 December 2026 for the study that uses 17 public Auriga level-4 haloes, mock Suns at R = 8 kpc, metal-poor stars within 4 kpc with idealised Gaussian errors, and a leave-one-host-out (LOHO) linear calibration with slope ≈ 0.64.

> **Status note (added after the analysis was complete).** This review was written while the analysis was in progress, and the project numbers it quotes are superseded: the final leave-one-galaxy-out RMS is 14.3 km/s, against 22.8 km/s (21.1 with ridge regression) from metal-intermediate stars observed the same way, 25.5 km/s from disc observables and 28.2 km/s with no stellar information (README and `results/summary.json`). Statements that something "does not appear to be published" (§2 ii) are limited to the searches documented in §0 and in the caveats of §2; the adjacent studies A13 (Shpigel+2025), A16 (Huang+2026), B12 (Folsom+2026) and B13 (Batrakov+2026) already relate stellar and dark-matter rotation, so the claim here is narrower: a *local*, noisy, cross-galaxy calibration with held-out-galaxy validation.

BibTeX keys in square brackets match `references.bib` in this folder. Keys of the form `Name:YYYYabc` are INSPIRE texkeys read from the INSPIRE API. All other keys are `FirstauthorYYYYword` and are local keys. Bozorgnia et al. 2019 and the Lisanti and Necib comment are covered only briefly here; see `bozorgnia2019_deep_read.md` in this folder for the separate deep read.

---

## 0. How this review was built and verified

- **Verification standard.** Every entry in Section 1 was checked against its arXiv abstract page (title, authors, dates, comments, related DOI) on 12 Dec 2026. Journal references come from the arXiv page, the INSPIRE literature API, or the Crossref works API, whichever gave the published volume and page. Where they disagree or where only one source lists a reference, this is noted.
- **Full-text reading.** Beyond abstracts, the arXiv or ar5iv HTML full text was read for the papers whose details matter most: Huang+2026, Batrakov+2026, Folsom+2026, Folsom+2025, Shpigel+2025, Bozorgnia+2016, +2019 and +2020, Necib+2019 (FIRE), Herzog-Arbeitman+2018a and b, Necib, Lisanti and Belokurov 2019, Poole-McKenzie+2020, Staudt+2024, Carollo+2010 and Deason+2019. For long pages only about the first 100k characters were read; where a statement relies on that partial reading, it is flagged.
- **Figures.** Four small figure images (under 0.5 MB each) were viewed from arXiv HTML to confirm axis labels and units: Folsom+2025 Fig. 2, Shpigel+2025 Figs. 1b and 5, and Batrakov+2026 Fig. 4a. The ar5iv image for Bozorgnia+2019 was unavailable, so its conventions come from the figure captions. Nothing is reproduced here.
- **Search coverage.**
  - INSPIRE citation trees of Bozorgnia+2019 (20 citing records), Necib+2019 FIRE (100), Herzog-Arbeitman+2018a (74), and Folsom+2025, Shpigel+2025 and Folsom+2026 combined (26).
  - arXiv API keyword queries on combinations of metal-poor, dark matter, velocity, direct detection, stellar halo, corotation and simulation names.
  - About 25 web searches, and one Semantic Scholar citation query (Dillamore+2023).
  - Pure astro-ph papers are unevenly indexed in INSPIRE, so a relevant paper that cites none of these anchors could have been missed (see Section 2).

---

## 1. Annotated bibliography

Each entry gives the authors, year, title, arXiv ID, journal reference, the data or simulations used, and the claims most relevant to our question. That means anything about stellar versus DM mean rotation, a slope or correlation between them, or whether full distributions match.

### (a) Stars as tracers of the local dark-matter velocity distribution

**A1. Herzog-Arbeitman, Lisanti, Madau & Necib (2018a). Empirical Determination of Dark Matter Velocities using Metal-Poor Stars.** arXiv:1704.04499; Phys. Rev. Lett. 120, 041102 (2018). [Herzog-Arbeitman:2017fte]
- *Data/simulations:* Eris hydrodynamic zoom (one Milky Way analogue); SDSS halo stars within 4 kpc of the Sun.
- *Comparison region:* solar shell |r − 8 kpc| < 2 kpc, with DM restricted to |z| ≤ 2 kpc.
- *Tracer result:* In Eris, stars with [Fe/H] < −3 and [α/Fe] > 0.2 trace the local virialised DM in the radial and vertical components; KS p-values are about 0.9 and 0.1.
- *Azimuthal component:* Both DM and halo stars are skewed prograde, but agreement is weaker. Eris hosts a dark disc of about 9% of local DM.
- *Milky Way application:* The authors simply assume that stellar and DM v_phi distributions match.
- *Relevance:* This is the origin of the idea. It has one host and no cross-host test of mean rotation. The empirical SDSS speed distributions peak near 160–180 km/s.

**A2. Herzog-Arbeitman, Lisanti & Necib (2018b). The Metal-Poor Stellar Halo in RAVE-TGAS and its Implications for the Velocity Distribution of Dark Matter.** arXiv:1708.03635; JCAP 04 (2018) 052. [Herzog-Arbeitman:2017zbm]
- *Data:* RAVE spectroscopy with TGAS astrometry. The samples are 141 stars with [Fe/H] < −1.5 and 69 with [Fe/H] < −1.8, at |z| > 1.5 kpc and heliocentric distances of about 2–7 kpc.
- *Method:* A Gaussian mixture separates the halo from outliers.
- *Halo means (their Table 2):* consistent with zero. mu_phi = +1.5 (+5.2/−3.8) km/s for [Fe/H] < −1.5 and 0.0 (+3.6/−4.5) km/s for [Fe/H] < −1.8, with sigma_phi ≈ 100 km/s.
- *Direct-detection result:* The SHM is about 6σ discrepant with this empirical distribution, mainly through anisotropy.
- *Relevance:* This is a Milky Way benchmark showing that the metal-poor halo has almost no net rotation at high |z|.

**A3. Necib, Lisanti & Belokurov (2019). Inferred Evidence for Dark Matter Kinematic Substructure with SDSS–Gaia** (v1 title: "Dark Matter in Disequilibrium: The Local Velocity Distribution from SDSS-Gaia"). arXiv:1807.02519; ApJ 874, 3 (2019) (Crossref). [Necib:2018iwb]
- *Data:* SDSS–Gaia DR2 accreted stars at 7.5 < r < 10 kpc and |z| > 2.5 kpc.
- *Method:* a mixture of disc, isotropic halo and radially anisotropic substructure (GSE debris).
- *Rotation at 7.5–8.5 kpc:*
  - Isotropic halo (median [Fe/H] ≈ −1.8): mu_phi = 24.9 (+4.6/−5.6) km/s.
  - Substructure (median [Fe/H] ≈ −1.4): mu_phi = 27.9 (+2.8/−2.9) km/s.
  - Substructure makes up about 60% of non-disc stars.
- *DM inference:* DM is assumed to follow the stars, so a large fraction of local DM would sit in "debris flow".
- *Relevance:* This gives a second Milky Way value, a metal-poor <v_phi> of about +25 km/s well off the plane. It shows how much the measured mean depends on selection when compared with A2.

**A4. Necib, Lisanti, Garrison-Kimmel, Wetzel, Sanderson, Hopkins, Faucher-Giguère & Kereš (2019). Under the Firelight: Stellar Tracers of the Local Dark Matter Velocity Distribution in the Milky Way.** arXiv:1810.12301; ApJ 883, 27 (2019) (Crossref). [Necib:2018igl]
- *Simulations:* FIRE-2 Latte m12i and m12f. The solar circle is |r − 8| < 2 kpc, |z| ≤ 1.5 kpc.
- *Classification:* Accreted DM is split into "relaxed" (z_acc ≳ 3), debris flow and streams.
- *Tracer quality:*
  - Stars with [Fe/H] ≲ −2, and better [Fe/H] < −3, trace the relaxed DM speed and component distributions to within roughly 0.5–17% per bin, with larger tail deviations.
  - Debris flow is traced to within about 15%.
  - Streams are traced poorly.
- *Reconstruction:* The local DM distribution is rebuilt by weighting each merger's stars by its DM-to-stellar mass ratio. Applied to the Milky Way, this gives a debris-flow fraction of 42 (+26/−22)%.
- *Relevance:* The paper does not compare mean v_phi between DM and metal-poor stars. It is a two-host demonstration and motivates decomposition by merger.

**A5. Bozorgnia, Fattahi, Cerdeño, Frenk, Gómez, Grand, Marinacci & Pakmor (2019). On the correlation between the local dark matter and stellar velocities.** arXiv:1811.11763; JCAP 06 (2019) 045. [Bozorgnia:2018pfa]
- *Simulations:* Auriga (6 haloes: Au6, Au16, Au21, Au23, Au24, Au27). The region is 7 ≤ rho ≤ 9 kpc, |z| ≤ 2 kpc.
- *Findings:*
  - There is no correlation between the velocity distributions of old stars and of DM.
  - Metallicity cuts ([Fe/H] < −1, −2 or −3, each with [α/Fe] > 0.2) do not produce strong correlations.
  - The DM peak speed always exceeds the metal-poor stellar peak speed. This is consistent with stellar density profiles that are 32–54% steeper than DM (slopes about 2.4–3.0 against 1.7–2.0).
  - A few extremely metal-poor samples agree with DM, but the statistics are poor.
- *Relevance:* This is the key Auriga negative result for full distributions. It contains no host-level regression of mean v_phi. See the separate deep read.

**A6. Lisanti & Necib (2018). Comment on the paper "On the correlation between the local dark matter and stellar velocities".** arXiv:1812.04114 (one-page comment; no journal reference). [Lisanti:2018rcw]
- The authors argue that A5 misstates their claims. Their claims concern accreted, relaxed components and specific metallicity regimes, not all old stars.
- This is covered in the separate deep read.

**A7. Evans, O'Hare & McCabe (2019). SHM++: A Refinement of the Standard Halo Model for Dark Matter Searches in Light of the Gaia Sausage** (published title: "Refinement of the standard halo model for dark matter searches in light of the Gaia Sausage"). arXiv:1810.11468; Phys. Rev. D 99, 023012 (2019) (INSPIRE). [Evans:2018bqy]
- *Model:* an analytic SHM plus a radially anisotropic "Sausage" component, with five parameters: circular speed, escape speed, local density, anisotropy and the Sausage density fraction.
- *Effect:* Changes to non-directional WIMP and axion signals are modest; directional signals change most.
- *Relevance:* SHM++ is a non-rotating benchmark. A stars-calibrated mean-v_phi shift would extend it.

**A8. O'Hare, Evans, McCabe, Myeong & Belokurov (2020). Dark Shards: velocity substructure from Gaia and direct searches for dark matter.** arXiv:1909.04684; Phys. Rev. D 101, 023006 (2020). [OHare:2019qxc]
- *Substructure:* Gaia action-space and metallicity clusters ("Shards") are given assumed DM counterparts. These include the retrograde stream S1 (about 550 km/s Earth-frame) and the prograde, polar S2.
- *Effect:* S2 shifts the annual-modulation peak day and adds non-sinusoidal distortions and directional features.
- *Relevance:* This shows how prograde or retrograde DM components change modulation phase. It assumes stars and DM share kinematics.

**A9. Bozorgnia, Fattahi, Frenk, Cheek, Cerdeño, Gómez, Grand & Marinacci (2020). The dark matter component of the Gaia radially anisotropic substructure.** arXiv:1910.07536; JCAP 07 (2020) 036. [Bozorgnia:2019mjk]
- *Sample:* Auriga, 10 MW-like haloes, of which 4 (Au5, Au9, Au22, Au24) host a GSE-like population. The torus is 7–9 kpc, |z| ≤ 2 kpc.
- *DM fraction and anisotropy:*
  - The GSE-like DM makes up 0.6–17% of local DM.
  - Its anisotropy (β = 0.48–0.82) is always lower than that of the stars from the same progenitor.
  - The DM fraction anticorrelates with anisotropy.
- *Relevance:* Even within one progenitor, DM is kinematically hotter and less radial than its stars. This supports a damped (slope < 1) stellar-to-DM mapping and dispersion "boosts". The paper contains no v_phi analysis.

**A10. Buckley, Mohlabeng & Murphy (2019). Direct Detection Anomalies in light of Gaia Data.** arXiv:1905.05189; Phys. Rev. D 100, 055039 (2019). [Buckley:2019skk]
- A Gaia-inferred fast retrograde stream reshapes recoil spectra and raises annual modulation, which improves the DAMA fit, but null results (especially XENON1T) still exclude it.
- *Relevance:* This is phenomenology of a non-isotropic, rotating DM component.

**A11. Buch, Fan & Leung (2020). Implications of the Gaia Sausage for Dark Matter Nuclear Interactions.** arXiv:1910.06356; Phys. Rev. D 101, 063026 (2020). [Buch:2019aiw]
- A Sausage-informed DM velocity distribution changes event counts and spectral shapes, and complicates model reconstruction near 10 GeV.
- *Relevance:* It shows the phenomenological stakes of an empirical velocity distribution.

**A12. Zhu, Guo, Shen, Liu, Liu, Xue, Zhang & Mao (2024). Deciphering the Kinematic Substructure of Local Dark Matter with LAMOST K Giants.** arXiv:2404.19655; ApJ 974, 167 (2024). [Zhu:2024sve]
- *Data:* LAMOST DR8 K giants with Gaia DR3.
- *Decomposition:* A Gaussian mixture splits the sample into disc, GSE-like substructure (about 85% of local non-disc stars) and an isotropic halo.
- *DM inference:* Using metallicity–stellar-mass and stellar-mass–halo-mass relations, about 25 (+24/−15)% of local DM sits in the substructure. The heliocentric DM distribution is slower and more peaked than the SHM.
- *Relevance:* This is an empirical star-to-DM mapping with mass weighting. Its abstract gives no DM rotation value.

**A13. Shpigel, Folsom, Lisanti, Necib, Vogelsberger & Hernquist (2025; ApJ 2026). How to Build an Empirical Speed Distribution for Dark Matter in the Solar Neighborhood.** arXiv:2510.21914; ApJ 1003, 102 (2026). [Shpigel:2025ulk]
- *Sample and region:* TNG50, 98 MW analogues. The region is 6 ≤ r ≤ 10 kpc, |z| ≤ 2 kpc.
- *Untraceable DM:* DM from old mergers and dark accretion is modelled as a non-rotating Maxwell–Boltzmann with v_0 = sqrt(GM(<R_sun)/R_sun).
- *Traceable DM:* DM from recent massive ("traceable") mergers is traced by the debris stars after a dispersion boost, Δσ = 34 (+10/−11) km/s, or 43 km/s for GSE-like mergers.
- *Star–DM comparison per merger (Fig. 5):*
  - Mean offset (stars minus DM) is −1 (+5/−3), −15 (+16/−34) and 0 (+4/−6) km/s in v_r, v_phi and v_theta.
  - Debris frequently co-rotates with the disc.
- *Validation:* Agreement is measured by Earth-mover's distance across hosts. In the part of the text read, no held-out validation was found; the boost and weight parameters come from the same 98 hosts.
- *Relevance:* This is the closest population-level stellar-to-DM method. However, the dominant untraceable DM is treated as non-rotating, which B12 (and C14) show is generally not the case. That is exactly the gap a stellar <v_phi> predictor could fill. The data products are on GitHub.

**A14. Zhang, Thoyas, Necib, Wetzel & Arora (2026). Set the Night on FIRE: Building an Empirical Local Dark Matter Velocity Distribution.** arXiv:2603.25783 (to be submitted to ApJ). [Zhang:2026qnl]
- *Simulations:* FIRE-2 MW-like hosts.
- *Traceable DM:* Stellar and DM distributions correlate strongly for DM with stellar counterparts, most tightly for low-mass, early mergers.
- *Untraceable DM:* This is the majority of DM. It is fitted with component-wise generalised Gaussians.
- *Reconstruction:* The full reconstruction captures co-rotation of accreted material with the disc. Uncertainty is dominated by the stellar-mass–halo-mass relation.
- *Relevance:* This is the first empirical framework that explicitly carries co-rotation. It is FIRE-only, with few hosts.

**A15. Zhang, Herrera, Thoyas & Necib (2026). Simulation-Informed High-Velocity Dark Matter in the Effective Theory of Direct Detection.** arXiv:2610.28731 (no journal reference). [Zhang:2026hmg]
- *Method:* The empirical method (A14) is applied to Gaia and combined with a FIRE-2 LMC analogue. No local DM is found above about 900 km/s.
- *Comparisons:* The result is compared with the SHM and with Auriga Au-25.
- *Application:* It is propagated through all NR-EFT operators. The inelastic splitting inferred for the LZ 248 keV event moves by up to about 130 keV.
- *Relevance:* This is a downstream direct-detection use of stars-based reconstructions.

**A16. Huang, Buckley, Read & Shih (2026). A Universal Distribution of Dark Matter in Milky Way-like galaxies and How to Infer It.** arXiv:2607.12008 (no journal reference). [Huang:2026hdx]
- *Sample:* 8 hosts from three suites: N-body Shop h239 and h277; VINTERGATAN-GM halo685 and two variants; FIRE-2 m12i, m12f and m12m.
- *Universality:* After virial rescaling and standardisation of each phase-space coordinate by its mean and dispersion, the DM distribution is nearly universal.
- *Stellar proxy:* Using [Fe/H] < −2 star moments in place of DM moments works almost as well. Mean offsets are negligible relative to dispersions, and dispersion ratios agree to about 5–8%.
- *Validation:* one-vs-rest (effectively leave-one-halo-out) LightGBM classifier tests, plus a normalising flow trained on halo subsets. Accuracy is about 10%.
- *Failure case:* m12m fails. It has a co-rotating accreted dark disc with v_phi ≈ 150 km/s, against about 20 km/s elsewhere, and neither standardisation captures the offset.
- *Relevance:* This is the closest in spirit to our study (metal-poor stellar moments to DM). But it implicitly sets DM mean equal to stellar mean (slope 1).
  - Its accuracy figures are mainly fractional errors on speed moments (about 4–8%). A roughly 25% rotation-related failure is quoted for m12m; the paper is internally inconsistent on whether that figure refers to v_phi or to the speed dispersion (about 16% in its table).
  - It reports no regression and no host-level v_phi prediction error in km/s.
  - The Gaia application is deferred to future work.

**A17. Genina, Deason & Frenk (2023). On the Edge: the relation between stellar and dark matter haloes of Milky Way-mass galaxies.** arXiv:2208.02266; MNRAS 520, 3767 (2023) (INSPIRE). [Genina:2022alg]
- *Assembly (APOSTLE):* The stellar halo comes from a few massive dwarfs. The DM halo comes mostly from unresolved small subhaloes and smooth accretion.
- *Shared material:* The massive dwarfs also supply a significant share of DM, with shared kinematics.
- *Relevance:* This gives a physical reason why DM rotation should follow stellar-halo rotation only partially, as a diluted response with slope < 1.

### (b) Dark-matter halo rotation, spin and alignment; dark discs

**B1. Read, Lake, Agertz & Debattista (2008). Thin, thick and dark discs in ΛCDM.** arXiv:0803.2714; MNRAS 389, 1041 (2008). [Read:2008fh]
- *Mechanism:* About a third of z > 1 mergers occur at less than 20° to the disc. They make thick-disc stars and a co-rotating DM disc of 0.25–1 times the halo density at the Sun.
- *Relevance:* This is the origin of the idea that accreted stars and DM can share disc-like rotation.

**B2. Bruch, Read, Baudis & Lake (2009). Detecting the Milky Way's Dark Disk.** arXiv:0804.2896; ApJ 696, 920 (2009). [Bruch:2008rx]
- *Rates:* A dark disc with stellar-like kinematics raises low-energy rates by up to 3 times (5–20 keV, m > 50 GeV).
- *Modulation:* It boosts annual modulation and shifts its phase by about 3 weeks.
- *Relevance:* This is the direct link from DM co-rotation to annual-modulation phase.

**B3. Read, Mayer, Brooks, Governato & Lake (2009). A dark matter disc in three cosmological simulations of Milky Way mass galaxies.** arXiv:0902.0009; MNRAS 397, 44 (2009). [Read:2009iv]
- *Simulations:* three hydrodynamic cosmological runs.
- *Result:* The accreted dark disc is 0.25–1.5 times the non-rotating halo density at the Sun. It is an equilibrium structure whose low lag enhances annual modulation.

**B4. Purcell, Bullock & Kaplinghat (2009). The Dark Disk of the Milky Way.** arXiv:0906.5348; ApJ 703, 2275 (2009). [Purcell:2009yp]
- *Constraint:* Accretion simulations bracketed by the Milky Way thick disc imply a dark disc of 20% or less of the local halo density, because the Milky Way's merger history is quiet.
- *Kinematics:* The co-rotating fraction (lag < 50 km/s) rises by 30% or less.
- *Relevance:* A quiet history implies weak DM co-rotation.

**B5. Ling, Nezri, Athanassoula & Teyssier (2010). Dark Matter Direct Detection Signals inferred from a Cosmological N-body Simulation with Baryons.** arXiv:0909.2028; JCAP 02 (2010) 012. [Ling:2009eh]
- *Result:* A cosmological hydrodynamic MW halo hosts a co-rotating dark disc of about 25% of the local DM density. Its velocities are strongly non-Maxwellian, with a sharper high-speed cut.

**B6. McCarthy, Font, Crain, Deason, Schaye & Theuns (2012). Global structure and kinematics of stellar haloes in cosmological hydrodynamic simulations.** arXiv:1111.1747; MNRAS 420, 2245 (2012). [McCarthy:2011vq]
- *Result (GIMIC):* The in-situ spheroid inside about 30 kpc rotates prograde with the disc; the accreted component does not.
- *Relevance:* A metal-poor sample contaminated by in-situ halo stars will rotate faster than the accreted material and DM. This is one mechanism for slope < 1.

**B7. Pillepich, Kuhlen, Guedes & Madau (2014). The Distribution of Dark Matter in the Milky Way's Disk.** arXiv:1308.1703; ApJ 784, 161 (2014). [Pillepich2014distribution] (INSPIRE lists this record under the texkey Kuhlen:2013tra; a local key is used to avoid confusion with the arXiv author order.)
- *Comparison:* Eris against ErisDark.
- *Density:* Baryons raise local DM density by about 30%, through contraction and through satellite disruption that gives DM net angular momentum.
- *Rotation:* The co-rotating dark disc is only about 9% of local DM, reflecting Eris's quiet history. Effects on rates and modulation are modest.

**B8. Schaller, Frenk, Fattahi, Navarro, Oman & Sawala (2016). The low abundance and insignificance of dark discs in simulated Milky Way galaxies.** arXiv:1605.02770; MNRAS 461, L56 (2016). [Schaller:2016uot]
- *Result:* In APOSTLE, a detectable dark disc appears in 1 of 24 hosts, from a late LMC-mass grazing merger. Even there, density rises about 35% and the tail changes by less than 1%.

**B9. Gómez, Grand, Monachesi, White, Bustamante, Marinacci, Pakmor, Simpson, Springel & Frenk (2017). Lessons from the Auriga discs: the hunt for the Milky Way's ex-situ disc is not yet over.** arXiv:1704.08261; MNRAS 472, 3722 (2017) (INSPIRE). [Gomez:2017yzr]
- *Ex-situ discs:* About a third of Auriga hosts have a significant ex-situ stellar disc, mostly from single massive satellites (over 6×10^10 Msun) at inclinations up to 85°.
- *Rotating DM:* Three examples also show a strongly rotating DM component.
- *Relevance:* In Auriga, accreted discs with co-rotating DM occur in a subset of hosts. These are natural outliers for a stellar-to-DM rotation relation.

**B10. Obreja, Buck & Macciò (2022). A first estimate of the Milky Way dark matter halo spin.** arXiv:2110.11490; A&A 657, A15 (2022); erratum A&A 678, C4 (2023) (INSPIRE). [Obreja:2022rod]
- *Relation (NIHAO):* log J_halo = α + β log J_z,component. The tightest version uses the stellar halo, with β = 0.46 ± 0.04.
- *Milky Way:* λ_MW = 0.061 (+0.022/−0.016) for a contracted NFW halo.
- *Relevance:* This is a global, angular-momentum analogue of our calibration, with a sub-linear slope in log space.

**B11. Dillamore, Belokurov, Evans & Font (2023). A correlation between accreted stellar kinematics and dark matter halo spin in the ARTEMIS simulations.** arXiv:2211.01378; MNRAS 519, L87 (2023; online 2022) (Crossref). [Dillamore2023correlation]
- *Result:* Hosts with GSE-like radially anisotropic accreted stars have lower DM spin; the median λ′ is about 1.7 times lower.
- *Interpretation:* High-spin hosts had about 10^10 Msun mergers that left no GSE-like feature.
- *Relevance:* Accreted-star kinematics carry information on DM rotation, and a GSE-dominated Milky Way may have a low-spin halo.

**B12. Folsom, Blanco, Lisanti & Vogelsberger (2026). Ubiquitous Corotation of Dark Matter Halos: Implications for Direct Detection.** arXiv:2608.00161 (no journal reference). [Folsom:2026dqs]
- *Sample and region:* TNG50, 98 hosts. The solar annulus is |R − 8.3| < 1 kpc, |z| < 1 kpc, after the scaling in B/C12.
- *Rotation:*
  - The median DM azimuthal velocity v̄_phi is nonzero and co-rotating, with a median across hosts of 31 km/s.
  - The 16th–84th percentile range is about 6–70 km/s; the abstract says 6 and the text implies about 7.
  - 91% of hosts are prograde. The DM angular momentum is offset from the disc axis by a median of about 5° (16th–84th percentile about 1°–34°).
- *Direct detection:*
  - Co-rotation suppresses rates for m below about 50 GeV.
  - The 21% spread in limits at peak sensitivity falls to about 7% if v̄_phi is known.
- *What it does not do:* The paper does not correlate v̄_phi with any stellar observable.
- *Relevance:* This is the strongest motivation for our study. It supplies a TNG50 "no-information" spread to compare with our Auriga 28 km/s baseline.

**B13. Batrakov, Deason, Fragkoudi, Tomlinson, Fattahi & Belokurov (2026). Slow stellar halo rotation as a signature of disc flips and GES-like mergers.** arXiv:2609.01208; MNRAS 552, stag1668 (2026) (Crossref). [Batrakov2026slow]
- *Sample:* Auriga, 25 hosts, z = 0–2.5.
- *Definitions:* Mean v_phi of accreted stars and of DM, both within r < 100 kpc.
- *Rotation relation:* DM = k·stars + b with k = 0.278 ± 0.078, b = −4.6 ± 3.9 km/s, Pearson r = 0.64 (p = 0.001).
  - In the DM frame, k = 0.19 ± 0.07.
  - The anisotropy relation is tighter (k = 0.24, r = 0.8).
- *Other findings:* Hosts with GSE-like debris, or with discs that flipped by 90° or more, have slower stellar haloes. The Milky Way may host a slowly rotating DM halo.
- *Sign convention:* Their convention takes negative v_phi as prograde.
- *Relevance:* This is the closest Auriga analysis. It is global, not solar-neighbourhood. It uses accreted stars rather than a metallicity selection, has no observational errors, and has no cross-validation. Its slope (0.28) must be reconciled with the local slope of about 0.64 found here (see Section 2).

**B14. Freese, Lisanti & Savage (2013). Annual Modulation of Dark Matter: A Review** (published as "Colloquium: Annual modulation of dark matter"). arXiv:1209.3339; Rev. Mod. Phys. 85, 1561 (2013). [Freese:2012xd]
- *Content:* the standard cosine modulation (peak around June) and how anisotropy, substructure and rotation change phase and amplitude.
- *Relevance:* framework for turning <v_phi>_DM into modulation predictions.

### (c) Local DM velocity distributions in hydrodynamic simulations and direct detection

**C1. Bozorgnia, Calore, Schaller, Lovell, Bertone, Frenk, Crain, Navarro, Schaye & Theuns (2016). Simulated Milky Way analogues: implications for dark matter direct searches.** arXiv:1601.04707; JCAP 05 (2016) 024. [Bozorgnia:2016ogo]
- *Sample and region:* 12 EAGLE-HR and 2 APOSTLE-IR analogues, selected by rotation curve and stellar mass. The torus is 7–9 kpc, |z| < 1 kpc.
- *Speeds:* Best-fit Maxwellian peaks are 223–289 km/s.
- *Rotation:*
  - 5 of 14 hosts have a mean DM v_phi above 20 km/s in magnitude, 4 of them prograde.
  - A co-rotating dark-disc component is hinted at in 2 of 14 (rotating fractions of about 43% and 32%), and it is absent in their DMO twins.

**C2. Kelso, Savage, Valluri, Freese, Stinson & Bailin (2016). The impact of baryons on the direct detection of dark matter.** arXiv:1601.04725; JCAP 08 (2016) 071. [Kelso:2016qqj]
- *Result (MaGICC, 2 hosts, hydro against DMO):* Baryons make the halo rounder and less anisotropic.
- *Rotation:* no significant dark disc, so the SHM is adequate locally.

**C3. Sloane, Buckley, Brooks & Governato (2016). Assessing Astrophysical Uncertainties in Direct Detection with Galaxy Simulations.** arXiv:1601.05402; ApJ 831, 93 (2016). [Sloane:2016kyi]
- *Result:* Baryons raise local DM speeds towards a Maxwellian, but the Maxwellian over-predicts the tail.
- *Advice:* Velocity structure is clearer in the lab frame.

**C4. Bozorgnia & Bertone (2017). Implications of hydrodynamical simulations for the interpretation of direct dark matter searches.** arXiv:1705.05853; Int. J. Mod. Phys. A 32, 1730016 (2017). [Bozorgnia:2017brl]
- *Content:* a review of MW-analogue selection, baryonic effects, substructure including dark discs, and implications for direct detection.

**C5. Besla, Peter & Garavito-Camargo (2019). The highest-speed local dark matter particles come from the Large Magellanic Cloud.** arXiv:1909.04140; JCAP 11 (2019) 013. [Besla:2019xbx]
- *Result:* LMC-bound DM and reflex-accelerated MW DM dominate the 700–900 km/s Earth-frame tail, peaking in June.

**C6. Lacroix, Núñez-Castiñeyra, Stref, Lavalle & Nezri (2020). Predicting the dark matter velocity distribution in galactic structures: tests against hydrodynamic cosmological simulations.** arXiv:2005.03955; JCAP 10 (2020) 031. [Lacroix:2020lhn]
- *Method:* Isotropic Eddington-type predictions built from fitted mass models are tested against zoom simulations.
- *Result:* About 10% predictivity for some observables.
- *Relevance:* This is a template for validating a physics-based predictor against simulations.

**C7. Poole-McKenzie, Font, Boxer, McCarthy, Burdin, Stafford & Brown (2020). Informing dark matter direct detection limits with the ARTEMIS simulations.** arXiv:2006.15159; JCAP 11 (2020) 016. [Poole-McKenzie:2020dbo]
- *Sample:* 42 ARTEMIS hosts, with a cylindrical shell at R_0 = 0.04 R_200.
- *Speeds:* Halo-to-halo scatter is large. Hydrodynamic haloes are more Maxwellian than DMO, with a median fitted peak of about 182 km/s.
- *Dark discs:* Double-Gaussian v_phi fits find co-rotating dark discs in about 14% of hosts (6/42), rising to about 36% if all rotating, disc-aligned haloes with v_phi > 50 km/s are counted.
- *Star–DM table:* Table 1 lists peak v_phi of DM and of all stars per halo; stars are faster in every halo.
- *Relevance:* A 42-host DM rotation sample. The stellar comparison is disc-dominated, not metal-poor, and the paper does not study stars as DM tracers.

**C8. Donaldson, Petersen & Peñarrubia (2022). Effects on the local dark matter distribution due to the Large Magellanic Cloud.** arXiv:2111.15440; MNRAS 513, L46 (2022) (INSPIRE). [Donaldson:2021byu]
- *Result:* An evolving MW–LMC model is required. LMC DM moves at a median of about 750 km/s, and the MW's reflex motion boosts MW DM. LMC DM arrives from a direction offset by 26 ± 6°.

**C9. Lawrence, Duffy, Blake & Hopkins (2023). Gusts in the headwind: uncertainties in direct dark matter detection.** arXiv:2207.07644; MNRAS 524, 2606 (2023; online 2022) (Crossref/INSPIRE). [Lawrence:2022niq]
- *Result (FIRE-2 Latte):* Local DM varies around the solar circle ("gusts") and is strongly non-Maxwellian. Changes to the annual-modulation peak day are small.
- *Relevance:* This supports sampling several mock-Sun azimuths per host.

**C10. Smith-Orlik, Ronaghi, Bozorgnia, Cautun, Fattahi, Besla, Frenk, Garavito-Camargo, Gómez, Grand, Marinacci & Peter (2023). The impact of the Large Magellanic Cloud on dark matter direct detection signals.** arXiv:2302.04281; JCAP 10 (2023) 070. [Smith-Orlik:2023kyl]
- *Result (Auriga, MW analogues with LMC analogues):* LMC DM dominates the local high-speed tail, and the native DM is boosted.
- *Relevance:* Auriga hosts with LMC-like satellites may be outliers.

**C11. Staudt, Bullock, Boylan-Kolchin, Kirkby, Wetzel & Ou (2024). Sliding into DM: Determining the local dark matter density and speed distribution using only the local circular speed of the Galaxy.** arXiv:2403.04122; JCAP 08 (2024) 022. [Staudt:2024tdq]
- *Sample and region:* 12 FIRE-2 discs (6 Latte, 6 ELVIS-on-FIRE). The region is a ring at 8.3 kpc, |z| < 0.5 kpc.
- *Scalings:* Local density and σ_3D follow power laws in v_c. For the Milky Way this gives ρ = 0.42 ± 0.06 GeV cm^-3 and a modified Maxwellian peaking at 257 km/s with a cut near 470 km/s.
- *Relevance:* This is a one-observable calibration across hosts, structurally like our stellar <v_phi> to DM <v_phi> relation. Only one Staudt et al. paper was found, not separate 2023 and 2024 papers.

**C12. Folsom, Blanco, Lisanti, Necib, Vogelsberger & Hernquist (2025). Dark Matter Velocity Distributions for Direct Detection: Astrophysical Uncertainties are Smaller Than They Appear.** arXiv:2505.07924; Phys. Rev. Lett. 135, 211004 (2025). [Folsom:2025lly]
- *Sample and scaling:* TNG50, about 98 hosts. Each host's phase space is scaled so that its v_LSR is 238 km/s.
- *Result:* Ensemble speed distributions are SHM-like. Cross-section limits vary by about 60% around the median, and the 1σ astrophysical uncertainty is at or below the ton-scale detector systematics.
- *Merger subsamples:* The conclusion is unchanged for GSE-like (32) or LMC-like (11) subsamples.
- *Relevance:* The scaling convention matters when combining hosts, and is relevant to our calibration.

**C13. Lilie, Rose, Lisanti, Garcia, Torrey, Kollmann, Li, Mostow, Wang, O'Neil, Shen, Brooks, Farahi, Kallivayalil, Necib, Pace & Vogelsberger (2025; ApJ 2026). The DREAMS Project: Disentangling the Impact of Halo-to-Halo Variance and Baryonic Feedback on Milky Way Dark Matter Speed Distributions.** arXiv:2512.04157; ApJ 1002, 168 (2026) (journal reference from INSPIRE; the arXiv page lists none). [Lilie:2025wkr]
- *Sample and method:* 1024 MW-mass zooms with varied cosmology and feedback (TNG model), analysed with a normalising-flow emulator.
- *Result:* Halo-to-halo variance dominates over feedback, and the SHM lies within the updated Milky Way prediction.
- *Relevance:* a large future calibration sample (public availability not checked).

**C14. O'Hare (2026). The high-velocity dark matter halo of the Milky Way in light of the LZ 248 keV event.** arXiv:2609.21444 (no journal reference). [OHare:2026nqi]
- *Sample:* TNG and FIRE MW analogues.
- *Shape of co-rotation:* Haloes are anisotropic and generally co-rotating, but co-rotation negatively skews the roughly Gaussian v_phi distribution rather than shifting it.
- *Tail:* The maximum lab-frame speed on 16 June is 792.7 (+82.9/−95.6) km/s.
- *Relevance:* The choice of mean, median or mode of v_phi matters for the regression target.

**C15. Chujo, Masaki, Nagao & Nakabayashi (2026). Disc-Based Estimation of the Local Dark Matter Density and Velocity Distribution in IllustrisTNG50.** arXiv:2609.02185 (no journal reference). [Chujo:2026kki]
- *Method:* The solar neighbourhood is defined using the disc star distribution.
- *Result:* ρ ≈ 0.47 ± 0.02 GeV cm^-3 averaged over hosts, with an isotropic Maxwellian peaking near 226 km/s. Differences between extraction methods are minor.
- *Relevance:* The definition of the "solar neighbourhood" is itself a systematic.

### (d) Milky Way stellar-halo rotation (Gaia and spectroscopic surveys)

**D1. Carollo, Beers, Chiba, Norris, Freeman, Lee, Ivezić, Rockosi & Yanny (2010). Structure and Kinematics of the Stellar Halos and Thick Disks of the Milky Way Based on Calibration Stars from SDSS DR7.** arXiv:0909.3019; ApJ 712, 692 (2010). [Carollo:2009dz]
- *Sample:* 16,920 stars within 4 kpc.
- *Components:*
  - Inner halo: <V_phi> = 7 ± 4 km/s, peak [Fe/H] ≈ −1.6.
  - Outer halo: −80 ± 13 km/s, peak [Fe/H] ≈ −2.2 (selected with Z_max > 15 kpc).
  - Thick disc: 182 ± 2 km/s.
  - MWTD: 100–150 km/s, peak [Fe/H] ≈ −1.3.
- *Relevance:* Local metal-poor samples are mixtures whose mean v_phi depends on selection.

**D2. Deason, Belokurov, Koposov, Gómez, Grand, Marinacci & Pakmor (2017). The slight spin of the old stellar halo.** arXiv:1703.09230; MNRAS 470, 1259 (2017) (Crossref). [Deason2017slight]
- *Data:* SDSS–Gaia DR1 proper motions for RR Lyrae, BHB stars and K giants.
- *Rotation:* Prograde 5–25 km/s, roughly flat to 50 kpc, averaging <V_phi> = 14 ± 2 (stat) ± 10 (sys) km/s. There is a tentative hint that metal-rich tracers rotate more.
- *Auriga comparison:* Old (> 10 Gyr) halo stars show mild prograde rotation with little radius or metallicity dependence.
- *Relevance:* the canonical Milky Way number, with an Auriga comparison and an explicit 10 km/s systematic.

**D3. Belokurov, Erkal, Evans, Koposov & Deason (2018). Co-formation of the disc and the stellar halo.** arXiv:1802.03414; MNRAS 478, 611 (2018). [Belokurov:2018vpl]
- *Data:* SDSS–Gaia main-sequence stars within about 10 kpc.
- *Anisotropy:* β ≈ 0.2–0.4 at the most metal-poor end and about 0.9 for [Fe/H] > −1.7.
- *Rotation:* Net rotation is small, about 20–30 km/s, across −3 < [Fe/H] < −1.

**D4. Helmi, Babusiaux, Koppelman, Massari, Veljanoski & Brown (2018). The merger that led to the formation of the Milky Way's inner stellar halo and thick disk.** arXiv:1806.06038; Nature 563, 85 (2018). [Helmi:2018hnh]
- *Result:* The inner halo is dominated by Gaia-Enceladus debris on slightly retrograde, elongated orbits. The merger heated the thick-disc precursor about 10 Gyr ago.

**D5. Tian, Liu, Xu & Xue (2019). Rotating halo traced by the K giant stars from LAMOST and Gaia.** arXiv:1805.08326; ApJ 871, 184 (2019) (Crossref). [Tian2019rotating]
- *Data:* K giants with [Fe/H] < −1 within 4 kpc of the Sun.
- *Rotation:* The halo has V_T = +27 (+4/−5) km/s (with V_LSR = 232 km/s) and σ_T = 72 ± 4 km/s, with essentially no trend with [Fe/H].
- *Disc component:* 182 km/s, MWTD-like.
- *Caveat:* The absolute value depends strongly on the adopted V_LSR.

**D6. Sestito, Longeard, Martin, Starkenburg, Fouesneau, González Hernández, Arentsen, Ibata, Aguado, Carlberg, Jablonka, Navarro, Tolstoy & Venn (2019). Tracing the formation of the Milky Way through ultra metal-poor stars.** arXiv:1811.03099; MNRAS 484, 2166 (2019) (Crossref). [Sestito2019tracing]
- *Result:* Of 42 ultra-metal-poor stars ([Fe/H] < −4), about 26% are on prograde orbits confined near the plane.
- *Relevance:* Disc-like prograde orbits persist even at the lowest metallicities.

**D7. Carollo, Chiba, Ishigaki, Freeman, Beers, Lee, Tissera, Battistini & Primas (2019). Evidence for the Third Stellar Population in the Milky Way's Disk.** arXiv:1904.04881; ApJ 887, 22 (2019) (Crossref). [Carollo2019evidence]
- *Result:* The MWTD rotates at about 150 km/s (lagging the thick disc by about 30 km/s) with a dispersion of about 60 km/s, at half the thick-disc metallicity.
- *Relevance:* This is a contaminant of [Fe/H] < −1 samples that raises <v_phi>.

**D8. Belokurov, Sanders, Fattahi, Smith, Deason, Evans & Grand (2020). The Biggest Splash.** arXiv:1909.04679; MNRAS 494, 3880 (2020) (Crossref). [Belokurov2020biggest]
- *Result:* The "Splash" is metal-rich ([Fe/H] > −0.7) heated proto-disc stars on eccentric, low or negative L_z orbits. The last massive accretion ended at least 9.5 Gyr ago.
- *Relevance:* The [Fe/H] < −1 cuts used here largely exclude it.

**D9. Iorio & Belokurov (2021). Chemo-kinematics of the Gaia RR Lyrae: the halo and the disc.** arXiv:2008.02280; MNRAS 502, 5686 (2021) (Crossref). [Iorio2021chemo]
- *Result:* From 3 to 30 kpc, RR Lyrae are dominated by a non-rotating halo with a minor rotating disc population. The radially biased Gaia Sausage component (β ≈ 0.9) makes up 50–80% of the halo at 5–25 kpc.

**D10. An & Beers (2021). A Blueprint for the Milky Way's Stellar Populations. III. Spatial Distributions and Population Fractions of Local Halo Stars.** arXiv:2104.09737; ApJ 918, 74 (2021) (Crossref). [An2021blueprint]
- *Data:* photometric metallicities with Gaia proper motions.
- *Result:* GSE, the MWTD and the Splash separate in [Fe/H]–v_phi space. GSE <v_phi> anticorrelates mildly with [Fe/H] (about −10 km/s per dex), and the Splash is more than 94% prograde.

**D11. Fernández-Alvar, Kordopatis, Hill, Starkenburg, Viswanathan, Martin, Thomas, Navarro, Malhan, Sestito, González Hernández & Carlberg (2021). The Pristine survey XIII: Uncovering the very metal-poor tail of the thin disc.** arXiv:2106.03406; MNRAS 508, 1509 (2021) (Crossref). [FernandezAlvar2021pristine]
- *Disc tail:* Toward the anticentre, the thin disc extends to [Fe/H] ≈ −2, with sparse fast rotators down to about −3.5.
- *Halo:* Below [Fe/H] = −1.5 the halo has net prograde rotation.

**D12. Santistevan, Wetzel, Sanderson, El-Badry, Samuel & Faucher-Giguère (2021). The origin of metal-poor stars on prograde disk orbits in FIRE simulations of Milky Way-mass galaxies.** arXiv:2102.03369; MNRAS 505, 921 (2021) (Crossref). [Santistevan2021origin]
- *Result:* 11 of 12 FIRE-2 hosts have prograde-biased [Fe/H] < −2 stars, with a prograde:retrograde ratio of about 2:1 that depends weakly on [Fe/H] below −1.
- *Origin:* mostly one gas-rich LMC/SMC-mass merger 7–12.5 Gyr ago.
- *Relevance:* The same events that spin up metal-poor stars could deposit co-rotating DM. Diverse histories imply scatter in the star–DM relation.

**D13. Belokurov & Kravtsov (2022). From dawn till disk: Milky Way's turbulent youth revealed by the APOGEE+Gaia data.** arXiv:2203.04980; MNRAS 514, 689 (2022) (Crossref). [Belokurov2022dawn]
- *Aurora:* The in-situ "Aurora" population ([Fe/H] ≲ −1.3) is kinematically hot with modest net rotation.
- *Spin-up:* Median v_phi rises sharply between [Fe/H] −1.3 and −0.9.
- *Relevance:* In-situ metal-poor stars contaminate −1.5 < [Fe/H] < −1 tracer samples.

**D14. Chandra, Semenov, Rix, Conroy, Bonaca, Naidu, Andrae, Li & Hernquist (2024). The Three-Phase Evolution of the Milky Way.** arXiv:2310.13050; ApJ 972, 112 (2024) (Crossref). [Chandra2024three]
- *Data:* about 10 million Gaia XP giants.
- *Result:* Angular momentum against [Fe/H] shows three phases: a chaotic protogalaxy, an old hot disc starting at [Fe/H] ≈ −1.0, and a cold young disc. This is compared with a TNG50 analogue.

**D15. Zhang, Ardern-Arentsen & Belokurov (2024). On the existence of a very metal-poor disc in the Milky Way.** arXiv:2311.09294; MNRAS 533, 889 (2024) (Crossref). [Zhang2024existence]
- *Disc onset:* A disc appears only at [M/H] ≈ −1.3 and is absent below −1.6.
- *VMP halo:* The very metal-poor ([M/H] < −2) halo is a mixture of a stationary component and a prograde component of about 80 km/s. A rotation-supported disc is at most about 3% of VMP stars.

**D16. González Rivera de La Vernhe, Hill, Kordopatis, Gran, Fernández-Alvar, Ardern-Arentsen, Thomas, Sestito, Navarrete, Martin, Starkenburg, Viswanathan, Battaglia, Venn & Vitali (2024). The Pristine survey XXIV: The Galactic underdogs — Dynamic tales of a Milky Way metal-poor population.** arXiv:2406.05728; A&A 692, A131 (2024) (Crossref; matched by first author, year and DOI 10.1051/0004-6361/202450513). [GonzalezRivera2024pristine]
- *Sample:* about 36,000 very metal-poor giants ([Fe/H] < −1.7).
- *Result:* The prograde excess is dominated by about 10% of stars on prograde-planar orbits. About 2% have thick-disc (MWTD) traits even if the halo itself rotates at 30–40 km/s.

**D17. Li, Wang, Koposov, Amarante, Deason, Valluri et al. (56 authors) (2026). The velocity field of our Milky Way outer stellar halo based on DESI DR2.** arXiv:2604.01628; ApJ 1005, 19 (2026) (INSPIRE). [Li:2026nwo]
- *Data:* about 64,000 halo K giants at 3–160 kpc.
- *Components:* metal-rich (GSE, β ≈ 0.94) and metal-poor (β ≈ 0.46).
- *Rotation:* Both rotate prograde at about 10–30 kpc, more strongly in the metal-poor component.
- *Note:* Batrakov+2026 quote about 14 km/s citing this work; that number was not verified in the abstract.

### (e) Auriga (and other suites) papers needed for methods

**E1. Grand, Gómez, Marinacci, Pakmor, Springel, Campbell, Frenk, Jenkins & White (2017). The Auriga Project: the properties and formation mechanisms of disc galaxies across cosmic time.** arXiv:1610.01159; MNRAS 467, 179 (2017). [Grand:2016mgo]
- *Content:* 30 MHD zooms (AREPO, with AGN and magnetic fields) of isolated MW-mass haloes.
- *Result:* Disc size tracks halo angular momentum, and quiescent high-angular-momentum mergers build large discs. This is the primary simulation reference.

**E2. Grand, Helly, Fattahi, Cautun, Cole, Cooper, Deason, Frenk, Gómez, Hunt, Marinacci, Pakmor, Simpson, Springel & Xu (2018). Aurigaia: mock Gaia DR2 stellar catalogues from the Auriga cosmological simulations.** arXiv:1804.08549; MNRAS 481, 1726 (2018) (ADS bibcode 2018MNRAS.481.1726G). [Grand2018aurigaia]
- *Content:* Gaia-DR2-like mocks with full error models for 6 Auriga haloes.
- *Result:* Stellar-halo spin is measurable to 100 kpc with RR Lyrae.
- *Relevance:* a precedent for our Gaia-like error model.

**E3. Fattahi, Belokurov, Deason, Frenk, Gómez, Grand, Marinacci, Pakmor & Springel (2019). The origin of galactic metal-rich stellar halo components with highly eccentric orbits.** arXiv:1810.07779; MNRAS 484, 4471 (2019) (Crossref). [Fattahi2019origin]
- *Result:* In 28 Auriga hosts, about three quarters have β > 0.6 components. About a third have a GSE-like component dominating the accreted halo, from one dwarf (stellar mass about 10^9–10^10 Msun) that merged 6–10 Gyr ago.
- *Relevance:* Use this to flag GSE-like hosts.

**E4. Monachesi, Gómez, Grand, Simpson, Kauffmann, Bustamante, Marinacci, Pakmor, Springel, Frenk, White & Tissera (2019). The Auriga Stellar Haloes: Connecting stellar population properties with accretion and merging history.** arXiv:1804.07798; MNRAS 485, 2589 (2019). [Monachesi:2018xya]
- *Result:* Across 30 stellar haloes, 1–14 significant progenitors (median 6.5) build the accreted halo. Few-progenitor haloes are more massive and steeper. The simulated haloes are somewhat too massive compared with observations.

**E5. Grand, Fragkoudi, Gómez, Jenkins, Marinacci, Pakmor & Springel (2024). Overview and public data release of the augmented Auriga Project: cosmological simulations of dwarf and Milky Way-mass galaxies.** arXiv:2401.08750; MNRAS 532, 1814 (2024); erratum MNRAS 533, 2614 (2024) (INSPIRE). [Grand:2024xnm]
- *Content:* 40 MW-mass and 26 dwarf zooms. The public release includes snapshots, group catalogues, merger trees, initial conditions and tools. This is the data-release citation.

**E6. Folsom, Lisanti, Necib, Horta, Vogelsberger & Hernquist (2025). Cosmological Simulations of Stellar Halos with Gaia Sausage-Enceladus Analogues: Two Sausages, One Bun?** arXiv:2408.02723; ApJ 983, 119 (2025). [Folsom:2024add]
- *Result:* In TNG50, GSE-like debris appears in 32 of 98 analogues, and about a third of those come from two mergers.
- *Relevance:* GSE flags for any TNG50 cross-check.

**E7. Wetzel, Hayward, Sanderson, Ma, Anglés-Alcázar et al. (26 authors) (2023). Public Data Release of the FIRE-2 Cosmological Zoom-in Simulations of Galaxy Formation.** arXiv:2202.06969; ApJS 265, 44 (2023) (INSPIRE). [Wetzel:2022man]
- *Content:* 14 MW-mass hosts with full snapshots, ex-situ flags and formation coordinates.
- *Relevance:* This enables a FIRE-2 cross-suite test, including m12m and its dark disc (A16).

**E8. Nguyen, Ou, Panithanpaisal, Shipp, Necib, Sanderson & Wetzel (2024). Synthetic Gaia DR3 surveys from the FIRE cosmological simulations of Milky-Way-mass galaxies.** arXiv:2306.16475; ApJ 966, 108 (2024) (INSPIRE). [Nguyen:2023vqf]
- *Content:* 9 Gaia-DR3-like surveys, from 3 hosts times 3 solar positions (Ananke).
- *Relevance:* a precedent for several mock Suns per host with realistic selection and errors.

### (f) Statistical and machine-learning methods for simulation-calibrated inference

**F1. Callingham, Cautun, Deason, Frenk, Wang, Gómez, Grand, Marinacci & Pakmor (2019). The mass of the Milky Way from satellite dynamics.** arXiv:1808.10456; MNRAS 484, 5453 (2019). [Callingham:2018vcf]
- *Method:* A satellite distribution function in (E, L) is calibrated on EAGLE mocks and then validated on 30 independent Auriga hosts, recovering their true masses and uncertainties.
- *Result:* M_200 = 1.17 (+0.21/−0.15)×10^12 Msun.
- *Relevance:* This is the reference example of calibrating on one suite and validating on another.

**F2. Deason, Fattahi, Belokurov, Evans, Grand, Marinacci & Pakmor (2019). The local high velocity tail and the Galactic escape speed.** arXiv:1901.02016; MNRAS 485, 3514 (2019). [Deason:2019tpl]
- *Method:* 28 Auriga haloes (two mid-merger haloes excluded) calibrate a prior range for the tail slope via its dependence on anisotropy. The per-halo slopes scatter widely (about 1–7); mock tests use 3 haloes.
- *Result:* v_esc = 528 (+24/−25) km/s.
- *Relevance:* An Auriga-calibrated prior with acknowledged scatter, but no formal cross-halo validation.

**F3. Ostdiek, Necib, Cohen, Freytsis, Lisanti, Garrison-Kimmel, Wetzel, Sanderson & Hopkins (2020). Cataloging Accreted Stars within Gaia DR2 using Deep Learning.** arXiv:1907.06652; A&A 636, A75 (2020). [Ostdiek:2019gnb]
- *Method:* A deep network classifies accreted stars from 5D kinematics. It is trained on FIRE mock Gaia catalogues and then fine-tuned by transfer learning on Gaia–RAVE.
- *Result:* about 767,000 accreted-star candidates.
- *Relevance:* This is the sim-to-data transfer pattern. Shpigel+2025 used this catalogue.

**F4. Necib, Ostdiek, Lisanti, Cohen, Freytsis & Garrison-Kimmel (2020). Chasing Accreted Structures within Gaia DR2 using Deep Learning.** arXiv:1907.07681; ApJ 903, 25 (2020). [Necib:2019zka]
- *Method:* clustering of the ML accreted-star catalogue at 6.5–9.5 kpc, |z| < 3 kpc.
- *Result:* It recovers GSE and the Helmi stream and finds Nyx, a prograde structure.

**F5. Kahn, Monzani, Palladino, Anderson, Bard et al. (37 authors) (2022). Snowmass2021 Cosmic Frontier: Modeling, statistics, simulations, and computing needs for direct dark matter detection.** arXiv:2203.07700 (Snowmass contribution). [Kahn:2022kae]
- *Content:* a community overview of modelling and statistical needs, including astrophysical inputs.

**F6. Buckley, Lim, Putney & Shih (2023). Measuring Galactic Dark Matter through Unsupervised Machine Learning.** arXiv:2205.01129; MNRAS 521, 5100 (2023) (INSPIRE). [Buckley:2022tjy]
- *Method:* Autoregressive normalising flows learn the stellar phase-space density in a cosmological MW-like simulation. Combined with the Boltzmann equation, they give accelerations and DM density without symmetry assumptions.
- *Result:* robust to Gaia-like errors.

**F7. Nguyen, Read, Necib, Mishra-Sharma, Faucher-Giguère, Wetzel & Starkenburg (2025). Trial by FIRE: Probing the dark matter density profile of dwarf galaxies with GraphNPE.** arXiv:2503.03812; MNRAS 541, 2707 (2025) (INSPIRE). [Nguyen:2025wjy]
- *Method:* Simulation-based inference with a graph network plus normalising flow, tested on FIRE-2 dwarfs.
- *Result:* Coverage is reported (at least 63% of systems within the 68% interval).
- *Relevance:* This is the coverage-testing practice.

**F8. Necib, Folsom, Davies, Starkman & Thoyas (2026). Galactic Amnesia: The Information Washout of the Milky Way Merger History.** arXiv:2605.04138 (no journal reference). [Necib:2026uqo]
- *Method:* Mutual information normalised by entropy, measured between present-day stellar chemodynamics and merger properties, in TNG50 compared with FIRE-2.
- *Result:* Energy and potential are the most informative. Radial-velocity information decays within about 5 Gyr, and angular momentum carries little information overall.
- *Relevance:* This frames how much local kinematics can know about the accretion that also set DM rotation.

**F9. Kim, Hwang, Hong, Jeong, Yang & Kim (2026). Towards three-dimensional dark matter mapping in the extended solar neighbourhood with Gaia Data Release 3 and deep learning.** arXiv:2611.33660 (accepted to MNRAS; no reference yet). [Kim2026towards]
- *Method:* VNet and ViT-VNet map 3D stellar kinematics to the DM density field, trained on 7 FIRE-2 hosts.
- *Result:* Gaia DR3 gives a local density of 0.80 or 1.12 GeV cm^-3 depending on architecture. Uncertainties come from scatter across the training set, and domain shift is discussed.

(Huang+2026 [A16] and Lilie+2026 [C13] are also methods references: leave-one-halo-out classifiers, normalising-flow emulators.)

**What counts as standard practice in this subfield (from the verified papers):**
1. **Halo-to-halo spread is shown as percentile bands across hosts** (16th–84th, sometimes 68%/95%). It is usually presented as an astrophysical uncertainty rather than as out-of-sample predictive error (C7, C12, A13, C13).
2. **When a mapping is calibrated on simulations, held-out validation is still uncommon, but it is used:**
   - one-vs-rest or leave-one-halo-out (A16);
   - validation on an independent suite (F1);
   - scatter across the training set as the uncertainty (F9);
   - robustness to the sub-grid model, by comparing TNG50 with FIRE-2 (B12, F8);
   - coverage tests for simulation-based inference (F7).
   - A13 derives its parameters from the same 98 hosts it evaluates, and F2 tests on 3 example haloes.
3. **Machine-learning tools in use:**
   - normalising flows (F6, A16, C13);
   - graph-network neural posterior estimation (F7);
   - CNN or transformer image-to-image mapping (F9);
   - gradient-boosted classifiers (A16);
   - deep classifiers with sim-to-data transfer learning (F3);
   - information theory (F8).
4. **Not found:** We found no Gaussian-process or hierarchical errors-in-variables host-level calibration in this subfield. Grouped cross-validation, with several mock Suns per host kept in the same fold, is the right default given C9 and E8. With 17 hosts, the LOHO RMS itself carries roughly 18% relative uncertainty (about 1/sqrt(2(N−1))).

---

## 1g. Unverified, excluded, or peripheral items

- **Not found:**
  - "Staudt et al. 2023": only the 2024 JCAP paper (C11) exists in INSPIRE under Patrick Staudt as of 12 Dec 2026.
- **Withdrawn:**
  - Chen, Orkney, Ting & Hayden, arXiv:2501.14089 ("Discovery of a starburst … at [Fe/H] < −2"). v2 (March 2026) is withdrawn by the authors because the MDF feature came from erroneous dwarf metallicities. Excluded.
- **Seen only in search results or listings; abstract page not verified:**
  - Classic halo kinematics: Carollo et al. 2007 (arXiv:0706.3005), Chiba & Beers 2000 (astro-ph/0003087), Smith et al. 2009, Bond et al. 2010.
  - An & Beers 2020 (arXiv:1912.06847) and Blueprint IV (arXiv:2210.07542): their journal references were not checked.
  - Han et al. 2022, "A Tilt in the Dark Matter Halo of the Galaxy" (arXiv:2202.07662).
  - Prada et al. 2019 on Auriga DM halo shapes.
  - Grand et al. 2020 (the GSE "dual origin" paper).
  - Orkney et al. 2023 (Auriga GSE analogues).
  - Kuhlen, Lisanti & Spergel 2012 (debris flows).
  - Petač et al. 2021 (arXiv:2106.01314), Radick et al. 2020 (arXiv:2011.02493), Maity et al. 2022 (arXiv:2208.14471), Dropulic et al. 2022 (arXiv:2205.12278), Arora et al. 2024 (arXiv:2406.12957), Das et al. 2026 (arXiv:2609.35737).
  - Lim et al. (normalising-flow DM mapping with Gaia DR3), Green & Ting (Deep Potential), Hermans et al. (simulation-based inference with streams), Kizhuprakkat et al. (DESI Y3 K giants).
  - Worth adding after verification if needed.
- **Verified but judged peripheral (not in the .bib):**
  - Hilgenberg, Jaeckel & Kulkarni 2026 (arXiv:2612.05283; inverse problem from future wave-DM velocity measurements).
  - Cervenka & Matas 2026 (arXiv:2612.16708; stellar slingshot effect, negligible).
  - McCabe 2026 (arXiv:2609.04181; seasonal LZ signal).
  - Blanco, Foster, Kahn & Lillard 2026 (arXiv:2602.15947; daily-modulation statistics).
  - Bonifacio et al. 2021 TOPoS VI (arXiv:2105.08360).
- **Numerical attribution not checked:**
  - The "≈14 km/s" Milky Way halo rotation that Batrakov+2026 attribute to Li+2026. The Li+2026 abstract gives no number.

---

## 2. Gap analysis

### (i) What has been published on predicting local DM mean rotation from local metal-poor stellar kinematics across many hosts

The table below gathers every quantitative statement we verified that links stellar and DM rotation. Positive values are prograde unless stated otherwise.

| Study | Suite (hosts) | Region | Stellar tracer | DM statistic | Relation found |
|---|---|---|---|---|---|
| Herzog-Arbeitman+2018a [A1] | Eris (1) | \|r−8\|<2 kpc | [Fe/H]<−3, [α/Fe]>0.2 | v_phi distribution | Qualitative; prograde skew in both; MW analysis assumes match |
| Necib+2019 [A4] | FIRE-2 (2) | \|r−8\|<2, \|z\|≤1.5 | [Fe/H]≲−2/−3 (relaxed) | full components | Bin-wise agreement; no mean-v_phi comparison |
| Bozorgnia+2019 [A5] | Auriga (6) | 7–9 kpc, \|z\|≤2 | old / metal-poor | full distributions | No correlation; DM peak speed > stellar |
| Bozorgnia+2016 [C1] | EAGLE/APOSTLE (14) | 7–9 kpc, \|z\|<1 | all stars | Gaussian means | 5/14 with \|<v_phi>_DM\|>20 km/s; 2 dark-disc hints |
| Poole-McKenzie+2020 [C7] | ARTEMIS (42) | 0.04 R_200 shell | all stars (disc-dominated) | peak v_phi | Stars faster than DM in every halo; dark discs in 14–36% |
| Shpigel+2025 [A13] | TNG50 (98; 108 mergers) | 6–10 kpc, \|z\|≤2 | debris stars of each traceable merger | mean v_phi per merger | stars−DM = −15 (+16/−34) km/s; untraceable DM taken as non-rotating |
| Huang+2026 [A16] | 8 hosts, 3 suites | 8.1 kpc torus (rescaled) | [Fe/H]<−2 | means used to standardise DM | Offsets small vs dispersion (implicit slope 1); fails for m12m dark disc |
| Batrakov+2026 [B13] | Auriga (25) | r<100 kpc (global) | accreted stars | mean v_phi | DM = 0.28(±0.08)·stars − 4.6; r = 0.64 |
| Dillamore+2023 [B11] | ARTEMIS | virial | GSE-like vs isotropic accreted stars | spin λ′ | GSE-like hosts ≈1.7× lower spin |
| Obreja+2022 [B10] | NIHAO | global | stellar-halo J_z | J_halo | log–log slope 0.46 |
| Folsom+2026 [B12] | TNG50 (98) | \|R−8.3\|<1, \|z\|<1 | none | median v_phi | 6–70 km/s (16–84%); no stellar predictor |
| **This study** | Auriga L4 (17) | R=8 kpc, d<4 kpc | metal-poor, idealised errors | mean v_phi | slope ≈ 0.64; LOHO RMS 14.3 vs 25.5 (disc) vs 28.2 km/s (no stars) |

In short:
- Prior work tested whether full local distributions match (one, two or six hosts).
- It measured the spread of local DM rotation across many hosts without a stellar predictor.
- It regressed global stellar-halo against DM-halo rotation in Auriga (slope 0.28 within 100 kpc).
- It used metal-poor stellar means to standardise DM phase space, which implicitly assumes slope 1.

### (ii) What does not appear to be published (to the limits of this search)

1. **No out-of-sample local calibration.** We found no paper that regresses the solar-neighbourhood DM mean azimuthal velocity on the solar-neighbourhood metal-poor stellar mean azimuthal velocity across many hosts. None does so with observational errors and a held-out (leave-one-host-out) evaluation, or reports a predictive RMS in km/s against a no-information baseline.
   - Batrakov+2026 is global (r < 100 kpc), uses all accreted stars, and has no errors or cross-validation.
   - Huang+2026 sets stellar mean equal to DM mean by construction. Its accuracy figures are fractional errors on speed moments, plus a qualitative failure for the m12m dark disc, not host-level v_phi errors in km/s.
   - Shpigel+2025 works per merger, without metallicity selection or held-out validation, and assumes the dominant untraceable DM does not rotate.
2. **No reported damped local slope.** A local slope below 1 (about 0.65) has not been reported. It sits between Huang's implicit 1 and Batrakov's global 0.28, and the observational literature (A1 and A3) has generally assumed a 1:1 relation when turning stellar kinematics into DM kinematics.
3. **No propagation to direct detection.** We found no paper that converts a stars-calibrated estimate of <v_phi>_DM, with predictive uncertainty, into Milky Way direct-detection rates, annual-modulation phase or amplitude, or daily modulation.
   - Folsom+2026 shows the limit uncertainty would drop from 21% to 7% if v̄_phi were known, but offers no stellar estimator.
4. **No cross-suite tests.** Auriga against TNG50, FIRE-2 or ARTEMIS has not been tried for a stellar-to-DM rotation relation. Folsom+2026 compares the DM v̄_phi distribution only between TNG50 and FIRE-2.
5. **No study of selection effects on the slope.** We found nothing on how the slope depends on metallicity threshold, α-cuts, accreted-only selection, or contamination by the MWTD, Aurora or prograde very metal-poor stars. The observational papers D5, D7, D12, D13, D15 and D16 quantify that contamination, but not its effect on DM inference.

**Caveats on absence.**
- The search followed INSPIRE citation trees of the main stars-as-tracers papers, arXiv API keyword queries and web searches.
- Pure astro-ph.GA papers that cite none of these anchors could be missed. So could theses, proceedings, and preprints from the last days before 12 Dec 2026.
- We read about the first 100k characters of the longest HTML pages (Shpigel, Batrakov, Bozorgnia 2016, Carollo 2010). A statement buried later in those texts could have been missed, so the claims "no held-out validation" for Shpigel and "no local analysis" for Batrakov rest on the parts read.
- Poole-McKenzie+2020 Table 1 already contains per-halo peak v_phi for DM and stars across 42 ARTEMIS hosts. A star–DM rotation regression could be built from it, but it uses all stars and peaks, not metal-poor stars and means, and the paper does not do it.

**Withdrawn: Milky Way arithmetic.** An earlier draft passed published Milky Way metal-poor ⟨v_φ⟩ values through the calibration. That step was removed from the study: published values such as the +27 km/s of Tian et al. are means of one fitted *component* of a mixture, whereas the simulated feature is an inclusive, luminosity-weighted sample with disc contamination. Applying the calibration to the Milky Way requires the same selection and estimator on mock and real catalogues.

### (iii) The most valuable next steps

1. **Fix the statistics of the calibration.**
   - Treat <v_phi>_stars as noisy: finite star-particle number, Gaia-like errors and mock-Sun azimuth.
   - Fit with an errors-in-variables (Deming or orthogonal distance) or Bayesian hierarchical model with host-level random effects.
   - Use grouped cross-validation (all mock Suns of a host in one fold), and report predictive intervals and coverage, not only RMS.
   - Test whether part of the slope of 0.65 is regression dilution.
   - Compare the mean, median and mode as targets, since O'Hare 2026 shows co-rotation skews rather than shifts v_phi.
2. **Run cross-suite transfer tests.**
   - Apply the Auriga-trained relation unchanged to TNG50 (98 hosts, as in B12, C12 and A13), to public FIRE-2 (E7, which includes m12m with its dark disc, a known failure case in A16), and to ARTEMIS or APOSTLE if accessible.
   - Report the suite-to-suite systematic alongside the within-suite LOHO RMS (the F1 pattern).
3. **Give the slope a physical explanation.**
   - Decompose local DM into luminous-accreted, dark or smooth, and in-situ-contracted components (A4, A13, A14, A17).
   - Correlate residuals with GSE-like flags (E3), disc flips and slow-halo indicators (B13), and ex-situ discs (B9).
   - Test multivariate predictors with grouped cross-validation: stellar <v_phi>, σ_phi and β, the [Fe/H] threshold, α-cuts, and accreted-only against all metal-poor.
4. **Apply to the Milky Way with matched selections.**
   - Build mocks matching specific survey footprints and cuts (|z| > 1.5 or 2.5 kpc, d < 4 kpc, K giants against main sequence, XP metallicities), using an Aurigaia-like error model (E2).
   - Turn the published values (Section 3) into a posterior on <v_phi>_DM.
   - Propagate the V_LSR and solar-motion systematic, which is about 10 km/s (D2, D5).
5. **Translate to direct detection.**
   - Propagate the <v_phi>_DM posterior, and ideally the full shape of f(v_phi), into η(v_min), light-DM limits (where B12 finds co-rotation matters below about 50 GeV), annual-modulation phase and amplitude (B2, B14), and directional and daily modulation (B12).
   - Compare with the SHM and SHM++ (A7).

---

## 3. Observational benchmarks: mean v_phi of metal-poor stars near the Sun

| Study | Sample / region | [Fe/H] | <v_phi> (km/s) | Notes |
|---|---|---|---|---|
| Herzog-Arbeitman+2018b [A2] | RAVE–TGAS, \|z\|>1.5 kpc, d≈2–7 kpc | <−1.5 | +1.5 (+5.2/−3.8) | 141 stars; halo component of mixture |
| " | " | <−1.8 | 0.0 (+3.6/−4.5) | 69 stars |
| Necib+2019 SDSS-Gaia [A3] | 7.5<r<8.5 kpc, \|z\|>2.5 kpc | isotropic halo, median −1.8 | +24.9 (+4.6/−5.6) | GSE component +27.9 (+2.8/−2.9) |
| Tian+2019 [D5] | LAMOST K giants, d<4 kpc | <−1 | +27 (+4/−5) | V_LSR=232 km/s; strongly V_LSR-dependent |
| Carollo+2010 [D1] | SDSS DR7, d<4 kpc, Z_max 1–10 kpc | <−2 (inner halo) | +7 ± 4 | outer halo −80 ± 13 (Z_max>15 kpc) |
| Belokurov+2018 [D3] | SDSS–Gaia MS, ≲10 kpc | −3 to −1 | ≈ +20 to +30 | "minimal" net rotation |
| Deason+2017 [D2] | RRL/BHB/K giants to 50 kpc | mixed | +14 ± 2 ± 10 (sys) | global halo, not local |
| Zhang+2024 [D15] | Gaia XP giants | [M/H]<−2 | mixture of ≈0 and ≈+80 components | disc ≤3% of VMP |
| González Rivera de La Vernhe+2024 [D16] | Pristine-Gaia giants | <−1.7 | prograde excess | ~10% prograde-planar; halo 30–40 assumed in test |

These estimates differ by up to about 25 km/s because of the |z| cut, metallicity threshold, decomposition method and assumed solar motion. A selection-matched mock is needed before applying any calibration.

---

## 4. Figure conventions in this subfield

### 4.1 Speed distributions f(v) and velocity components

- **Normalisation and units.**
  - Distributions are normalised to unit integral. Component distributions are each normalised to 1 in A5 and C1.
  - Recent papers label the y-axis as "f(v) [10^-3 km^-1 s]" (Shpigel A13, Fig. 1) or "Prob. density (10^-3 km^-1 s)" (Folsom C12, Fig. 2). Speeds are in km s^-1.
  - Staudt (C11) plots 4πv²f(v), with uncertainties in 10^-3 km^-1 s.
- **Axis ranges and bins.**
  - Galactic-frame speeds run 0–600 km/s (A13) or 0–650 km/s (C12).
  - Bin widths seen: 25 km/s (C1, A9), 10 km/s (C7), about 30 km/s (A13), and 50 bins up to the fastest particle (C11).
- **Single-host style (Bozorgnia papers).**
  - One panel per halo.
  - A5 Figs. 2–3 use a 3-column (v_r, v_theta or v_phi, v_z) by 6-row (one per halo) grid.
  - DM is black. Stellar samples are coloured: all stars red, ages < 3 Gyr blue and < 1 Gyr yellow; [Fe/H] < −1 purple, < −2 green, < −3 orange, with [α/Fe] > 0.2.
  - Shaded bands are 1σ Poisson errors.
  - C1 instead plots points with Poisson error bars and horizontal bin-width bars, with coloured dashed best-fit Maxwellians and a black SHM curve.
- **Other single-host styles.**
  - Herzog-Arbeitman (A1): DM solid black; stars by [Fe/H] cut (dotted brown −1, dashed red −2, solid orange −3); all stars cyan.
  - Necib (A4): relaxed DM black and relaxed stars red, with metal-poor stars green dashed. Ratio panels (stars/DM) show a mean line and a ±1σ band across 10 sampling spheres.
- **Ensemble style (TNG50, ARTEMIS, FIRE).**
  - A solid median line with a shaded 16th–84th percentile band across hosts (C12, A13). C7 uses 68% and 95% contours and residual sub-panels.
  - Bands are often drawn as stepped (histogram-like) envelopes, with smooth best-fit lines overlaid (C12).
  - The SHM is a thick black dashed line (C12, B12). Necib uses grey dashed; Bozorgnia 2020 uses black dot-dashed; Poole-McKenzie uses green.
  - A vertical dashed grey line marks v_LSR (C12).
- **Rotation-coded ensembles.** B12 draws every host's curve coloured by its v̄_phi on a diverging map: blue co-rotating, yellow about 0, red retrograde.
- **Residual panels.** Fractional differences relative to the SHM or to the truth (C7, C12 Fig. 3; A16 plots Δf/f_true).
- **Rotation diagnostics.** v_phi histograms with single and double Gaussian fits, where the second Gaussian is the dark disc (C1 Fig. 6, C7 Fig. 8). DM v_phi is overlaid on the stellar v_phi distribution (C1, C7 Fig. 9).

### 4.2 Halo integrals η(v_min)

- **Bozorgnia style:** time-averaged η against v_min, with a solid line for the mean and a shaded ±1σ band. The SHM is solid black, and best-fit (generalised) Maxwellians are dashed (C1 Fig. 7, A5 Fig. 5, A9 Figs. 10–12).
- **Ratio panels:** Herzog-Arbeitman+2018b and Staudt add a ratio to the SHM. Vertical lines can mark v_min for chosen DM masses (A2).
- **Rotation-coded residuals:** Folsom 2026 shows η residuals relative to the SHM, coloured by v̄_phi.
- **Units:** km^-1 s, often rescaled. Check each paper before copying the exact scaling.

### 4.3 Exclusion limits

- σ_SI against m_χ on log-log axes at 90% CL.
- An SHM band spanning ρ = 0.3–0.6 GeV cm^-3 (C12), or a solid SHM line.
- Simulation results as coloured bands or median plus 68% contour (A9, C7, C12).
- A lower panel with the ratio or fractional difference to the SHM.

### 4.4 Scatter and correlation plots of stellar against DM quantities

- **Shpigel+2025 (A13) Fig. 5.**
  - A 2×3 grid: means on top (v̄_r, v̄_phi, v̄_theta), dispersions below.
  - x is "Stars from traceable mergers" and y is "Traceable dark matter".
  - A hexbin density of all mergers in blues, GSE-like mergers as star markers, and a grey dashed 1:1 line.
  - Equal, shared axis ranges (±350 km/s for means, 0–275 km/s for dispersions), with the region annotated in a corner.
- **Batrakov+2026 (B13) Fig. 4.**
  - One point per Auriga halo: x is the stellar-halo v_phi, y is the DM v_phi.
  - An orange linear fit with a shaded jackknife envelope, and Pearson r and p in the corner.
  - No 1:1 line and no per-point error bars. Their convention takes negative v_phi as prograde.
- **Other host-level plots.**
  - Per-halo bar or scatter of a stellar against DM parameter, indexed by halo number (A9 Fig. 4).
  - Fitted peak speed against v_c(8 kpc) with an isothermal reference line (A9 Fig. 9).
  - ρ_0 against v_circ,max with hydrodynamic and DMO runs as distinct symbols and colours (C7 Fig. 2).
- **Recommendation for this study.** Plot <v_phi>_DM against <v_phi>_stars with both a dashed 1:1 line (as in A13) and the fitted relation with a bootstrap or jackknife band (as in B13).
  - Use one marker per host, with faint points for individual mock Suns.
  - Add x and y error bars from bootstrap resampling of particles.
  - Annotate the LOHO RMS and the no-information RMS.
  - Add a second panel of LOHO-predicted against true <v_phi>_DM with a 1:1 line.

### 4.5 Colour conventions

- **DM against stars:** DM is most often black and stars coloured (A1, A4, A5, C1). In A13, DM is filled blue and stars are orange, with boosted stars orange dashed.
- **Stellar metallicity subsamples:** sequential colours (purple, green, orange) or line styles.
- **Hydrodynamic against DMO:** blue against red (C7), or black against brown (A9).
- **Scaled against unscaled:** pink against blue (C12).
- **Accessibility:** Journals now ask for colour-blind-safe palettes, with line style or marker as a second cue (APS, AAS, JCAP guidance below).

### 4.6 Journal formatting

- **MNRAS** (mnras.cls, checked):
  - Two-column, Times, 9 pt body text.
  - \textwidth = 508 pt and \columnsep = 20 pt, so the column width is 244 pt (about 86 mm or 3.4 in) and the full width is 508 pt (about 179 mm or 7.0 in).
  - Use `figure*` for full-width figures and width=\columnwidth for single-column figures.
- **PRD and PRL** (APS style page, checked):
  - Two-column, with single-column figures of 8.5 cm (3 3/8 in); 1.5- or 2-column figures are allowed.
  - Smallest lettering at least 2 mm, lines at least 0.5 pt, data points at least 1 mm.
  - Distinguish curves by line style as well as colour, and use accessible palettes.
- **JCAP** (author template page, checked):
  - Single-column, with template fonts and margins left unchanged.
  - Vector figures (pdf or eps, fonts embedded) or high-resolution png.
  - Colour-blind-safe palettes, with line styles, markers or hatching.
- **ApJ** (AAS graphics guide, checked):
  - Minimum 6 pt font and 0.5 pt lines; common fonts (Times or Helvetica).
  - Do not use colour as the only distinguishing element; viridis-like colour maps are suggested.
  - Vector EPS or PDF preferred, raster at least 300 dpi.
  - An official column width was not found on that page.
- **Fonts in recent papers:** serif, Times-like (C12, A13), or Computer Modern via LaTeX (B13). Velocities in km s^-1, with region annotations inside panels.

---

## 5. Definitions that differ between papers and must be stated explicitly

- **Rotation statistic:**
  - mean (A13, A16, B13, this study);
  - median (B12);
  - peak or mode (C7);
  - Gaussian-component mean (C1, A2, A3).
  - Co-rotation skews v_phi rather than shifting it (C14), so these statistics differ.
- **Sign convention:** Most papers take positive v_phi as co-rotating; B13 uses negative for prograde.
- **Solar region:**
  - 7–9 kpc torus with |z| < 1 kpc (C1) or |z| ≤ 2 kpc (A5, A9);
  - |r − 8| < 2 kpc with |z| ≤ 1.5 kpc (A4);
  - |R − 8.3| < 1 kpc with |z| < 1 kpc after rescaling to v_LSR = 238 km/s (C12, B12);
  - 6 ≤ r ≤ 10 kpc with |z| ≤ 2 kpc (A13);
  - a ring at 8.3 kpc with |z| < 0.5 kpc (C11);
  - an 8.1 kpc torus with 4 kpc minor radius after virial rescaling (A16);
  - r < 100 kpc globally (B13).
- **Host scaling:** Scaling to the Milky Way v_LSR (C12) or to the virial radius (A16) changes velocity units across hosts. State whether our calibration uses raw or scaled velocities.
- **Tracer definition:** metallicity-selected (A1, A5, A16, this study); accreted or ex-situ tagged (A13, B13); age-selected (A5); merger-tagged (A4, A14).
