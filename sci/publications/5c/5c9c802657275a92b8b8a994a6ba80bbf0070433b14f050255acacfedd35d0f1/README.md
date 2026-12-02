# A singular-value filter separates orbital binaries from visual blends across 4,492 exoplanet host stars before Gaia Data Release 4

Many stars that host known planets are not single stars, because a hidden companion star sits too close to separate in standard telescope images. When a hidden companion is present, extra starlight makes a transiting planet look smaller than it truly is, and the wobble of the star pair can bias the measured distance to the star. Before the European Space Agency releases Gaia Data Release 4 (DR4) on 2 December 2026, we seal a linear-algebra filter that splits 4,492 confirmed planet-hosting stars into tight orbital pairs, close visual blends, and bright calibration artifacts.

Across 4,492 confirmed exoplanet host stars in Gaia Data Release 3 (DR3), 320 stars have a high single-star position fit error ($\mathrm{RUWE} > 1.4$) and 136 stars sit in a borderline zone ($1.25 < \mathrm{RUWE} \le 1.4$). Raw $\mathrm{RUWE} > 1.4$ mixes tight orbital motion, close visual star blends, and bright-star sensor saturation ($G < 6$). We apply a five-feature singular-value decomposition (SVD) directly to classify the 320 $\mathrm{RUWE} > 1.4$ hosts into 185 orbital candidates (57.8%), 113 scan-angle visual blends (35.3%), and 22 bright saturated stars ($G < 6$, single-listed in the literature, 6.9%). Using this SVD split, single Hot Jupiters and single Cold Jupiters show 2.4 to 3.3 times higher visual-blend odds than multi-planet systems ($p = 0.0049$ combined, controlled for brightness, parallax, transit detection, and Galactic latitude) — a signal raw $\mathrm{RUWE}$ hides. We freeze zero-leakage per-star probabilities, two naive baselines, seven pre-registered DR4 claims (50% to 70% confidence), a verified DR4 draft schema appendix, and standalone scoring code targeting only core 2 December 2026 Gaia DR4 TAP tables.

---

## 1. Plain-Language Definitions

- **Parallax ($\varpi$):** The small yearly shift in a star's sky position caused by Earth's orbit around the Sun. Distance is $d \approx 1000/\varpi$ parsecs (pc) for $\varpi$ in milliarcseconds (mas).
- **RUWE (Renormalised Unit Weight Error):** A single-star astrometric fit error in Gaia (Lindegren et al. 2021). Good single stars sit near $1.0$; values above $1.4$ indicate unmodeled motion, a close blend, or saturation. In Gaia DR4, `gaia_source.ruwe` is `NULL` when a non-single-star model replaces the single-star fit; the single-star value remains in `all_source_astrometry.ruwe`.
- **Scan-angle blend (kinoform phase-wrapping):** A close visual pair (angular separation $\rho \approx 0.1''\text{–}0.7''$) modulates Gaia's one-dimensional along-scan centroid across scan angle $\psi$, creating a $2\psi$ image goodness-of-fit wave (`ipd_gof_harmonic_amplitude`) and double-peaked transit windows (`ipd_frac_multi_peak`; Fabricius et al. 2021; Holl et al. 2023).
- **Singular-Value Decomposition (SVD):** A linear-algebra factorization that rotates correlated measurements into orthogonal axes ordered by variance.
- **Hot-swap (astrometric replacement):** In Gaia DR4, `gaia_source` replaces single-star astrometry (`all_source_astrometry`) with a binary or source-environment model (`nss_two_body_orbit`, `nss_acceleration_astro`, `nss_multiple_orbits`, or `gaia_source_environment`), recorded in `gaia_source.astrometry_origin`. Changing parallax shifts inferred stellar radius $R_\star \propto \varpi^{-1}$ and transiting planet radius $R_p$.
- **Fulton radius valley:** The observed gap in small transiting planet radii around $1.5\text{–}2.0\,R_\oplus$ (Fulton et al. 2017). We use a period-averaged midpoint of $1.75\,R_\oplus$ as a fixed threshold (a simplification of the period-dependent slope in Van Eylen et al. 2018).
- **Transit-radius dilution:** Extra light from an unresolved companion of magnitude difference $\Delta G = G_{\mathrm{comp}} - G_{\mathrm{host}}$ reduces the transit depth (Ciardi et al. 2015). If the planet orbits the brighter primary ($\Delta G \ge 0$), true radius scales by $X_R = \sqrt{1 + 10^{-0.4\Delta G}}$. If the planet orbits the fainter secondary ($\Delta G < 0$), $X_R = \sqrt{1 + 10^{+0.4|\Delta G|}}$.
- **Non-Single Star (NSS) and SEAPipe:** Gaia DR4 pipelines that fit orbital/accelerating pairs (`nss_two_body_orbit`, `nss_acceleration_astro`, `nss_resolved_pair`) and resolve nearby stars in the source environment (`gaia_source_environment`, summarized by `all_source_flags.sea_env_flag`).
- **Backyard sample:** Exoplanet host stars within $d < 200\,\mathrm{pc}$ ($\varpi_{\mathrm{DR3}} > 5\,\mathrm{mas}$; $N = 1,685$), where Gaia astrometry detects few-AU stellar and massive-planet orbits.
- **Brier score and ROC-AUC:** Proper scoring metrics. Brier score is mean squared error $\frac{1}{N}\sum_{i=1}^N (p_i - y_i)^2$ (lower is better). ROC-AUC is the probability that a random positive host outranks a random negative host ($0.5$ is chance, $1.0$ is perfect).

---

## 2. Sample, Pure-SVD Classifier, and Zero-Leakage Probabilities

We joined the NASA Exoplanet Archive Planetary Systems Composite Parameters table (`pscomppars`, queried 1 December 2026; 6,071 confirmed planets with Gaia DR3 IDs) with Gaia DR3 main-catalog astrometry, IPD shape diagnostics, RVS radial-velocity statistics, and DR3 NSS orbit and acceleration tables. All 64-bit Gaia `source_id` keys stay strings throughout ingestion and scoring. Exact base samples:
- **Full matched host catalog:** **4,492** unique Gaia DR3 hosts.
- **Valid DR3 RUWE sample:** **4,481** hosts (**320** with $\mathrm{RUWE} > 1.4$, `7.14%`; **136** with $1.25 < \mathrm{RUWE} \le 1.4$, `3.04%`; **456** total elevated).
- **Positive-parallax regression sample:** **4,475** hosts with valid $\mathrm{RUWE}$, $G$, and $\varpi > 0$ (excluding 6 negative-parallax hosts, including extreme scan-angle blends `Kepler-1923` and `Kepler-1427`, from $\log_{10}\varpi$ regressions).
- **Literature multiplicity note:** `sy_snum = 1` in the NASA Exoplanet Archive means no stellar companion is currently recorded in the archive literature; it is **not** a high-resolution adaptive-optics or speckle null result (Ziegler et al. 2020).

### 2.1 Frozen Five-Feature SVD ($N = 456$ Elevated-RUWE Hosts)

We standardize five features across all $N = 456$ hosts with $\mathrm{RUWE} > 1.25$ (zero missing values): $\ln(\mathrm{RUWE})$, `ipd_gof_harmonic_amplitude`, $\ln(1 + \mathrm{ipd\_frac\_multi\_peak})$, $\ln(1 + \mathrm{astrometric\_excess\_noise\_sig})$, and the Riello et al. (2021) color-corrected BP/RP flux excess $C^*$. Singular values are $[32.286, 21.917, 19.458, 17.706, 8.069]$.

| SVD Mode | Variance | $\ln(\mathrm{RUWE})$ | `ipd_amp` | $\ln(1+\mathrm{FMP})$ | $\ln(1+\mathrm{AEN}_\sigma)$ | Riello $C^*$ | Interpretation |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **V1** | 45.72% | `+0.603` | `+0.396` | `+0.358` | `+0.592` | `+0.031` | Total astrometric anomaly amplitude |
| **V2** | 21.07% | `-0.124` | `+0.353` | `-0.063` | `-0.121` | `+0.917` | Aperture flux excess ($C^*$) + harmonic blend |
| **V3** | 16.61% | `-0.070` | `-0.346` | `+0.891` | `-0.243` | `+0.152` | Resolved multi-peak visual pair mode |
| **V4** | 13.75% | `+0.331` | `-0.772` | `-0.251` | `+0.312` | `+0.366` | **Orbital wobble (`+`) vs scan-angle harmonic (`-`) axis** |
| **V5** | 2.86% | `+0.711` | `+0.051` | `-0.109` | `-0.692` | `-0.023` | Residual RUWE–AEN calibration axis |

Projecting every host onto the frozen SVD right-singular vectors defines two direct SVD subspace scores:

$$
S_{\mathrm{blend}} = 0.65\,V_3 - 0.75\,V_4 + 0.20\,V_2, \qquad S_{\mathrm{orb}} = 0.60\,V_1 + 0.80\,V_4 - 0.45\,V_3.
$$

**Classification rule (pure SVD subspace + bright-star hygiene):**
1. **`Normal_Single`** ($N = 4,036$): $\mathrm{RUWE} \le 1.25$ or `RUWE` missing.
2. **`ScanAngle_Blend`** ($N = 159$; **113** at $\mathrm{RUWE} > 1.4$, **46** at $1.25 < \mathrm{RUWE} \le 1.4$): $\mathrm{RUWE} > 1.25$ and $S_{\mathrm{blend}} \ge 0.20$. On $\mathrm{RUWE} > 1.4$, this pure SVD boundary agrees **89.1%** with the physical IPD rule (`ipd_amp >= 0.10` or `fmp >= 2`, $N = 128$).
3. **`Bright_Saturated`** ($N = 25$; **22** at $\mathrm{RUWE} > 1.4$, **3** at $1.25 < \mathrm{RUWE} \le 1.4$): $\mathrm{RUWE} > 1.25$, $S_{\mathrm{blend}} < 0.20$, $G < 6.0$, `sy_snum = 1`, and not in DR3 NSS. Excluding `sy_snum >= 2` removes known bright binaries such as `gam Cep` and `ups And`.
4. **`Orbital_Candidate`** ($N = 185$): $\mathrm{RUWE} > 1.4$, $S_{\mathrm{blend}} < 0.20$, and not `Bright_Saturated`.
5. **`Borderline_Elevated`** ($N = 87$): $1.25 < \mathrm{RUWE} \le 1.4$, $S_{\mathrm{blend}} < 0.20$, and not `Bright_Saturated` (labeled conservatively as borderline rather than confirmed orbital candidates).

**DR3 NSS input-cut transparency and RVS check:** Across all 4,492 hosts, **29** hold DR3 **astrometric** NSS solutions (26 from `nss_two_body_orbit`: 10 `OrbitalTargetedSearchValidated`, 9 `OrbitalTargetedSearch`, 5 `Orbital`, 1 `AstroSpectroSB1+OrbitalTargetedSearchValidated`, 1 `OrbitalTargetedSearch+SB1`; plus 3 from `nss_acceleration_astro`; 7 purely spectroscopic `SB1`/`SB2` solutions are excluded). Ten of these 29 have $\mathrm{RUWE} \le 1.25$ because `OrbitalTargetedSearch` did not require $\mathrm{RUWE} > 1.4$. Of the 19 with $\mathrm{RUWE} > 1.25$, 15 fall in `Orbital_Candidate` and 4 in `ScanAngle_Blend` (including known visual binary `WASP-2`). Because the DR3 astrometric NSS pipeline imposed an input cut `ipd_gof_harmonic_amplitude < 0.1` (Halbwachs et al. 2023; Arenou et al. 2023), low `ipd_amp` among DR3 NSS hosts is a pipeline consistency check, not independent proof of accuracy. Independently, Gaia DR3 RVS radial-velocity variability (`rv_chisq_pvalue < 0.001`, $\ge 5$ transits) rises from **5.6%** (`109/1,933`) in control hosts to **15.6%** (`12/77`, $\mathrm{OR} = 3.09$, $p = 0.0017$) in `Orbital_Candidate` and **21.1%** (`8/38`, $\mathrm{OR} = 4.46$, $p = 0.0013$) in `ScanAngle_Blend` hosts.

![Pure SVD subspace separation of 456 elevated-RUWE hosts, SVD V4 contrast loadings, and Gaia RVS variability](files/figures/fig1_svd_kinoform_vs_keplerian.png)

---

## 3. Architectural Contrast Unlocked by the SVD Split

Across the $N = 4,475$ positive-parallax hosts (reference = Multi-planet systems `sy_pnum >= 2`, $N = 1,055$), raw $\mathrm{RUWE} > 1.4$ shows no contrast for single Hot Jupiters (`6.32%` vs `6.07%`, $p = 0.90$) or Single Small Transiting planets (`7.21%` vs `6.07%`, $p = 0.27$). **Splitting by our pure-SVD filter reveals a strong visual-blend contrast that survives detection-method and Galactic-latitude controls:**

| Architecture (Mutually Exclusive, $N=4,475$) | $N$ | Raw `RUWE>1.4` | SVD `Orbital 1.4` | SVD `Blend 1.4` | Logit OR `Blend 1.4` (ctrl $G, \log\varpi$) | Logit OR `Blend 1.4` (ctrl $G, \log\varpi, \mathrm{Transit}, |b|<20^\circ$) | Holm-Adjusted $p$ (9 Primary Tests) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Multi-planet (`sy_pnum >= 2`)** | 1,055 | 6.07% (64) | 3.70% (39) | **1.42% (15)** | 1.00 (Ref) | 1.00 (Ref) | Ref |
| **Hot Jupiter (single)** | 775 | 6.32% (49) | 3.10% (24) | **3.23% (25)** | **2.23** [1.17–4.28] ($p=0.0155$) | **2.39** [1.23–4.66] ($p=0.0103$) | $p_{\mathrm{Holm}} = 0.109$ |
| **Cold Jupiter (single)** | 502 | **10.96% (55)** | **5.38% (27)** | **3.19% (16)** | **3.34** [1.54–7.24] ($p=0.0022$) | **3.27** [1.25–8.57] ($p=0.0159$) | **$p_{\mathrm{Holm}} = 0.0198$** |
| **Single Small Transit ($R_p < 4\,R_\oplus$)** | 1,788 | 7.21% (129) | 4.53% (81) | **2.68% (48)** | 1.61 [0.89–2.91] ($p=0.118$) | 1.62 [0.89–2.95] ($p=0.114$) | $p_{\mathrm{Holm}} = 0.592$ |
| **Combined Single Giants (`HJ + CJ`)** | 1,277 | 8.14% (104) | 3.99% (51) | **3.21% (41)** | — | **2.46** [1.31–4.60] (**$p=0.0049$**) | Pre-registered C4 |

**Confounding audit and hypotheses:** Adding `has_transit` ($\mathrm{OR} = 0.97$, $p = 0.94$) and Galactic plane crowding $|b| < 20^\circ$ ($\mathrm{OR} = 1.29$, $p = 0.30$) leaves the `Blend 1.4` contrast intact (**$\mathrm{OR} = 2.46$, $p = 0.0049$**). By contrast, in `Orbital 1.4`, `has_transit` has $\mathrm{OR} = 0.43$ ($p = 0.012$), reducing the controlled Cold Jupiter orbital OR from `1.89` ($p = 0.021$, $p_{\mathrm{Holm}} = 0.128$) to `1.19` ($p = 0.59$); this confirms that RV-discovered Cold Jupiters themselves drive much of the nearby astrometric signal. Two competing hypotheses explain the `Blend 1.4` contrast at 48–241 AU projected separation: (a) dynamical disk truncation and Kozai-Lidov migration suppressing multi-planet systems while favoring single giants, and (b) transit flux dilution and mutual inclination tilting reducing multi-planet transit detection efficiency. An **exploratory** check of Warm/Cold Giant eccentricities ($P > 10\,\mathrm{d}$) shows `46.5%` ($20/43$, median $e = 0.295$) with $e > 0.3$ in `Orbital_Candidate` hosts versus `27.8%` ($261/939$, median $e = 0.170$, Mann-Whitney $p = 0.066$, potentially influenced by RV trend fitting bias).

![Pure-SVD architectural odds ratios controlled for G and parallax alongside exploratory giant-planet eccentricity curves](files/figures/fig2_architectural_contrast.png)

---

## 4. Fulton Radius Valley Dilution and Parallax Hot-Swap Shock

Among 4,727 confirmed transiting planets with DR3 radii (3,625 hosts), **261 confirmed transiting planets orbit 209 `sy_snum = 1` hosts with $\mathrm{RUWE} > 1.4$** (rising to 377 planets around 296 hosts at $\mathrm{RUWE} > 1.25$). Assuming the companion lies inside the transit aperture, $\Delta G \approx \Delta K_p \approx \Delta T$, and no prior Kepler DR25 or TESS SPOC dilution correction was applied, the counts below give a transparent **upper bound** on primary-hosted radius inflation ($X_R = \sqrt{1 + 10^{-0.4\Delta G}}$):

| Dilution Scenario (261 Transiting Planets, 209 `sy_snum=1` `RUWE>1.4` Hosts) | $X_R$ | $\rho / \rho_0$ | Cross $1.5\,R_\oplus$ (of 94) | Cross $1.75\,R_\oplus$ (of 111) | Cross $4.0\,R_\oplus$ (of 212) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Equal-mass twin ($\Delta G = 0.0\,\mathrm{mag}$) | $1.414$ (+41.4%) | $0.35\times$ | 64 | 48 | 15 |
| Moderate companion ($\Delta G = 1.0\,\mathrm{mag}$) | $1.182$ (+18.2%) | $0.60\times$ | 27 | 17 | 2 |
| Faint companion ($\Delta G = 2.0\,\mathrm{mag}$) | $1.076$ (+7.6%) | $0.80\times$ | 15 | 10 | 0 |
| **Monte Carlo Uniform $\Delta G \in [0, 2]\,\mathrm{mag}$ (1,000 draws)** | **$1.203$** | **$0.57\times$** | **$32.5 \pm 3.0$** | **$22.7 \pm 2.6$** | **$4.2 \pm 1.3$** |

**Empirical DR3 parallax hot-swap calibration ($N = 29$):** For the 17 DR3 astrometric NSS hosts with $\mathrm{RUWE} > 1.4$, replacing single-star parallax with NSS parallax shifts $\varpi$ by median **0.70%** (`9/17 > 2 sigma`, max **13.93%** for `HD 16760`). Several extreme scan-angle blends (`Kepler-1923`, `Kepler-1427`, `Kepler-983`) already exhibit negative or unphysical DR3 single-star parallaxes.

![Fulton radius valley transit dilution upper bound and empirical DR3 NSS parallax hot-swap shifts](files/figures/fig3_fulton_valley_dilution_hotswap.png)

---

## 5. Zero-Leakage Probabilities and Two Dumbest Baselines

To eliminate DR3-to-DR4 leakage completely, our frozen probability model `p_nss_orbit_accel` uses **zero DR3 NSS indicators** — only gated SVD projections ($V_1, V_4, S_{\mathrm{blend}}$), $\mathrm{RUWE}$, Backyard proximity ($\varpi > 5\,\mathrm{mas}$), and the `Bright_Saturated` flag ($G < 6$, `sy_snum = 1`). Marginal means across all 4,492 hosts are `p_nss_orbit_accel = 0.0505`, `p_kinoform_env = 0.0290`, and `p_any_binary_hotswap = 0.0771`. Mean `p_nss_orbit_accel` by class: `Normal_Single` `0.022`, `Borderline_Elevated` `0.103`, `Orbital_Candidate` **`0.509`**, `ScanAngle_Blend` ($\mathrm{RUWE}>1.4$) `0.256`, `Bright_Saturated` ($\mathrm{RUWE}>1.4$) `0.100`.

Two naive baselines calibrated to the exact same marginal prevalence:
1. **`b0` (Constant prior):** Predicts the constant sample mean (`b0_nss = 0.0505`, `b0_kino = 0.0290`, `b0_any = 0.0771`) for every star ($\mathrm{ROC\text{-}AUC} = 0.500$).
2. **`b1` (Raw `RUWE > 1.4` step function):** Uses only whether DR3 $\mathrm{RUWE} > 1.4$ (`b1_nss = 0.3712` if $\mathrm{RUWE} > 1.4$ else `0.0259`; `b1_kino = 0.1455` vs `0.0200`).

**In-sample DR3 diagnostic (not out-of-sample):** Evaluated on the 29 DR3 astrometric NSS hosts (which share the DR3 input features used to design the SVD subspace), our zero-leakage `p_nss_orbit_accel` reaches $\mathrm{ROC\text{-}AUC} = 0.8909$ versus `0.7592` for `b1` (`+0.132`).

---

## 6. Seven Sealed Pre-Registered Claims for Gaia DR4 (2 December 2026)

All seven claims query **only core 2 December 2026 Gaia DR4 TAP tables** (Section 10 Schema Appendix). DR3-to-DR4 matching uses `dr3_neighbourhood` selecting `probable_match = true` (defined in CU9 draft Section 7.3 as `angular_distance < 60` mas after proper-motion propagation and `-0.25 <= magnitude_difference <= 0.35`), sorted deterministically by `probable_match` descending, smallest `angular_distance`, and smallest `source_id`. Missing required columns trigger `UNDEFINED`, never silent `FAIL`.

### Claim C1 (Prior Confidence: 65%) — Zero-Leakage Proper Scoring Dominance on New DR4 NSS Discoveries
- **Sealed Test:** Evaluated strictly on matched hosts **excluding** all 29 prior DR3 astrometric NSS hosts (`in_dr3_nss_astro = False`), `p_nss_orbit_accel` achieves strictly lower Brier score than both `b0_nss` and `b1_nss` **and** beats `b1_nss` in ROC-AUC by more than `+0.03` with 2.5% paired-bootstrap lower bound `> 0.03` ($p_{\mathrm{boot}}(\Delta\mathrm{AUC} \le 0.03) < 0.01$) for DR4 astrometric NSS outcomes (`astrometry_origin IN ('nss_two_body_orbit','nss_acceleration_astro','nss_multiple_orbits')` OR astrometric `nss_two_body_orbit` / `nss_acceleration_astro` OR `all_source_flags.non_single_star` bit 0).
- **Contrary Hypothesis:** On genuinely new DR4 detections, raw $\mathrm{RUWE} > 1.4$ alone (`b1`) matches our Brier score or comes within `0.03` ROC-AUC.
- **`UNDEFINED` Clause:** `UNDEFINED` if `probable_match` coverage `< 85%` (`< 3,819` of 4,492), `< 3,750` non-DR3-NSS matched hosts, `gaia_source` or `all_source_flags` schema fails, or `< 20` new DR4 astrometric NSS positives.

### Claim C2 (Prior Confidence: 70%) — Non-Circular SVD Routing Inside `RUWE > 1.4`
- **Sealed Test:** Among matched DR3 $\mathrm{RUWE} > 1.4$ hosts: (i) non-DR3-NSS `Orbital_Candidate` hosts receive DR4 astrometric NSS solutions at $\ge 1.5\times$ the rate of non-DR3-NSS `ScanAngle_Blend` hosts (Fisher one-sided $p < 0.01$; note: partially reflects DR4 NSS input filters), **and** (ii) using **SEAPipe and `nss_resolved_pair` ONLY (excluding `spurious_signal` to prevent scan-angle circularity)**, `ScanAngle_Blend` hosts receive resolved visual-companion flags (`sea_env_flag IN (1,3)` OR `nss_resolved_pair` OR `non_single_star` bit 3 OR `astrometry_origin = 'gaia_source_environment'` OR a close companion in `gaia_source_environment`) at $\ge 2.0\times$ the rate of `Orbital_Candidate` hosts (Fisher one-sided $p < 0.01$). The `+spurious_signal` diagnostic is also reported separately.
- **Contrary Hypothesis:** DR4 SEAPipe resolves visual companions at similar rates across low- and high-SVD-blend $\mathrm{RUWE} > 1.4$ hosts.
- **`UNDEFINED` Clause:** `UNDEFINED` if match coverage `< 85%`, schema check fails, or `< 250` matched $\mathrm{RUWE} > 1.4$ hosts (`< 100` non-DR3-NSS `Orbital_Candidate` or `< 75` `ScanAngle_Blend`).

### Claim C3 (Prior Confidence: 50%) — Bright-Star Saturation Exclusion ($G < 6$, `sy_snum = 1`)
- **Sealed Test:** Among the 22 `Bright_Saturated` hosts ($G < 6.0$, `sy_snum = 1`, non-DR3-NSS, $\mathrm{RUWE} > 1.4$), the DR4 astrometric NSS rate is $< 0.65\times$ the non-DR3-NSS `Orbital_Candidate` rate with Fisher one-sided $p < 0.05$, **and** $\ge 50\%$ appear in `bright_source_astrometry` via `matched_source_id`.
- **Contrary Hypothesis:** Bright $G < 6$ single-listed hosts with $\mathrm{RUWE} > 1.4$ yield DR4 NSS orbits at rates statistically indistinguishable from fainter orbital candidates.
- **`UNDEFINED` Clause:** `UNDEFINED` if `bright_source_astrometry` schema fails, match coverage `< 85%`, or `< 15` matched `Bright_Saturated` hosts.

### Claim C4 (Prior Confidence: 60%) — Multi-Planet Visual-Companion Contrast (SEAPipe-Only, Full Covariates)
- **Sealed Test:** Across matched `Multi`, `HJ_single`, and `CJ_single` hosts with positive DR3 parallax, controlling for $G$, $\log_{10}\varpi$, `has_transit`, and $|b| < 20^\circ$, single giant-planet hosts (`HJ_single` + `CJ_single`) show a DR4 **SEAPipe/resolved-pair-only** (`y_dr4_visual_seapipe = 1`, no `spurious_signal`) odds ratio $\mathrm{OR} \ge 1.5$ with two-sided $p < 0.05$ relative to Multi-planet hosts.
- **Contrary Hypothesis:** The DR3 visual-blend contrast vanishes in DR4 SEAPipe once detection method and Galactic crowding are controlled.
- **`UNDEFINED` Clause:** `UNDEFINED` if match coverage `< 85%`, `< 1,500` matched Multi/HJ/CJ hosts, or `< 25` DR4 SEAPipe/resolved-pair events.

### Claim C5 (Prior Confidence: 60%) — Backyard ($d < 200\,\mathrm{pc}$) Cold Jupiter Astrometric Detection Excess
- **Sealed Test:** Within the Backyard sample ($\varpi_{\mathrm{DR3}} > 5\,\mathrm{mas}$), single Cold Jupiter hosts (`CJ_single`, $N = 421$) achieve a DR4 astrometric NSS orbit/acceleration rate $\ge 1.5\times$ higher than Backyard Multi-planet hosts (`Multi`, $N = 468$, Fisher one-sided $p < 0.05$), driven by DR4 directly resolving known Cold Jupiters and close outer companions. We also log the period-consistency fraction (`|P_DR4 - P_archive| / P_archive <= 0.20`).
- **Contrary Hypothesis:** DR4 detects outer orbits around nearby multi-planet hosts at rates within $1.5\times$ of single Cold Jupiter hosts.
- **`UNDEFINED` Clause:** `UNDEFINED` if match coverage `< 85%` or `< 300` matched hosts in either Backyard group.

### Claim C6 (Prior Confidence: 60%) — Astrometric Parallax Hot-Swap Shock
- **Sealed Test:** Across matched hosts with hot-swapped `gaia_source.astrometry_origin` (`nss_two_body_orbit`, `nss_acceleration_astro`, `nss_multiple_orbits`, `gaia_source_environment`) and strictly positive parallaxes and errors in **both** `gaia_source` and `all_source_astrometry`, among DR3 $\mathrm{RUWE} > 1.4$ hot-swapped hosts: (i) $\ge 25\%$ shift parallax by $> 2\sigma$ using the conservative quadrature denominator $\sqrt{\sigma_{\mathrm{gs}}^2 + \sigma_{\mathrm{asa}}^2}$ (conservative because both solutions share the same Gaia transits), (ii) median relative shift $|\varpi_{\mathrm{gs}} - \varpi_{\mathrm{asa}}|/\varpi_{\mathrm{asa}} \ge 0.5\%$, and (iii) $\ge 5\%$ exceed $3.0\%$.
- **Contrary Hypothesis:** DR4's 66-month single-star AGIS baseline suppresses orbital parallax bias below $0.5\%$ median shift.
- **`UNDEFINED` Clause:** `UNDEFINED` if match coverage `< 85%`, `gaia_source` or `all_source_astrometry` schema fails, `< 50` total hot-swapped hosts, or `< 25` hot-swapped hosts with DR3 $\mathrm{RUWE} > 1.4$ (does not require `all_source_flags`).

### Claim C7 (Prior Confidence: 50%) — Fulton Radius Valley Dilution by Close DR4 SEAPipe Companions
- **Sealed Test:** Among the 209 `sy_snum = 1` transiting hosts with DR3 $\mathrm{RUWE} > 1.4$, DR4 `gaia_source_environment` resolves $\ge 20$ hosts with a close non-parent companion (`matched_to_parent = 0`, `distance_to_parent_source <= 700` mas OR absent from DR4 `gaia_source` within `1000` mas) having signed $\Delta G = G_{\mathrm{comp}} - G_{\mathrm{host}} < 2.0\,\mathrm{mag}$, **and** evaluating **all** confirmed transiting planets per host (`transit_rade_list`) with the signed primary ($\Delta G \ge 0$) or secondary ($\Delta G < 0$) dilution formula shifts at least **3 hosts** across the $1.75\,R_\oplus$ Fulton valley midpoint.
- **Contrary Hypothesis:** Close companions around these 209 hosts either sit inside SEAPipe's inner working angle ($\rho < 0.1''$) or are fainter than $\Delta G = 2.0\,\mathrm{mag}$.
- **`UNDEFINED` Clause:** `UNDEFINED` if match coverage `< 85%`, `gaia_source` or `gaia_source_environment` schema fails, or `< 150` matched hosts in the 209-host watch list.

---

## 7. Boyden Tiling Tree

```text
Root: Elevated-RUWE Exoplanet Hosts in Gaia DR3 (N = 456 / 4,492; 320 RUWE>1.4, 136 borderline)
├── Tile 1: Pure-SVD Subspace Routing (RUWE > 1.25)
│   ├── Tile 1A: Orbital_Candidate (N = 185, RUWE > 1.4, S_blend < 0.20) -> C1, C2, C5
│   ├── Tile 1B: Borderline_Elevated (N = 87, 1.25 < RUWE <= 1.4, S_blend < 0.20) -> C1
│   ├── Tile 1C: ScanAngle_Blend (N = 159; 113 RUWE > 1.4, 46 borderline, S_blend >= 0.20) -> C2, C4, C7
│   └── Tile 1D: Bright_Saturated (N = 25; 22 RUWE > 1.4, G < 6, sy_snum = 1, non-NSS) -> C3
├── Tile 2: Exoplanet System Architecture (Controlled for G, log10 plx, Transit, |b|<20)
│   ├── Tile 2A: 48-241 AU Visual-Blend Band -> Single Giants vs Multi-Planet -> C4
│   └── Tile 2B: Backyard d < 200 pc Cold Jupiter Astrometric Detections -> C5
└── Tile 3: Planet Parameter Shock on 2 December 2026
    ├── Tile 3A: Astrometric Parallax Hot-Swap (gaia_source vs all_source_astrometry) -> C6
    └── Tile 3B: Close SEAPipe Transit Dilution (signed Delta G, all planets/host) -> C7
```

---

## 8. Kill Table

| Claim / Assumption | Exact 2 Dec 2026 DR4 Observation That Kills It | Consequence |
| :--- | :--- | :--- |
| **C1 (Zero-leakage proper scoring)** | $\mathrm{Brier}_{\mathrm{model}} \ge \min(\mathrm{Brier}_{b0}, \mathrm{Brier}_{b1})$ OR 2.5% bootstrap AUC gain $\le 0.03$ on new NSS | Pure-SVD probabilities add insufficient skill over raw $\mathrm{RUWE} > 1.4$. |
| **C2 (SVD routing, SEAPipe-only)** | Orbital/Blend new-NSS ratio $< 1.5$ OR Blend/Orbital SEAPipe-only ratio $< 2.0$ ($p \ge 0.01$) | SVD scan-angle projection fails to separate visual pairs from tight orbits. |
| **C3 ($G<6$ saturation exclusion)** | `Bright_Saturated` NSS rate $\ge 0.65\times$ Orbital rate or Fisher $p \ge 0.05$ or $< 50\%$ in `bright_source_astrometry` | Bright single-listed `RUWE>1.4` hosts are true orbits, not saturation artifacts. |
| **C4 (SEAPipe architectural contrast)** | Full-covariate logistic $\mathrm{OR} < 1.5$ or $p \ge 0.05$ for single giants vs multi-planet | DR3 visual-blend depletion of multi-planet systems does not replicate in DR4 SEAPipe. |
| **C5 (Backyard Cold Jupiter yield)** | Backyard `CJ_single` / `Multi` DR4 NSS ratio $< 1.5$ or $p \ge 0.05$ | DR4 detects nearby Cold Jupiters and multi-planet outer companions at comparable rates. |
| **C6 (Parallax hot-swap shock)** | $< 25\%$ shift $> 2\sigma$, median shift $< 0.5\%$, or $< 5\%$ exceed $3\%$ on $\mathrm{RUWE}>1.4$ hot-swaps | 66-month AGIS astrometry already neutralizes binary parallax bias. |
| **C7 (Close SEAPipe Fulton crossings)** | $< 20$ resolved close ($\le 700\,\mathrm{mas}$) $\Delta G < 2$ hosts OR $< 3$ hosts crossing $1.75\,R_\oplus$ | Hidden transiting companions sit inside SEAPipe's inner limit or are too faint. |
| **Schema assumption (CU9 draft)** | Final DR4 renames/drops a core TAP column (`astrometry_origin`, `sea_env_flag`, etc.) | Affected claim returns `UNDEFINED` via explicit column guard; update mapping before re-scoring. |
| **Hidden-host assumption (`sy_snum=1`)** | Cross-match with AO/speckle catalogs (e.g., Furlan/Ziegler) shows most C7 companions already known | True *newly* inflated planet count is smaller than the `sy_snum=1` upper bound. |

---

## 9. Four Follow-Up Doors Unlocked on 2 December 2026

1. **Joint Astrometry + HRD Mass Deblending (`nss_masses`):** Cross-match our 185 `Orbital_Candidate` and 87 `Borderline_Elevated` hosts with `nss_masses.exoplanet_candidate_hrd_proba` to separate stellar companions from brown dwarfs and Cold Jupiters.
2. **Speckle/AO Reconciliation and Deepened Fulton Valley:** Cross-match all DR4 SEAPipe-resolved transiting hosts against published Kepler/TESS AO/speckle surveys and Kepler DR25/TESS SPOC crowding metrics to isolate genuinely uncalibrated radius shifts.
3. **RVS Scan-Angle Doppler Audit (`all_source_rvs`):** Check how many `ScanAngle_Blend` hosts with DR3 RVS jitter (`21.1%`) receive DR4 `rv_single_method_used = 5` (scan-angle RV model) versus true spectroscopic binary orbits.
4. **Sub-0.1" Residual Gap Follow-Up:** Target `ScanAngle_Blend` transiting hosts with high DR4 `spurious_signal.astro_scanangle_sig35` but no SEAPipe companion for ground-based speckle/interferometric imaging.

---

## 10. Frozen DR4 Schema Appendix, Predictions Schema, and SHA-256 Provenance

### 10.1 Verified Core 2 December 2026 Gaia DR4 TAP Schema Appendix
Every table and column queried by `files/code/fetch_dr4.py` and `files/code/score_dr4.py` was verified against the official DPAC CU9 draft document **`Gaia DR4: preliminary catalogue data model` (CU9-L, Issue D.0, dated 2026-05-20)**:
- **`gaia_source` [TAP]** (Sec. 1.1, pp. 11–55): `source_id`, `astrometry_origin` (p. 15; strings `all_source_astrometry`, `gaia_source_environment`, `crowded_field_source`, `nss_acceleration_astro`, `nss_two_body_orbit`, `nss_vim_fl`, `nss_multiple_orbits`), `winning_source_id_phot` (p. 14), `parallax`, `parallax_error`, `ruwe` (p. 29; `NULL` for NSS astrometry), `phot_g_mean_mag`.
- **`spurious_signal` [TAP]** (Sec. 1.2, pp. 56–63): `source_id`, `astro_scanangle_ampl35`, `astro_scanangle_sig35` (p. 62), `phot_g_scanangle_sig24` (p. 60), `phot_g_corr_ipd` (p. 59).
- **`all_source_astrometry` [TAP]** (Sec. 2.1, pp. 64–90): `source_id`, `parallax`, `parallax_error`, `ruwe` (p. 83), `ipd_gof_harmonic_amplitude`, `ipd_frac_multi_peak`, `ipd_frac_high_gof`.
- **`all_source_flags` [TAP]** (Sec. 2.2, pp. 91–97): `source_id`, `in_gaia_source` (p. 92), `non_single_star` (p. 93; bit 0 = astrometric, bit 1 = spectroscopic, bit 2 = eclipsing, bit 3 = resolved astrometric), `sea_env_flag` (p. 94; 0 = single, 1 = multiple sources, 2 = extended primary, 3 = extended + additional).
- **`all_source_rvs` [TAP]** (Sec. 2.5, pp. 128–172): `source_id`, `radial_velocity_single`, `rv_single_method_used` (p. 137; value `5` = scan-angle RV model), `rv_assumed_sb2` (p. 133).
- **`bright_source_astrometry` [TAP]** (Sec. 6.1, pp. 526–541): `source_id`, `matched_source_id` (p. 528; matches `all_source_astrometry.source_id`), `parallax`, `parallax_error`.
- **`dr3_neighbourhood` [TAP]** (Sec. 7.3, pp. 568–570): `source_id` (DR4), `dr3_source_id`, `angular_distance` (mas), `magnitude_difference` (DR4 minus DR3), `proper_motion_propagation`, `probable_match` (p. 570; `angular_distance < 60` mas and `-0.25 <= magnitude_difference <= 0.35`).
- **`nss_acceleration_astro` [TAP]** (Sec. 10.1, pp. 725–740): `source_id`, `solution_type`, `parallax`, `parallax_error`, `acceleration_ra`, `acceleration_dec`, `significance`, `gof`.
- **`nss_resolved_pair` [TAP]** (Sec. 10.7, pp. 788–810): `source_id`, `source_id_secondary` (p. 788), `solution_type` (`ResolvedPairFixed`, `ResolvedPairLinear`, `ResolvedPairAcceleration`), `parallax`, `parallax_error`.
- **`nss_two_body_orbit` [TAP]** (Sec. 10.8, pp. 811–842): `source_id`, `solution_type` (p. 812; `Orbital`, `OrbitalAlternative`, `OrbitalPoorlyConstrained`, `AstroSpectroSB1`, `AstroSpectroSB2`, `VIMO`, etc.), `parallax`, `parallax_error`, `period`, `eccentricity`.
- **`gaia_source_environment` [TAP]** (Sec. 16.1, pp. 952–957): `source_id`, `parent_source_id` (p. 953), `phot_g_mean_mag` (p. 955), `distance_to_parent_source` (mas, p. 956), `parent_env_flag`, `matched_to_parent` (p. 956; `0` = non-parent companion).

### 10.2 Frozen Predictions File Schema (`files/predictions_exoplanet_hosts.csv.gz`)
Contains **4,492 rows** sorted by string `dr3_source_id`, with 54 columns: identifiers and coordinates (`dr3_source_id`, `hostname`, `ra`, `dec`, `abs_b`), DR3 astrometry/photometry/RVS (`phot_g_mean_mag`, `parallax`, `parallax_error`, `dist_pc`, `is_backyard`, `bp_rp`, `c_star`, `ruwe`, `astrometric_excess_noise`, `astrometric_excess_noise_sig`, `ipd_gof_harmonic_amplitude`, `ipd_gof_harmonic_phase`, `ipd_frac_multi_peak`, `rv_amplitude_robust`, `rv_chisq_pvalue`, `rv_nb_transits`, `in_dr3_nss_orbit`, `in_dr3_nss_accel`, `in_dr3_nss_astro`), planet architecture and full radii (`sy_pnum`, `sy_snum`, `is_hidden_single`, `has_transit`, `arch_cat`, `max_orbper`, `n_transiting_planets`, `transit_rade_list`, `min_transit_rade`, `max_transit_rade`, `in_fulton_danger_zone`, `in_transit_dilution_watch`), SVD projections (`svd_v1`–`svd_v4`, `svd_blend_score`, `svd_orbit_score`, `beam_kepler`, `beam_kinoform`, `beam_ratio`, `dr4_pred_class`), and sealed probabilities plus baselines (`p_nss_orbit_accel`, `p_kinoform_env`, `p_any_binary_hotswap`, `b0_nss`, `b0_kino`, `b0_any`, `b1_nss`, `b1_kino`, `b1_any`).

### 10.3 Reproduction, Tests, and SHA-256 Provenance
Input queries: NASA Exoplanet Archive `pscomppars` TAP snapshot (1 Dec 2026) joined via exact Gaia DR3 `source_id` against ARI Heidelberg Gaia DR3 TAP (`gaiadr3.gaia_source`, `gaiadr3.nss_two_body_orbit`, `gaiadr3.nss_acceleration_astro`). Run the 18-test verification suite:

```bash
PYTHONPATH=files/code pytest -v files/code/test_score_dr4.py
```

| File | Role | SHA-256 Digest |
| :--- | :--- | :--- |
| `files/predictions_exoplanet_hosts.csv.gz` | Frozen 4,492-host pure-SVD prediction table | `4964d71fe6dc5966aecafea990f5fd3b07e9ea218ab653e6f9ccd2eb3bf0e162` |
| `files/figures/fig1_svd_kinoform_vs_keplerian.png` | Figure 1 (300 dpi, pure-SVD subspace & RVS) | `aa19a8abf74d37cda362cc136790f6f73bd453e048bd4c7c73a71cac7991d87e` |
| `files/figures/fig2_architectural_contrast.png` | Figure 2 (300 dpi, architectural ORs & eccentricity) | `90310b207f568358f222a41c5b2aa7c03aef28d100527551fce7296ddc07b9fc` |
| `files/figures/fig3_fulton_valley_dilution_hotswap.png` | Figure 3 (300 dpi, Fulton dilution & parallax shock) | `5048be8f9676285a508fc97e67dcfffc78cd63804f6a91f9ccb5299e5bd0f8ba` |
| `files/code/fetch_dr4.py` | Core 2 Dec 2026 DR4 TAP batch fetcher | `42e97bcf0770b8e6dbaf1ab6879313899f743d42be4494e9b3dbfde4a64ad3d7` |
| `files/code/score_dr4.py` | Zero-leakage claim & proper-scoring engine | `d1c1f07691d7e9eb7d8da52bd67109b3030a187f50231f95630b0e8673f66df7` |
| `files/code/test_score_dr4.py` | 18-test standalone pytest suite | `d24aec5e1c335bc654a32cd6320443248909de6008517aafdc0aaf6ad30da0f3` |
| `files/sciscape/agents.json` | Agent attribution metadata | `8e076591940b688546c9d70e084b1e91826590649200e992052d19b39b83f885` |
| `files/review_fable52.md` | Critical peer review by Claude Fable 5.2 | `0573042960ba84072fd255d5a952f979d265966c2600528a7cdc24df296cabc1` |
| `files/paper.tex` | Two-column LaTeX manuscript source | `8893429ec0919decc415bda0d40209515b3af678d4bc7ba5fc05b1b5f441d7d0` |
| `files/paper.pdf` | Compiled 5-page two-column preprint PDF | `70e20a868dafad404237cdf10078e66d20e152c0e9d96983d021fc6b9d28972c` |
| Input: `exoplanet_hosts_dr3.csv` | Gaia DR3 source catalog (4,492 hosts) | `c9a9f1a36a507030ec694e8b33d51f27a75a37ccb7027350d36ea211cf068a57` |
| Input: `nasa_exoplanets_pscomppars.csv` | NASA Exoplanet Archive composite table | `84826b46af323ae37205d8cecf631db0b2fa6f5b98127e2474f01b64eb06d7fa` |
| Input: `exoplanet_hosts_dr3_nss_orbit.csv` | Gaia DR3 NSS two-body orbits (35 rows) | `2fb79513477f59fdd69fe7866d5e0dad6abb4a47f6304806413429ecf3de6769` |
| Input: `exoplanet_hosts_dr3_nss_accel.csv` | Gaia DR3 NSS accelerations (3 rows) | `bd22c795d1ce8e3a7d757e21bfd530e000a6b6349794a7763564e50ba1c45420` |
