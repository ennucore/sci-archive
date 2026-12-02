# Singular value decomposition and coherent beamforming separate disguised twin binaries from rapid rotators before Gaia DR4

When a single star spins fast, its dark spectral lines smear out evenly in wavelength. Two nearly identical stars in a tight orbit can mimic that same smeared signature when one telescope spectrum blends their shifting light together. Before Gaia Data Release 4 opens on 2 December 2026, we separate hidden twin pairs from true fast spinners among 5,901 nearby Sun-like stars within 250 parsecs and seal eight testable predictions.

## 1. Plain-Language Glossary

We define every technical term before we use it.

- **Doppler broadening (`vbroad`)**: The widening of dark absorption lines in a star spectrum. A fast-spinning star pushes one side toward Earth (blueshift) and pulls the opposite side away (redshift). In Gaia Data Release 3 (DR3), `vbroad` measures this line width in $\mathrm{km\,s^{-1}}$ using a single-star spin kernel (Frémat et al. 2023).
- **Double-lined spectroscopic binary (SB2)**: Two stars in a close orbit whose light blends in one telescope image, producing two shifting sets of absorption lines. When both stars have nearly equal mass and brightness (a **twin binary**), the combined pair is up to $0.753\,\mathrm{mag}$ brighter than a single star of the same color.
- **TODCOR**: Two-Dimensional Correlation, invented by Zucker & Mazeh (1994). TODCOR matches an observed spectrum against two stellar templates at two velocities at the same time to separate blended double lines. According to the Gaia DPAC CU9 Preliminary Catalogue Data Model (`CU9-L`, Draft Issue D Rev 0, 2026-05-20, `gaia.cu9.archive 21.7.branch`), Gaia DR4 runs `TodCorHeavy` on Radial Velocity Spectrometer (RVS) transits brighter than `external_apparent_grvs = 12` and publishes `fraction_double_lined` and `rv_assumed_sb2` in `all_source_rvs`.
- **2nd-harmonic line-width breathing**: The transit-to-transit swing in apparent line width of a blended twin binary. A single spinning star keeps one constant line width across transits. An equal-mass twin opens its line separation $|\Delta v(t)| = (K_1 + K_2)|\sin(\Omega t)|$ twice per orbit (at both quadratures) and closes it twice per orbit (at both conjunctions), creating a modulation at twice the orbital frequency ($2 f_{\mathrm{orb}}$). Because Gaia DR3 derives `vbroad_error` from the scatter of single-transit widths (Frémat et al. 2023), this breathing inflates the epoch dispersion $\sigma_{\mathrm{vbroad,epoch}}$. (The same formula appears in the DR4 draft data model, subject to final DR4 documentation.)
- **Singular Value Decomposition (SVD)**: A matrix factorization $X = U \Sigma V^{\top}$ that extracts independent directions of shared variation across measurements without class labels.
- **Coherent multi-channel beamforming**: A linear matched filter $w \propto \Sigma^{-1}(\mu_1 - \mu_0)$ that weights signals across Doppler, photometric, and astrometric channels while dividing out shared noise covariance.
- **Scan-angle harmonic signal**: A periodic modulation tied to the scan angle $\psi$ of the spinning Gaia spacecraft (Holl et al. 2023; optically analogous to a kinoform phase-grating harmonic). A partially resolved pair (angular separation roughly $50\text{--}500\,\mathrm{mas}$) projects differently along different scan angles, producing harmonics in image fit (`ipd_gof_harmonic_amplitude`), photometry ($K_2, K_4$), astrometry ($K_3, K_5$), and RVS velocity ($K_1$).
- **Consolidated replacement (`gaia_source` vs `all_source_rvs`)**: In the DR4 draft data model, `gaia_source` consolidates only validated solutions across modules (`vbroad_origin`, `radial_velocity_origin`). When DR4 flags a star as a suspected SB2 (`fraction_double_lined >= 0.1`, Bit 2 of `rv_invalid_reason`), DR4 omits the single-star `vbroad` from `gaia_source` (setting it to `NULL`) while retaining raw flags in `all_source_rvs`. Importantly, normal single-lined radial-velocity variability (SB1) does **not** set an invalidation bit in `rv_invalid_reason`; only SB2 double lines (Bit 2), `rv_assumed_sb2` (Bit 24), emission lines (Bit 3), or extreme scatter ($\ge 577\,\mathrm{km\,s^{-1}}$, Bit 25) invalidate bright-star radial velocities and `vbroad`.

## 2. The DR3 `vbroad` Blind Spot in the Solar Neighborhood

We queried Gaia DR3 (ARI Heidelberg TAP mirror) to build four complete nearby catalogs:

1. **100 pc complete bright sample** (`parallax > 10 mas`, `grvs_mag < 12.0`): $N = 88{,}489$ sources, including **$16{,}938$** FGK main-sequence stars with measured `vbroad`, `parallax_over_error > 15`, $0.65 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} \le 1.35$, and $3.0 \le M_G \le 8.5$.
2. **250 pc high-broadening sample** (`parallax > 4 mas`, `vbroad > 20 km/s`): $N = 38{,}866$ sources, including **$9{,}459$** FGK main-sequence stars (**$6{,}538$** at $G_{\mathrm{RVS}} \le 11.0$ and **$2{,}884$** at $11.0 < G_{\mathrm{RVS}} < 12.0$).
3. **All-sky DR3 confirmed SB2 reference set** (`gaiadr3.nss_two_body_orbit` with `nss_solution_type LIKE '%SB2%'`): $N = 5{,}376$ systems ($4{,}630$ `SB2`, $746$ `SB2C`), including **$1{,}245$** FGK main-sequence stars within $250\,\mathrm{pc}$ ($197$ within $100\,\mathrm{pc}$).
4. **DR3 rotation modulation and non-single-star cross-matches**: `vari_rotation_modulation` ($N = 385$ within $250\,\mathrm{pc}$ at `vbroad > 20`) and `nss_two_body_orbit` for all `non_single_star > 0` stars in our frozen cohort.

As documented by Katz et al. (2023) and Frémat et al. (2023), Gaia DR3 withheld single-star `radial_velocity` and `vbroad` from all systems detected as SB2. We verify this pipeline behavior directly: **0 of 5,376 (0.00%)** DR3 confirmed SB2s have a published DR3 `vbroad` or `radial_velocity`. In the 250 pc FGK SB2 reference set ($N = 1{,}245$), **98.9%** sit on the photometric twin sequence ($\Delta M_G < -0.45\,\mathrm{mag}$, median $\Delta M_G = -0.868\,\mathrm{mag}$), with median $K_1 + K_2 = 102.2\,\mathrm{km\,s^{-1}}$, median period $P = 7.87\,\mathrm{d}$, and mostly normal astrometry (`ruwe > 1.4` for 23.1%; `ipd_gof_harmonic_amplitude > 0.05` for 9.0%). Because we select on non-null DR3 `vbroad > 20 km/s`, our frozen sample starts with **zero** DR3-confirmed SB2s by construction; any twin SB2 inside it escaped DR3's SB2 filter.

We restrict our frozen catalog to **$G_{\mathrm{RVS}} \le 11.0$**. In the DR4 draft data model (`all_source_rvs.vbroad_invalid_reason`), Bit 1 invalidates `vbroad` for all stars fainter than `external_apparent_grvs = 11`. Cutting at $G_{\mathrm{RVS}} \le 11.0$ removes that faintness confound so `gaia_source.vbroad IS NULL` isolates Bit 0 / SB2 invalidation. Removing evolved subgiants ($\Delta M_G \le -1.3$) and requiring complete 8-channel DR3 inputs leaves exactly **$N = 5{,}901$** stars (`files/predictions_fgk_250pc.csv.gz`).

## 3. Methods: Ridge Calibration, 2nd-Harmonic Detrending, SVD, and Beamforming

### 3.1 Empirical Single-Star Main-Sequence Ridge
From the 100 pc catalog, we select clean slow stars (`vbroad < 12`, `ruwe < 1.15`, `ipd_frac_multi_peak == 0`, `non_single_star == 0`, and `rv_chisq_pvalue > 0.05` or null; $N = 7{,}611$). Across 28 color bins in $0.65 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} \le 1.35$, we take the kernel-density mode of $M_G$ and fit a fourth-degree polynomial $M_{G,\mathrm{MS}}(c)$:

$$
M_{G,\mathrm{MS}}(c) = -5.53588\,c^4 + 24.95820\,c^3 - 44.30566\,c^2 + 39.78381\,c - 9.27439.
$$

Photometric overluminosity is $\Delta M_G = M_G - M_{G,\mathrm{MS}}(G_{\mathrm{BP}} - G_{\mathrm{RP}})$. Negative $\Delta M_G$ marks a star brighter than the single-star ridge (an equal-mass twin lies near $-0.753\,\mathrm{mag}$). On clean slow stars, the median residual is $-0.005\,\mathrm{mag}$ with $\mathrm{MAD} = 0.147\,\mathrm{mag}$.

### 3.2 SNR-Detrended 2nd-Harmonic Breathing (`svb_excess`)
In Gaia DR3 (Frémat et al. 2023), the pipeline computes

$$
\texttt{vbroad\_error} = \sqrt{\frac{\pi}{2}} \frac{\sigma_{\mathrm{vbroad,epoch}}}{\sqrt{\texttt{vbroad\_nb\_transits}}}.
$$

We invert this relation to recover $\sigma_{\mathrm{vbroad,epoch}}$. Because measurement noise increases with magnitude and line width, we fit a linear baseline on quiet single-sequence stars ($|\Delta M_G| < 0.25$, `rv_chisq_pvalue > 0.05`, `ruwe < 1.15`; $N = 249$):

$$
\log_{10}\sigma_{\mathrm{vbroad,epoch,base}} = -3.0113 + 0.3321\,G_{\mathrm{RVS}} + 0.6591\,\log_{10}(\texttt{vbroad}).
$$

The residual $\texttt{svb\_excess} = \log_{10}\sigma_{\mathrm{vbroad,epoch}} - \log_{10}\sigma_{\mathrm{vbroad,epoch,base}}$ measures transit-to-transit line-width dispersion above the quiet noise floor.

### 3.3 Equal-Variance SVD, Supervised Proxy Model, and Rule-Defined Subsets
We build an $N \times 8$ anomaly matrix: `svb_excess`, $\log_{10}(\texttt{rv\_amplitude\_robust} + 0.5)$, $\log_{10}(\texttt{radial\_velocity\_error})$, $-\log_{10}(\texttt{rv\_chisq\_pvalue} + 10^{-16})$, $-\Delta M_G$, $\log_{10}(\texttt{ruwe})$, $\log_{10}(\texttt{ipd\_gof\_harmonic\_amplitude} + 10^{-3})$, and $\log_{10}(\texttt{vbroad})$. We apply rank-Gaussian scaling (`QuantileTransformer`) and unit-variance standardization before SVD so heavy astrometric tails do not dominate `SV1`.

We compute two separate linear projections:
1. **Strictly non-photometric 7-channel models (zero-leakage in DR3):** Unsupervised `sv1_doppler` and `sv2_kinoform`, plus a 5-fold cross-validated coherent beamformer `beam_score_np` ($w \propto (\Sigma + 0.05 I)^{-1}(\mu_1 - \mu_0)$) that excludes $-\Delta M_G$ completely and is validated against held-out photometric overluminosity.
2. **Full 4-SV probability model (`p_beam_sb2`) for out-of-sample DR4 scoring:** A regularized 5-fold CV logistic model on `(sv1, sv2, sv3, sv4)` trained against the explicit DR3 tight-twin Doppler proxy label $Y_{\mathrm{proxy}} = (\Delta M_G < -0.45) \wedge (\texttt{rv\_chisq\_pvalue} < 10^{-3}) \wedge (\texttt{rv\_amplitude\_robust} > 20\,\mathrm{km\,s^{-1}})$, which has prevalence **$24.32\%$ ($1{,}435 / 5{,}901$)** and includes Island 1 plus astrometrically perturbed high-RV twins. Because $Y_{\mathrm{proxy}}$ is built from the same DR3 channels, `p_beam_sb2` is **not** zero-leakage within DR3; its true out-of-sample test is Gaia DR4. We clip probabilities to $[0.02, 0.95]$ and fit simple reference baselines `b0_const` ($0.2432$), `b1_vbroad` (logistic on `vbroad` alone), and `b1_rvamp` (logistic on `rv_amplitude_robust` alone) to the same $24.32\%$ prevalence.

To separate distinct physical failure modes for DR4 testing, we also define three **rule-defined, mutually exclusive subsets** on raw DR3 columns (visualized in the SVD plane in Figure 2B):
- **Island 1 — Tight Unresolved Disguised SB2 Candidates ($N = 695$: $521$ GK dwarfs, $174$ F dwarfs):** $\Delta M_G < -0.45$, `rv_chisq_pvalue < 1e-3`, `rv_amplitude_robust > 20 km/s`, `ruwe < 1.4`, `ipd_gof_harmonic_amplitude < 0.05`.
- **Island 2 — Partially Resolved Scan-Angle Binary Candidates ($N = 1{,}235$):** $\Delta M_G < -0.35$ and (`ruwe > 2.0` or `ipd_gof_harmonic_amplitude > 0.08`).
- **Island 3 — Pure Single Rapid Rotator Candidates ($N = 225$: $39$ GK dwarfs, $186$ F dwarfs):** $|\Delta M_G| < 0.25$, `rv_chisq_pvalue > 0.05`, `ruwe < 1.2`, `ipd_gof_harmonic_amplitude < 0.05`, `non_single_star == 0`.

**Spectral-type composition disclosure:** Because cooler GK dwarfs ($G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.85$) spin down by magnetic braking while warmer F dwarfs ($0.65 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} < 0.85$) retain rapid rotation, Island 1 is 75% GK whereas Island 3 is 83% F. To control for this effective-temperature confound, Claim C1 explicitly tests **both** the full Island 1 vs Island 3 contrast and the color-balanced F-dwarf subsample ($0.65 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} < 0.85$, where $N = 174$ vs $N = 186$ are nearly 1:1).

## 4. Empirical Evidence on Real Gaia DR3 and DR2 Data

### 4.1 Nine-Fold Twin-Sequence Pile-Up Below the Kraft Break
In our complete 100 pc GK dwarf sample ($G_{\mathrm{BP}} - G_{\mathrm{RP}} \ge 0.85$):
- At `vbroad < 10 km/s` ($N = 10{,}287$), **$499/10{,}287 = 4.9\%$** (Wilson 95% CI: **$4.5\%\text{--}5.3\%$**) sit on the twin sequence ($\Delta M_G < -0.45$), **14.0%** have `rv_chisq_pvalue < 1e-3`, and median `rv_amplitude_robust` is **$2.54\,\mathrm{km\,s^{-1}}$**.
- At `vbroad` $20\text{--}25\,\mathrm{km\,s^{-1}}$, **$26/59 = 44.1\%$** (95% CI: **$32.2\%\text{--}56.7\%$**, a **9.0×** jump) sit on the twin sequence and **59.3%** are RV-variable. At `vbroad` $50\text{--}100\,\mathrm{km\,s^{-1}}$, **$20/47 = 42.6\%$** (95% CI: **$29.5\%\text{--}56.7\%$**) sit on the twin sequence and **87.2%** are RV-variable (median `rv_amp` $= 17.5\,\mathrm{km\,s^{-1}}$).
- Across the 250 pc GK sample at $G_{\mathrm{RVS}} \le 11$ and `vbroad > 25 km/s`, **4.4× more stars** sit on the twin sequence ($N = 1{,}211$, 92.7% RV-variable, median `rv_amp` $= 33.3\,\mathrm{km\,s^{-1}}$) than on the single-star main sequence ($N = 277$).

![Cosmic Backyard CMD and 100 pc GK Twin Pile-Up](files/figures/fig1_cmd_twin_pileup.png)

### 4.2 Exact 1-to-1 Matched-Pair Tests (Paired Wilcoxon)
Within the 250 pc FGK `vbroad > 25 km/s` sample, we matched 2,737 twin-sequence stars ($\Delta M_G < -0.45$) 1-to-1 with single-sequence stars ($-0.25 < \Delta M_G < 0.30$) at matched `vbroad` ($34.3$ vs $34.3\,\mathrm{km\,s^{-1}}$), $G_{\mathrm{RVS}}$ ($10.52$ vs $10.53$), and color. Paired Wilcoxon signed-rank tests confirm strong excess variability on the twin sequence:
- `radial_velocity_error`: **$2.04$ vs $1.09\,\mathrm{km\,s^{-1}}$** (**1.87×**, paired Wilcoxon $p = 1.1 \times 10^{-81}$).
- `rv_amplitude_robust`: **$26.6$ vs $14.1\,\mathrm{km\,s^{-1}}$** (**1.89×**, paired Wilcoxon $p = 2.2 \times 10^{-80}$).
- `ruwe > 1.4`: **41.1% vs 25.5%** (median $1.206$ vs $1.043$, paired Wilcoxon $p = 4.0 \times 10^{-19}$).
- In bright matched pairs ($G_{\mathrm{RVS}} < 10$, $N = 1{,}340$), single-sequence stars show **5.0× higher** DR3 `vari_rotation_modulation` detection (**9.4% vs 1.9%**), whereas twin-sequence stars show **1.52× higher** `rv_renormalised_gof` (paired Wilcoxon $p = 2.8 \times 10^{-17}$) and elevated `ipd_gof_harmonic_amplitude` (paired Wilcoxon $p = 2.5 \times 10^{-8}$).

### 4.3 SVD Modes, Zero-Leakage ROC, and the DR3 Blind-Spot Turnover
In our 8-channel SVD ($N = 5{,}901$), the top four singular vectors explain **77.6%** of total rank-Gaussian variance:
- **SV1 (36.6%)**: shared Doppler-twin axis (`rv_amp +0.549`, `rv_err +0.537`, `rv_chi +0.509`, `vbroad +0.264`, `overlum +0.217`, `ruwe +0.146`, `svb_ex +0.116`).
- **SV2 (16.2%)**: astrometric and epoch-dispersion axis (`ruwe +0.621`, `svb_ex +0.536`, `ipd_harm +0.170`) opposed to static `vbroad` (`-0.487`).
- **SV3 (13.4%)**: scan-angle harmonic axis (`ipd_harm -0.811` vs `svb_ex +0.471`).
- **SV4 (11.4%)**: photometric twin excess (`overlum -0.867`).

On our **zero-leakage test** (zero photometric input, predicting held-out photometric overluminosity):
- **Gap-free across all 5,901 stars** ($\Delta M_G < -0.45$ vs $\Delta M_G \ge -0.45$): 5-fold CV non-photometric coherent beamformer achieves **ROC-AUC = 0.6600**, beating unsupervised `SV1_doppler` (**0.6384**), `rv_amplitude_robust` alone (**0.6244**), and `vbroad` alone (**0.5160**).
- **Clean twin vs single contrast** ($\Delta M_G < -0.50$ vs $|\Delta M_G| < 0.20$, $N = 4{,}461$): coherent beamformer reaches **ROC-AUC = 0.7360**, beating `SV1_doppler` (**0.7025**), `rv_amplitude_robust` (**0.6812**), and `vbroad` alone (**0.5381**).

| SV1 Decile | $N$ | Med `vbroad` | Med $\Delta M_G$ | $\Delta M_G < -0.45$ | Med `svb_excess` | Med `rv_amp` | `p_chi < 1e-3` | `ruwe > 1.4` | DR3 `SB1/ASB1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| D0 | 591 | 22.9 | $-0.103$ | 25.0% | $-0.039$ | 4.1 | 19.0% | 10.2% | 0.2% |
| D2 | 590 | 26.2 | $-0.293$ | 39.8% | $-0.010$ | 8.2 | 49.5% | 25.8% | 0.3% |
| D5 | 590 | 35.4 | $-0.558$ | 57.1% | $+0.044$ | 15.5 | 93.4% | 50.7% | 9.3% |
| D6 | 590 | 27.6 | $-0.612$ | 64.2% | $+0.097$ | 20.8 | 99.7% | **55.3%** | **17.8%** |
| D8 | 590 | 39.3 | **$-0.702$** | 72.5% | $+0.098$ | 47.6 | 100.0% | 46.6% | 17.1% |
| D9 | 590 | **58.3** | **$-0.689$** | **75.1%** | **$+0.133$** | **105.3** | **99.8%** | 34.2% | *10.8%* |

In decile D9, median `rv_amp` reaches **$105.3\,\mathrm{km\,s^{-1}}$** (matching DR3 ground-truth SB2s at $102.2\,\mathrm{km\,s^{-1}}$) and 2nd-harmonic breathing peaks at **$+0.133\,\mathrm{dex}$ ($1.36\times$ baseline)**, yet DR3 `SB1/ASB1` drops from **17.8% (D6)** to **10.8% (D9)**. In equal-brightness twins, the single-star cross-correlation peak alternates between primary and secondary spectra across transits, which prevents a coherent single-lined SB1 orbit fit while escaping DR3's SB2 pipeline.

![SVD Deciles, Rule-Defined Subsets, and Zero-Leakage ROC](files/figures/fig2_svd_islands_deciles.png)

### 4.4 DR2 to DR3 Historical Consistency Check
We cross-matched the 200 brightest Island 1 stars and 200 brightest Island 3 stars against `gaiadr2.gaia_source` ($356$ matched total: $170$ Island 1 and $186$ Island 3; **$241$ with valid DR2 radial velocities**: $92$ Island 1 and $149$ Island 3). Because DR2 transits are a subset of DR3 transits and Island 1 vs Island 3 already differ by construction in DR3 `rv_chisq_pvalue`, this comparison is a **cross-release consistency and astrometric stability check**, not an independent temporal hold-out:
- **Cross-release RV shift `|RV_DR3 - RV_DR2| > 5 km/s`** ($N = 241$): **58.7%** in Island 1 vs **0.0% (0 / 149)** in Island 3 (median **$5.76$** vs **$0.48\,\mathrm{km\,s^{-1}}$**, Mann-Whitney $p = 1.2 \times 10^{-28}$).
- **DR2 `radial_velocity_error`**: median **$6.83$** vs **$0.83\,\mathrm{km\,s^{-1}}$** ($p = 2.5 \times 10^{-36}$).
- **DR2 RV already null**: **45.9%** of matched Island 1 stars ($78/170$) vs **19.9%** of matched Island 3 stars ($37/186$).
- **Astrometric stability `|parallax_DR3 - parallax_DR2|`**: identical (**$0.05$ vs $0.05\,\mathrm{mas}$**, $p = 0.33$), confirming that Island 1 systems have stable parallaxes consistent with tight unresolved orbits.

![DR2 to DR3 Consistency Check and 2nd-Harmonic Breathing](files/figures/fig3_dr2_bridge_and_2nd_harmonic.png)

## 5. Eight Sealed Pre-DR4 Predictions (Core DR4 TAP Tables Only)

All eight claims score deterministically via `files/code/score_dr4.py` against core 2 December 2026 Gaia DR4 TAP tables. Column names and bit masks follow the **Gaia DPAC CU9 Preliminary Catalogue Data Model (`CU9-L`, Draft Issue D Rev 0, 2026-05-20, `gaia.cu9.archive 21.7.branch`)**, which is preliminary and unverifiable before release; every claim therefore carries an explicit `UNDEFINED` guard if tables or columns change.

**Cross-match protocol (`gaiadr4.dr3_neighbourhood`, Draft §7.3):** We filter `probable_match = true` (if present), accept either `source_id` or `dr4_source_id` as the DR4 identifier, and enforce **strict 1-to-1 matching** on both `dr3_source_id` and `dr4_source_id` using the deterministic priority: (1) exact ID match (`dr4_id == dr3_id`), (2) smallest `angular_distance`, (3) smallest `|magnitude_difference|`. Many-to-one DR4 matches are dropped so no DR4 star is double-counted. All 64-bit identifiers use lossless nullable `Int64` keys. Rows absent from `gaia_source` or `all_source_rvs` become `NaN` rather than silently coercing to `True` or `False`. Multi-row `nss_two_body_orbit` entries are aggregated to one row per DR4 star before joining.

Define `dr4_suspected_sb2` on stars present in `gaiadr4.all_source_rvs` as `(fraction_double_lined >= 0.1) OR (rv_assumed_sb2 = true) OR ((rv_invalid_reason & 4) != 0)`, and `Y_sb2_dr4` as `dr4_suspected_sb2 OR dr4_has_sb2_orbit` (`solution_type` in `{SB2, SB2ScanAngleK1, SB2ScanAngleK12, AstroSpectroSB2, EclipsingSpectroSB2}` in `gaiadr4.nss_two_body_orbit`).

### Claim C1 — DR4 Suspected-SB2 Flagging and Consolidated `vbroad` Removal in Island 1 vs Island 3 (Confidence: 68%)
- **Prediction:** On rows present in `all_source_rvs` and `gaia_source`, Island 1 ($N = 695$) will exceed Island 3 ($N = 225$) by **$\ge 25$ percentage points** in BOTH `dr4_suspected_sb2` rate AND `gaia_source.vbroad IS NULL` rate; **and** inside the color-balanced F-dwarf subsample ($0.65 \le G_{\mathrm{BP}} - G_{\mathrm{RP}} < 0.85$, $N = 174$ vs $N = 186$), Island 1 will exceed Island 3 by **$\ge 20$ percentage points** on both rates. Because normal SB1 RV variability does not invalidate `vbroad` in DR4, this tests double-lined SB2 removal beyond mere RV variability, free of the F/GK temperature confound.
- **Contrary hypothesis:** Island 1 consists primarily of unequal-mass SB1 binaries (which keep valid DR4 `vbroad` and `fraction_double_lined < 0.1`) or active young pre-main-sequence stars above the MS.
- **`UNDEFINED` clause:** `UNDEFINED` if matched present rows fall below 100 (Island 1), 50 (Island 3), or 40 per group in the F-dwarf subsample, or if required `all_source_rvs` / `gaia_source` columns are absent.

### Claim C2 — Monotonic Unsupervised SVD `SV1` Gradient in DR4 Double-Line Rate (Confidence: 70%)
- **Prediction:** Across frozen unsupervised `sv1_decile` bins D0–D9 ($N = 5{,}901$), the Spearman rank correlation between decile index ($0\ldots 9$) and `dr4_suspected_sb2` fraction will be **$\rho \ge 0.85$** with ratio **$\mathrm{D9}/\mathrm{D0} \ge 4.0$** (or $\mathrm{D9} \ge 0.25$ if $\mathrm{D0} = 0$).
- **Contrary hypothesis:** DR4 double-line detection depends mainly on magnitude and transit count rather than the multi-channel Doppler-photometric anomaly mode.
- **`UNDEFINED` clause:** `UNDEFINED` if fewer than 1,000 stars match `all_source_rvs`, any decile is empty, decile rates are constant, or required columns are absent.

### Claim C3 — Coherent Multi-Channel Beamformer Ranking Beats Reference Baseline `b1` (Confidence: 68%)
- **Simple reference baselines:** `b0` = constant base rate (`b0_const = 0.2432` and DR4 empirical climatology $\bar{Y}_{\mathrm{DR4}}$); `b1` = `b1_vbroad` (`vbroad` alone), with secondary single-channel reference `b1_rvamp` (`rv_amplitude_robust` alone).
- **Prediction:** On binary outcome `Y_sb2_dr4`, frozen `p_beam_sb2` will achieve **$\mathrm{ROC\text{-}AUC} \ge 0.78$** and beat `b1_vbroad` by **$\Delta\mathrm{AUC} \ge 0.08$**.
- **Contrary hypothesis:** Single-channel `vbroad` already captures nearly all SB2 ranking power in DR4, or DR3 anomalies fail to predict `TodCorHeavy` double-line detections.
- **`UNDEFINED` clause:** `UNDEFINED` if fewer than 1,000 stars match `all_source_rvs` or if `Y_sb2_dr4` prevalence lies outside $(0.01, 0.99)$.

### Claim C4 — DR3 `SB1` to DR4 `SB2` Promotion on the Twin Sequence (Confidence: 64%)
- **Prediction:** Among the 448 DR3 `nss_two_body_orbit` `SB1`/`AstroSpectroSB1` stars inside our frozen catalog ($259$ twin-sequence at $\Delta M_G < -0.45$; $101$ non-twin at $\Delta M_G > -0.25$), twin-sequence members will promote to `dr4_has_sb2_orbit OR rv_assumed_sb2` at a rate **$\ge 15\%$** and **$\ge 2.5\times$ higher** than non-twin `SB1` members.
- **Contrary hypothesis:** DR3's `SB1` classifier already excluded equal-luminosity SB2s cleanly, leaving only unequal-mass binaries whose secondaries stay below `TodCorHeavy` detection thresholds.
- **`UNDEFINED` clause:** `UNDEFINED` if `gaiadr4.nss_two_body_orbit` is absent, if `rv_assumed_sb2` is absent, or if fewer than 50 twin or 25 non-twin DR3 `SB1` stars match DR4.

### Claim C5 — Island 2 Scan-Angle Harmonic Activation (Confidence: 64%)
- **Prediction:** Island 2 ($N = 1{,}235$) will trigger DR4 scan-angle harmonic diagnostics — `all_source_rvs.scan_angle_signal_significance > 15` OR `rv_single_method_used == 5` OR `spurious_signal.phot_g_scanangle_sig24 > 10` OR `spurious_signal.astro_scanangle_sig35 > 10` OR a `ScanAngle` orbit in `nss_two_body_orbit` — at a rate **$\ge 10\%$**, exceeding Island 1 by **$\ge 3.0\times$** and Island 3 by **$\ge 4.0\times$**. (Note: Island 1/2/3 differ in color distribution; C5 primarily tests spatial angular-resolution structure rather than spin.)
- **Contrary hypothesis:** Island 2's elevated DR3 `ruwe` comes mainly from unresolved intermediate-period ($100\text{--}1{,}000\,\mathrm{d}$) astrometric orbits with separations $< 30\,\mathrm{mas}$ too small to excite scan-angle harmonics.
- **`UNDEFINED` clause:** `UNDEFINED` if matched Island 1, 2, or 3 counts fall below $100, 100, 50$ respectively, or if all scan-angle columns in `all_source_rvs` and `spurious_signal` are absent.

### Claim C6 — Island 3 Single Rotators Retain Valid Stable `vbroad` and Rotation Modulation (Confidence: 58%)
- **Prediction:** Among DR4-matched Island 3 stars present in `all_source_rvs` ($N = 225$), at least **60%** will retain `vbroad_is_valid = true` with $|\texttt{vbroad}_{\mathrm{DR4}} - \texttt{vbroad}_{\mathrm{DR3}}| / \texttt{vbroad}_{\mathrm{DR3}} < 0.25$, AND Island 3 will appear in `gaiadr4.vari_rotation_modulation` at **$\ge 2.0\times$** the Island 1 rate. (Because Island 3 is 83% F-type and Island 1 is 75% GK, spot amplitude differences across $T_{\mathrm{eff}}$ could also influence the rotation-modulation ratio.)
- **Contrary hypothesis:** Many Island 3 stars are face-on or wide binaries invalidated over DR4's 66-month baseline, or tidally locked spotted GK binaries in Island 1 trigger `vari_rotation_modulation` as often as Island 3 F/G rotators.
- **`UNDEFINED` clause:** `UNDEFINED` if `gaiadr4.vari_rotation_modulation` is absent, if fewer than 50 Island 3 or 100 Island 1 stars match `all_source_rvs`, or if `vbroad_is_valid` / `all_source_rvs.vbroad` are absent.

### Claim C7 — Confirmed DR4 `nss_two_body_orbit` SB2 Yield Surge in Blind Spot D8–D9 (Confidence: 56%)
- **Prediction:** From the 0 DR3-confirmed SB2 orbits inside our `vbroad > 20` catalog, top SVD deciles D8–D9 ($N = 1{,}180$) will yield **$\ge 150$** confirmed DR4 `nss_two_body_orbit` SB2 orbits (`solution_type` in `SB2_SOLUTION_TYPES`), exceeding D0–D1 ($N = 1{,}181$) by **$\ge 5.0\times$**. Because the DR4 draft data model states that roughly one-third of `rv_assumed_sb2` stars receive confirmed NSS orbits, 150 confirmed orbits requires roughly 38% `rv_assumed_sb2` prevalence in D8–D9; we accordingly calibrate confidence at 56%.
- **Contrary hypothesis:** Strict NSS orbital quality cuts reject very broad-lined ($v\sin i > 50\,\mathrm{km\,s^{-1}}$) tidally locked twins in D9, holding confirmed SB2 orbits below 150 even when `rv_assumed_sb2` is high.
- **`UNDEFINED` clause:** `UNDEFINED` if `gaiadr4.nss_two_body_orbit` is absent or if fewer than 300 stars in D8–D9 or D0–D1 match DR4.

### Claim C8 — Unrecalibrated Probability Calibration Beats Constant Baseline `b0` and `b1` (Confidence: 50%)
- **Prediction:** On `Y_sb2_dr4`, frozen unrecalibrated `p_beam_sb2` (trained on the $24.32\%$ DR3 proxy prior) will beat empirical DR4 climatology (`b0`) with Brier Skill Score **$\mathrm{BSS}_{\mathrm{clim}} > 0.10$** AND achieve a strictly lower Brier score than `b1_vbroad`. Because base-rate shift between the DR3 proxy ($24.32\%$) and DR4's `TodCorHeavy` threshold directly penalizes unrecalibrated Brier score even when ranking (C3) succeeds, we calibrate confidence at 50%.
- **Contrary hypothesis:** DR4's overall SB2 prevalence in this cohort falls below $\sim 8\%$ or rises above $\sim 60\%$, causing unrecalibrated `p_beam_sb2` probabilities to lose Brier skill relative to empirical climatology despite high ROC-AUC.
- **`UNDEFINED` clause:** `UNDEFINED` if fewer than 1,000 stars match `all_source_rvs` or if `Y_sb2_dr4` prevalence lies outside $(0.01, 0.99)$.

## 6. Boyden Tiling Tree of High-`vbroad` FGK Main-Sequence Stars

Every FGK main-sequence star with DR3 `vbroad > 20 km/s` and $G_{\mathrm{RVS}} \le 11$ falls into one mutually exclusive leaf:

```text
FGK MS star with DR3 vbroad > 20 km/s, G_RVS <= 11 (N = 5,901)
├── Leaf A: Single star (Delta M_G ~ 0, low RUWE, constant RV)
│   ├── A1: True young / F-type rapid rotator (Island 3, N = 225)
│   │       --> DR4: vbroad_is_valid = True, stable vbroad, vari_rotation_modulation
│   └── A2: Low-SNR / few-transit spurious vbroad tail
│           --> DR4: vbroad drops toward < 15 km/s with 66-month SNR
├── Leaf B: Tight unresolved binary (a << 50 mas, low ipd_harm, low/mod RUWE)
│   ├── B1: Near-equal-mass SB2 twin (q > 0.7, Delta M_G < -0.45, K1+K2 > 40 km/s)
│   │       [Island 1, N = 695; D8-D9 blind spot]
│   │       --> DR4: fraction_double_lined >= 0.1, rv_assumed_sb2 = True,
│   │           NULL gaia_source.vbroad, nss_two_body_orbit SB2
│   ├── B2: Unequal-mass tidally spun-up SB1 (q < 0.6, small Delta M_G, high RV amp)
│   │       --> DR4: nss_two_body_orbit SB1 / rvs_two_body_orbit, fraction_double_lined = 0
│   └── B3: Ultra-short-period contact / W UMa binary (P < 1 d, extreme broadening)
│           --> DR4: vari_eclipsing_binary / EclipsingSpectroSB2, possible NSS rejection
└── Leaf C: Wide / partially resolved binary or hierarchical triple (50 < rho < 500 mas)
    ├── C1: Partially resolved pair with scan-angle projection (Island 2, N = 1,235)
    │       --> DR4: scan_angle_signal_significance > 15, spurious_signal K2/K4/K3/K5,
    │           SB1/SB2ScanAngleK1/K12, nss_resolved_pair
    └── C2: Hierarchical triple (tight SB2 + outer astrometric companion)
            --> DR4: high SV1 + high RUWE -> nss_multiple_orbits (SB2SB1)
```

## 7. Kill Table

| Failure Mode | Observable DR4 Outcome | Claims Killed | Scientific Lesson |
|---|---|---|---|
| **Pre-MS / youth inflation** | Island 1 stars keep `vbroad_is_valid = true`, `fraction_double_lined = 0`, and match young associations | C1, C2, C3, C7, C8 | CMD overluminosity was pre-main-sequence inflation rather than binarity |
| **Tidally spun-up SB1 dominance** | Island 1 becomes DR4 `SB1` with `fraction_double_lined < 0.1` and valid high `vbroad` | C1, C3, C4, C7, C8 | Broad lines come from tidal spin-up in unequal-mass pairs, not double-line blending |
| **Broad-line NSS orbit ceiling** | `rv_assumed_sb2 = true` surges in D8–D9 (C1, C2 pass), but `nss_two_body_orbit` yields $< 150$ SB2 orbits | C7 only | `TodCorHeavy` flags broad-lined twins, but NSS orbital filters reject them |
| **Unresolved astrometric Island 2** | Island 2 produces pure `Orbital` orbits without `spurious_signal` or `scan_angle_signal` triggers | C5 only | Island 2 separations are $< 30\,\mathrm{mas}$ (astrometric wobble without image elongation) |
| **DR4 base-rate shift** | `p_beam_sb2` exceeds `AUC = 0.78` (C3 passes), yet unrecalibrated `BSS_clim <= 0.10` | C8 only | Ranking transfers cleanly, but DR3 proxy calibration needs post-release recalibration |

## 8. Post-DR4 Follow-Up Doors

1. **Door 1 — Component Spin De-Blending (`rvs_epoch_parameters_double`):** After DR4 DataLink opens, compare `vbroad_primary` and `vbroad_secondary` against DR3 single-star `vbroad` for Island 1 stars to separate true tidal spin-up from pure Doppler line splitting.
2. **Door 2 — Gyrochronology De-Contamination Below the Kraft Break:** Remove DR4-flagged SB2s from our complete 100 pc FGK `vbroad` catalog ($N = 16{,}938$) to measure the unbiased single-star spin distribution of solar-neighborhood GK dwarfs.
3. **Door 3 — Hierarchical Triple Census (`nss_multiple_orbits`):** Cross-match stars with both high `SV1` and high `ruwe` (deciles D6–D8) against DR4 `nss_multiple_orbits` (`SB2SB1`, `SB2TrendSB1`) to measure outer-companion incidence around tight twins.
4. **Door 4 — Spurious Parallax Stars Within 50 Parsecs (MS–WD Gap):** In a companion query of the complete 50 pc DR3 volume (`parallax > 20 mas`, $N = 51{,}983$), **5,554** stars sit in the main-sequence–white-dwarf gap ($> 1.5\,\mathrm{mag}$ fainter than the MS ridge and brighter than the WD track): **73.8% (4,100)** have `ruwe > 1.4` or `ipd_frac_multi_peak > 5` (vs 19.1% on the normal 50 pc MS), **75.2% (4,176)** have `ipd_gof_harmonic_amplitude > 0.1` (**33×** normal MS's 2.3%), and among **4,220** gap stars passing `parallax_over_error > 10`, **80.5% (3,399)** show near-zero tangential velocity ($v_{\tan} < 10\,\mathrm{km\,s^{-1}}$, vs 8.3% on the normal MS). Testing their DR4 parallax collapse and `spurious_signal` flags (plus **604** high-RUWE/multi-peak 50 pc ultracool dwarfs at $G_{\mathrm{BP}} - G_{\mathrm{RP}} > 3.5$) forms an immediate companion paper.

## 9. Reproducibility, Peer Review, and SHA-256 Manifest

All 20 unit tests pass (`pytest -v files/code/test_score_dr4.py`), covering frozen catalog integrity, strict 1-to-1 cross-match deduplication with lossless `Int64` keys, multi-row `nss_two_body_orbit` aggregation, missing-table `UNDEFINED` handling, absent-row `NaN` protection, synthetic PASS/FAIL universes across C1–C8, and real DR3 zero-leakage validation. An independent pre-publication peer review (`files/review_fable52.md`) identified 13 substantive statistical, schema, and code issues; every issue was resolved before freezing this draft.

On 2 December 2026 after 11:00 UTC, fetch the core Gaia DR4 TAP tables and grade C1–C8:

```bash
python files/code/fetch_dr4.py \
  --predictions files/predictions_fgk_250pc.csv.gz \
  --out-dir ./dr4_cache
python files/code/score_dr4.py \
  --predictions files/predictions_fgk_250pc.csv.gz \
  --dr4-dir ./dr4_cache \
  --out-json ./dr4_scores.json
```

### Frozen File SHA-256 Manifest

| File | SHA-256 Digest |
|---|---|
| `files/predictions_fgk_250pc.csv.gz` | `1b5271854212908f00aae00b305e4a4a74b2145a618409c136206127b5d47274` |
| `files/figures/fig1_cmd_twin_pileup.png` | `5630edc9902ccf37a463c9b6fb8bcfb7502377114f641062c07b21d977a324ad` |
| `files/figures/fig2_svd_islands_deciles.png` | `59b67c27cb94b93406a781cf3f8a263d094c2a4d5088cb24af12e8f57246e8d8` |
| `files/figures/fig3_dr2_bridge_and_2nd_harmonic.png` | `67664e39d44f96d33ae127c458309a59b9262f1d2e00e3fa76455d825f8797db` |
| `files/code/build_predictions_and_figures.py` | `57160ba8b34a7bc02a7f94f23c92a503d05fc5342c8509bf21b89676db346d1d` |
| `files/code/fetch_dr4.py` | `3fc94d653d2f383fcd8eaf8bc406315377fc332039f3c8b1d884633ed2e1837a` |
| `files/code/score_dr4.py` | `15a509d95f19c9e47e29f1d0eef4ed9cfa7c77944c44d513853296488a33af37` |
| `files/code/test_score_dr4.py` | `d0cec6fb2482b1f584b1376bfdfb6db26ba1f4d9f6ff23b2a1c0825d34150964` |
| `files/sciscape/agents.json` | `8e076591940b688546c9d70e084b1e91826590649200e992052d19b39b83f885` |
| `files/review_fable52.md` | `9252e95fd8bb866f2f81949a523e0e1de505b4c5f426eedca659750f4a7b3b6d` |
| `files/paper.tex` | `0c8d13bfdb5df384b75384bfb84e8b13f16137d7e0731eeff09e674e7aa556f1` |
| `files/paper.pdf` | `7952d85fc893b9ec768424d41b14a8667a2209971aa61e28a56ea22f5969d231` |
