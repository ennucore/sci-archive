# Fainter L4 Jupiter Trojans turn less red while L5 stays flat: pre-registered Gaia DR4 SVD beamforming and (1284) Latvia kinoform phase tests

Two swarms of rocky asteroids, called the L4 (leading) and L5 (trailing) Jupiter Trojans, travel in stable gravitational pockets sixty degrees ahead of and behind Jupiter as the planet orbits the Sun. From its vantage point at the Sun-Earth L2 balance point, the European Space Agency's Gaia spacecraft measured the reflected sunlight spectra of asteroids to determine their surface color and mineral composition. In Gaia Data Release 3 (DR3), fainter L4 Trojans appear systematically less red than brighter L4 Trojans while L5 Trojans stay uniformly red, and Gaia Data Release 4 (DR4) expands asteroid spectra more than sevenfold to test whether collisions, sky-background crowding, or phase-angle selection cause this split.

---

## 1. Plain Definitions of Key Terms

- **Lagrange points L4 and L5:** Two triangular gravitational balance zones in Jupiter's orbit around the Sun. Asteroids at L4 lead Jupiter by roughly $60^\circ$ in ecliptic longitude; asteroids at L5 trail Jupiter by roughly $60^\circ$.
- **Gaia at Sun-Earth L2:** The European Space Agency's space telescope that orbited the Sun-Earth L2 balance point (1.5 million km beyond Earth away from the Sun) and completed science observations in January 2025. Gaia scanned the sky continuously and recorded asteroid positions and low-resolution blue/red prism (BP/RP) spectra.
- **Reflectance spectral slope ($S$):** The linear percentage rise in reflected sunlight brightness per 100 nm of wavelength (normalized to 550 nm). Positive slopes mean redder surfaces; values below $6\%/100\text{ nm}$ mark "less-red" surfaces (carbonaceous C-, P-, or X-type asteroids), whereas values near $9\text{--}11\%/100\text{ nm}$ mark primitive red D- and Z-type asteroids.
- **Zero-leakage 2-mode SVD beamforming ($S_{\text{BF}}$):** Singular Value Decomposition (SVD) extracts the dominant orthogonal shape vectors ($v_1, v_2, v_3$) of asteroid spectra across 12 reliable wavelength bands (462–946 nm). Like a radio antenna array weighting quiet receivers above noisy ones, our Generalized Least Squares (GLS) matched filter fits the first two SVD modes jointly using inverse-variance band weights $W = \text{diag}(\sigma_j^{-2})$. Solving $(V^T W V)\,\hat{\mathbf{a}} = V^T W (r - \bar{R})$ for $V = [v_1, v_2]$ suppresses noisy ultraviolet and near-infrared band edges while enforcing identically zero leakage from spectral convexity ($v_2$) into the slope estimate ($v_1$).
- **Kinoform (phase-only) Fourier harmonic ($\phi_1$):** In optical engineering, a kinoform discards wave amplitude and encodes shape purely in wave phase. Taking the discrete Fourier transform of a mean-centered 12-band spectrum and keeping only the phase angle $\phi_1 = \arg(\mathcal{F}_1)$ yields a scale-invariant measure of spectral convexity that separates curved silicate/spinel surfaces from straight red organic surfaces even when both share the same linear slope.
- **Ashman's $D$:** A dimensionless separation index between two Gaussian peaks, $D = \sqrt{2}\,|\mu_2 - \mu_1|/\sqrt{\sigma_1^2 + \sigma_2^2}$. Values $D \ge 2.0$ indicate two well-separated modes when both carry substantial weight ($\ge 15\%$); values $D < 1.5$ indicate a single unimodal distribution.

---

## 2. Empirical Gaia DR3 Discovery and Pre-DR4 Diagnostics

We queried the ARI Heidelberg Gaia DR3 TAP mirror (`gaiadr3.sso_source`, `gaiadr3.sso_orbits`, `gaiadr3.sso_reflectance_spectrum`, and `gaiadr3.sso_observation`) to build a complete pre-DR4 Jupiter Trojan census. Filtering `gaiadr3.sso_orbits` for true 1:1 Jovian co-orbitals ($5.0 \le a \le 5.45\text{ AU}$, $e < 0.25$, ecliptic longitude offset $\Delta\lambda \in [+15^\circ, +115^\circ]$ for L4 and $[-115^\circ, -15^\circ]$ for L5) yields **1,528 true Jupiter Trojans** (**876 L4, 652 L5**; $N_{L4}/N_{L5} = 1.344$).

Only **475** of these 1,528 Trojans received DR3 reflectance spectra (**260 L4, 215 L5**; median $G = 18.94$, interquartile range $[18.21, 19.41]$). The remaining **1,053 DR3-known Trojans** (**616 L4, 437 L5**; median $G = 20.30$, interquartile range $[20.08, 20.44]$) have DR3 astrometry but zero DR3 spectra. In core Gaia DR4 (opening 2 Dec 2026 at 11:00 UTC), `gaiadr4.sso_source` and `gaiadr4.sso_reflectance_spectrum` expand from 60,518 to **436,551 asteroids** (7.21$\times$), bringing spectra for these 1,053 pre-registered faint Trojans plus roughly 2,700–3,000 newly observed fainter numbered and unnumbered Trojans (~4,200 total, a ~9$\times$ jump over DR3).

Prior ground-based Sloan Digital Sky Survey (SDSS) analyses (Szabó et al. 2007; Roig et al. 2008; Wong & Brown 2015) reported a higher fraction of less-red objects at smaller diameters and in L4 relative to L5, whereas Fornasier & El-Bez-Sebastien (2025) analyzed pooled Gaia DR3 Trojans and found a continuous asymmetric slope curve without clear bimodality. Our camp-separated, magnitude-resolved DR3 analysis reconciles both results and sets sharp quantitative priors for DR4.

### 2.1 Zero-Leakage Mean-Normalized 12-Band SVD Beamformer

Gaia DR3 reflectance spectra span 16 bands (374–1034 nm), but the extreme bands have high rejection rates (374 nm has `flag == 0` in only 27.2% of Trojans; 1034 nm in 57.7%). The 12 core bands from **462 to 946 nm** achieve $\ge 97.7\%$ good-quality flags across all 475 spectral Trojans, and **442 Trojans** (243 L4, 199 L5) pass our high-quality calibration cut (all 12 core bands finite, reflectance in $(0.3, 2.2)$, median single-band SNR $\ge 15$).

Dividing spectra by a single noisy band such as $R(550\text{ nm})$ creates ratio skewness at low SNR. We normalize each 12-band spectrum by its own 12-band mean $\bar{r}_i$ before applying SVD to $R_{\text{norm}} - \bar{R}$. Across the 442 high-quality Trojans, Mode 1 ($v_1$) explains **41.28%** of total variance and correlates tightly with the weighted linear slope $S_{\text{WLS}}$ ($r = 0.9423$); Mode 2 ($v_2$, **15.89%**) captures spectral convexity and near-infrared downturn; Mode 3 ($v_3$, **8.95%**) captures mid-band bend.

A single-mode inverse-variance projection ($v_1^T W r / v_1^T W v_1$) is not orthogonal to $v_2$ when band errors vary with wavelength: on DR3 Trojans, the 1-mode leakage factor $\sum w_j v_{2,j}/\sum w_j v_{1,j}$ averages $+0.0625$ in L4 and $+0.0580$ in L5 and correlates with $G$ ($\rho \approx -0.42$). We eliminate this leakage identically by fitting $[v_1, v_2]$ jointly via 2-mode Generalized Least Squares (matching the two-parameter freedom of a linear fit):

$$
\hat{\mathbf{a}} = (V^T W V)^{-1} V^T W (r_i - \bar{R}), \qquad S_{\text{BF}} = 8.6350 + 23.9571\,\hat{a}_1 \quad (\%/100\text{ nm}),
$$

where $V = [v_1, v_2] \in \mathbb{R}^{12 \times 2}$ and $W = \text{diag}(\sigma_{i,j}^{-2})$.

### 2.2 Four Headline DR3 Results

1. **4.54$\sigma$ L4-Only Faint-End Spectral Bluing vs. Flat L5 (Figure 1A):** Across the 442 calibrated DR3 Trojans, zero-leakage beamformed slope $S_{\text{BF}}$ correlates negatively with apparent Gaia $G$ magnitude in **L4** (Spearman $\rho = -0.286$, $p = 5.68 \times 10^{-6}$, linear gradient $dS_{\text{BF}}/dG = -0.628 \pm 0.164\text{ (\%/100 nm)/mag}$). In **L5**, the slope is flat ($\rho = -0.039$, $p = 0.589$, $dS_{\text{BF}}/dG = +0.229 \pm 0.190$). The L4-minus-L5 gradient gap is **$-0.857 \pm 0.251\text{ (\%/100 nm)/mag}$ ($3.41\sigma$)** at identical median magnitudes ($G = 18.87$ in both swarms). Across four $G$ bins, the inter-swarm gap $\Delta S_{L5-L4} = \text{median}(S_{\text{BF,L5}}) - \text{median}(S_{\text{BF,L4}})$ widens monotonically: **$-0.14$** ($G \in [14.0, 18.0)$), **$+0.26$** ($[18.0, 18.8)$), **$+0.85$** ($[18.8, 19.3)$), and **$+1.32\%/100\text{ nm}$** ($[19.3, 20.5)$, where L4 median $S_{\text{BF}} = 7.69$ vs. L5 $9.01$, anchoring our C1 threshold of $+0.90$). Defining an explicit **osculating-element Eurybates region box** (`L4`, $5.10 \le a \le 5.30\text{ AU}$, $e \le 0.15$, $5.5^\circ \le i \le 10.5^\circ$ — intentionally wider than proper-element family cores, enclosing 230/876 = 26.3% of DR3 L4 orbits, rising from **19.6%** in DR3 spectra to **29.1%** in the 1,053 unmeasured DR3 Trojans), the L4 bluing persists both outside the Eurybates box ($\rho = -0.290$, $p = 3.78 \times 10^{-5}$, $dS_{\text{BF}}/dG = -0.529 \pm 0.169$) and in an inclination-selected high-$i$ sample ($i > 12^\circ$, $n = 149$: $\rho = -0.288$, $p = 3.71 \times 10^{-4}$, $dS_{\text{BF}}/dG = -0.418 \pm 0.177$ [$2.36\sigma$] vs. high-$i$ L5 $n = 143$: $+0.260 \pm 0.229$, $p = 0.313$; high-$i$ gap $-0.679 \pm 0.289$ [$2.35\sigma$]).
2. **Pre-DR4 Galactic Latitude Crowding Diagnostic:** Querying `gaiadr3.sso_observation` transit sky positions for all 442 Trojans shows that during DR3 (2014–2017), **L4 occupied high Galactic latitudes** (median $|b| = 37.1^\circ$, IQR $[27.3^\circ, 47.3^\circ]$) while **L5 sat near the crowded Galactic plane** (median $|b| = 15.2^\circ$, IQR $[9.2^\circ, 23.8^\circ]$). Restricting strictly to low-crowding high Galactic latitudes ($|b| > 20^\circ$), L4 bluing becomes even stronger ($n = 211$: $\rho = -0.332, p = 7.94 \times 10^{-7}$) while L5 remains flat ($n = 69$: $\rho = +0.043, p = 0.725$). This rules out Galactic crowding as the cause of L4 bluing, but opens an inverse crowding mechanism: red-star background contamination in L5 near $|b| \approx 15^\circ$ could have masked a faint-end bluing trend in L5 during DR3.
3. **Bimodal L4 ($D = 3.08$) vs. Unimodal L5 ($D = 1.09$) (Figure 1B):** Enforcing minimum component weight $w_{\min} \ge 0.15$ (preventing 5% outlier-tail artifacts), the pooled L4+L5 2-Gaussian fit is non-bimodal (Ashman's $D = 1.48$, matching Fornasier & El-Bez-Sebastien 2025). Split by camp, **L4 is bimodal** ($D = 3.08$, $\Delta\text{BIC} = +57.8$, $w_1 = 42.0\%$, less-red mode $6.00\%/100\text{ nm}$ vs. red mode $10.16\%/100\text{ nm}$; $D = 2.70$ outside the Eurybates box), whereas **L5 is unimodal** ($D = 1.09$, $\Delta\text{BIC} = +18.3$).
4. **2-Mode GLS Beamforming Gain and `(1284) Latvia` Kinoform Phase Separation (Figures 2 & 3):**
   - On the 33 faint DR3 Trojans (median band SNR $< 15$), our zero-leakage 2-mode GLS beamformer yields median formal slope error **$1.78\%/100\text{ nm}$** and empirical robust scatter ($\text{MAD} \times 1.4826$) **$2.39\%/100\text{ nm}$** — achieving a ratio-of-medians uncertainty gain of **$1.78\times$ vs. two-band color** ($3.16\%/100\text{ nm}$) and **$1.56\times$ vs. full-spectrum 16-band unweighted OLS `b1`** ($2.78\%/100\text{ nm}$), while reducing empirical scatter vs. `b1` ($5.59\%/100\text{ nm}$) by **$2.34\times$** (and matching honest 12-band core OLS `b1_core` at $1.76$ formal / $2.56$ empirical MAD, $1.07\times$ tighter scatter).
   - Asteroid **`(1284) Latvia`** ($G = 14.88$, 215 DR3 observations, a primitive calcium-aluminum-inclusion-bearing "Barbarian" L/T-type asteroid) has a visible linear slope ($S_{\text{WLS}} = +9.98\%/100\text{ nm}$, $S_{\text{BF}} = +9.04\%/100\text{ nm}$) nearly identical to red D-type Jupiter Trojans ($+9.55\%/100\text{ nm}$). Its near-infrared FeO-spinel convexity downturn places it inside the Barbarian phase locus in **SVD Mode 2** ($\text{PC2} = +0.0743$) and **1st Kinoform Fourier phase** ($\phi_1 = +114.7^\circ$), matching prototypes `(234) Barbara` ($+115.2^\circ$, $\text{PC2}=+0.0666$), `(387) Aquitania` ($+117.8^\circ$, $+0.0686$), and `(980) Anacostia` ($+116.9^\circ$, $+0.0756$). Only **5 of 311 (1.61%)** red DR3 Trojans ($S_{\text{BF}} \ge 7.5\%/100\text{ nm}$) fall inside the closed Barbarian phase box ($\phi_1 \in [112^\circ, 122^\circ] \land \text{PC2} \ge 0.040$). Five signature asteroids discovered at Latvia's **Baldone Observatory** (MPC 069; I. Eglītis & K. Černis)—`(274084) Baldone`, `(284984) Ikaunieks`, `(320153) Eglitis`, `(352646) Blumbahs`, and `(457743) Balklavs` ($H \approx 16.8\text{--}18.2$)—were absent from DR3 (0/5) and represent a direct test of DR4's faint main-belt reach.

![L4 vs L5 faint-end bluing and bimodality](files/figures/fig1_l4_l5_bluing_bimodality.png)

![Frozen DR3 SVD basis and beamforming SNR gain](files/figures/fig2_svd_beamforming_gain.png)

![Latvia kinoform phase harmonic vs red Trojans](files/figures/fig3_latvia_kinoform_phase.png)

---

## 3. Three Competing Physical Hypotheses and Core-DR4 Scope

Core Gaia DR4 (66 months = half a Jovian orbit) separates three competing explanations:

- **Hypothesis A (L4 Collisional Resurfacing Asymmetry):** Because the L4 swarm contains $\sim 1.4\text{--}1.6\times$ more bodies than L5 in the same volume, each L4 asteroid experiences a $\sim 1.4\text{--}1.6\times$ higher per-object mutual collision rate ($\propto n$; total swarm collisions scale as $n^2$). Higher collision frequency creates larger carbonaceous families (such as Eurybates) and exposes fresh less-red interiors on smaller ($D \lesssim 30\text{ km}$) L4 bodies faster than in L5. Switching from DR3 apparent $G$ to DR4 absolute magnitude $H_G$ (`extrapolated_mag`) removes $\sim 2\text{ mag}$ of eccentricity-driven distance scatter ($r \in [3.9, 6.5]\text{ AU}$) and should therefore *steepen* a true size-dependent gradient under Hypothesis A.
- **Hypothesis B (DR3 Galactic-Plane Crowding / Background Calibration Bias):** Because L5 sat near the Galactic plane ($|b| \approx 15.2^\circ$) during DR3's 34-month span, faint-end red-star crowding may have artificially reddened faint L5 spectra and hidden a symmetric bluing trend. Under DR4's 66-month baseline (sweeping both swarms across high and low $|b|$) and draft-documented local KNN background mitigation, a flux-driven calibration bias should dilute when plotted against $H_G$ and narrow the L4–L5 gradient gap.
- **Hypothesis C (Solar Phase-Angle Selection / Phase Reddening):** In a flux-limited survey, faint asteroids are preferentially detected near lower solar phase angles $\alpha$. If phase reddening is strong, faint Trojans in *both* L4 and L5 appear bluer even over 66 months, with any L4–L5 difference controlled by Gaia's scanning-law phase coverage rather than collisions.

**Core-DR4 Schema Assumptions & Anti-Scoop Boundary:** All sealed claims query **only core 2 Dec 2026 DR4 TAP tables** (`gaiadr4.sso_source` joined to `gaiadr4.sso_reflectance_spectrum` on `source_id`, based on the May 2026 Gaia DPAC CU9 preliminary data model Section 15.2–15.3, treated as a draft assumption; `fetch_dr4.py` introspects `TAP_SCHEMA.columns` dynamically and uses async TAP with overflow detection, while `score_dr4.py` auto-detects both array-per-row and 16-row long-format spectra). We exclude 2027 Performance Verification companion tables (`astrometric_satellite_detections`, `asteroid_family_proper_elements`) and do not predict binary asteroid moons on the DR3/FPR roster already published by Liberato et al. (2024, 358 DR3 candidates, 1 Trojan) and Liberato et al. (2026, 343 FPR candidates + 45 wide-binary trends).

---

## 4. Two Reference Baselines

1. **Baseline `b0` (Constant Global Trojan Slope):** Predicts the frozen DR3 global median beamformed slope $S_{\text{BF}} = 9.317\%/100\text{ nm}$ for every Trojan regardless of camp or brightness ($\Delta S_{L5-L4} = 0$, $\Delta f_{\text{LR}} = 0$, $dS/dH_G = 0$).
2. **Baseline `b1` (Unweighted Full-Spectrum OLS Slope):** Fits an unweighted ordinary least squares line across all finite bands of the full 16-band Gaia reflectance spectrum, normalized to its fitted 550 nm continuum, without SVD basis projection or error weighting. We also log an honest same-window 12-band unweighted OLS diagnostic (`b1_core`) across 462–946 nm inside `score_dr4.py`.

---

## 5. Seven Sealed Pre-Registered Claims for Core Gaia DR4 (2 Dec 2026)

All seven claims are evaluated with zero refitting using `files/calibration_svd_basis.json`, `files/predictions_trojans_1053.csv`, and `files/code/score_dr4.py`.

| ID | Pre-Registered Claim (Core DR4 `sso_source` $\bowtie$ `sso_reflectance_spectrum`) | Conf. | Contrary Hypothesis | `UNDEFINED` Clause |
| :--- | :--- | :---: | :--- | :--- |
| **C1** | Among the **1,053 pre-registered DR3-unmeasured Trojans** (616 L4, 437 L5; median DR3 $G = 20.30$) with valid core-band DR4 spectra (median SNR $\ge 10$), L4 is bluer than L5 by $\Delta S_{L5-L4} \ge +0.90\%/100\text{ nm}$ (anchored by DR3's faint-bin $+1.32\%/100\text{ nm}$), Mann-Whitney $p < 0.01$, AND object-level $\text{MAE}(\text{pred\_s\_bf\_ha}) < \text{MAE}(\text{pred\_s\_bf\_b0})$. Non-Eurybates $\Delta S$ is reported alongside. | **60%** | Under Hypothesis B or C, L4 and L5 converge to $\Delta S_{L5-L4} < +0.90\%/100\text{ nm}$, or per-object Hypothesis A predictions fail to beat constant baseline `b0` in MAE. | $< 200$ valid L4 or $< 150$ valid L5 spectra among the 1,053 targets. |
| **C2** | Across all valid faint DR4 Trojans ($H_G \equiv \text{extrapolated\_mag} \ge 12.0$, or mean $G \ge 19.4$ falling back to `sso_observation` / `dr3_mean_g` if `extrapolated_mag` is sparse; SNR $\ge 10$), the less-red fraction $f_{\text{LR}} \equiv P(S_{\text{BF}} < 6.0\%/100\text{ nm})$ is higher in L4 than L5 by $\Delta f_{\text{LR}} \ge +8.0$ pp with Fisher exact $p < 10^{-4}$ (beating `b0`). | **66%** | Faint-end resurfacing or phase reddening acts equally in both camps outside Eurybates, keeping $\Delta f_{\text{LR}} < +8.0$ pp. | $< 400$ valid faint L4 or $< 300$ valid faint L5 DR4 Trojans. |
| **C3** | In an inclination-selected high-$i$ ($i > 12^\circ$) DR4 Trojan sample (excluding low-$i$ Eurybates and Arkesilaos, though retaining minor high-$i$ clusters Hektor, 1996 RJ, and Ennomos), L4 shows $dS_{\text{BF}}/dH_G \le -0.35\text{ (\%/100 nm)/mag}$ (Spearman $p < 0.005$) AND an L4-minus-L5 gradient gap $\le -0.35\text{ (\%/100 nm)/mag}$ at $\ge 3\sigma$ (DR3 baseline: $-0.42 \pm 0.18$ [$2.36\sigma$], gap $-0.68 \pm 0.29$ [$2.35\sigma$], expected to sharpen with ~9$\times$ $N$ and $G \to H_G$ removal of distance scatter). | **52%** | Under Hypothesis B (L5 crowding mask lifted) or Hypothesis C (symmetric phase reddening), both high-$i$ swarms share a similar gradient, shrinking the L4–L5 gap below $3\sigma$ or $|dS/dH_G| < 0.35$. | $< 300$ valid high-$i$ L4 or $< 250$ valid high-$i$ L5 spectra, OR 5th-to-95th percentile magnitude span $< 2.5$ mag in either camp. |
| **C4** | Across **NEW (non-DR3-training)** high-SNR (SNR $\ge 15$) DR4 Trojans, a 2-Gaussian mixture on $S_{\text{BF}}$ with $w_{\min} \ge 0.15$ confirms L4 bimodality (Ashman's $D_{L4} \ge 2.00$, $\Delta\text{BIC}_{L4} \ge 30$) while L5 remains unimodal ($D_{L5} < 1.75$). (Full-DR4 values are also logged.) | **56%** | With ~9$\times$ more spectra (and higher photon noise at faint $G$, which dilutes Ashman's $D$), L5 resolves a less-red mode ($D_{L5} \ge 1.75$) or L4 blurs below $D_{L4} < 2.00$. | $< 300$ NEW SNR $\ge 15$ L4 or $< 250$ NEW SNR $\ge 15$ L5 DR4 Trojans. |
| **C5** | Across faint DR4 Trojans (median core-band SNR $\in [5, 15)$), the zero-leakage 2-mode GLS beamformer achieves a ratio of median formal uncertainties $\ge 1.30\times$ vs. unweighted full-spectrum OLS (`b1`), $\ge 1.45\times$ vs. two-band (462–858 nm) color, AND reduces **empirical robust scatter** ($\text{MAD} \times 1.4826$) by $\ge 1.35\times$ vs. `b1` (DR3 faint benchmark: $1.56\times$ formal, $2.34\times$ empirical MAD vs. `b1`; $1.78\times$ formal vs. 2-band). | **68%** | Improved DR4 UV/NIR edge calibration flattens edge errors across 374–1034 nm, dropping the `b1` formal or empirical MAD gain below threshold. | $< 100$ faint DR4 Trojans with SNR $\in [5, 15)$ and finite positive errors. |
| **C6** | In core DR4, `(1284) Latvia` retains its Barbarian kinoform locus ($\phi_1 \in [110^\circ, 122^\circ]$ and $\text{PC2} \ge 0.040$), while **$< 5\%$** of **NEW (non-DR3-training)** red high-SNR DR4 Trojans ($S_{\text{BF}} \ge 7.5\%/100\text{ nm}$, SNR $\ge 15$) fall in the closed Barbarian phase box ($\phi_1 \in [112^\circ, 122^\circ] \land \text{PC2} \ge 0.040$; DR3 baseline: 5/311 = 1.61%). | **70%** | DR4 solar-analogue recalibration shifts `(1284) Latvia` outside the phase locus or increases red-Trojan box overlap to $\ge 5\%$. | `(1284) Latvia` missing or has `flag == 2` in any core band, or $< 300$ NEW red high-SNR DR4 Trojans. |
| **C7** | At least **3 of the 5** Baldone Observatory signature asteroids (`274084 Baldone`, `284984 Ikaunieks`, `320153 Eglitis`, `352646 Blumbahs`, `457743 Balklavs`; 0/5 in DR3, $H \approx 16.8\text{--}18.2$) pass all 12 core-band quality cuts (`flag <= 1`, reflectance in $(0.3, 2.2)$, positive errors) in core DR4 `sso_source` $\bowtie$ `sso_reflectance_spectrum`. | **48%** | Because $H \approx 16.8\text{--}18.2$ corresponds to apparent $G \approx 20\text{--}21$, $\le 2/5$ Baldone asteroids meet full 12-band quality cuts in DR4. | Incomplete DR4 catalog input (`n_scored < 1,000`). |

---

## 6. Boyden Tiling Tree (Decision & Interpretation Map)

```text
Core Gaia DR4 TAP (2 Dec 2026: sso_source JOIN sso_reflectance_spectrum)
├── Branch 1: High-i L4 Gradient C3 PASSES (dS/dH <= -0.35, >=3 sigma vs L5)
│   ├── C1 + C2 + C4 PASS  --> CONFIRMATION of Hypothesis A: L4 per-object collisional
│   │                          resurfacing (~1.4-1.6x L5) drives both Eurybates & high-i bluing.
│   └── C4 FAILS (D_L5>=1.75) -> Both swarms are bimodal, but L4 resurfaces smaller bodies faster.
├── Branch 2: High-i C3 FAILS (L5 also blues at faint H_G), while C1/C2 narrow
│   ├── Both L4 and L5 show dS/dH <= -0.35 at high i --> Hypothesis B (DR3 L5 Galactic-plane
│   │   crowding mask lifted) OR Hypothesis C (symmetric phase-angle reddening; check phase_angle).
│   └── Only Eurybates-box L4 is blue (non-Eurybates C1 delta < 0.5) --> Eurybates-Family-Only
│       solution (identical L4/L5 background origin, consistent with common TNO capture).
└── Branch 3: C1, C2, AND C3 ALL FAIL (both L4 and L5 flat outside Eurybates)
    └── DR3 Calibration Artifact: faint-end L4 bluing was a 34-month DR3 background systematic.
```

---

## 7. Kill Table (What Falsifies Each Component)

| Component | Kill Condition in Core DR4 | Action / Revision |
| :--- | :--- | :--- |
| **Collisional Resurfacing (Hyp. A)** | `C3` fails ($|dS_{\text{BF}}/dH_G| < 0.35$ or L4–L5 gap $< 3\sigma$) AND `C1` fails ($\Delta S_{L5-L4} < 0.90$ or `MAE(HA) >= MAE(b0)`). | Reject Hypothesis A; check whether L5 now blues (Hyp. B/C) using `sso_observation.phase_angle` and `sso_xp_epoch_spectrum` crowding flags. |
| **L4-Only Bimodality** | `C4` fails on NEW DR4 Trojans ($D_{L4} < 2.0$ or $D_{L5} \ge 1.75$ with $w_{\min} \ge 0.15$). | Abandon single-camp bimodality; model continuous skewed or symmetric two-population mixtures across both camps. |
| **2-Mode GLS Beamforming** | `C5` fails (formal gain $< 1.30\times$ or empirical MAD gain $< 1.35\times$ vs. `b1`, or empirical MAD worse than 12-band OLS `b1_core`). | Measure full DR4 inter-band error covariance matrix and replace diagonal inverse-variance weights with full covariance whitening. |
| **Latvia Kinoform Classifier** | `C6` fails (`(1284) Latvia` leaves $\phi_1 \in [110^\circ, 122^\circ]$ or $\ge 5\%$ of NEW red Trojans enter closed box). | Audit DR4 858–946 nm solar-analogue calibration and add 2nd harmonic $\phi_2$ plus `taxonomic_class_probabilities`. |

---

## 8. Four Concrete Follow-Up Doors

1. **Direct Phase-Angle & Crowding Control (`sso_observation.phase_angle` & `sso_xp_epoch_spectrum`):** Regress transit-level BP/RP epoch slopes against solar phase angle $\alpha$ and crowding flags (`bp_ccd_proc_flags` bit 13) to separate Hypothesis C (phase reddening) from Hypothesis A (size-dependent collisional resurfacing).
2. **Coherent Multi-Window Astrometric Beamforming on 280,000 Brand-New DR4 Asteroids (`sso_observation.al_orbit_residual`):** Because Liberato et al. (2024, 2026) already searched the 156,800 DR3/FPR asteroids with single-window periodograms, applying a coherent scan-angle-projected beamformer $\mathcal{B}(f, \psi_0) = \sum_k w_k\,r_{\text{AL}}(t_k)\cos(\theta_{\text{scan}}(t_k)-\psi_0)e^{-i 2\pi f t_k}$ across DR4's ~280,000 newly added main-belt asteroids—and to Jupiter Trojan binary `(16974) Iphthime` ($A_{\text{wobble}} = 2.85\text{ mas}$)—offers a $\sqrt{N_{\text{WO}}} \approx 2.2\text{--}3.0\times$ SNR gain.
3. **Full-Belt Kinoform Barbarian Census Across 436,551 DR4 Spectra:** Apply the frozen $(\phi_1 \in [112^\circ, 122^\circ], \text{PC2} \ge 0.040, S_{\text{BF}} \ge 7.5)$ filter across all 436,551 DR4 spectra (including Baldone Observatory discoveries) to expand the CAI-rich Barbarian main-belt census by ~7$\times$ and benchmark against `sso_source.taxonomic_class`.
4. **Spin-Color Coupling in DR4 `sso_source`:** Cross-correlate $S_{\text{BF}}$ with DR4 `spin_period`, `ba_ratio`, and `mag_phase_slope` to test whether faster-rotating or more elongated L4 Trojans expose fresher, bluer surfaces.

---

## 9. Reproducibility, Dry Run, and SHA-256 Provenance

Run offline verification before DR4 release:

```bash
pytest -v files/code/test_score_dr4.py
python files/code/score_dr4.py --dr3-dry-run
python files/code/fetch_dr4.py --dry-run
```

On 2 Dec 2026 at 11:00 UTC, execute:

```bash
python files/code/fetch_dr4.py --full-catalog --output dr4_sso_fetched.csv
python files/code/score_dr4.py --dr4-csv dr4_sso_fetched.csv --output dr4_scores.json
```

### Artifact SHA-256 Provenance Table

| Relative Path | Role | SHA-256 Digest |
| :--- | :--- | :--- |
| `files/predictions_trojans_1053.csv` | 1,053 pre-reg. Trojans + 442 DR3 cal. + 6 anchors + 5 Baldone | `0d819a2e4e33754909a9e8b785e141ead0ca13b83cc619abfc7f4d86889ecfa3` |
| `files/calibration_svd_basis.json` | Frozen DR3 12-band SVD basis, 2-mode GLS params, closed Barbarian box | `fec5c675f7ad026486da67784920107f8809cccb56f5d422bf4ada624d28e5cf` |
| `files/code/fetch_dr4.py` | Core DR4 async TAP fetcher with dynamic TAP_SCHEMA introspection | `1dd73a68f4d0fd4a190c8b3e0f7a26bb96e7203802da8ed369e5418443a7a22a` |
| `files/code/score_dr4.py` | Zero-leakage 2-mode GLS scorer for C1-C7 (array & long format) | `286d8d6e86b076e608761bda842e130be88aacc8fba6cb537c231a62b4b100f3` |
| `files/code/test_score_dr4.py` | 17 pytest unit, schema, zero-leakage, synthetic, and DR3 dry-run tests | `5834465fa2f82e3aaae6c45d53cbb9f40c02599371b1aad675c87e1d798f3c00` |
| `files/figures/fig1_l4_l5_bluing_bimodality.png` | Figure 1 (300 dpi, L4/L5 faint-end bluing & 2-GMM bimodality) | `9b60357d94f91ea7bf503e234b86c4f1fe43a00cffebd4650492b6c3e943b996` |
| `files/figures/fig2_svd_beamforming_gain.png` | Figure 2 (300 dpi, SVD basis modes & 2-mode GLS beamforming gain) | `6462942656601f32751fb75b868baa3a82990fa89c4617c99aeb3e433ea9b7d0` |
| `files/figures/fig3_latvia_kinoform_phase.png` | Figure 3 (300 dpi, `(1284) Latvia` kinoform phase vs Trojans) | `2ec9b054e81348f92d72604f685991fea2ee85493dce3733572ee86200aa0271` |
| `files/paper.tex` | Two-column astrophysics LaTeX manuscript source | `aac52ed4cb886cf9124268ca812b410619137d6be8ab92ddbb8e4495b431f0ab` |
| `files/paper.pdf` | Compiled two-column astrophysics PDF preprint | `bbc6dd4358a04384c997d5ee93e0a68905d190c4fec88c00398b6b35f328d5ce` |
| `files/review_fable52.md` | Claude Fable 5.2 critical peer review log | `c34192c3a3158f45b841abedaf10ab260315764e736f6632a620b683c7c9765e` |
| `files/sciscape/agents.json` | Agent attribution metadata | `eb623cdda249c11181a595c8eec8b8819e0cce5da896f3d17ecd24270098ddca` |
