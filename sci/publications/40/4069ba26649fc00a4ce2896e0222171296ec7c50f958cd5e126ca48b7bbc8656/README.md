# Gaia DR3 Scan-Angle Phase Predicts Hidden Companion Position Angles and Odd-Even Diffraction Parity in Gaia DR4

Many stars that look single in space telescope images actually hide a close companion star just a fraction of an arcsecond away. The European Space Agency's Gaia spacecraft sweeps across each star from many different angles over several years, and a hidden companion stretches the star's image more along one direction than along the perpendicular direction. This pre-registered forecast uses those directional image-fit residuals in Gaia Data Release 3 (DR3), which most pipelines discard as noise flags, to predict the exact sky orientation and brightness symmetry of hidden companions before Gaia Data Release 4 (DR4) opens on 2 December 2026 at 11:00 UTC.

---

## 1. Plain-Language Terms and Physical Idea

To keep this report self-contained for readers outside astronomy, we define each technical term below:

- **Position angle (PA, $\theta_{\text{sky}}$)**: The compass direction on the sky from one star to its companion, measured in degrees East of North. Because an unresolved pair looks identical after a $180^\circ$ rotation, orientation is measured modulo $180^\circ$ on $[0^\circ, 180^\circ)$.
- **Kinoform (phase-only imaging)**: An optical method that reconstructs source geometry from wave phase alone, without a direct 2D picture. Here, Gaia's per-star harmonic phase `ipd_gof_harmonic_phase` ($\phi_{\text{IPD}}$) acts as a phase-only kinoform compass storing sky direction purely in Fourier phase, while even ($K_2, K_4$) and odd ($K_3, K_5$) scan-angle modes act as symmetric and antisymmetric diffraction orders in `gaiadr4.spurious_signal`.
- **Beamforming direction-of-arrival (DOA)**: A signal-processing method that locates a source by sweeping a directional sensor across many angles. Operating from its Sun–Earth L2 Lagrangian orbit, Gaia sweeps its narrow 1D along-scan astrometric window across each star at many scan angles $\psi$, acting as a rotating angular beamforming array whose fit residual varies as $A\cos 2(\psi - \phi_{\text{IPD}})$. In the 14th century, Levi ben Gerson (Gersonides) measured celestial separations with the Jacob's staff from 1D cross-staff projections; Gaia's 1D along-scan window extends that geometric idea to milliarcsecond scales.
- **1D along-scan (AL) vs. across-scan (AC) window**: For stars fainter than $G = 13$ mag (Tier 1), Gaia collapses each focal-plane transit into a 1D profile inside a rectangular window that is narrow AL ($12\text{ pixels} = 0.71''$) and wide AC ($12\text{ pixels} = 2.12''$). Stars brighter than $G = 13$ mag use 2D windows and are kept separate as Tier 2.
- **Axial circular statistics ($r_2, C_2, r_4$, MedAE)**: For modulo-$180^\circ$ angular differences $\Delta_j = (\theta_j - \hat{\theta}_j) \bmod 180^\circ$, the axial concentration is $r_2 = \left|\frac{1}{N}\sum_{j=1}^N e^{2i\Delta_j}\right| \in [0, 1]$ and the signed alignment is $C_2 = \frac{1}{N}\sum_{j=1}^N \cos(2\Delta_j)$ ($+1$ for exact $0^\circ$ agreement, $-1$ for an exact $90^\circ$ offset). The quadrupolar score $r_4 = \left|\frac{1}{N}\sum_{j=1}^N e^{4i\Delta_j}\right|$ stays large even when a sample splits between $0^\circ$ and $90^\circ$. We report median absolute error ($\text{MedAE}$, in degrees), fraction within $\pm 15^\circ$ ($f_{15}$), and finite-sample Mardia–Jupp (2000) Rayleigh $p$-values.
- **Even vs. odd diffraction harmonics**: When Gaia scans a blended pair at angle $\psi$, total-flux modulation is symmetric under $180^\circ$ scan reversal and excites **even photometric harmonics** ($K_2, K_4$, tabulated as `phot_g_scanangle_sig24` in `gaiadr4.spurious_signal`). By contrast, centroid shift breaks $180^\circ$ symmetry and excites **odd astrometric harmonics** ($K_3, K_5$, tabulated as `astro_scanangle_sig35`). Equal-brightness twins ($\Delta G \approx 0$) suppress odd harmonics by symmetry, whereas unequal pairs ($\Delta G \sim 1\text{--}2$ mag) break symmetry and amplify odd harmonics.

---

## 2. Ground-Truth Calibration on Real Gaia DR3 Data

Before locking any DR4 forecast, we calibrated the DOA phase law on **3,994 unique resolved close pairs** ($< 2.0''$). We extracted these pairs from **six complete, un-truncated Gaia DR3 HEALPix sky patches** across both hemispheres (Scorpius, Cygnus, Monoceros, Vela, Crux, and Ophiuchus; 78,036 stars with $G < 19.5$ mag matched locally via `scipy.spatial.cKDTree`). We also inspected 5,000 binaries in `gaiadr3.nss_acceleration_astro` and confirmed that DR3 truncated that catalogue at `ipd_gof_harmonic_amplitude <= 0.10` (maximum observed `0.0999`). High-amplitude close pairs were therefore systematically excluded from DR3 non-single-star acceleration solutions.

### Key Empirical Findings

1. **Exact chirality, $90^\circ$ offset, and SVD mode collapse in the $0.15''\text{--}1.0''$ regime**: Across 224 golden Tier-1 primaries ($G \ge 13$, separation $\rho \in [0.15'', 1.0'']$, `ipd_gof_harmonic_amplitude > 0.08`, `scan_direction_strength_k2 < 0.5`), true East-of-North position angles lock onto $\hat{\theta}_{90} = (\phi_{\text{IPD}} + 90^\circ) \bmod 180^\circ$. This achieves **$r_2 = 0.876$** (Mardia–Jupp Rayleigh $p < 10^{-70}$), raw phase offset **$\delta_0 = 90.68^\circ$**, median absolute error **$\text{MedAE} = 6.54^\circ$**, and **$87.5\%$ within $\pm 15^\circ$** (95% bootstrap CI $[83.0\%, 91.5\%]$; $67.4\%$ within $\pm 10^\circ$; $39.3\%$ within $\pm 5^\circ$). Reversing the sign ($\theta_{\text{sky}} + \phi_{\text{IPD}}$) yields noise ($r_2 = 0.038$, $p = 0.72$). A Singular Value Decomposition (SVD) of the centered 4-column harmonic matrix $[\cos 2\theta_{\text{sky}}, \sin 2\theta_{\text{sky}}, \cos 2\hat{\theta}_{90}, \sin 2\hat{\theta}_{90}]$ collapses **94.1%** of total variance into the top two shared companion modes (49.9% + 44.2%), compared to only **61.2%** when $\hat{\theta}_{90}$ is replaced by scan-law baseline `b1` (`scan_direction_mean_k2`).
2. **Window-geometry physics and phase-flip boundary**: At $\rho \in [0.15'', 1.0'']$, scanning perpendicular to the pair keeps the companion inside the $2.12''$ AC window and blends its flux onto the 1D AL profile, maximizing goodness-of-fit at $\psi = \theta_{\text{sky}} \pm 90^\circ$. Scanning along the pair pushes the companion toward the $0.71''$ AL window edge or triggers multi-peak handling, lowering goodness-of-fit. By contrast, the Gaia DR4 data model notes that sub-$0.12''$ single-peak binaries (`ipd_frac_multi_peak < 2`) maximize goodness-of-fit **along** the pair ($\delta_0 \approx 0^\circ$). On fainter resolved secondaries ($\Delta G \in [0.5, 2.5]$ mag, $N=169$), we observe a contrast- and role-driven $0^\circ/90^\circ$ split ($r_2 = 0.091$ vs. $r_4 = 0.570$, with $32.0\%$ near $0^\circ$); this contrast effect does not directly test primary separation, so we exclude secondary-role matches from primary DR4 claims and set a conservative confidence on C2.
3. **Hemisphere invariance and sharp operating boundaries**: The $90^\circ$ lock holds identically in North and South fields: Cygnus ($N=94$, $r_2=0.901$, $\delta_0=90.8^\circ$, $f_{15}=86.2\%$), Vela ($N=37$, $r_2=0.893$, $\delta_0=89.9^\circ$, $f_{15}=94.6\%$), Crux ($N=83$, $r_2=0.864$, $\delta_0=90.8^\circ$, $f_{15}=89.2\%$), and Monoceros ($N=8$, $r_2=0.733$, $\delta_0=91.0^\circ$, $f_{15}=75.0\%$). Accuracy peaks at $\rho \in [0.65'', 0.85'']$ ($r_2=0.911$, $f_{15}=93.1\%$), falls to random past the $1.10''$ horizon ($r_2=0.211$, $f_{15}=15.8\%$), and drops sharply at `scan_direction_strength_k2 >= 0.6` ($N=40$, $f_{15}=45.0\%$, $\text{MedAE}=18.6^\circ$). Note that DR3-unresolved stars newly resolved in DR4 will sit mainly near $0.15''\text{--}0.45''$, where our DR3 calibration has $N=28$, $r_2=0.814$, and $f_{15}=75.0\%$; we calibrate C1 confidence conservatively to reflect that extrapolation.

| DR3 Calibration Subset ($G \ge 13$) | $N$ | $r_2$ | $\delta_0$ (raw) | MedAE | Within $\pm 15^\circ$ ($f_{15}$) | Baseline $b_1$ ($k_2$) $f_{15}$ |
|---|---:|---:|---:|---:|---:|---:|
| **Golden ($0.15''\text{--}1.0''$, `amp>0.08`, `k2<0.5`)** | **224** | **0.876** | **90.7°** | **6.5°** | **87.5%** | **26.3%** |
| Separation $0.15''\text{--}0.45''$ (`amp>0.08`, `k2<0.5`) | 28 | 0.814 | 90.8° | 6.6° | 75.0% | 7.1% |
| Separation $0.45''\text{--}0.65''$ (`amp>0.08`, `k2<0.5`) | 97 | 0.910 | 90.6° | 6.2° | 88.7% | 24.7% |
| Separation $0.65''\text{--}0.85''$ (`amp>0.08`, `k2<0.5`) | 72 | 0.911 | 91.0° | 6.3° | 93.1% | 34.7% |
| Separation $0.85''\text{--}1.10''$ (`amp>0.08`, `k2<0.5`) | 41 | 0.704 | 90.2° | 10.1° | 73.2% | 24.4% |
| Beyond horizon $1.10''\text{--}1.50''$ (`amp>0.08`, `k2<0.5`) | 19 | 0.211 | 101.4° | 34.9° | 15.8% | 15.8% |
| High scan anisotropy `k2 >= 0.6` ($0.15''\text{--}1.0''$, `amp>0.08`) | 40 | 0.636 | 86.9° | 18.6° | 45.0% | 10.0% |
| Flipped chirality ($\theta_{\text{sky}} + \phi_{\text{IPD}}$, golden) | 224 | 0.038 | 45.2° | 45.7° | 19.6% | — |

![Gaia DR3 6-field DOA calibration and primary/secondary phase-flip distribution](files/figures/fig1_dr3_doa_calibration.png)

![Operating boundaries across separation, amplitude, and scan anisotropy k2](files/figures/fig2_regime_boundaries.png)

---

## 3. Frozen Multi-Population Target Roster and Parity Sample

We freeze two complementary pre-DR4 datasets before release, preserving all 19-digit Gaia `source_id` values strictly as strings:

1. **Multi-Population DOA Forecast Roster (`files/predictions_doa_targets.csv.gz`, $N = 1,634$ unique DR3 stars)**:
   - **Field unresolved doubles (`field_unresolved`, $N=491$)**: Verified DR3-isolated (no DR3 neighbor within $1.5''$ in complete HEALPix patches), $G \in [13.0, 18.5]$, `amp > 0.08`, `k2 < 0.5`, `non_single_star = 0` (`323` `multi_peak_shift90` + `168` `single_peak_phase_flip`).
   - **Field high-$k_2$ anisotropy control (`field_high_k2_control`, $N=60$)**: DR3-isolated multi-peak field stars with `k2 >= 0.6`. Combined with 13 curated high-$k_2$ multi-peak stars (6 M6, 6 cooling WDs, 1 exoplanet host), the full roster contains **73** Tier-1 high-$k_2$ (`k2 >= 0.6`) multi-peak targets for Claim C3.
   - **Exoplanet host stars (`exoplanet_host`, $N=403$)**: Known exoplanet hosts with `amp > 0.05`, enriched with `scan_direction_strength_k2` and `scan_direction_mean_k2` (`38` Tier-1 `mp>=2`, `88` Tier-1 `mp<2`, `21` Tier-2 `mp>=2`, `256` Tier-2 `mp<2`).
   - **Clean 100-pc cooling white dwarfs (`cooling_wd_100pc`, $N=274$)**: Volume-limited white dwarfs ($\varpi > 10$ mas, $\varpi/\sigma_\varpi > 10$, $G < 18.5$, `bp_rp` $\in [-0.6, 1.3]$, `visibility_periods_used >= 10`, `phot_bp_rp_excess_factor < 1.5`, filtered free of faint Galactic-plane spurious parallaxes; `46` Tier-1 `mp>=2`, `226` Tier-1 `mp<2`, `2` Tier-2).
   - **Butterfly Cluster M6 / NGC 6405 (`butterfly_m6`, $N=406$)**: Proper-motion and parallax selected cluster members with `amp > 0.05` (`29` Tier-1 `mp>=2`, `237` Tier-1 `mp<2`, `9` Tier-2 `mp>=2`, `131` Tier-2 `mp<2`).
2. **Matched SOAR Speckle Parity Forecast Pairs (`files/soar_harmonic_forecast_pairs.csv`, 55 pairs = 110 unique DR3 stars)**:
   - Sub-$0.14''$ SOAR speckle binaries matched one-to-one on separation (median $0.081''$ vs. $0.083''$), $G$ magnitude, ecliptic latitude $|\beta|$, `ipd_frac_multi_peak`, and `visibility_periods_used`: 55 near-equal twins ($\Delta I \le 0.3$ mag, median $0.1$ mag) paired against 55 unequal binaries ($\Delta I \in [1.0, 2.0]$ mag, median $1.3$ mag).

![Frozen pre-DR4 multi-population roster and 55 matched SOAR speckle pairs](files/figures/fig3_pre_dr4_roster_and_parity.png)

---

## 4. Two Dumbest Baselines and DR4 Scoring Safeguards

Every claim must beat two zero-skill baselines:

- **Baseline `b0` (Uniform Random / Coin Flip)**: Random sky orientation gives $r_2 = 0$, $\text{MedAE} = 45.0^\circ$, and $f_{15} = 16.7\%$. Random parity assignment gives paired win rate $\Pr(\Delta H > 0) = 50.0\%$ and median $\Delta H = 0$.
- **Baseline `b1` (Gaia Scan-Direction Orientation Alone)**: Predicting $\hat{\theta}_{b1} = \text{scan\_direction\_mean\_k2} \bmod 180^\circ$. Because Gaia resolves close pairs more easily along preferred scan axes, `b1` reaches $f_{15} = 26.3\%$ on DR3 pairs ($r_2 = 0.098$). Beating `b1` by a wide margin rules out scan-law selection artifacts.

Verification queries use **only core 2 December 2026 Gaia DR4 TAP tables** verified against the DR4 data model: `gaiadr4.dr3_neighbourhood`, `gaiadr4.gaia_source`, `gaiadr4.all_source_flags`, `gaiadr4.gaia_source_environment`, `gaiadr4.nss_resolved_pair`, `gaiadr4.optical_pair`, and `gaiadr4.spurious_signal`. `files/code/score_dr4.py` enforces four pre-registered integrity safeguards:
1. **Split-source crossmatch deduplication**: When DR4 hot-swaps an unresolved single-star DR3 entry into split resolved components in `nss_resolved_pair` or `gaia_source_environment`, `dr3_neighbourhood` rows are stably sorted (`mergesort`) by `probable_match`, smallest $|\text{magnitude\_difference}|$ (selecting the primary component over a faint split companion), and smallest `angular_distance`.
2. **Primary-role restriction**: Best companions in $[0.05'', 1.50'']$ merge with priority `nss_resolved_pair` $>$ `optical_pair` $>$ closest `gaia_source_environment` (`matched_to_parent = 0`). Primary-star claims (C1–C4, C6) restrict strictly to targets matched in the primary role so bimodal secondaries cannot contaminate primary statistics.
3. **Unit and $\cos\delta$ auto-verification**: `score_dr4.py` asserts milliarcsecond scale on `separation` and `distance_to_parent_source`, and geometrically verifies whether `nss_resolved_pair.ra_diff` is $\Delta\alpha$ or $\Delta\alpha\cos\delta$ on high-$|\delta|$ rows against `separation`.
4. **Brightness-confound control in C6**: Because `Z35` and `Z24` are detection significances that scale with SNR and visit count, C6 requires a positive $G$-controlled partial Spearman correlation ($\rho_{s,\text{partial}} > 0.10$) in addition to raw Mann–Whitney and Spearman tests.

For parity claims C5 and C6, we lock the odd-vs-even log-contrast index:

$$H = \ln\!\left(\frac{1 + \max(0, Z_{35})}{1 + \max(0, Z_{24})}\right)$$

where $Z_{35} = \text{astro\_scanangle\_sig35}$ and $Z_{24} = \text{phot\_g\_scanangle\_sig24}$.

---

## 5. Six Sealed Pre-DR4 Claims (Unconditional $P(\text{PASS})$ in 40%–75%)

All confidences below are **unconditional $P(\text{PASS})$**, explicitly accounting for extrapolation to closer DR4 separations ($0.15''\text{--}0.45''$) and the risk of an `UNDEFINED` sample-size trigger.

| ID | Sealed Claim | $P(\text{PASS})$ | Pass Criterion (Primary-Role DR4 Matches) | `UNDEFINED` Clause | Contrary Hypothesis |
|---|---|---:|---|---|---|
| **C1** | **Tier-1 Multi-Peak DOA Recovery**: DR3-unresolved Tier-1 multi-peak stars ($G \ge 13$, `amp > 0.08`, `k2 < 0.5`, `mp >= 2`, `nss = 0`) newly resolved in DR4 at $\rho \in [0.15'', 1.0'']$ align with $\hat{\theta}_{90} = (\phi_{\text{IPD}} + 90^\circ) \bmod 180^\circ$. | **58%** | $r_2 \ge 0.65$, $f_{15} \ge 0.65$, and $f_{15} > f_{15}^{(b1)} + 0.25$ | $N < 30$ primary-role targets or missing `b1` | DR3 phase on unresolved stars reflects PSF/scan noise ($r_2 < 0.30$ or aligns only with `b1`). |
| **C2** | **$0^\circ \leftrightarrow 90^\circ$ Window-Geometry Phase Flip**: Relative to raw $\phi_{\text{IPD}}$, close DR3 single-peak stars (`mp < 2`) newly resolved at $\rho \in [0.05'', 0.25'')$ cross into positive $C_2$ while wide multi-peak pairs ($\rho \in [0.35'', 1.0'']$) stay locked near $90^\circ$ ($C_2 < -0.50$). | **45%** | $C_2(\text{close, mp}<2) > 0.0$ and $C_2(\text{wide, mp}\ge 2) < -0.50$ | $N < 20$ primary-role pairs in either arm | Resolved DR4 pairs stay locked near $90^\circ$ ($C_2 < 0$), randomize below $0.25''$, or yield $N < 20$ below Gaia's resolution limit. |
| **C3** | **Scan-Law Anisotropy Cliff ($k_2 < 0.5$ vs. $k_2 \ge 0.6$; $[0.5, 0.6)$ excluded)**: Across all populations ($G \ge 13$, `amp > 0.08`, `mp >= 2`, `nss = 0`, $\rho \in [0.15'', 1.0'']$), low-anisotropy stars outperform high-anisotropy stars and exceed `b1` by $\ge 35$ pp. | **64%** | $f_{15}(k_2 < 0.5) - f_{15}(k_2 \ge 0.6) \ge +0.15$ and $f_{15}(k_2 < 0.5) - f_{15}^{(b1)} \ge +0.35$ | $N < 20$ primary-role stars in either arm or missing `b1` | 66-month DR4 scanning removes DR3's $k_2 \ge 0.6$ phase bias ($\Delta f_{15} < 0.15$). |
| **C4** | **Curated Astrophysical Yield & DOA Lock (Exoplanet Hosts + 100-pc WDs + M6)**: Tier-1 curated targets ($G \ge 13$, `amp > 0.08`, `mp >= 2`, `nss = 0`) show high DR4 companion yield (`k2 < 0.5`) and accurate $\hat{\theta}_{90}$ recovery (`k2 < 0.6`). | **60%** | Yield $\ge 30\%$ (`sea_env_flag IN (1,3)` or primary-role resolved $\le 1.1''$), plus $f_{15} \ge 0.60$ and $r_2 \ge 0.55$ | $N_{\text{pool}} < 15$ or $N_{\text{resolved}} < 15$ | Curated high-amplitude stars are artifacts or blends below DR4 resolution. |
| **C5** | **SOAR 55-Pair Matched Odd-vs-Even Parity Test**: In `gaiadr4.spurious_signal`, unequal SOAR speckle binaries ($\Delta I \in [1.0, 2.0]$ mag) have higher odd-to-even index $H$ than matched near-equal twins ($\Delta I \le 0.3$ mag): $\Delta H_i = H_{\text{unequal},i} - H_{\text{equal},i} > 0$. | **62%** | Paired win rate $\Pr(\Delta H_i > 0) \ge 0.65$, median $\Delta H_i \ge +0.20$, one-sided Wilcoxon $p < 0.01$ | $N < 30$ pairs with valid $Z_{35}, Z_{24}$ for both stars | Instrumental calibration harmonics or 2D-window effects ($G < 11$) wash out brightness-contrast parity ($\Pr(\Delta H > 0) \approx 0.50$). |
| **C6** | **All-Population DR4 Parity Gradient Across $|\Delta G|$**: Across all primary-role targets newly resolved in DR4 at $[0.15'', 1.0'']$ with valid `spurious_signal`, unequal pairs ($|\Delta G| \in [1.0, 2.5]$ mag) have higher $H$ than near-equal pairs ($|\Delta G| \le 0.4$ mag), persisting after controlling for $G$. | **56%** | $\text{med}(H_{\text{unequal}}) - \text{med}(H_{\text{equal}}) \ge +0.15$, Mann–Whitney $p < 0.01$, raw Spearman $\rho_s > 0.15$, and $G$-controlled partial Spearman $> 0.10$ | $N < 25$ primary-role targets in either $|\Delta G|$ bin | Partial resolution above $0.15''$ deblends centroids before $K_3/K_5$ fitting, or brightness/visit confounds drive $H$. |

---

## 6. Boyden Tiling Tree, Kill Table, and Scientific Doors

### Boyden Tiling Tree (Parameter Space Partition)

```text
All DR3 Close-Companion Candidates (amp > 0.05)
├── Tier 1: 1D AL Window (G >= 13 mag)  [Calibrated on DR3 at r2 = 0.876]
│   ├── Low Scan Anisotropy (k2 < 0.5)
│   │   ├── Multi-Peak (mp >= 2, sep ~ 0.15"-1.0") --> Predict PA = (phi_IPD + 90°) mod 180° [C1, C4]
│   │   │   ├── Equal Contrast (|dG| <= 0.4 mag)    --> Even K2/K4 strong, Odd K3/K5 suppressed [C6]
│   │   │   └── Unequal Contrast (|dG| 1.0-2.5 mag) --> Odd K3/K5 rises, H increases (ctrl G) [C6]
│   │   └── Single-Peak (mp < 2, sep < 0.25")       --> Predict 0° <-> 90° Phase Flip (C2 > 0) [C2]
│   ├── Buffer Zone (0.5 <= k2 < 0.6)               --> Excluded from C3 arms (included in C4 PA)
│   └── High Scan Anisotropy (k2 >= 0.6)            --> Degraded DOA control arm (N=73 total) [C3]
└── Tier 2: 2D PSF Window (G < 13 mag)
    ├── Bright Exoplanet / M6 / WD Targets          --> Logged for exploratory DR4 2D-window calibration
    └── 55 Matched SOAR Speckle Pairs (0.05"-0.14") --> Paired Odd-vs-Even Parity Test (Delta H > 0) [C5]
```

### Kill Table

| Observation on 2 December 2026 | Killed Component | Interpretation |
|---|---|---|
| C1 fails with $r_2 < 0.30$ or $f_{15} \le f_{15}^{(b1)} + 0.10$ | Core kinoform DOA method | Unresolved DR3 harmonic phase is mostly scan-law noise, not hidden companions. |
| C1 shows $r_2 \ge 0.65$ at $\delta_0 \approx 0^\circ$ instead of $90^\circ$ | $90^\circ$ shift model | DR3-unresolved stars newly found by SEAPipe sit predominantly below the phase-flip radius. |
| C2 shows $C_2(\text{close, mp}<2) \le -0.30$ | $0^\circ \leftrightarrow 90^\circ$ phase-flip boundary | Perpendicular AL/AC blending extends all the way down to Gaia's visual resolution limit. |
| C5 and C6 both fail near $\Pr(\Delta H > 0) \approx 0.50$ | Diffraction-order parity diagnostics | `spurious_signal` $K_3/K_5$ vs. $K_2/K_4$ ratio is governed by PSF/window systematics rather than flux contrast. |

### Doors Opened After Scoring

1. **Door 1 (Blind Sub-Arcsecond Companion Compass for Exoplanet & White Dwarf Surveys)**: If C1 and C4 pass, adaptive-optics, speckle, and coronagraphic observers can use `pred_pa_shift90_deg` as a $\pm 7^\circ$ beamforming compass to confirm hidden companions around exoplanet hosts (correcting transit radius dilution), cooling white dwarfs (finding double-degenerate and WD+M binaries shaped by Roche-lobe L1/L2 Lagrangian mass transfer), and Butterfly Cluster M6 binaries.
2. **Door 2 (Zero-Resolution Contrast Meter from `spurious_signal`)**: If C5 and C6 pass, the odd-to-even harmonic index $H$ becomes an all-sky flux-contrast diagnostic for unresolved binaries below $0.15''$, separating equal-mass twins from faint companions across 1.98 billion DR4 stars.
3. **Door 3 (Full 2D-Window Calibration & Epoch-Astrometry Beamforming)**: Combining DR4 `spurious_signal`, `gaia_source_environment`, and Tier-2 bright stars ($G < 13$) extends the phase-flip transfer function across the full Gaia magnitude range.

---

## 7. Reproducibility, Peer Review, and SHA-256 Provenance

An adversarial pre-release peer review (`files/review_fable52.md`, Claude Fable 5.2) identified eight substantive issues—including C1 extrapolation confidence, C2 redundancy, split-source crossmatch ordering, C4 yield consistency, `nss_resolved_pair.ra_diff` $\cos\delta$ verification, primary-role filtering, Mardia–Jupp finite-sample Rayleigh $p$-values, and $G$-controlled partial Spearman in C6. All eight issues were resolved in code, tests, and text prior to freezing. A compiled two-column PDF (`files/paper.pdf`, source `files/paper.tex`) is included alongside the executable bundle.

```bash
# 1. Verify all 19 unit tests and real 6-field DR3 dry run
pytest -v files/code/test_score_dr4.py

# 2. Fetch core Gaia DR4 TAP verification tables after 2 Dec 2026 11:00 UTC
python files/code/fetch_dr4.py --out-dir ./dr4_verify

# 3. Score all 6 sealed claims deterministically
python files/code/score_dr4.py --dr4-dir ./dr4_verify --out-json ./dr4_scores.json
```

| File | Description | SHA-256 |
|---|---|---|
| `files/predictions_doa_targets.csv.gz` | Frozen multi-population DOA roster ($N=1,634$ DR3 stars) | `2a808a5099ddc769cfcca70f22350810adc44d142b50e0c391fb050578404c5d` |
| `files/soar_harmonic_forecast_pairs.csv` | Frozen 55 matched SOAR speckle pairs ($N=110$ DR3 stars) | `916211688d83652fe65e7d38c80367051ca17b7e09c30ac20a81cf931742b73a` |
| `files/code/fetch_dr4.py` | Core DR4 TAP fetcher (7 verified TAP tables, string IDs) | `5947aa7a9bd23856fca164ddd504b5f00910754c1f1950296d4aff6a7ec7b26d` |
| `files/code/score_dr4.py` | Deterministic C1–C6 scoring engine + DR3 dry run | `f0cce22507ed45109a6cfe136f5dfa58477eb10da64953c581730b8470031107` |
| `files/code/test_score_dr4.py` | 19 unit & end-to-end pytest tests | `688cb1c0cef95297e243bb71b5127771eb90ba5b172cee06a7b36419fcf15d2a` |
| `files/figures/fig1_dr3_doa_calibration.png` | 6-field DR3 calibration & $90^\circ$ lock (300 dpi) | `76781ca074dc0b92f46e14a3ab88f7b80b4a1b034f789b17cece7ffcc6fde737` |
| `files/figures/fig2_regime_boundaries.png` | Separation, amplitude, and $k_2$ cliff boundaries (300 dpi) | `4cfefbdedb2355191857fcfdcfc8ee65b3c52f5f09e4f5b5ccc1ba03491adfcc` |
| `files/figures/fig3_pre_dr4_roster_and_parity.png` | Frozen multi-population roster & SOAR parity pairs (300 dpi) | `92ca24fd44eb5d35f65e358d09f24dd2a687d46438d2e142b87f927814fd9969` |
| `files/review_fable52.md` | Pre-release critical peer review (Claude Fable 5.2) | `8ca0afa253ef316cd7161c019f7456c3c6db5d7c7e6ee7f3be3c41e28de9ac92` |
| `files/paper.tex` | Two-column LaTeX source (author: Lev and Agents) | `bfa831593c935a013b7aee56a661e9635f2b77f3463dca108424f8ff1751eb70` |
| `files/paper.pdf` | Compiled 6-page publication-grade PDF | `099897d4effaac408067c63db96428b17b49381e466b4e427e89a92dbcb2486a` |
