# Five-channel matched-filter beamforming and scan-angle harmonic vetting predict hierarchical triple stars in Gaia Data Release 4

Many tight pairs of stars orbit so closely that a telescope cannot see them wobble on the sky. When the Gaia telescope measures a strong sideways wobble around such a pair, a third star or a nearby light blend is causing it. We combine five Gaia measurements to split 11,539 triple-star candidates from 4,019 blend controls, and we seal seven tests for Gaia Data Release 4.

> **Typeset Preprint PDF:** See [files/paper.pdf](files/paper.pdf) (compiled from [files/paper.tex](files/paper.tex)) and the adversarial referee report in [files/review_fable52.md](files/review_fable52.md), whose 7 must-fix and 6 should-fix findings were fully incorporated prior to freezing this draft.

---

## 1. Scientific Motivation and Pre-DR4 Discovery

Gaia Data Release 3 (DR3) published 186,905 spectroscopic binaries (`SB1`: 181,327; `SB2`: 4,630; `SB2C`: 746; `SB1C`: 202) in `gaiadr3.nss_two_body_orbit`. Of these systems, 75,273 have short inner orbital periods $P_{\mathrm{in}} < 50\ \mathrm{d}$. For total inner mass $M_{\mathrm{tot}} = 2\,M_\odot$ and a completely dark secondary star, the maximum possible photocentric semi-major axis produced by the inner orbit itself is

$$
\alpha_{\mathrm{in,max}} = \frac{1}{2}\,\varpi\,M_{\mathrm{tot}}^{1/3}\left(\frac{P_{\mathrm{in}}}{365.25\ \mathrm{d}}\right)^{2/3} \approx 0.63\,\varpi\left(\frac{P_{\mathrm{in}}}{365.25\ \mathrm{d}}\right)^{2/3}\ \mathrm{mas},
$$

where $\varpi$ is the parallax in milliarcseconds. A luminous secondary shifts the photocentre toward the barycentre and shrinks the wobble further. For $P_{\mathrm{in}} < 10\ \mathrm{d}$ at $d > 300\ \mathrm{pc}$, $\alpha_{\mathrm{in,max}} < 0.10\ \mathrm{mas}$, which is too small to drive Gaia's Renormalised Unit Weight Error (`RUWE`) above 1.4.

Despite this inner-orbit ceiling, our census of all 186,905 DR3 spectroscopic binaries shows a sharp **U-shaped** curve of high-`RUWE` incidence versus inner period $P_{\mathrm{in}}$ (Figure 1):

| DR3 Inner Period Bin | Total SBs | `RUWE > 1.4` (%) | `RUWE > 2.0` (%) | Clean Unresolved (`RUWE > 1.4`, `IPD < 2`, `harm < 0.05`) (%) |
| :--- | ---: | ---: | ---: | ---: |
| $P_{\mathrm{in}} < 10\ \mathrm{d}$ | 43,568 | 11,707 (26.9%) | 7,073 (16.2%) | 8,780 (20.2%) |
| $10 \le P_{\mathrm{in}} < 30\ \mathrm{d}$ | 21,892 | 4,930 (22.5%) | 2,319 (10.6%) | 3,926 (17.9%) |
| $30 \le P_{\mathrm{in}} < 50\ \mathrm{d}$ | 9,813 | 2,432 (24.8%) | 932 (9.5%) | 2,062 (21.0%) |
| **Subtotal $P_{\mathrm{in}} < 50\ \mathrm{d}$** | **75,273** | **19,069 (25.3%)** | **10,324 (13.7%)** | **14,768 (19.6%)** |
| $50 \le P_{\mathrm{in}} < 100\ \mathrm{d}$ | 14,407 | 4,119 (28.6%) | 1,506 (10.5%) | 3,546 (24.6%) |
| $100 \le P_{\mathrm{in}} < 300\ \mathrm{d}$ | 27,568 | 9,409 (34.1%) | 3,748 (13.6%) | 8,301 (30.1%) |
| $P_{\mathrm{in}} \ge 300\ \mathrm{d}$ | 69,657 | 37,012 (53.1%) | 18,885 (27.1%) | 33,801 (48.5%) |
| **All DR3 SBs** | **186,905** | **69,609 (37.2%)** | **34,463 (18.4%)** | **60,416 (32.3%)** |

In finer log-period bins, `RUWE > 2.0` reaches **19.3%** at $1.0 \le P_{\mathrm{in}} < 2.5\ \mathrm{d}$ ($N = 9,377$), which is **$2.08\times$ higher** than its minimum of **9.3%** at $35 \le P_{\mathrm{in}} < 50\ \mathrm{d}$ ($N = 6,868$), even though the inner semi-major axis is $9.4\times$ smaller. While the raw U-shape also reflects distance, brightness, and close-binary photometric effects at $P_{\mathrm{in}} < 2.5\ \mathrm{d}$, parallax- and magnitude-matched DR3 tests (Section 4, Claim C6) confirm a $+8.80\%$ Mantel-Haenszel tertiary excess across all three parallax bins, consistent with **Lidov-Kozai migration with tidal friction** (Tokovinin et al. 2006).

Gaia Data Release 4 (DR4) doubles the baseline from 34 months to 66 months (boosting astrometric acceleration S/N by $\sim (66/34)^{5/2} \approx 5.3\times$) and introduces the brand-new 16,681-row table `nss_multiple_orbits`, multi-row orbital entries in `nss_two_body_orbit`, `nss_masses` (`m1_ref = 'Multiple'`), `nss_resolved_pair`, and `spurious_signal`. We freeze per-star scores for all 19,069 DR3 short-period ($P_{\mathrm{in}} < 50\ \mathrm{d}$) spectroscopic binaries with `RUWE > 1.4` and lock all verification code before DR4 opens on 2 December 2026 at 11:00 UTC.

![U-shaped astrometric excess across all 186,905 Gaia DR3 spectroscopic binaries](files/figures/fig1_lidov_kozai_ruwe_u_curve.png)

---

## 2. Plain Definitions of Key Terms

- **Spectroscopic binary (SB1 / SB2):** A tight pair of stars detected by periodic Doppler shifts in spectral lines as the stars move toward and away from Earth. `SB1` tracks one star; `SB2` tracks both stars.
- **Hierarchical triple (3-body dynamical bridge):** A stable three-star system where a tight inner pair (period $P_{\mathrm{in}}$) is orbited by a distant third star (period $P_{\mathrm{out}} \gg P_{\mathrm{in}}$) that transfers angular momentum via gravity.
- **Lidov-Kozai migration:** Secular forcing by an inclined outer star drives cycles of high eccentricity in the inner pair. At closest approach, stellar tides remove orbital energy and shrink $P_{\mathrm{in}}$ below 10 days.
- **Mardling-Aarseth stability bound:** For comparable stellar masses and a circular outer orbit, long-term three-body stability requires $P_{\mathrm{out}} / P_{\mathrm{in}} \ge 4.7$ (Mardling & Aarseth 2001). Eccentric outer orbits require even larger period ratios, so 4.7 is a lower stability bound rather than a sufficient condition.
- **Scan-angle harmonic vetting (optical blend veto):** Gaia observes along rotating 1-D scan directions $\psi$. A marginally resolved pair ($0.1''\text{--}0.5''$) or background blend modulates the 1-D image profile coherently with $\psi$, raising `ipd_frac_multi_peak` and `ipd_gof_harmonic_amplitude` (analogous to an asymmetric diffraction/kinoform image signature; Holl et al. 2023). Unresolved temporal orbital motion keeps both diagnostics low (`ipd_frac_multi_peak < 2` and `ipd_gof_harmonic_amplitude < 0.05`).
- **DR2 $\to$ DR3 $\to$ DR4 Temporal Bridge (Proper Motion Anomaly, PMa):** Comparing Gaia DR2 (epoch 2015.5) and DR3 (epoch 2016.0) proper motions detects multi-year curvature via
  $$
  \chi^2_{\mathrm{PMa}} = \frac{(\mu_{\alpha,3} - \mu_{\alpha,2})^2}{\sigma_{\mu_\alpha,3}^2 + \sigma_{\mu_\alpha,2}^2} + \frac{(\mu_{\delta,3} - \mu_{\delta,2})^2}{\sigma_{\mu_\delta,3}^2 + \sigma_{\mu_\delta,2}^2}.
  $$
  Note that DR2 and DR3 uncertainties are correlated through shared observations and bright ($G < 13$) DR2 proper motions contain a small frame rotation; both caveats are folded into our conservative 54%–70% claim confidences.
- **Singular Value Decomposition (SVD):** A linear-algebra factorization $Z = U \Sigma V^T$ that rotates standardized multi-channel measurements into orthogonal unsupervised modes ordered by variance.
- **Five-channel matched-filter beamforming:** A regularized logistic matched filter combining five standardized physical channels (`RUWE`, DR2 $\to$ DR3 PMa, RV residual `goodness_of_fit`, inner-period compactness, and scan-angle cleanliness) with signed weights that amplify genuine triples and suppress blends.

---

## 3. Cohort Partition, SVD Discovery, and Model Calibration

We partition all **19,069** DR3 short-period ($P_{\mathrm{in}} < 50\ \mathrm{d}$) spectroscopic binaries with `RUWE > 1.4` into four mutually exclusive arms in `files/predictions_triple_bridges.csv.gz` (every 19-digit `dr3_source_id` preserved strictly as a string):

| Cohort Arm | Selection Rule | Count $N$ | Mean `RUWE` | DR2 Match Rate | $>3\sigma$ PMa (of $N$) | $>5\sigma$ PMa (of $N$) | Mean `p_model` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `arm_A_clean_new` | `IPD < 2`, `harm < 0.05`, `nss = 2` | **11,539** | 3.07 | 99.9% (11,533) | 6,353 (55.1%) | 3,751 (32.5%) | 0.450 |
| `arm_B_blend_new` | (`IPD >= 2` or `harm >= 0.05`), `nss = 2` | **4,019** | 8.01 | 95.5% (3,840) | 2,323 (57.8%) | 1,483 (36.9%) | 0.299 |
| `arm_C_clean_dr3astro` | `IPD < 2`, `harm < 0.05`, `nss != 2` | **3,229** | 3.69 | 100.0% (3,229) | 2,910 (90.1%) | 2,599 (80.5%) | 0.712 |
| `arm_D_blend_dr3astro` | (`IPD >= 2` or `harm >= 0.05`), `nss != 2` | **282** | 4.00 | 100.0% (282) | 246 (87.2%) | 216 (76.6%) | 0.601 |

*(Note: PMa percentages above use total arm count $N$ in the denominator; among DR2-matched stars in `arm_B_blend_new`, $>3\sigma$ and $>5\sigma$ rates are 60.5% and 38.6%.)*

In a matched $P_{\mathrm{in}} < 10\ \mathrm{d}$, $G < 12$ check, clean `RUWE > 1.4` candidates ($N = 5,057$) show $>5\sigma$ PMa at **44.6%** (mean $|\Delta\mu| = 1.435\ \mathrm{mas\ yr}^{-1}$) versus **6.2%** ($946/15,201$, mean $0.311\ \mathrm{mas\ yr}^{-1}$) in `RUWE <= 1.2` binaries ($7.2\times$ higher; Figure 2, left). Because selecting on `RUWE <= 1.2` excludes astrometric noise, this contrast confirms real multi-year proper motion curvature rather than serving as an independent discovery test.

### 3.1 Unsupervised SVD Modes vs. Pure 5-Channel Matched Filter
We standardize five purely physical channels across all 19,069 stars (**excluding** `has_dr2_pma` and any data-availability flags): $z_1 = \mathrm{std}(\log_{10}\mathrm{RUWE})$, $z_2 = \mathrm{std}(\log_{10}(1 + \chi^2_{\mathrm{PMa}}))$ (median-imputed when DR2-unmatched), $z_3 = \mathrm{std}(\mathrm{clip}(\mathrm{RV\_GoF}, -3, 15))$, $z_4 = \mathrm{std}(-\log_{10} P_{\mathrm{in}})$, and $z_5 = \mathrm{std}(-\log_{10}(\max(\mathrm{harm}, 10^{-3}) + 0.02\,\mathrm{IPD}))$.

Unsupervised SVD decomposes the 19,069-star cohort into two orthogonal physical modes:
- **PC1 (28.9% variance — Marginally Resolved Blend Mode):** $v_1 = [+0.681, +0.281, +0.087, +0.311, -0.594]$. High `RUWE` couples negatively with scan-angle cleanliness, explaining why `arm_B_blend_new` has mean `RUWE = 8.01` yet only 6.0% DR3 confirmed triples versus 21.5% in clean stars.
- **$-$PC2 (21.8% variance — Unresolved Dynamical Triple Mode):** $-v_2 = [-0.122, +0.690, +0.285, +0.457, +0.468]$. Without any labels, $-\mathrm{PC2}$ achieves DR3 out-of-fold **ROC-AUC = 0.822** on the 3,439 DR3 confirmed triples (Figure 2, right).

Our frozen **5-channel matched filter** (`p_model`, L2 logistic regression $C = 0.5$ on $z_1\text{--}z_5$ trained against DR3 confirmed triples) learns strictly positive weights on all five physical channels: `log10_1p_pma_chi2` ($+1.234$), `scanangle_cleanliness` ($+0.700$), `neg_log10_period` ($+0.357$), `log10_ruwe` ($+0.176$), and `rv_gof_clipped` ($+0.029$; DR3 intercept $-2.115$). In 5-fold stratified out-of-fold DR3 validation:
- **All 19,069 stars:** 5-channel matched filter **ROC-AUC = 0.8428** (Brier `0.1105`) vs. unsupervised SVD ($-\mathrm{PC2}$) **0.8223**, vs. `RUWE`-only `b1` **0.6402** (Brier `0.1475`) and constant `b0` (Brier `0.1478`).
- **Clean arm only (`arm_A + arm_C`, $N = 14,768$):** 5-channel matched filter **ROC-AUC = 0.8302** (Brier `0.1263`) vs. clean-arm-fitted `RUWE`-only `b1` (slope $+0.5140$) **0.7032** (Brier `0.1648`) and constant `b0` (Brier `0.1690`) — a gain of **$\Delta\mathrm{AUC} = +0.1270$**.

**Honest Transfer & Calibration Statement:** Because `arm_A_clean_new` contains zero DR3 astrometric positives by definition (`nss = 2`), DR3 out-of-fold validation measures separation of DR3-threshold-crossing triples (`arm_C`) from sub-threshold candidates (`arm_A`), NOT in-sample DR4 Arm A AUC. To guard against DR3 $\to$ DR4 domain shift, we apply a pre-registered temperature shrinkage $T = 1.25$ (fixed a priori, not tuned on DR4) and align the intercepts of BOTH `p_model` and clean-arm-fitted `b1_prob` to a common conservative prior mean **$\pi_0 = 0.45$** on `arm_A_clean_new` (matching constant baseline `b0_prob = 0.45`, clipped to $[0.05, 0.95]$; Figure 3). We also log the oracle DR4 base-rate Brier score (`brier_b0_oracle_diagnostic`) transparently in `score_dr4.py`.

![DR2 to DR3 temporal bridge proper motion anomaly enrichment and DR3 dry-run ROC validation](files/figures/fig2_dr2_dr3_pma_beamforming.png)

![Scan-angle harmonic A/B bifurcation and frozen DR4 triple score distributions](files/figures/fig3_svd_kinoform_ab_map.png)

---

## 4. Pre-Registered Sealed Claims (Gaia DR4 Day-1 Verification)

All seven sealed claims are scored strictly by `files/code/score_dr4.py` using **only** core 2 December 2026 Gaia DR4 TAP tables (`dr3_neighbourhood`, `nss_multiple_orbits`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_masses`, `nss_resolved_pair`, `spurious_signal`, `all_source_flags`) verified against the preliminary Gaia DR4 data model. Cross-matching requires strict `dr3_neighbourhood.angular_distance < 200.0` mas (proper-motion-propagated; note that nearby stars with severely corrupted DR3 proper motions can occasionally exceed 200 mas). Because exact Gaia DR4 CU4 NSS pipeline acceptance thresholds are unknown prior to release, all sealed confidences are capped between **54% and 70%**.

Define **`is_dr4_triple = 1`** for a DR4-matched star if it satisfies ANY of:
1. Presence in `gaiadr4.nss_multiple_orbits` with `solution_type` in `{SB1SB1, SB1TrendSB1, SB2SB1, SB2TrendSB1, OrbitalAlternativeAcceleration, OrbitalAlternativeJerk, OrbitalAlternativeMultiple}` (excluding `Pulsation*`), setting $P_{\mathrm{out}} = \max(\mathrm{period}, \mathrm{period2})$;
2. Presence in `gaiadr4.nss_two_body_orbit` with `solution_type` in `{Orbital, OrbitalAlternative, OrbitalPoorlyConstrained, AstroSpectroSB1, AstroSpectroSB2}` obeying **$P_{\mathrm{out}} / P_{\mathrm{in}} \ge 4.7$ unconditionally** (preventing a 66-month astrometric detection of a 30–50 d inner binary from ever counting as a triple);
3. Presence in `gaiadr4.nss_acceleration_astro`;
4. Presence in `gaiadr4.nss_masses` with `m1_ref` in `{'Multiple', 'MultipleLower'}`.

Define **`is_dr4_blend_artifact = 1`** if the matched DR4 `source_id` satisfies ANY of: `spurious_signal.astro_scanangle_sig35 > 5.0`, `nss_two_body_orbit.solution_type LIKE '%ScanAngle%'`, presence in `nss_resolved_pair` (as `source_id` or `source_id_secondary`), or `all_source_flags.sea_env_flag IN (1, 2, 3)`. Because Arm B contains both background blends and physical $0.1''\text{--}0.5''$ wide companions, `score_dr4.py` also logs pure scan-angle artifacts and `nss_resolved_pair` separately.

| ID | Conf. | Sealed Quantitative Pass Condition (Exact Parity with `score_dr4.py`) | Contrary Hypothesis | `UNDEFINED` Guard (Exact Parity with `score_dr4.py`) |
| :--- | :---: | :--- | :--- | :--- |
| **C1** | **62%** | DR4 triple yield on matched `arm_A_clean_new` ($N=11,539$) satisfies $Y_A \ge 0.35$. (Doubling baseline $34 \to 66$ mo boosts acceleration S/N by $\sim 5.3\times$ over DR3's 21.5% clean-arm rate.) | Outer periods peak well past 15 yr or DR4 NSS cuts are unexpectedly strict, keeping $Y_A < 0.35$. | `< 8,000` matched `arm_A_clean_new` stars, or missing/schema-invalid `dr3_neighbourhood`, `nss_multiple_orbits`, `nss_two_body_orbit`, or `nss_acceleration_astro`. |
| **C2** | **64%** | On matched `arm_A_clean_new`, frozen `p_model` beats clean-arm-fitted `b1_prob` (`RUWE` alone) by $\Delta\mathrm{AUC} \ge +0.030$ AND achieves strictly lower Brier score than both `b1_prob` and fixed-prior `b0_prob` ($0.45$). (`brier_b0_oracle_diagnostic` also logged.) | Over 66 mo, DR3 `RUWE` alone captures nearly all ranking signal inside Arm A ($\Delta\mathrm{AUC} < 0.030$) or domain shift hurts Brier calibration. | `< 500` positive or `< 500` negative `is_dr4_triple` outcomes in `arm_A_clean_new`, or invalid core NSS tables. |
| **C3** | **70%** | Comparing matched `nss = 2` arms, `arm_B_blend_new` ($N=4,019$) shows $\ge 2.2\times$ higher `is_dr4_blend_artifact` rate than `arm_A_clean_new`, AND `arm_A_clean_new` achieves higher triple yield ($Y_A - Y_B \ge +0.08$). | High `ipd_gof_harmonic_amplitude` mostly flags eccentric unresolved binaries rather than marginally resolved pairs or blends. | `< 8,000` matched Arm A, `< 2,500` matched Arm B, invalid core NSS/`spurious_signal`/`all_source_flags` schema, or 0 Arm A blends with `< 50` Arm B blends. |
| **C4** | **54%** | Within `arm_A_clean_new` restricted identically to **`SB1`/`SB1C` AND `RUWE > 2.0`**, RV-strained stars ($2.0 < \mathrm{goodness\_of\_fit} < 3.0$, $N=759$) enter `nss_multiple_orbits` (non-pulsation) at $\ge 1.8\times$ the rate of unstrained stars ($\mathrm{goodness\_of\_fit} \le 0.0$, $N=1,697$) AND at rate $\ge 0.04$. (`SB2`/`SB2C` `RUWE > 2` logged separately.) | Strained DR3 SB1 `goodness_of_fit` arises from spots, rotation, or template mismatch rather than outer-companion RV trends. | `< 400` matched strained, `< 800` matched unstrained, `< 10` total `nss_multiple_orbits` hits in SB1 `RUWE > 2`, or invalid `nss_multiple_orbits` schema. |
| **C5** | **64%** | (a) $\ge 35\%$ of matched DR3 `SB (P<50d) + nss_acceleration_astro` stars upgrade to a **closed outer orbit** ($P_{\mathrm{out}}/P_{\mathrm{in}} \ge 4.7$ in `nss_two_body_orbit` or closed `nss_multiple_orbits`), AND (b) inside `arm_A_clean_new`, **closed outer orbit** yield for $>5\sigma$ PMa exceeds $\le 3\sigma$ PMa by $\ge +0.15$. | DR3 accelerations arise from $P_{\mathrm{out}} > 15\ \mathrm{yr}$ orbits unclosed at 66 mo ($< 35\%$), or DR2 PMa fails to predict closed outer orbits ($\Delta < 0.15$). | `< 800` matched DR3-acceleration stars, `< 1,500` matched stars in either PMa stratum, or invalid core NSS tables. |
| **C6** | **58%** | Within `arm_A_clean_new` restricted to identical parallax $\varpi \in [0.5, 2.0]\ \mathrm{mas}$ and magnitude $G \in [10.0, 13.5]$, the Mantel-Haenszel parallax-stratified risk difference ($P_{\mathrm{in}} < 10\ \mathrm{d}$ minus $15 \le P_{\mathrm{in}} < 50\ \mathrm{d}$ across `[0.5,1.0)`, `[1.0,1.5)`, `[1.5,2.0]` mas) obeys $\Delta Y_{\mathrm{LK,MH}} \ge +0.05$, AND $\ge 95\%$ of newly recovered two-period Arm A triples obey the circular equal-mass Mardling-Aarseth lower bound $P_{\mathrm{out}}/P_{\mathrm{in}} \ge 4.7$. | Parallax- and $G$-matched period strata yield equal confirmation ($\Delta Y_{\mathrm{LK,MH}} < 0.05$) or short-period aliases violate $4.7$ in $> 5\%$ of orbits. | `< 100` matched stars in either period stratum in any of the 3 parallax bins, `< 100` newly recovered two-period Arm A triples, or invalid core NSS tables. |
| **C7** | **65%** | Among the 15 pre-registered golden `arm_A_clean_new` benchmarks (`is_golden_top15 = 1`; Table below), at least **$11/15$ ($\ge 73.3\%$)** of DR4-matched golden stars achieve `is_dr4_triple = 1`. | Extreme `RUWE > 7` causes DR4 outlier-rejection dropouts despite `IPD = 0` and `harm < 0.03`, keeping hit rate $< 73.3\%$. | `< 12` of the 15 golden benchmarks match in `gaiadr4.dr3_neighbourhood`, or invalid core NSS tables. |

### 4.1 Top-15 Pre-Registered Golden Benchmarks (`arm_A_clean_new`, `nss = 2`)
All 15 stars have zero DR3 astrometry (`non_single_star = 2`), $P_{\mathrm{in}} < 10\ \mathrm{d}$, `ipd_frac_multi_peak = 0`, `ipd_gof_harmonic_amplitude < 0.03`, $\alpha_{\mathrm{in,max}} < 0.05\ \mathrm{mas}$, and $>5\sigma$ DR2 $\to$ DR3 PMa:

| DR3 `source_id` | Type | $P_{\mathrm{in}}$ [d] | RV GoF | DR3 `RUWE` | $\varpi$ [mas] | $G$ | `ipd_harm` | $\alpha_{\mathrm{in,max}}$ [mas] | $\chi^2_{\mathrm{PMa}}$ | `p_model` | `b1_prob` |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `489471004385054976` | SB1 | 2.687 | 1.47 | 14.65 | 2.04 | 12.49 | 0.007 | 0.049 | 86.3 | 0.853 | 0.690 |
| `2843546943007722112` | SB1 | 1.206 | 0.12 | 13.94 | 3.19 | 12.89 | 0.020 | 0.045 | 84.0 | 0.815 | 0.685 |
| `3029297028660804224` | SB1 | 1.901 | -1.31 | 12.72 | 2.48 | 11.89 | 0.008 | 0.047 | 38.0 | 0.771 | 0.674 |
| `2218511794218868480` | SB1 | 0.391 | -0.44 | 12.69 | 1.92 | 12.34 | 0.008 | 0.013 | 53.8 | 0.860 | 0.673 |
| **`1927627781108785152`** | **SB2** | **0.551** | **14.91** | **10.06** | **5.12** | **8.37** | **0.021** | **0.042** | **52.9** | **0.803** | **0.645** |
| `2914775883237185664` | SB1 | 2.558 | 0.27 | 9.73 | 1.95 | 11.82 | 0.018 | 0.045 | 45.0 | 0.714 | 0.641 |
| `5939405824364571904` | SB1 | 0.572 | -2.09 | 8.99 | 3.18 | 10.55 | 0.023 | 0.027 | 127.1 | 0.853 | 0.631 |
| `1974738968147093632` | SB1 | 2.931 | -1.56 | 8.79 | 1.30 | 11.94 | 0.021 | 0.033 | 87.2 | 0.768 | 0.628 |
| `6620857979896461440` | SB1 | 0.257 | -2.74 | 8.62 | 7.60 | 8.56 | 0.021 | 0.038 | 430.6 | 0.940 | 0.625 |
| `3117854989396446208` | SB1 | 3.827 | -0.55 | 8.52 | 1.46 | 12.11 | 0.015 | 0.044 | 74.0 | 0.763 | 0.624 |
| `506711411131469824` | SB1 | 2.757 | 1.98 | 8.36 | 1.67 | 12.70 | 0.026 | 0.040 | 41.2 | 0.662 | 0.621 |
| `5695422025170753280` | SB1 | 3.497 | -0.42 | 7.87 | 1.10 | 12.33 | 0.012 | 0.031 | 34.6 | 0.688 | 0.614 |
| `3632388635481195904` | SB1 | 0.338 | -1.79 | 7.86 | 1.65 | 12.17 | 0.022 | 0.010 | 221.1 | 0.902 | 0.613 |
| `3895210642240226048` | SB1 | 0.299 | -2.21 | 7.50 | 3.21 | 11.17 | 0.009 | 0.018 | 234.3 | 0.933 | 0.607 |
| `2907194132087785856` | SB1 | 2.087 | 2.51 | 7.39 | 2.12 | 10.99 | 0.002 | 0.043 | 32.3 | 0.823 | 0.605 |

### 4.2 Unsealed Sanity Checks (High Prior Confidence $> 75\%$; Excluded from Sealed Score)
- **S1 (DR3 $\to$ DR4 Continuity):** $\ge 80\%$ of the 3,229 `arm_C_clean_dr3astro` triples retain a DR4 NSS triple solution.
- **S2 (Unsupervised SVD Directionality):** Unsupervised `svd_pc2_triple_mode` achieves `ROC-AUC > 0.60` on DR4-matched `arm_A_clean_new + arm_B_blend_new`.
- **S3 (5-Channel SB2 Showcase `Gaia DR3 1927627781108785152`):** Bright ($G = 8.37$) $0.551\ \mathrm{d}$ SB2 firing on all five channels (`RUWE = 10.06`, `RV GoF = 14.91`, $\chi^2_{\mathrm{PMa}} = 52.9$, `IPD = 0`, `harm = 0.021`), tracked individually for `SB2TrendSB1`/`SB2SB1` or `SB2 + Orbital`.

---

## 5. Outcome Partition Tree (Boyden Tiling Tree), Kill Table, and Follow-Up Doors

An **outcome partition tree (Boyden tiling tree)** divides the entire sample and all possible DR4 release outcomes into mutually exclusive, exhaustive tiles so no target is dropped or double-counted:

```text
All 19,069 DR3 SBs (P_in < 50 d, RUWE > 1.4)
├── Tile 1: Clean Unresolved, nss=2 (arm_A_clean_new, N=11,539)
│   ├── Tile 1a: Closed DR4 outer orbit (P_out/P_in >= 4.7 or nss_multiple_orbits) -> Tests C1, C2, C4, C5b, C6, C7
│   ├── Tile 1b: DR4 astrometric acceleration (nss_acceleration_astro) -> Wide P_out (~8-25 yr) triples
│   ├── Tile 1c: DR4 scan-angle/resolved-pair flag -> Measures residual blend leakage (C3)
│   └── Tile 1d: Single-star DR4 solution -> Wide P_out > 25 yr, faint companion, or DR3 RUWE noise
├── Tile 2: Marginally Resolved / Blend Control, nss=2 (arm_B_blend_new, N=4,019)
│   ├── Tile 2a: DR4 spurious_signal / ScanAngle / sea_env_flag / nss_resolved_pair -> Tests scan-angle veto (C3)
│   └── Tile 2b: True unresolved triple -> Marginally resolved physical 0.1"-0.5" triple
├── Tile 3: Already DR3 Astrometric, Clean (arm_C_clean_dr3astro, N=3,229)
│   ├── Tile 3a: DR3 Accel -> DR4 Closed Outer Orbit -> Temporal bridge upgrade (C5a)
│   └── Tile 3b: Retained DR3 Orbital / Accel -> Pipeline continuity check (S1)
└── Tile 4: Already DR3 Astrometric, Marginally Resolved (arm_D_blend_dr3astro, N=282)
```

### 5.1 Kill Table
| Failure Observation in Gaia DR4 | Mechanism Killed / Diagnosis |
| :--- | :--- |
| **C1 FAIL** ($Y_A < 0.35$) & **C5a FAIL** ($< 35\%$ upgrade) | DR4 66-month NSS acceptance cuts are unexpectedly restrictive or outer periods peak well beyond 15 yr. |
| **C2 FAIL** ($\Delta\mathrm{AUC} < +0.030$ or higher Brier) | Five-channel matching adds negligible ranking or calibration skill over clean-arm-fitted DR3 `RUWE` alone. |
| **C3 FAIL** ($R_{\mathrm{blend}} < 2.2$ or $Y_A - Y_B < 0.08$) | The DR3 scan-angle harmonic cut (`harm < 0.05`, `IPD < 2`) fails to separate marginally resolved pairs/blends from unresolved triples. |
| **C4 FAIL** (ratio $< 1.8$ or rate $< 0.04$) | Strained DR3 SB1 `goodness_of_fit` ($2.0\text{--}3.0$) reflects stellar activity or template mismatch rather than outer RV drift. |
| **C6 FAIL** ($\Delta Y_{\mathrm{LK,MH}} < 0.05$ or MA $< 95\%$) | The parallax- and $G$-matched Lidov-Kozai recovery excess vanishes in DR4, or DR4 outer periods suffer short-period aliasing. |

### 5.2 Four Follow-Up Doors After 2 December 2026
1. **Door 1 — Mutual Inclination & Kozai Angle:** Combine DR4 `epoch_astrometry` + `nss_two_body_orbit` (`Orbital` + `SB1/SB2`) + `vari_eclipsing_binary` on recovered triples to map mutual inclinations around the $39.2^\circ$ Kozai threshold.
2. **Door 2 — Dark Compact-Object Tertiaries in `nss_masses`:** Inspect `nss_masses` (`m1_ref = 'Multiple'`) across our 11,539 Arm A triples for dark outer white dwarfs, neutron stars, or black holes orbiting close inner binaries.
3. **Door 3 — Eclipsing Binary & RV-Trend Expansion:** Apply the identical 5-channel matched filter + scan-angle veto to the 10,786 brand-new clean DR3 `nss_non_linear_spectro` (`nss = 2`, `RUWE > 1.4`) RV-trend stars and 1,403 clean DR3 NSS `EclipsingBinary` triple candidates.
4. **Door 4 — Quasar Varstrometry vs. Lensed Pairs:** Transfer the scan-angle harmonic A/B veto (`spurious_signal` + `grav_lens_component`) to the 1,612,202 Gaia CRF3 quasars to separate static gravitational lenses from unresolved dual-SMBH varstrometry.

---

## 6. Reproducibility, Dry-Run Verification, and SHA-256 Provenance

Run all 18 unit/integration tests and the offline DR3 dry run:
```bash
pytest -v files/code/test_score_dr4.py
python files/code/score_dr4.py --dr3-dry-run
```
On 2 December 2026 (after 11:00 UTC), execute the frozen Day-1 verification pipeline against the ESA Gaia DR4 TAP archive:
```bash
python files/code/fetch_dr4.py --predictions files/predictions_triple_bridges.csv.gz --out-dir dr4_eval_data
python files/code/score_dr4.py --predictions files/predictions_triple_bridges.csv.gz --dr4-dir dr4_eval_data --out-json dr4_scores.json
```

### Frozen File SHA-256 Manifest
Generated programmatically from disk via `shasum -a 256 sci.json files/predictions_triple_bridges.csv.gz files/paper.tex files/paper.pdf files/review_fable52.md files/code/*.py files/figures/*.png files/sciscape/agents.json` (`README.md` itself is hashed by `sci sign` in `manifest.json`):

| File | SHA-256 Digest |
| :--- | :--- |
| `sci.json` | `95e768bc15b418814b4bd26e5e81ada8e9680aa2b396fbee3290386e1c26b42b` |
| `files/predictions_triple_bridges.csv.gz` | `50a349d35da93f2fcb11e368a94ad1320244ffcd5aad8bbd2f8a3ff5852a4528` |
| `files/paper.tex` | `5c944ffab4ece096d17b42ca6abe748f5ef3c418b0477611963f9a238c46b5a8` |
| `files/paper.pdf` | `bd5e40eb75317f616af4687e5db08b1e0bae8376445595d840663e9f852204f4` |
| `files/review_fable52.md` | `678d469a1d224670d4f10d90a6fa8fc21f3ab6866bc7839747ac66be95ac8b36` |
| `files/code/fetch_dr4.py` | `936f3ea8e7a64821da9d247c9525db3835d0c6a8142e891b1f7084aa71a96c9b` |
| `files/code/score_dr4.py` | `b66a2df985f094a709c42df2ebbed322d28bfeb2911e0cf4b70b1c19cb229ba7` |
| `files/code/test_score_dr4.py` | `433cc07857551986f72285225d62862625867ddb976dcaac09e673f0ad8bb673` |
| `files/figures/fig1_lidov_kozai_ruwe_u_curve.png` | `5672d6ee3d48a70b17d9f95560c43c63276425e321b0b8cdf36af7a7eba64c8d` |
| `files/figures/fig2_dr2_dr3_pma_beamforming.png` | `96a41974e4de0fbc03b8a644f1bef0c473d5a9978dad6f593d3330aa57733b5a` |
| `files/figures/fig3_svd_kinoform_ab_map.png` | `c4a5d115fcb853f35b99f3e05661cb1e2579c7e7bd135a733a6355cf7c38f591` |
| `files/sciscape/agents.json` | `fefd3c8ceceebefd8f62bac761b4e580293d3d7026ed43d5fd4c6847a5012920` |
