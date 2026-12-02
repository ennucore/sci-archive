# Gaia DR4 pre-registration: whitened beamforming and SVD test binary fractions in 13,274 100-pc cooling white dwarfs and 73 open-cluster white-dwarf candidates

White dwarfs are dense stellar cores that no longer fuse fuel and slowly cool over billions of years. Using 13,274 clean white dwarfs within 100 parsecs and 73 white-dwarf candidates across six star clusters (including the Butterfly Cluster, M6), we freeze seven quantitative predictions for Gaia Data Release 4 to separate single-star crystal cooling stalls from merged or orbiting pairs. Our frozen Python scorer falsifies these claims if heavy stalled white dwarfs hold short-period companions at normal rates, if well-constrained orbits between 1,100 and 1,800 days stay circular, if our whitened binary filter fails to beat two simple baselines, or if Gaia DR4 confirms fewer than four M6 white dwarfs or fewer than three binary cluster white dwarfs.

A typeset two-column PDF version of this pre-registration is included at `files/paper.pdf` (source: `files/paper.tex`), and the pre-submission critical peer review that guided our schema and statistical hardening is archived at `files/review_fable52.md`.

---

## 1. Plain-Language Definitions

| Term | Plain Definition |
| :--- | :--- |
| **White dwarf (WD)** | A dense, Earth-sized stellar core left after a star sheds its outer gas. It has no nuclear fusion and evolves by cooling. |
| **Parallax ($\varpi$)** | The tiny yearly shift in a star's sky position from Earth's orbit, in milliarcseconds (mas). Distance in parsecs is $1000 / \varpi$. |
| **Color-magnitude diagram (CMD)** | A plot of intrinsic brightness ($M_G$) against color ($G_{BP}-G_{RP}$). Heavier white dwarfs are smaller and sit fainter (lower). |
| **Q-branch and buoyant crystals** | A narrow diagonal pile-up of heavy white dwarfs ($M \gtrsim 0.9\,M_\odot$) where cooling stalls for billions of years. Two models compete: single-star $^{22}\text{Ne}$ distillation—where neutron-poor crystals float upward like buoyant microbubbles (Bedard, Blouin & Cheng 2024)—versus mergers of two white dwarfs. |
| **A-branch (DA) vs B-branch (DB/DC)** | A split in the middle cooling track ($G_{BP}-G_{RP} \in [0.05, 0.55]$). A-branch stars have hydrogen atmospheres (DA). B-branch stars have helium atmospheres (DB/DC). |
| **RUWE** | Renormalized Unit Weight Error. Values near 1.0 fit a single star. Values above 1.4 flag orbital wobble or a blended neighbor. Per the Gaia DR4 preliminary data model (`CU9-L Draft, 2026-05-20`, p. 29), `gaia_source.ruwe` is `NULL` for orbital non-single-star (NSS) solutions. |
| **DR2-to-DR3 temporal bridge ($\Delta\mu$, $\Delta\varpi$)** | The shift in proper motion or parallax between Gaia DR2 (22 months) and DR3 (34 months). Real long-period binaries accelerate across releases. |
| **Scan-angle harmonic (kinoform fringe)** | A periodic image-fit distortion as Gaia scans from its Sun–Earth L2 Lagrange-point orbit at different angles (`ipd_gof_harmonic_amplitude` in DR3; `spurious_signal.astro_scanangle_sig35` in DR4). Static close pairs produce a kinoform-like phase fringe that mimics binary noise in RUWE. |
| **Singular Value Decomposition (SVD)** | A matrix factorization ($Z = U S V^T$) that separates correlated data channels into orthogonal orbital, cooling-age, and kinoform scan-angle subspaces without training labels. |
| **Whitened Matched-Filter Beamforming (`MF-BF`)** | A coherent Wiener/MVDR linear beamformer, $w_{\mathrm{MF}} = \Sigma_0^{-1}\Delta\mu / \sqrt{\Delta\mu^T \Sigma_0^{-1}\Delta\mu}$, that sums orbital signals while using background covariance $\Sigma_0$ to cancel correlated kinoform scan-angle blends. |
| **DR4 astrometry hot-swapping** | In Gaia DR4 (`CU9-L Draft`, p. 11), `gaia_source` hot-swaps single-star `all_source_astrometry` solutions for consolidated binary (`nss_two_body_orbit`) or crowded-field solutions, shifting binary parallaxes vertically on the CMD (Claim C5). |
| **Lagrangian L1 mass transfer** | Mass flow through the inner gravitational saddle point (L1) between close stars. Stable transfer circularizes binary orbits ($e < 0.10$, Claim C3). |
| **Galactic L1/L2 Lagrangian Jacobi radius ($r_J$)** | The tidal boundary where Galactic gravity balances a cluster's self-gravity: $r_J = [G M_{\mathrm{cl}} / (4\Omega^2 - \kappa^2)]^{1/3}$. Escaping Butterfly Cluster (M6) stars exit through the inner (L1) and outer (L2) Lagrangian necks and shear along Galactic longitude (Claim C7). |
| **Boyden tiling tree** | A structured method that splits a research problem along non-overlapping physical axes and kills weak ideas before data collection. |

---

## 2. Empirical Gaia DR3 Baseline & Explicit Regime Definitions

All pre-DR4 tables were queried from Gaia DR3 and DR2 via asynchronous TAP (`gaiadr3.gaia_source`, `gaiadr3.nss_two_body_orbit`, `gaiadr3.nss_acceleration_astro`, `gaiadr3.dr2_neighbourhood`, `gaiadr2.gaia_source`).

### 2.1 Purity Filter & Explicit Numeric Regime Boundaries
A raw 100-pc query (`parallax > 10 AND parallax_over_error > 10 AND M_G > 6 + 5*(bp_rp)`) returns **42,431 rows**. Of these, **22,606 (53%)** are blended Galactic-plane stars with high Riello et al. (2021) flux excess ($|C^*| \ge 0.3$, median $|b| = 6.1^\circ$, median $v_\perp = 5.2\,$km/s, `RUWE > 1.4` = 81%). Applying photometric and visibility cuts *without cutting on RUWE, IPD, or excess noise* ($|C^*| < 0.15$, $\mathrm{S/N}_{BP,RP} > 10$, `visibility_periods_used >= 10`, $G < 19.5$, $\sigma_\varpi < 0.45\,$mas, $-0.6 < G_{BP}-G_{RP} < 1.7$, $M_G > 8.5 + 3.0(G_{BP}-G_{RP})$) yields **$N = 13,274$ clean 100-pc white dwarfs** (median $|b| = 30.3^\circ$, median $G = 18.05$, median $d = 75.0\,$pc) in `files/predictions_wd_100pc.csv.gz` (plus $N = 29,110$ clean WDs within 150 pc for wider checks).

We fit a 4th-degree polynomial $M_{G,\mathrm{ridge}}(c)$ to the KDE mode of quiet high-S/N 100-pc WDs (`RUWE < 1.25`, $\varpi/\sigma_\varpi > 20$) and define $\Delta M_G \equiv M_G - M_{G,\mathrm{ridge}}(c)$ where $c \equiv G_{BP}-G_{RP}$. Every frozen `regime` and `ab_branch` label in `files/predictions_wd_100pc.csv.gz` uses these exact numeric rules:

- **`Overluminous`:** $-2.5 < \Delta M_G < -0.40$ ($N = 898$).
- **`Normal_CO`:** $-0.40 \le \Delta M_G \le +0.50$ ($N = 11,212$).
- **`Q_branch`:** $+0.50 < \Delta M_G < +2.8$, $c \in [-0.15, +0.65]$, and $|M_G - (13.25 + 0.95 c)| \le 0.45$ ($N = 464$). Note: this photometric box captures all massive WDs crossing the Q-branch (both young IFMR stars and old high-$v_\perp$ stalled stars), so median $v_\perp = 32.3\,$km/s is lower than Normal CO; Claim C2 isolates the kinematically old extra-delay subset using $v_\perp > 50\,$km/s ($N = 67$ in $G \in [16.5, 18.2]$).
- **`UM_Hot_preQ`:** $+0.50 < \Delta M_G < +2.8$, $c \le +0.35$, and $M_G < 13.25 + 0.95 c - 0.45$ ($N = 360$).
- **`UM_Cool_postQ`:** Remaining stars with $+0.50 < \Delta M_G < +2.8$ ($N = 327$).
- **`A_branch_DA` vs `B_branch_DBDC`:** Inside $c \in [0.05, 0.55]$ and $G < 18.0$, `A_branch_DA` is $-0.25 \le \Delta M_G \le +0.12$ ($N = 1,212$) and `B_branch_DBDC` is $+0.12 < \Delta M_G \le +0.42$ ($N = 877$).

| 100-pc Clean Regime ($G < 19.5$) | $N$ | Med $G$ | `RUWE>1.4` (`>1.25`) | `IPD_mp>2` | DR3 `NSS>0` | DR2$\to$3 $\Delta\mu>3\sigma$ | Med $v_\perp$ ($>80\,$km/s) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **All Clean 100-pc WDs** | 13,274 | 18.05 | 0.89% (1.07%) | 0.75% | 31 (0.23%) | 2.52% | 36.7 (8.6%) |
| **Overluminous** | 898 | 17.53 | **8.69%** (9.91%) | **2.12%** | **22 (2.45%)** | **10.36%** | 39.9 (10.8%) |
| **Normal CO** | 11,212 | 18.15 | 0.28% (0.37%) | 0.65% | 9 (0.08%) | 1.93% | 37.3 (8.7%) |
| **Q-branch box** | 464 | 17.90 | 0.43% (0.43%) | 0.22% | 0* (0.00%) | 1.30% | 32.3 (5.4%) |
| **UM Hot (pre-Q)** | 360 | 16.45 | 1.11% (1.67%) | 1.67% | 0* (0.00%) | 3.89% | 20.7 (0.3%) |
| **UM Cool (post-Q)** | 327 | 18.78 | 0.31% (0.31%) | 0.00% | 0* (0.00%) | 1.24% | 41.6 (14.1%) |

*\*Zero DR3 NSS counts in `Q_branch` (expected ~0.37 at the 0.08% CO rate; ~1.3 in 150 pc, Poisson $P(0)\approx 0.27$) are statistically uninformative in DR3 and are NOT cited as proof of depletion; Gaia DR4's 66-month baseline provides the first real test.*

### 2.2 Empirical DR3 Findings, Honest Caveats & Theoretical Motivation
1. **30x Magnitude Cliff & All-Sky DR3 NSS Scarcity:** At $|b| > 10^\circ$, `RUWE > 1.4` drops from **6.19%** ($G \in [11,15)$) to **0.21%** ($G \in [18,19)$) and **0.00%** ($G \ge 19$). All-sky Gaia DR3 published only **67 astrometric NSS white dwarfs** (**38** `nss_two_body_orbit`, **29** `nss_acceleration_astro`). Among the 38 orbits, **71.1% (27/38)** are overluminous ($\Delta M_G < -0.40$) and **78.9% (30/38)** have $e < 0.10$ (median $e = 0.046$, $P = 33.7\text{--}969.3\,$d). Four of the 29 accelerations (13.8%) are hot pre-Q ultramassive WDs ($\Delta M_G = +0.68\text{ to }+1.86$, $21\sigma\text{--}51.5\sigma$).
2. **B-Branch Anomaly Deficit:** In 150 pc ($c \in [0.05, 0.55]$, $G < 18.0$, median $G = 17.43$ vs $17.42$), B-branch WDs ($N=1,118$) show **3.8x fewer `RUWE > 1.4`** (0.09% vs 0.34%) and **3.5x fewer `ipd_frac_multi_peak > 2`** (0.27% vs 0.92%, Fisher $p = 0.042$) than A-branch WDs ($N=2,059$). Independent 100-pc Q-branch checks ($0.2 < c < 0.8$, $N=431$) also show **4x lower `AEN_sig > 2`** (2.09% vs 7.94% on single WDs, OR $= 0.25$, $p = 4.3 \times 10^{-7}$).
3. **SVD, Whitened Beamforming & Honest Circularity Caveat:** Across $N = 6,431$ bright ($G < 18$) 100-pc WDs with a DR2 bridge, 8-channel **SVD** orthogonalizes orbital wobble (**SV1**, 26.9%), cooling/kinematic age (**SV2**, 14.2%), and static **kinoform-like scan-angle harmonics** (**SV3/SV4**, 24.7%; Figure 2A). Our covariance-whitened Wiener/MVDR **beamforming** score (`mf_bf_score`) automatically assigns negative interference-cancellation weights to `log1p(ipd_frac_multi_peak)` ($-0.191$) and `ipd_gof_harmonic_amplitude` ($-0.080$). **Important caveat:** Because DR3 NSS primarily ingested stars with `RUWE > 1.4`, any RUWE-using model attains high DR3 CV ROC-AUC (`0.9937` for `mf_bf_score` vs `0.9894` for `b0` RUWE-only, PR-AUC `0.512` vs `0.448` on 30 positives). The contrast widens sharply when blends are not pre-stripped: in an unfiltered $G < 18.5$ companion audit ($N = 9,295$, 34 NSS), static blends saturate the top 1% of RUWE (dropping `ruwe` PR-AUC to `0.052` and blind out-of-volume recall@1%FPR to `0%`), whereas covariance-whitened beamforming maintains PR-AUC `0.491` and cuts kinoform blend FPR from `16.7%` to `0.3%`. Claim C4 therefore tests `mf_bf_score` blindly on **6,401 non-NSS DR3 stars** against new DR4 orbits and accelerations.
4. **Theoretical Motivation (Model-Dependent):** Unlike main-sequence binaries ($L \propto M^{3.5}$, where mass fraction $f$ and light fraction $\beta$ cancel), white dwarfs obey an inverted mass-radius relation ($R \propto M^{-1/3}$). If the heavier white dwarf formed first and is cooler/fainter ($L_2/L_1 \sim 3 q^{-0.8}$), $f < 0.5$ while $\beta > 0.5$, yielding a model-dependent photocenter factor $|\beta - f| = 0.51\text{--}0.66$ at $q = 0.3\text{--}0.5$ (**1.5x–2.8x larger than a dark companion**; Figure 3B). This effect is a physical motivation for DR4 binary sensitivity rather than a standalone claim.

### 2.3 Butterfly Cluster (M6 / NGC 6405) & Open-Cluster Candidates
In the young massive-WD cluster **Butterfly Cluster (M6 / NGC 6405)** at $(l, b) = (356.60^\circ, -0.77^\circ)$, $d_0 = 459.1\,$pc ($\varpi_0 = 2.178\,$mas, $\mu = (-1.39, -5.84)\,$mas/yr, age $\approx 95\,$Myr), crowding corrupts **25 of 27** DR3 core WD candidates ($|C^*| = 0.6\text{--}11.9$). Only **2 clean core WDs** survive (`4054946076626363520`, $G=19.63$, $\varpi=2.13\pm0.61\,$mas; `4054623369967196928`, $G=20.13$, $\varpi=2.18\pm0.68\,$mas).

For $M_{\mathrm{cl}} = 750\text{--}880\,M_\odot$ and $4\Omega^2 - \kappa^2 \approx 1.95 \times 10^{-30}\,\mathrm{s}^{-2}$ at $R_{\mathrm{GC}} = 7.72\,$kpc, M6's Galactic Jacobi tidal radius is $r_J = 12.02\text{--}12.77\,$pc ($\theta_J = 1.50^\circ\text{--}1.59^\circ$). Because M6 sits $3.4^\circ$ from the Galactic Center direction, its L1–L2 saddle axis ($\varpi_{\mathrm{L1}} = 2.119\,$mas vs $\varpi_{\mathrm{L2}} = 2.240\,$mas) points nearly along the line of sight, while Coriolis shear stretches tidal wings along $\Delta l$. **Honest measurement limit:** DR3 individual WD parallax errors ($0.23\text{--}0.68\,$mas) exceed the $0.12\,$mas L1–L2 separation by 2x–5x, so individual WDs cannot separate L1 from L2 in DR3 (nor is L1/L2 depth claimed in C7). Our frozen cluster catalog (`files/predictions_clusters_m6.csv`) tracks **39 M6 core/halo WD candidates** (including bright halo/wing candidates `4054988098577837440` [$G=18.51$, $2.73\sigma$ DR2$\to$3 PM shift], `4054579767456491264` [$1.05\,r_J$], `4056661550979082624` [$1.19\,r_J$, $\Delta b = -0.19^\circ$], and `4053721770446469632` [$0.84\,r_J$, trailing wing]) plus **34 clean benchmark cluster WDs** across Hyades (13; 5 show DR2$\to$3 $\Delta\mu > 2\sigma$, though bright-star DR2 systematics may contribute), Praesepe (12), NGC 2516 (7), Pleiades (1), and Coma Ber (1)—all **0/34** in DR3 NSS.

---

## 3. Sealed Pre-Registered Predictions for Gaia DR4 (7 Claims, 48%–58% Confidence)

All claims use **only verified core Gaia DR4 TAP tables** per the Gaia DR4 preliminary data model (`CU9-L Draft, 2026-05-20`): `dr3_neighbourhood`, `gaia_source`, `all_source_astrometry`, `all_source_flags`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_resolved_pair` (matching both `source_id` and `source_id_secondary`), and `spurious_signal`. (`nss_masses`, `crowded_field_source`, and `gaia_source_environment` are fetched by `fetch_dr4.py` for post-hoc physical follow-up only and are not inputs to C1–C7.) Circular orbits (`eccentricity IS NULL` or `subtype = 'Circular'`, CU9-L p. 828) are mapped to $e = 0.0$. Note that Riello et al. (2021) DR3 $C^*$ coefficients are reused inside the wide $|C^*|<0.25$ C7 window.

| ID | Conf. | Sealed Quantitative Prediction & Expected Counts | Contrary Physical Hypothesis (FAIL) | UNDEFINED Clause |
| :---: | :---: | :--- | :--- | :--- |
| **C1** | **54%** | **Q-Branch Short-Period Depletion:** In 100-pc WDs ($G<18$, $c\in[-0.15,0.65]$), DR4 `nss_two_body_orbit` ($P < 1826.25\,$d) rate on `Q_branch` ($N=272$) vs `Normal_CO` ($N=3,772$) satisfies $f_Q / f_{\mathrm{CO}} \le 0.50$. *(Expected counts at 1.5% CO rate: ~57 CO vs ~4 Q under null $H_0$, vs 0–2 Q under $H_1$; scorer reports Fisher $p$. Caveat: unresolved luminous companions also lift stars upward out of `Q_branch`, so C1 tests the combined merger + projection signature, while dark/cool companions stay in-box.)* | Single-star $^{22}\text{Ne}$ distillation stalls WDs that keep dark/cool close companions at normal rates ($f_Q / f_{\mathrm{CO}} > 0.50$). | $<15$ Normal CO orbits ($P<1826.25\,$d) or $<80\%$ Q-branch DR4 cross-match. |
| **C2** | **54%** | **Magnitude-Matched Q-Branch Triple-Merger Test:** Strictly matched to **$G \in [16.5, 18.2]$**, combined `nss_acceleration_astro` OR `nss_resolved_pair` rate for high-$v_\perp$ ($>50\,$km/s) Q-branch WDs ($N=67$) vs `UM_Hot_preQ` ($N=172$) satisfies $f_{Q,\mathrm{hi}} / f_{\mathrm{UM,hot}} < 1.50$. *(Expected at 5% pre-Q rate: ~9 pre-Q vs ~3–4 Q under $H_0$, vs $\ge 6$ Q under triple-merger $H_{\rm alt}$.)* | Kozai-Lidov triple-driven mergers leave wide tertiaries ($3\text{--}100\,$AU) around old Q-branch stars ($f_{Q,\mathrm{hi}} / f_{\mathrm{UM,hot}} \ge 1.50$). | $<5$ long-period detections in pre-Q WDs ($G\in[16.5,18.2]$) or $<20$ matched high-$v_\perp$ Q-branch WDs. |
| **C3** | **55%** | **Breaking the L1 Wall on Well-Constrained Orbits:** Among 100-pc DR4 astrometric orbits with **`significance >= 10` AND `eccentricity_error < 0.10`** (guarding against upward partial-cycle $e$-bias!), orbits at **$P \in [1100, 1800]\,$d** ($>1.1$ cycles in 66 months) have median $e_{\mathrm{med,long}} \ge 0.22$ AND $e_{\mathrm{med,long}} - e_{\mathrm{med,short}} \ge +0.12$ vs $P < 1000\,$d. | Tidal/wind-RLOF circularization persists out to $P \sim 1,800\,$d once partial-cycle high-$e$ fits are excluded ($e_{\mathrm{med,long}} < 0.22$ or $\Delta e < 0.12$). | $<15$ well-constrained orbits in $P \in [1100, 1800]\,$d OR $<15$ in $P < 1000\,$d. |
| **C4** | **58%** | **Whitened Beamformer Beats Simple Baselines:** On $N=6,401$ non-NSS DR3 100-pc WDs ($G<18$, DR2 bridge), `mf_bf_score` reaches Precision@100 $\ge 0.45$ on new DR4 orbits + accels, beats `b0` (RUWE-only) by $\ge +0.03$ and `b1` (CMD-only) by $\ge +0.05$ in P@100, AND beats both in PR-AUC. | DR3 `ruwe` (`b0`) already saturates clean-sample ranking (DR2$\to$3 bridge adds mostly noise), or faint low-RUWE binaries let `b1` win. | **$<60$** new DR4 NSS detections in the $6,401$-star pool (ensuring P@100 $\ge 0.45$ is always feasible) or $<90\%$ DR4 match. |
| **C5** | **56%** | **Internal DR4 Hot-Swap Parallax-Jump CMD Shift:** Among 100-pc WDs where DR4 hot-swaps single-star `all_source_astrometry` for orbital astrometry (`gaia_source.astrometry_origin == 'nss_two_body_orbit'`) with positive parallax in both tables, the fraction with $|5\log_{10}(\varpi_{\mathrm{gs}}/\varpi_{\mathrm{agis}})| > 0.10\,$mag lies in $[0.25, 0.55]$. | 66 months averages out orbital parallax bias ($<0.25$), OR near-1-yr orbital degeneracy pushes $>0.55$ beyond $0.10\,$mag. | $<20$ matched 100-pc WDs with `astrometry_origin == 'nss_two_body_orbit'` and positive AGIS parallax. |
| **C6** | **50%** | **B-Branch Desert in Photometrically Unblended Pairs:** In $c \in [0.05, 0.55]$ ($G<18$), `B_branch_DBDC` ($N=877$) vs `A_branch_DA` ($N=1,212$) total binary rate (orbits + accels + `nss_resolved_pair` with `separation > 300` mas) satisfies $f_B / f_A \le 0.55$, AND in unblended `nss_resolved_pair` alone $f_{B,\mathrm{res}} / f_{A,\mathrm{res}} \le 0.70$. *(Expected at 1.5% resolved rate: ~18 A-branch vs ~13 B under null, vs $\le 9$ B under $H_1$.)* | The DR3 B-branch deficit was purely CMD projection from blended companions; unblended $>300\,$mas pairs show no DB/DC deficit. | $<10$ A-branch unblended resolved pairs (`>300` mas) OR $<15$ total A-branch binaries. |
| **C7** | **48%** | **Butterfly Cluster (M6) Deblending & Cluster-WD NSS Unlock:** (A) Between **4 and 12** of 39 frozen M6 targets pass clean DR4 membership ($\varpi/\sigma_\varpi > 4$, $|\varpi - 2.178| < \max(0.45, 2.5\sigma_\varpi)$, **$\Delta\mu < 2.5\,$mas/yr**, $|C^*_{\mathrm{DR4}}|<0.25$ or `astrometry_origin` in `crowded_field_source`/`gaia_source_environment`), AND (B) **$\ge 3$** of 34 benchmark cluster WDs gain a DR4 orbit, accel, or resolved-pair detection. *(Conjunction of two ~70% events $\to$ 48% confidence.)* | M6 Bulge crowding leaves $<4$ clean WDs (or $>12$ interlopers), OR cluster dynamical kicks leave $\le 2/34$ benchmark WDs in DR4 NSS. | $<50\%$ DR4 match for the 39 M6 targets OR $<80\%$ match for the 34 benchmark cluster WDs. |

### Unsealed Pipeline Sanity Checks (>85% Expected — Excluded from Sealed Claims)
- **S1 (Unsealed):** Total DR4 `nss_two_body_orbit` + `nss_acceleration_astro` detections inside our 13,274 clean 100-pc WDs jump from **31** in DR3 to **$\ge 150$** in DR4.
- **S2 (Unsealed):** Overluminous 100-pc WDs maintain $\ge 5\times$ higher DR4 orbit rate than Normal CO WDs, AND `spurious_signal.astro_scanangle_sig35` correlates positively (Spearman $\rho > 0.20$) with DR3 `beam_kinoform`.

### Pre-Registered Schema-Only Amendment Protocol
`score_dr4.py` fails loudly (`ValueError`) if final Gaia DR4 tables rename a column, change `angular_distance`/`separation` units, or introduce an unlisted `solution_type` or `astrometry_origin` token. If—and only if—such a schema error occurs on release day, a schema-mapping patch may be published as a new SCI bundle citing this bundle, without changing any numeric claim threshold, sample membership, or score column.

---

## 4. Boyden Tiling Tree, Kill Table & Follow-Up Doors

We tiled the problem across three non-overlapping axes: **(1) Internal physics** (single-star $^{22}\text{Ne}$ distillation vs binary merger vs L1 RLOF vs atmospheric mixing), **(2) Spatial scale** (unresolved $<100\,$mas orbits vs $100\text{--}300\,$mas scan-angle blends vs $>300\,$mas resolved pairs vs $12\,$pc cluster Jacobi tidal shells), and **(3) Signal channel** (single-release RUWE vs DR2$\to$DR3$\to$DR4 bridge vs covariance-whitened beamforming).

| Killed Candidate Leaf | One-Line Reason for Kill |
| :--- | :--- |
| Predict total 100-pc WD NSS count exceeds DR3's 31 | $>95\%$ obvious from 66-month baseline; demoted to unsealed sanity check S1. |
| Predict raw `AEN_sig > 2` excess on hot blue ultramassive WDs | Killed by color-matched control: Normal CO blue WDs show 21.9% vs 24.6% for UM Hot (chromatic calibration artifact). |
| Search M67 ($d=880\,$pc, 4 Gyr) cooling WDs in DR4 astrometry | Killed by flux limit: M67 WDs sit at $G > 21$, below Gaia astrometric completeness. |
| Query `gaiadr4.cluster_members` for Butterfly Cluster WDs | Killed by DR4 data-model audit (`CU9-L Draft`): no `cluster_members` table exists in core DR4 TAP. |
| Test individual M6 WD L1 vs L2 parallax depth ($0.12\,$mas) | Killed by SNR check: DR3/DR4 parallax errors at $G=19\text{--}20$ ($0.16\text{--}0.50\,$mas) exceed the $0.12\,$mas dipole. |

### Four Follow-Up Doors Opened After Gaia DR4
1. **Dynamical WD Mass-Radius Relation:** Pairing `nss_resolved_pair.total_mass_from_separation_au` and `nss_masses` (`m1_ref='WD'`) with DR4 XP spectra tests degenerate equations of state directly.
2. **Type Ia Supernova Progenitor Rate Calibration:** Pinning down the eccentricity transition beyond $P = 1,100\,$d (C3) separates common-envelope evolution from stable L1/wind-RLOF channels.
3. **Crowded-Plane Cluster IFMR:** Confirming M6 core deblending (`crowded_field_source`) and escaped WDs (C7) unlocks young Galactic-plane clusters across $400\text{--}900\,$pc.
4. **Epoch-Astrometry Q-Branch Triple Search:** Re-analyzing DR4 `epoch_astrometry` DataLink time series on our 464 Q-branch WDs pushes tertiary sensitivity down to brown-dwarf masses.

---

## 5. Origins of the Method

This pre-registration adapts tools across neighboring fields. Separating Gaia's 1D scan-angle harmonic (`ipd_gof_harmonic_amplitude`, `spurious_signal`) from true orbital motion echoes the off-axis phase-fringe separation of Riga-born physicist Juris Upatnieks's holography, while the covariance-whitened matched filter (`MF-BF`) applies Wiener/MVDR array interference cancellation and SVD subspace projection. The astrophysical targets connect buoyant $^{22}\text{Ne}$ crystal microbubbles in cooling white dwarfs, inner Lagrangian L1 mass transfer, and escaping cooling white dwarfs near the Galactic L1/L2 Jacobi boundary of the Butterfly Cluster (M6), drawing on the Baltic Struve/Baldone double-star and post-AGB white-dwarf heritage and Tel Aviv's (Zucker & Mazeh) Gaia binary program. Freezing every claim, baseline, and verification test before data release follows the classical discipline of pre-witnessed astronomical calculation exemplified by Maimonides' *Kiddush HaChodesh* and Gersonides' empirical celestial tables.

---

## 6. Frozen Artifacts, SHA-256 Checksums & Reproduction

| File | SHA-256 |
| :--- | :--- |
| `files/predictions_wd_100pc.csv.gz` | `bf7fe4ac9f48a89c76b346b44fa7a6563c9a8e67a917f38e71fbab35285d368c` |
| `files/predictions_clusters_m6.csv` | `b4e30a31e8a690a80bc614efc6ce1c35c0d6c81170ae7e9817c70410c5a38441` |
| `files/code/build_predictions.py` | `39f2458d57111029dbae1057bc5f1ba72e4d465d5cee6839e656e8630cf2ffd3` |
| `files/code/fetch_dr4.py` | `19724bb330f4e6641fbc20f3ae7f81eac927f53c6773b5d5681165a38da37ea4` |
| `files/code/score_dr4.py` | `bc3af2e866f7a71b00a27d39af181c5a6c145b551950e40096fd04d68ad44d2c` |
| `files/code/test_score_dr4.py` | `eb77ce942f760816a80a112032849bcd24eb217325b9f51397689440f842d677` |
| `files/figures/fig1_wd_cmd_cooling_butterfly.png` | `f2764ff3db75010e5a7a97f99f52fd899634fddd337924256c22ff68f058a34d` |
| `files/figures/fig2_svd_beamformer_bridge.png` | `8c6de6e7699f2a14f240ded8983ccc5c0ee85ce8389c1a6793e1d697ebdadf80` |
| `files/figures/fig3_l1_wall_dr4_predictions.png` | `5864e4310a3e25ba74dc5d1bb3cec91678f8b748ceb38b64e643533ea1471947` |

### Step-by-Step Verification Upon Gaia DR4 Release
```bash
# 1. Verify all 19 self-contained offline unit tests
pytest -v files/code/test_score_dr4.py

# 2. Fetch Gaia DR4 core TAP tables (supports --tap mirror URL & --skip-existing)
python files/code/fetch_dr4.py --tap https://gea.esac.esa.int/tap-server/tap/sync --out-dir dr4_cache --skip-existing

# 3. Score all 7 sealed claims, 2 baselines, and 2 sanity checks
python files/code/score_dr4.py \
  --pred-wd files/predictions_wd_100pc.csv.gz \
  --pred-clusters files/predictions_clusters_m6.csv \
  --dr4-dir dr4_cache \
  --out-json dr4_scores.json
```
