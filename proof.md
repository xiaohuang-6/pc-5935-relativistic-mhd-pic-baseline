# Deep Audit, Patched Solver, and Closure Baseline for PC-005935

## 1. Honesty & Scope Assessment

**Problem PC-005935** asks to *"develop and validate a two-way numerical coupling between a global relativistic magnetohydrodynamic (MHD) plasma and an embedded region evolved by a fully kinetic particle-in-cell (PIC) method"*, specify kinetic-to-fluid moment reduction and fluid-to-kinetic incoming boundary conditions, and test conservation and interface errors under refinement in a relativistic reconnection benchmark.

The archived code `data/solve.cpp.gz` (`md5 = 09cf10e29988011193c770e57b33f8a9`, 10,803 B; shared byte-identically with `fam03` siblings `#7317`/`PC-8963`, `#7336`/`PC-755`, `#7345`/`PC-4227`, `#7366`/`PC-3172`, and `#7368`/`PC-4850`):

- **Contains NO MHD solver, NO two-way coupling, NO fluid-kinetic interface, and NO open/incoming kinetic boundary condition.** It is a standalone periodic 2D (`nz = 1`) spectral-Maxwell relativistic PIC simulation.
- **Operates in a non-relativistic-ion, mildly/trans-relativistic-electron regime, not a Poynting-dominated ($\sigma_i \gg 1$) relativistic reconnection regime:**
  - `case 0..3`: $B_0 = 0.15$, $\sigma_i = B_0^2 = 0.0225$, $\sigma_e = (m_i/m_e) B_0^2 = 0.5625$, $\sigma_{\mathrm{tot}} = 0.02163$, $\omega_{pe}/\Omega_{ce} = 1.333$, $T_{e,\mathrm{sh}}/m_e c^2 = 0.0516$.
  - `case 4..7`: $B_0 = 0.30$, $\sigma_i = 0.0900$, $\sigma_e = 2.250$, $\sigma_{\mathrm{tot}} = 0.08654$, $\omega_{pe}/\Omega_{ce} = 0.667$, $T_{e,\mathrm{sh}}/m_e c^2 = 0.2063$.
- **Covers a small domain and short duration:** $L_x \times L_y = 10 \times 5\,d_i$, $m_i/m_e = 25$, $\beta = 0.10$, $T_i/T_e = 1$, guide field $B_g = 0$, evolved to $t_{\mathrm{end}} = L_x / B_0 = 66.67\,\omega_{pi}^{-1}$ ($B_0 = 0.15$) or $33.33\,\omega_{pi}^{-1}$ ($B_0 = 0.30$). Since $c = \epsilon_0 = \mu_0 = m_i = q_i = n_{\mathrm{up}} = 1$ gives $\omega_{pi} = 1$, $d_i = 1$, and $\Omega_{ci} = q_i B_0 / m_i = B_0$, **both end times equal $10\,\Omega_{ci}^{-1}$** (10 inverse ion cyclotron times, roughly one nominal Alfvén transit time $L_x / v_A$ with $v_A = B_0$).
- **Does not reach developed reconnection:** net reconnected flux grows by only `0.019–0.032 B0 d_i` in the archive (average rate `0.0019–0.0032 vA B0`, vs $\sim 0.1\,v_A B_0$ for fast reconnection), `0.021 B0 d_i` in `b030_all_ppc128`, and `0.088 B0 d_i` (rate `0.0088 vA B0`) in `b030_ly16_all`, with `59.1%–94.5%` of archive magnetic energy loss $-\Delta E_b$ occurring before `flux_range` first stays above its initial value (Section 2.3). Consequently, the $L_y = 5$ energy ratios and end-state closure residuals mainly measure **relaxation of the initial state** rather than developed reconnection.

Accordingly, **full PC-005935 remains open**. This submission reports a **partial result**: a complete forensic audit of the 512-run kinetic archive, exact repairs of its initialization and diagnostic bugs, and a 35-run controlled baseline (28 initial runs plus 7 revision-1 ablation and noise-floor controls) quantifying conservation errors, refinement scaling, and zone-split MHD-PIC closure residuals (ideal-MHD Ohm's law, electron non-ideal field, quasi-neutrality, and Swisdak agyrotropy) relative to PIC shot-noise floors.

---

## 2. Archive Audit (`results_0..3.json.gz`, 512/512 Complete)

All four shards completed cleanly: 4 tasks × 128 runs = **512 complete runs**, `failed = 0`, 33 snapshots per run (**16,896 snapshots** total). Cases `0..3` ($B_0 = 0.15$) and `4..7` ($B_0 = 0.30$) refine the same physical domain $10 \times 5\,d_i$ across $n_x \times n_y \in \{64\times 32,\, 128\times 64,\, 192\times 96,\, 256\times 128\}$ at fixed CFL $c\Delta t/\Delta x = 0.21$, with 32 realizations at `ppc = 16` and 32 at `ppc = 32` per case.

### 2.1 Resolution & Debye/Gyroscale Table

Units: $c = \epsilon_0 = \mu_0 = m_i = q_i = n_{\mathrm{up}} = 1$, $d_e = 0.2\,d_i$, $\rho_{e,\mathrm{up}} = 0.03162\,d_i$, $\rho_{i,\mathrm{up}} = 0.15811\,d_i$.

| Case | $B_0$ | Grid | $\Delta x$ | $\Delta t$ | $\Delta x/\lambda_{De,\mathrm{up}}$ | $\Delta x/\lambda_{De,\mathrm{sh}}$ | $\Delta x/\rho_{e,\mathrm{up}}$ | $\omega_{pe,\mathrm{sh}}\Delta t$ | $\Omega_{ce}\Delta t$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.15 | 64×32 | 0.15625 | 0.03281 | 6.59 | 5.96 | 4.94 | 0.284 | 0.123 |
| 1 | 0.15 | 128×64 | 0.07813 | 0.01641 | 3.29 | 2.98 | 2.47 | 0.142 | 0.062 |
| 2 | 0.15 | 192×96 | 0.05208 | 0.01094 | 2.20 | 1.99 | 1.65 | 0.095 | 0.041 |
| 3 | 0.15 | 256×128 | 0.03906 | 0.00820 | 1.65 | 1.49 | 1.24 | 0.071 | 0.031 |
| 4 | 0.30 | 64×32 | 0.15625 | 0.03281 | 3.29 | 2.98 | 4.94 | 0.284 | 0.246 |
| 5 | 0.30 | 128×64 | 0.07813 | 0.01641 | 1.65 | 1.49 | 2.47 | 0.142 | 0.123 |
| 6 | 0.30 | 192×96 | 0.05208 | 0.01094 | 1.10 | 0.99 | 1.65 | 0.095 | 0.082 |
| 7 | 0.30 | 256×128 | 0.03906 | 0.00820 | 0.82 | 0.74 | 1.24 | 0.071 | 0.062 |

Only `case 6` (sheet) and `case 7` ($B_0 = 0.30$, $256\times 128$) resolve $\lambda_{De}$. The Gaussian filter $f(k) = e^{-\frac{1}{2}\Delta x^2 k^2}$ suppresses aliasing relative to bare CIC (Langdon 1970), producing the steep $\Delta x^{2.2\text{--}3.1}$ self-heating reduction observed below.

### 2.2 Conservation Residuals & Scaling (Ensemble Means, 32 Realizations Each)

Across all 512 runs: $\max(\text{gauss}) = 3.496\times 10^{-18}$, $\max(\mathrm{div}\,B) = 2.258\times 10^{-17}$, $\max|E_{\mathrm{tot}} - (E_b + E_e + E_i + E_{e,p})| = 1.887\times 10^{-10}$, $\max|\Delta E_{\mathrm{tot}}/E_{\mathrm{tot},0}| = 6.462\times 10^{-3}$, and the single-run maximum momentum drift is $\max|\Delta P_z|/(E_{\mathrm{tot},0}/c) = 9.114\times 10^{-4}$ ($\max|\Delta\mathbf{P}|/(E_{\mathrm{tot},0}/c) = 9.258\times 10^{-4}$), both in `case 0, ppc=16, seed_pair=0` (`k=30, t=62.51 omega_pi^-1`).

| Case | $B_0$ | `ppc` | $\Delta E_{\mathrm{tot}}$ | $\Delta E_{\mathrm{tot}}/(-\Delta E_b)$ | $\max|\Delta E_{\mathrm{tot}}|$ | $\Delta E_e$ | $\overline{\max|\Delta P_y|}$ | $\overline{\max|\Delta P_z|}$ | $\Delta E_i/\Delta E_{e,p}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.15 | 16 | $+9.850\times 10^{-5}$ | 0.2997 | $9.850\times 10^{-5}$ | $5.263\times 10^{-5}$ | $6.811\times 10^{-6}$ | $1.039\times 10^{-5}$ | 1.115 |
| 0 | 0.15 | 32 | $+4.946\times 10^{-5}$ | 0.1530 | $4.946\times 10^{-5}$ | $2.669\times 10^{-5}$ | $4.876\times 10^{-6}$ | $6.638\times 10^{-6}$ | 1.155 |
| 1 | 0.15 | 16 | $+2.273\times 10^{-5}$ | 0.0687 | $2.274\times 10^{-5}$ | $2.649\times 10^{-5}$ | $1.495\times 10^{-6}$ | $1.745\times 10^{-6}$ | 1.417 |
| 1 | 0.15 | 32 | $+1.125\times 10^{-5}$ | 0.0352 | $1.126\times 10^{-5}$ | $1.346\times 10^{-5}$ | $1.041\times 10^{-6}$ | $1.231\times 10^{-6}$ | 1.352 |
| 2 | 0.15 | 16 | $+9.518\times 10^{-6}$ | 0.0289 | $9.518\times 10^{-6}$ | $1.872\times 10^{-5}$ | $6.587\times 10^{-7}$ | $7.521\times 10^{-7}$ | 1.418 |
| 2 | 0.15 | 32 | $+4.869\times 10^{-6}$ | 0.0151 | $4.869\times 10^{-6}$ | $9.518\times 10^{-6}$ | $4.261\times 10^{-7}$ | $4.617\times 10^{-7}$ | 1.352 |
| 3 | 0.15 | 16 | $+4.570\times 10^{-6}$ | 0.0138 | $4.572\times 10^{-6}$ | $1.452\times 10^{-5}$ | $3.485\times 10^{-7}$ | $3.845\times 10^{-7}$ | 1.396 |
| 3 | 0.15 | 32 | $+2.317\times 10^{-6}$ | 0.0071 | $2.328\times 10^{-6}$ | $7.350\times 10^{-6}$ | $2.134\times 10^{-7}$ | $2.536\times 10^{-7}$ | 1.342 |
| 4 | 0.30 | 16 | $+4.717\times 10^{-5}$ | 0.0305 | $4.818\times 10^{-5}$ | $1.871\times 10^{-4}$ | $2.115\times 10^{-5}$ | $2.673\times 10^{-5}$ | 2.022 |
| 4 | 0.30 | 32 | $+2.312\times 10^{-5}$ | 0.0147 | $2.444\times 10^{-5}$ | $9.419\times 10^{-5}$ | $1.428\times 10^{-5}$ | $1.763\times 10^{-5}$ | 1.664 |
| 5 | 0.30 | 16 | $+9.809\times 10^{-6}$ | 0.0060 | $1.014\times 10^{-5}$ | $1.087\times 10^{-4}$ | $5.079\times 10^{-6}$ | $5.382\times 10^{-6}$ | 1.786 |
| 5 | 0.30 | 32 | $+4.950\times 10^{-6}$ | 0.0030 | $5.304\times 10^{-6}$ | $5.562\times 10^{-5}$ | $3.415\times 10^{-6}$ | $4.086\times 10^{-6}$ | 1.630 |
| 6 | 0.30 | 16 | $+2.694\times 10^{-6}$ | 0.0017 | $3.518\times 10^{-6}$ | $7.312\times 10^{-5}$ | $2.180\times 10^{-6}$ | $2.323\times 10^{-6}$ | 1.689 |
| 6 | 0.30 | 32 | $+1.212\times 10^{-6}$ | 0.0007 | $2.964\times 10^{-6}$ | $3.808\times 10^{-5}$ | $1.523\times 10^{-6}$ | $1.603\times 10^{-6}$ | 1.594 |
| 7 | 0.30 | 16 | $+8.625\times 10^{-7}$ | 0.0005 | $2.235\times 10^{-6}$ | $5.449\times 10^{-5}$ | $1.166\times 10^{-6}$ | $1.289\times 10^{-6}$ | 1.622 |
| 7 | 0.30 | 32 | $+2.649\times 10^{-7}$ | 0.0002 | $2.212\times 10^{-6}$ | $2.937\times 10^{-5}$ | $7.961\times 10^{-7}$ | $9.017\times 10^{-7}$ | 1.571 |

Key archive scalings:
- **Secular self-heating $\Delta E_{\mathrm{tot}}$:** scales as $\mathrm{ppc}^{-1}$ (ratios `1.96–2.04` in cases `0..5`) and $\Delta x^{2.194}$ (`R^2 = 0.9987`, `ppc=16`) / $\Delta x^{2.183}$ (`R^2 = 0.9986`, `ppc=32`) at $B_0 = 0.15$; steeper ($\Delta x^{2.84\text{--}3.12}$) at $B_0 = 0.30$ where $\Delta x/\lambda_{De}$ crosses unity. At coarse `case 0, ppc=16`, **30.0% of $-\Delta E_b$ is spurious numerical self-heating**!
- **Momentum drift $\max|\Delta P|$:** scales as $\mathrm{ppc}^{-1/2}$ (ratios `1.32–1.63`) and $\Delta x^{2.07\text{--}2.25}$. The values in the table above are **32-seed means** of each run's peak drift: at `case 0, ppc=16`, the 32-seed mean is `6.186e-4 Etot0/c` (`6.2e-4`) in $\max_t|\Delta P_z|$ (`6.220e-4` in max component, `6.609e-4` in vector norm $|\Delta\mathbf{P}|$), while at `case 7, ppc=32`, the 32-seed mean is `1.390e-5 Etot0/c` (`1.4e-5`) in $\max_t|\Delta P_z|$ (`1.632e-5` vector norm). Across individual runs, the **true single-run maximum** reaches **`9.114e-4 Etot0/c`** (`9.1e-4` in $|\Delta P_z|$ / max component; **`9.258e-4 Etot0/c`** in vector norm) at `case 0, ppc=16, seed_pair=0`, and `2.203e-5 Etot0/c` (component; `2.270e-5` vector norm) at `case 7, ppc=32`.
- **Electrostatic field energy $E_e$:** scales as $\mathrm{ppc}^{-1}$ (`1.86–1.99`), proving it is dominated by thermal electrostatic fluctuation noise. At `case 4, ppc=16`, $\Delta E_e / (-\Delta E_b) = 0.121$, shifting $\Delta E_i/\Delta E_{e,p}$ from `1.571` (`case 7, ppc=32`) to `2.022`.
- **Hidden first-order $O(\Delta t)$ transient error floor:** at snapshot $k = 3$ ($t = 3.13$, during initial wave/reconnection onset at $B_0 = 0.30$), $\Delta E_{\mathrm{tot}}$ is **independent of `ppc`** and strictly proportional to $\Delta t \propto \Delta x$:
  - `case 5` ($n_x=128$, `ppc=32`): $-4.308\times 10^{-6}$
  - `case 6` ($n_x=192$, `ppc=32`): $-2.949\times 10^{-6}$ (`c5/c6 = 1.461`, exact $1.500$)
  - `case 7` ($n_x=256$, `ppc=32`): $-2.212\times 10^{-6}$ (`c6/c7 = 1.333`, exact $1.333$; `ppc16/32 = 0.9995`!)
  Terminal-time $\Delta E_{\mathrm{tot}}$ misses this dominant non-noise error at fine $\Delta x$ and high `ppc`.
- **Spectra:** purely quasi-thermal in both `case 3` and `case 7` (only 2–4 log-energy bins above $E_{\mathrm{th}} = \max(6T_s, B_0^2/2)$ with $n > 10^{-5}$; no power-law tail).

### 2.3 Reconnection Extent & Pre-Reconnection Relaxation (Stored `flux_range` Series)

In every archive run, $t_{\mathrm{end}}\Omega_{ci} = 10.00$ (`66.67` or `33.33` $\omega_{pi}^{-1}$). Measuring net reconnected flux $\Delta\psi = \text{flux\_range}(t_{\mathrm{end}}) - \text{flux\_range}(0)$ from the 32-seed mean `flux_range` series and defining the time-averaged rate $R_{\mathrm{rec}} = \Delta\psi / (B_0 v_A t_{\mathrm{end}})$ with $v_A = B_0$ (in parentheses using relativistic $v_{A,\mathrm{rel}} = B_0/\sqrt{1+B_0^2}$), **none of the archive or $L_y = 5$ runs reaches developed reconnection**:

| Case | $B_0$ | `ppc` | $\Delta\psi/(B_0 d_i)$ | Avg rate $R_{\mathrm{rec}}/(v_A B_0)$ | Peak dip / $(B_0 d_i)$ | Stay-above $k$ ($t\,\omega_{pi}^{-1}$) | Pre-stay $\Delta E_b / \Delta E_{b,\mathrm{tot}}$ | Per-run mean pre-stay |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.15 | 16 | $+0.02986$ | 0.00299 (0.00302) | $-0.01576$ | 10 (20.84) | **59.1%** | 74.9% (32/32) |
| 0 | 0.15 | 32 | $+0.02524$ | 0.00252 (0.00255) | $-0.01892$ | 12 (25.00) | **75.5%** | 80.3% (32/32) |
| 1 | 0.15 | 16 | $+0.02122$ | 0.00212 (0.00215) | $-0.01633$ | 18 (37.50) | **87.7%** | 88.5% (31/32) |
| 1 | 0.15 | 32 | $+0.01931$ | 0.00193 (0.00195) | $-0.01749$ | 18 (37.50) | **90.1%** | 92.9% (32/32) |
| 2 | 0.15 | 16 | $+0.02088$ | 0.00209 (0.00211) | $-0.01588$ | 18 (37.50) | **88.8%** | 89.2% (32/32) |
| 2 | 0.15 | 32 | $+0.01881$ | 0.00188 (0.00190) | $-0.01682$ | 18 (37.50) | **90.7%** | 91.1% (32/32) |
| 3 | 0.15 | 16 | $+0.02032$ | 0.00203 (0.00205) | $-0.01829$ | 19 (39.58) | **86.7%** | 89.9% (32/32) |
| 3 | 0.15 | 32 | $+0.02138$ | 0.00214 (0.00216) | $-0.01825$ | 19 (39.58) | **88.2%** | 89.6% (32/32) |
| 4 | 0.30 | 16 | $+0.03154$ | 0.00315 (0.00329) | $-0.02186$ | 12 (12.50) | **69.3%** | 84.1% (32/32) |
| 4 | 0.30 | 32 | $+0.02804$ | 0.00280 (0.00293) | $-0.02337$ | 17 (17.72) | **90.7%** | 85.2% (32/32) |
| 5 | 0.30 | 16 | $+0.02392$ | 0.00239 (0.00250) | $-0.01860$ | 18 (18.75) | **91.0%** | 87.8% (32/32) |
| 5 | 0.30 | 32 | $+0.02571$ | 0.00257 (0.00268) | $-0.02087$ | 19 (19.79) | **89.3%** | 90.4% (32/32) |
| 6 | 0.30 | 16 | $+0.02533$ | 0.00253 (0.00264) | $-0.01967$ | 18 (18.75) | **94.5%** | 89.7% (32/32) |
| 6 | 0.30 | 32 | $+0.02465$ | 0.00247 (0.00257) | $-0.02034$ | 19 (19.80) | **93.2%** | 92.7% (32/32) |
| 7 | 0.30 | 16 | $+0.02212$ | 0.00221 (0.00231) | $-0.02147$ | 20 (20.84) | **88.8%** | 89.4% (32/32) |
| 7 | 0.30 | 32 | $+0.02259$ | 0.00226 (0.00236) | $-0.02151$ | 20 (20.84) | **89.3%** | 90.8% (32/32) |

Key control runs in `data/controls.json.gz` (all ending at $t_{\mathrm{end}} = 10.00\,\Omega_{ci}^{-1}$ except `b015_lx20_*` at $5.00\,\Omega_{ci}^{-1}$) show the same early-onset regime:
- `b030_all_ppc128`: $\Delta\psi = +0.02128\,B_0 d_i$, avg rate `0.00213 vA B0` (`0.00222` with $v_{A,\mathrm{rel}}$; peak snapshot rate `0.0215`), and **83.5%** of $-\Delta E_b$ occurs before `k=16` ($t = 16.67\,\omega_{pi}^{-1} = 5.00\,\Omega_{ci}^{-1}$).
- `b030_all_ppc32`: $\Delta\psi = +0.05755\,B_0 d_i$, avg rate `0.00575 vA B0` (`0.00601` with $v_{A,\mathrm{rel}}$; peak `0.0309`), no initial dip (`k=1`, `10.8%` pre-stay).
- `b030_ly16_all` ($L_y = 15.94$, `ppc=32`): $\Delta\psi = +0.08793\,B_0 d_i$, avg rate `0.00879 vA B0` (`0.00918` with $v_{A,\mathrm{rel}}$; peak `0.0487`), and **46.2%** of $-\Delta E_b$ occurs before `k=11` ($t = 11.45\,\omega_{pi}^{-1} = 3.44\,\Omega_{ci}^{-1}$).
- `b050_all_ppc32`: $\Delta\psi = +0.00592\,B_0 d_i$, avg rate `0.00059 vA B0` (`0.00066` with $v_{A,\mathrm{rel}}$), and **90.0%** of $-\Delta E_b$ occurs before `k=21` ($t = 13.12\,\omega_{pi}^{-1} = 6.56\,\Omega_{ci}^{-1}$).

All average rates (`0.0006–0.0088 vA B0`, and archive means `0.0019–0.0032 vA B0`) are more than an order of magnitude below canonical fast reconnection ($\sim 0.1\,v_A B_0$; peak snapshot-to-snapshot archive-mean rates are `0.0135–0.0297 vA B0`). In every archive ensemble mean, **59.1%–94.5%** of the total magnetic energy loss occurs before `flux_range` first stays above its initial value (one run in `case 1, ppc=16` never stays above its initial value). Therefore, **the $L_y = 5$ energy ratios ($\Delta E_i/\Delta E_{e,p}$, `ki/ke`, $\Delta E_{\mathrm{tot}}/(-\Delta E_b)$) and end-state closure residuals mainly measure relaxation of the initial state rather than developed reconnection.** No longer, substantially reconnecting run is included in this baseline bundle.

---

## 3. All Bugs Found, Root Causes, and Verified Fixes (`fam03` Checklist)

1. **Gaussian-`u` relativistic pressure & kinetic energy deficit (`fix_mj=1`)** — `solve.cpp` draws 4-velocity `u ~ N(0, T/m)` rather than Maxwell-Jüttner (Zenitani 2015). Because $\gamma = \sqrt{1+u^2}$ is sub-quadratic, at $B_0 = 0.30$ sheet electron temperature $\Theta_e = T_{e,\mathrm{sh}}/m_e c^2 = 0.20625$, unit tests give $P_{\mathrm{gauss}}/T = 0.7261$ (**27.4% pressure deficit**) and $E_{\mathrm{gauss}}/T = 1.256$ vs Maxwell-Jüttner $P_{\mathrm{MJ}}/T = 0.9971$ and $E_{\mathrm{MJ}}/T = 1.817$. At $\Theta = 0.05156$ ($B_0 = 0.15$), $P_{\mathrm{gauss}}/T = 0.8963$; at $\Theta = 1$, $P_{\mathrm{gauss}}/T = 0.4521$. In the full simulation, this creates a mid-sheet-to-lobe Harris pressure imbalance $\Delta_{\mathrm{HB}} = (P_{yy,\mathrm{sh}} - P_{yy,\mathrm{lb}})/(B_0^2/2) = -0.1465$ ($B_0=0.15$), $-0.2117$ ($B_0=0.30$), and $-0.2209$ ($B_0=0.50$). Replacing the draw with our exact 4-Gamma-mixture Maxwell-Jüttner sampler (acceptance $\ge 1/\sqrt{2} = 70.7\%$ for all $\Theta > 0$) eliminates the deficit (`+0.0234`, `+0.0138`, `+0.0015`). At $B_0 = 0.50$ (same seed `rep=1`, `dt=0.01640625`, `ppc=32`, `t_end=20`), applying **all five changes together** (`fix_mj, fix_jrel, fix_jpert, fix_e1, pert_mode`) lowers $-\Delta E_b$ by **72.2%** (`-5.858e-3` to `-1.630e-3`). Isolated reruns separate the two groups: `fix_mj` alone reduces the loss by **25.2%** (`-4.379e-3`), the loading fixes together (`fix_mj, fix_jrel`) reduce it by **37.3%** (`-3.674e-3`), and the perturbation changes alone (`fix_jpert, fix_e1, pert_mode`, which also lower the seed $B_{\mathrm{pert},x}$ from `0.184 B0` to `0.08 B0`) reduce it by **45.7%** (`-3.182e-3`). Thus the 72.2% reduction reflects **all five changes combined**, not the Gaussian-`u` pressure deficit alone.
2. **Missing Lorentz-boost Jacobian weight (`fix_jrel=1`)** — boosting equally weighted rest-frame draws $u_z = \Gamma(u'_z + v_d \gamma')$ omits the Jacobian $d^3u/d^3u' = \gamma/\gamma' = \Gamma(1 + v_d u'_z/\gamma')$, diluting the lab current to $\langle v_z \rangle = v_d (1 - \langle v_z'^2 \rangle)$ (unit test at $\Theta = 0.20625, v_d = 0.2$: `vz_nojac = 0.17353`, `-13.2%` deficit). Multiplying each member of the symmetric opposite pair by $1 + v_d (u'_z/\gamma')$ preserves exact $\rho = 0$, exact $n$, and exact $\langle v_z \rangle = v_d = 0.200000000000$. In full runs, `jz_proj = <J_z·curl B_z>/||curl B_z||^2` rises from `0.9434 -> 1.0024` ($B_0 = 0.30$) and `0.9061` ($B_0 = 0.50$) -> `1.0334` (the residual $+3.3\%$ at `dx = 0.15625` matches the inverse Gaussian filter + central-diff factor `e^{0.5 dx^2 k^2}/sinc(k dx)` on the analytical `J_z,pert` mode, shrinking to `1.0089` at `nx = 128`).
3. **Missing perturbation current $J_{z,\mathrm{pert}} = (\nabla\times\mathbf{B}_{\mathrm{pert}})_z$ (`fix_jpert=1`)** — omitting $J_{z,\mathrm{pert}}$ launches large-amplitude oscillations that dip `flux_range` before reconnection (`-0.00314` at $B_0=0.15$, `-0.00836` at $B_0=0.30$, `-0.01832` at $B_0=0.50$). Initializing $J_{z,\mathrm{pert}}$ in electron drift drops `jzErr0` from `0.2332 -> 0.1622` and **reduces** the initial flux dip rather than universally eliminating it: at $B_0 = 0.30$, the single-seed `ppc=16` (`rep=0`, also `dt2`/`dt4`) and `ppc=32` (`rep=1`) runs reach `+0.00000`, whereas the higher-`ppc` runs still dip by **`-0.00303`** (`ppc=64, rep=2`) and **`-0.00316`** (`ppc=128, rep=3`), the refined run `b030_nx128_all` dips by `-0.00077`, the separated runs dip by `-0.00270` (`Ly=10`) and `-0.00161` (`Ly=15.94`), and the fully fixed $B_0 = 0.50$ run still dips by **`-0.00891`** (vs `-0.01832` originally).
4. **Accidental 2D $e = 1.15$ boost (`fix_e1=1`)** — `e = 1 + 0.15*cos(z)` evaluates to `1.15` at `z = 0` (`nz = 1`). Fixed to `1.0` in 2D.
5. **Aspect-ratio blowup `pert*(k_y/k_x)` (`pert_mode=1`)** — at $L_x = 10, L_y = 5$, $k_y/k_x = 2$ (already $B_{\mathrm{pert},x} = 0.184 B_0$ with `e=1.15`); at $L_x = 20, L_y = 5$, $k_y/k_x = 4$ gives `0.368 B0`, yielding `jzErr0 = 0.3234`, `fr_min = -0.00503`, and negative net `dflux = -0.00141`. Holding $B_{\mathrm{pert},x} = \mathrm{pert}\,B_0$ removes the dip in the single-seed `ppc=16` run `b015_lx20_all` (`fr_min = +0.00000`, `dflux = +0.00187`); multi-seed/higher-`ppc` verification at $L_x = 20$ was not run.
6. **Severe $L_y = 5$ double-sheet overlap** — with $\delta = 0.65$ and $L_y = 5$, $1/(k_y\delta) = 1.224$, so analytically at the mid-lobe ($y = 0$): $B_x/B_0 = \tanh(1.224) = 0.8409$, $a_{\mathrm{lobe}} = 0.2929$, $n_{\mathrm{lobe}} = 1.5857$, $P_B/P_{B,0} = 0.7071$, and **$\beta_{e,\mathrm{lobe}} = 0.2778$ (5.56× the nominal $0.05$!)** — worse than `PC-3172`'s $L_y = 8$. Expanding to $L_y = 10$ gives `beta_e_lb = 0.0640` ($P_{m,\mathrm{lb}}/P_{B,0} = 0.9730$); $L_y = 15.94$ recovers true **`beta_e_lb = 0.0514`** ($P_{m,\mathrm{lb}}/P_{B,0} = 1.0015$).
7. **Diagnostic & time-centering bugs:**
   - **Paired opposite-thermal `bulk(0 -> 1)` jump:** placing `+thermal` and `-thermal` at identical `r` cancels shot noise at $t = 0$, causing `bulk_e` to jump **5.5×** (`2.77e-5 -> 1.52e-4`) between $t = 0$ and $t = 2.08$. Unpairing (`b015_unpair`) starts `bulk_e` at `8.59e-5`, and uniform controls confirm pure $1/\mathrm{ppc}$ Jensen bias (`2.97e-5 -> 1.50e-5`, ratio `1.98`).
   - **Pre-rotation $v_-$ Boris work bias vs exact midpoint identity:** our exact midpoint $\mathbf{v}_{\mathrm{eff}} = \frac{1}{2}\big(\frac{\mathbf{u}_0+\mathbf{u}_-}{\gamma_0+\gamma_-} + \frac{\mathbf{u}_++\mathbf{u}_1}{\gamma_++\gamma_1}\big)$ closes `w_ex - dE` and `(w_par+w_perp) - dE` to **`<= 3.094e-20`** across all 35 runs (unit test: `2.71e-18` vs pre-rotation `6.55e-6`).
   - **Parseval vs filtered field energy:** `solve.cpp` reports Parseval energy of *unfiltered* `(ek, bk)` while particles feel Gaussian-filtered `(E, B)`. At $n_x = 64, B_0 = 0.30$, `Eb0_k - Eb0_g = +7.836e-4` (**4.0%** of `Eb0`), and `max|dEtot_g| = 2.17e-4` (5× larger than Parseval `4.35e-5`).
   - **First-order $O(\Delta t)$ stagger:** $\Delta t$-halving at $B_0 = 0.30, k = 3$ yields $\Delta E_{\mathrm{tot}} = -1.607\times 10^{-6}, +8.464\times 10^{-7}, +2.112\times 10^{-6}$, giving Richardson ratio **`2.938`** (exact first-order $O(\Delta t)$ = `3.000`).
   - **NGP `tail_frame` inflation, aliased `JdotE`, and `jet_max` noise:** NGP cell velocity inflates `tail_e` relative to CIC (`1.66e-3` vs `1.53e-3` in `b030_all_ppc32`; up to 70% in `b030_orig`), 33-snapshot trapezoidal `JdotE` aliases $\omega_{pe}\Delta t_{\mathrm{snap}} > \pi$ (even flipping sign), and `jet_max` scales as `ppc^{-1/2}`.

---

## 4. 35-Run Controlled Verification & MHD-PIC Closure Benchmark (`data/controls.json.gz`)

All unit tests in `solve_fixed --mode unit` pass (`UNIT_BORIS` ratios `3.9937, 3.9984`, `max_dg = 2.12e-16`; `UNIT_EXB_OK` `0.05004` vs `0.05`; `UNIT_WORK` `2.71e-18` vs `6.55e-6`; `UNIT_MAXWELL` `1.08e-14`; `UNIT_MJ` $P_{\mathrm{MJ}}/T = 0.9964, 0.9971, 1.0019$; `UNIT_AGYRO` exact `0.19245008973`; `UNIT_JREL` `0.200000000000`). Compatibility run `compat_c0_orig` matches archive `results_0` case 0 rep 0 to `0.000e+00` at $t = 0$ and `1.30e-10` ($E_b$) / `2.00e-10` ($E_{\mathrm{tot}}$) at $t = 66.675\,\omega_{pi}^{-1}$ ($10.00\,\Omega_{ci}^{-1}$).

### 4.1 Key Ablation & Separation Results

| Run | $\Delta_{\mathrm{HB},0}$ | `jz_proj0` | $\Delta E_b$ | $\Delta\psi_{\mathrm{min}}$ | $\beta_{e,\mathrm{lb}}$ | `ki/ke` |
|---|---:|---:|---:|---:|---:|---:|
| `compat_c0_orig` ($B_0=0.15$) | $-0.1465$ | 0.9805 | $-3.223\times 10^{-4}$ | $-0.00314$ | 0.278 | 1.046 |
| `b015_all_fixes` ($B_0=0.15$) | $+0.0397$ | 1.0332 | $-1.417\times 10^{-4}$ | $-0.00057$ | 0.284 | 1.005 |
| `b030_orig` ($B_0=0.30$) | $-0.2117$ | 0.9434 | $-1.490\times 10^{-3}$ | $-0.00836$ | 0.220 | 2.153 |
| `b030_mj_jrel` ($B_0=0.30$) | $+0.0138$ | 1.0024 | $-1.146\times 10^{-3}$ | $-0.00642$ | 0.284 | 2.802 |
| `b030_all_ppc128` ($B_0=0.30$) | $+0.0217$ | 1.0331 | $-4.949\times 10^{-4}$ | $-0.00316$ | 0.284 | 1.289 |
| `b030_ly10_all` ($L_y=10$) | $-0.0268$ | 1.0246 | $-8.523\times 10^{-4}$ | $-0.00270$ | 0.0640 | 1.509 |
| `b030_ly16_all` ($L_y=15.94$) | $-0.0155$ | 1.0243 | $-1.238\times 10^{-3}$ | $-0.00161$ | 0.0514 | 1.377 |
| `b050_orig_ppc32` ($B_0=0.50$, all 0) | $-0.2209$ | 0.9061 | $-5.858\times 10^{-3}$ | $-0.01832$ | 0.178 | 1.864 |
| `b050_mj_only` ($B_0=0.50$, `fix_mj=1`) | $-0.0131$ | 0.8808 | $-4.379\times 10^{-3}$ | $-0.02647$ | 0.279 | 1.467 |
| `b050_mj_jrel` ($B_0=0.50$, `fix_mj,jrel`) | $-0.0148$ | 1.0035 | $-3.674\times 10^{-3}$ | $-0.02598$ | 0.279 | 1.591 |
| `b050_pert_only` ($B_0=0.50$, `jpert,e1,pert`) | $-0.2046$ | 0.9327 | $-3.182\times 10^{-3}$ | $-0.00618$ | 0.181 | 1.785 |
| `b050_all_ppc32` ($B_0=0.50$, all 1) | $+0.0015$ | 1.0334 | $-1.630\times 10^{-3}$ | $-0.00891$ | 0.284 | 2.336 |
| `b015_lx20_orig` ($L_x=20$) | $-0.1410$ | 0.9300 | $-4.046\times 10^{-4}$ | $-0.00503$ | 0.254 | 1.941 |
| `b015_lx20_all` ($L_x=20$) | $+0.0015$ | 1.0333 | $-5.512\times 10^{-5}$ | $+0.00000$ | 0.265 | 1.966 |

Note `ki/ke` sensitivity and relaxation regime: after removing the artificial sheet collapse and wave launch in $B_0 = 0.30$, `ki/ke` swings wildly at low `ppc` (`-1.69` at `ppc=16`, `+5.50` at `ppc=32`) before settling at `1.47` (`ppc=64`) and `1.29` (`ppc=128`), confirming that $O(1/\mathrm{ppc})$ noise dominates weak-flux energy partitioning. Because these $L_y = 5$ runs reach only $\Delta\psi = 0.006\text{--}0.058\,B_0 d_i$ over $10\,\Omega_{ci}^{-1}$ (with `83.5%` of $-\Delta E_b$ before sustained flux growth in `b030_all_ppc128` and `90.0%` in `b050_all_ppc32`; Section 2.3), the $L_y = 5$ energy ratios mainly measure **relaxation of the initial state** rather than developed reconnection.

### 4.2 Zone-Split Relativistic MHD-PIC Closure Diagnostics ($t = 0$ and $t = t_{\mathrm{end}}$; sheet / patch-interface / lobe)

We compute ideal-MHD Ohm's law residual $R_{\mathrm{id}} = \|\mathbf{E} + \mathbf{v}_f \times \mathbf{B}\|/(v_A B_0)$, electron non-ideal residual $R_{\mathrm{el}} = \|\mathbf{E} + \mathbf{v}_e \times \mathbf{B}\|/(v_A B_0)$, quasi-neutrality residual $|\rho|/n_i$, and Lorentz-boosted rest-frame Swisdak (2016) agyrotropy $\sqrt{Q_{e,i}}$ across three zones: sheet ($d_y \le 0.5\delta$), candidate embedded-PIC patch interface ($d_y \approx y_{\mathrm{iface}}$), and mid-lobe ($d_y \ge 0.85 L_y/4$). Because `solve_fixed.cpp` uses the mass-weighted velocity $\mathbf{v}_f$ and initializes $\mathbf{E} = 0$, $R_{\mathrm{id}}(t=0)$ is already nonzero whenever the Harris equilibrium carries ion diamagnetic drift ($m_i/m_e = 25$), so **initial values at $t=0$ must be reported alongside $t = t_{\mathrm{end}}$**, and only the growth beyond $t=0$ is emergent.

Additionally, the nominal `uniform=1, beta=0.10` runs are colder than the overlapped $L_y = 5$ mid-lobe, whose analytic species temperature is $T_{s,\mathrm{lb}} = [(\beta + a_{\mathrm{lb}})/n_{\mathrm{lb}}](B_0^2/4) = 0.247753\,(B_0^2/4)$ (note that `uniform=1` holds $n=1$ and $B=B_0$, whereas the actual $L_y = 5$ lobe has $n_{\mathrm{lb}} = 1.586$, $B_{\mathrm{lb}} = 0.841 B_0$, and $\beta_{e,\mathrm{lb}} = 0.278$). We therefore include both nominal `beta=0.10` and lobe-temperature `beta=0.247753` uniform runs at `ppc = 32, 64, 128`.

| Run ($t = t_{\mathrm{end}}$, unless marked) | $R_{\mathrm{id}}$ (sh/if/lb) | $R_{\mathrm{el}}$ (sh/if/lb) | $|\rho|/n_i$ (sh/if/lb) | $\sqrt{Q_e}$ (sh/if/lb) | $\sqrt{Q_i}$ (sh/if/lb) |
|---|---|---|---|---|---|
| `b030_unif_ppc32` (`beta=0.10` floor) | 0.043/0.042/0.044 | 0.129/0.129/0.131 | 0.139/0.149/0.140 | 0.121/0.129/0.128 | 0.128/0.131/0.129 |
| `b030_unif_ppc64` (`beta=0.10` floor) | 0.030/0.032/0.030 | 0.089/0.091/0.093 | 0.098/0.094/0.094 | 0.086/0.089/0.087 | 0.090/0.092/0.090 |
| `unif_b010_ppc128` (`beta=0.10` floor) | 0.022/0.021/0.021 | 0.064/0.060/0.061 | 0.069/0.071/0.066 | 0.064/0.064/0.063 | 0.064/0.064/0.065 |
| `unif_b0248_ppc32` (lobe-$T$ floor) | 0.073/0.071/0.074 | 0.194/0.203/0.210 | 0.154/0.156/0.152 | 0.118/0.121/0.124 | 0.127/0.123/0.128 |
| `unif_b0248_ppc64` (lobe-$T$ floor) | 0.054/0.052/0.052 | 0.142/0.140/0.143 | 0.096/0.100/0.100 | 0.089/0.086/0.086 | 0.092/0.093/0.092 |
| `unif_b0248_ppc128` (lobe-$T$ floor) | **0.035/0.038/0.037** | **0.101/0.099/0.103** | **0.074/0.072/0.075** | **0.060/0.060/0.060** | **0.063/0.064/0.064** |
| `b030_all_ppc16` | 0.171/0.154/0.148 | 0.189/0.278/0.279 | 0.200/0.228/0.227 | 0.171/0.182/0.176 | 0.177/0.224/0.229 |
| `b030_all_ppc32` | 0.139/0.123/0.114 | 0.146/0.207/0.192 | 0.140/0.150/0.153 | 0.119/0.124/0.129 | 0.130/0.173/0.169 |
| `b030_all_ppc64` | 0.102/0.091/0.078 | 0.110/0.150/0.141 | 0.101/0.109/0.105 | 0.083/0.091/0.090 | 0.102/0.144/0.142 |
| `b030_all_ppc128` **($t = 0$)** | 0.066/0.061/0.019 | 0.073/0.071/0.023 | 0.000/0.000/0.000 | 0.085/0.087/0.085 | 0.088/0.091/0.091 |
| `b030_all_ppc128` **($t = t_{\mathrm{end}}$)** | **0.085/0.070/0.055** | 0.097/0.118/0.098 | 0.067/0.076/0.077 | 0.059/0.065/0.066 | **0.084/0.120/0.127** |
| `b030_all_ppc128` ($\Delta$ from $t = 0$) | +0.019/+0.009/+0.036 | +0.024/+0.047/+0.075 | +0.067/+0.076/+0.077 | -0.026/-0.022/-0.020 | -0.005/+0.029/+0.035 |
| `b030_ly16_all` **($t = 0$, $L_y=15.94$)** | 0.063/0.064/0.000 | 0.069/0.091/0.010 | 0.000/0.000/0.000 | 0.172/0.173/0.177 | 0.179/0.178/0.182 |
| `b030_ly16_all` (`ppc=32`, $L_y=15.94$) | **0.103/0.104/0.062** | 0.135/0.197/0.145 | 0.130/0.161/0.145 | 0.117/0.130/0.128 | **0.144/0.173/0.129** |
| `b030_ratio1_pair` ($m_i/m_e=1$) | 0.076/0.111/0.098 | 0.112/0.151/0.111 | 0.127/0.164/0.165 | 0.129/0.173/0.165 | 0.128/0.164/0.166 |
| `b030_ratio100` ($m_i/m_e=100$) | 0.141/0.124/0.105 | 0.167/0.261/0.241 | 0.135/0.147/0.149 | 0.114/0.122/0.121 | 0.131/0.170/0.173 |

Crucial closure takeaway for future MHD-PIC coupling design (all end-state residuals below come from runs that reach only $\Delta\psi = 0.021\,B_0 d_i$ in `b030_all_ppc128` and $0.088\,B_0 d_i$ in `b030_ly16_all`, so they mainly measure **relaxation of the initial state and finite-`ppc` noise, not developed reconnection**):
1. **Uniform shot noise scales strictly as $\mathrm{ppc}^{-1/2}$** across all five diagnostics: at nominal `beta=0.10`, `R_id` falls `0.043 -> 0.031 -> 0.021` (`ppc = 32 -> 64 -> 128`) and `sqrtQ_e` falls `0.126 -> 0.087 -> 0.064`; at the warmer $L_y = 5$ lobe temperature (`beta=0.247753`), `R_id` is **1.72× higher** (`0.072 -> 0.053 -> 0.036`) and `R_el` reaches **`0.101`** at `ppc = 128` (vs `0.061` at `beta=0.10`). At `ppc = 16–32` (the archive values), **most of the raw closure signal is PIC shot noise**!
2. **Ideal-MHD breakdown $R_{\mathrm{id}}$ shows only modest growth above its $t = 0$ equilibrium value:** in `b030_all_ppc128`, $R_{\mathrm{id}}$ starts at `0.066 / 0.061 / 0.019` (sheet / interface / lobe) from the initial Harris ion-diamagnetic drift (`v_f x B` with `E = 0`; for $m_i/m_e = 1$ in `b030_ratio1_pair`, $R_{\mathrm{id}}(t=0)$ drops to `0.007 / 0.013 / 0.005`) and ends at `0.085 / 0.070 / 0.055`, giving net growth **`+0.019 / +0.009 / +0.036`**. Compared against the lobe-temperature `beta=0.247753, ppc=128` uniform floor of **`0.036`** (not the colder `0.021` nominal `beta=0.10` floor), the emergent growth in `b030_all_ppc128` does not cleanly separate from shot noise (and $R_{\mathrm{el}} = 0.097 / 0.118 / 0.098$ likewise sits near the `0.101` lobe-temperature floor). In the separated cold-lobe run `b030_ly16_all` (`ppc = 32`, $\beta_{e,\mathrm{lb}} = 0.0514$), $R_{\mathrm{id}}$ grows from `0.063 / 0.064 / 0.000` at $t = 0$ to `0.103 / 0.104 / 0.062` ($\Delta = +0.040 / +0.040 / +0.061$), comparable to or modestly above the cold `beta=0.10, ppc=32` floor of `0.043`.
3. **Ion agyrotropy $\sqrt{Q_i}$ rises above noise at the interface and lobe** (`0.120–0.127` at `ppc = 128` vs `0.064` floor and `0.091` at $t=0$, $\Delta = +0.029 / +0.035$; `0.173` at the `Ly = 15.94` interface vs `0.129` lobe/uniform floor), whereas the sheet value drops slightly (`0.088 -> 0.084`). **Electron agyrotropy $\sqrt{Q_e}$ stays indistinguishable from the `ppc^{-1/2}` noise floor** (`0.059–0.066` vs `0.060` at `beta=0.247753` / `0.064` at `beta=0.10`) in this initial-state-relaxation 2D run (not developed reconnection; $t = 0$ is inflated by $\sim\sqrt{2}$ to `0.085–0.087` because opposite-sign pairs share identical positions and halve the independent sample count per cell).
4. **Quasi-neutrality $|\rho|/n_i$ stays at the `ppc^{-1/2}` floor** (`0.067–0.077` at `ppc = 128` vs `0.074` lobe-$T$ / `0.069` nominal uniform floor, starting from `0.000` at $t = 0$), confirming that MHD charge neutrality is not violated at the scale of this patch.
5. **High-`ppc` boundary averaging is mandatory:** passing raw cell-level PIC moments at `ppc = 16–32` into an MHD solver would inject $O(0.1\text{--}0.2)$ spurious non-ideal electric field, charge density, and pressure agyrotropy across the interface!

---

## 5. Literature Context (Verified Citations Only)

- True multiscale plasma coupling frameworks require explicit fluid-kinetic interfaces and feedback: Daldorff et al. (2014) introduced two-way Hall-MHD–EPIC coupling; Bai et al. (2015) and Mignone et al. (2018) formulated non-relativistic/fluid MHD-PIC cosmic-ray coupling; Drake et al. (2019), Arnold et al. (2021), Yin et al. (2024), and Seo et al. (2024) developed macroscale guiding-center/energetic-particle feedback models (`kglobal`); Soudais et al. (2024) coupled force-free electrodynamics to localized PIC for pulsar magnetospheres (bypassing full relativistic MHD thermal pressure and heat-flow moments); and Hu, Bai, & Sun (2025) developed non-relativistic MHD-gPIC. None of that machinery is present in `solve.cpp`.
- Reviews of relativistic reconnection and cross-scale modeling remain open on two-way relativistic MHD-PIC coupling (Guo et al. 2024; Pradhan et al. 2025).
- In the transrelativistic/relativistic reconnection regime ($\sigma \gtrsim 1$, $L \gg d_i$), kinetic PIC simulations produce hard non-thermal spectra (Sironi & Spitkovsky 2014; Guo et al. 2014; Werner et al. 2018; Comisso & Sironi 2018), unlike the small, low-$\sigma_i$, short-duration quasi-thermal archive audited here.
- Relativistic Maxwell-Jüttner loading follows Zenitani (2015), gyrotropy quantification uses Swisdak (2016), and grid-heating suppression reflects Langdon (1970).

### Verified References

1. F. Guo, Y.-H. Liu, S. Zenitani, & M. Hoshino (2024), *Space Sci. Rev.* 220, 43, https://doi.org/10.1007/s11214-024-01073-2 (`arXiv:2309.13382`)
2. H. Pradhan, K. D. Makwana, & B. Ripperda (2025), *Energy conversion and scaling analysis of relativistic magnetic reconnection*, https://arxiv.org/abs/2506.16227
3. A. Soudais, B. Cerutti, & I. Contopoulos (2024), *A&A* 690, A170, https://doi.org/10.1051/0004-6361/202450238
4. Z. Hu, X.-N. Bai, & X. Sun (2025), *Magnetohydrodynamic-guiding-center-particle-in-cell Method for Multiscale Plasma Kinetic Simulations*, https://arxiv.org/abs/2510.15156
5. X.-N. Bai, D. Caprioli, L. Sironi, & A. Spitkovsky (2015), *ApJ* 809, 55, https://doi.org/10.1088/0004-637X/809/1/55
6. A. Mignone, G. Bodo, B. Vaidya, & G. Mattia (2018), *ApJ* 859, 13, https://doi.org/10.3847/1538-4357/aabccd
7. L. K. S. Daldorff et al. (2014), *J. Comput. Phys.* 268, https://doi.org/10.1016/j.jcp.2014.03.009
8. J. F. Drake, H. Arnold, M. Swisdak, & J. T. Dahlin (2019), *Phys. Plasmas* 26, 012901, https://doi.org/10.1063/1.5058140
9. H. Arnold, J. F. Drake, M. Swisdak, F. Guo, et al. (2021), *Phys. Rev. Lett.* 126, 135101, https://doi.org/10.1103/PhysRevLett.126.135101
10. Z. Yin, J. F. Drake, & M. Swisdak (2024), *Phys. Plasmas* 31, 062901, https://doi.org/10.1063/5.0199679
11. L. Comisso & L. Sironi (2018), *Phys. Rev. Lett.* 121, 255101, https://doi.org/10.1103/PhysRevLett.121.255101
12. J. Seo, F. Guo, X. Li, & H. Li (2024), *ApJ* 977, 146, https://doi.org/10.3847/1538-4357/ad8e64
13. L. Sironi & A. Spitkovsky (2014), *ApJ* 783, L21, https://doi.org/10.1088/2041-8205/783/1/L21
14. F. Guo, H. Li, W. Daughton, & Y.-H. Liu (2014), *Phys. Rev. Lett.* 113, 155005, https://doi.org/10.1103/PhysRevLett.113.155005
15. G. R. Werner, D. A. Uzdensky, M. C. Begelman, B. Cerutti, & K. Nalewajko (2018), *MNRAS* 473, 4840–4861, https://doi.org/10.1093/mnras/stx2530
16. S. Zenitani (2015), *Phys. Plasmas* 22, 042116, https://doi.org/10.1063/1.4919383
17. M. Swisdak (2016), *Geophys. Res. Lett.* 43, 43–49, https://doi.org/10.1002/2015GL066980
18. A. B. Langdon (1970), *J. Comput. Phys.* 6, 247–267, https://doi.org/10.1016/0021-9991(70)90024-0
