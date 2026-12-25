# PC-005935 — Audited Kinetic Baseline & Patched Spectral-Maxwell PIC Solver

**Claim: `partial result` (NO coupled relativistic MHD-PIC solver is present).**

Full problem **PC-005935** (*Self-consistent coupled relativistic MHD-PIC cross-scale modeling of astrophysical magnetic reconnection*) asks for a validated two-way coupling between a global relativistic MHD solver and an embedded fully kinetic PIC region, including moment reduction, incoming kinetic boundary injection, conservation tests, and interface-error refinement.

The archived code `data/solve.cpp.gz` (`md5 = 09cf10e29988011193c770e57b33f8a9`, 10,803 B) is a **standalone periodic 2D relativistic spectral-Maxwell PIC model** with **no MHD solver, no fluid-kinetic interface, and no boundary injection**. This submission therefore claims a **partial result only**:

1. Full audit of the **512/512 complete** archive runs (`results_0..3.json.gz`, 16,896 snapshots, `failed = 0`), all evolved to $t_{\mathrm{end}} = 66.67 / 33.33\,\omega_{pi}^{-1} = 10\,\Omega_{ci}^{-1}$, documenting exact net flux growth (`0.019–0.032 B0 d_i`, avg rate `0.0019–0.0032 vA B0`, with `59.1%–94.5%` of $-\Delta E_b$ before `flux_range` first stays above its initial value) and both 32-seed mean (`6.2e-4 Etot0/c`) and single-run maximum (`9.1e-4 Etot0/c` component; `9.3e-4` vector norm) momentum drift.
2. Discovery, causal ablation, and repair of **five initialization/diagnostic bugs** plus **first-order $O(\Delta t)$ transient energy-stagger error** and **severe $L_y = 5$ double-sheet overlap** in the shared `fam03` `!wave` branch (`data/solve_fixed.cpp.gz`).
3. **35 controlled 2D verification runs** (`data/controls.json.gz`, 28 initial plus 7 revision-1 ablation and noise-floor controls) quantifying exact bug-fix ablations (including isolated $B_0=0.50$ loading vs perturbation splits), initial flux-dip reduction, $\Delta t$-halving Richardson scaling, separated double Harris sheets ($L_y = 10, 15.94$), mass-ratio ($m_i/m_e = 1, 25, 100$) and transrelativistic ($B_0 = 0.50$) baselines, and **zone-split MHD-PIC closure diagnostics** (ideal-MHD Ohm's law residual $R_{\mathrm{id}}$, electron non-ideal residual $R_{\mathrm{el}}$, charge neutrality $|\rho|/n_i$, and Swisdak 2016 agyrotropy $\sqrt{Q}$) reported at both $t=0$ and $t=t_{\mathrm{end}}$ and benchmarked against nominal (`beta=0.10`) and $L_y=5$ lobe-temperature (`beta=0.247753`) uniform Maxwell-Jüttner $1/\sqrt{\mathrm{ppc}}$ shot-noise floors. Because net flux growth reaches only `0.021 B0 d_i` in `b030_all_ppc128` and `0.088 B0 d_i` (rate `0.0088 vA B0`) in `b030_ly16_all`, the $L_y = 5$ energy ratios and end-state closure residuals mainly measure **relaxation of the initial state**, not developed reconnection.
4. Pure Python 3 stdlib verification suite (`verify.py` / `verify.sh`, byte-identical across repeated runs, including revision-2 flux-growth, pre-reconnection $\Delta E_b$, `10 Omega_ci^-1` time-unit, and single-run momentum-drift checks; initial 28-run bundle passed 10/10 tamper tests).

**Shared lineage disclosure:** `data/solve.cpp.gz` is byte-identical to sibling `fam03` archives `#7317` (`PC-8963`), `#7336` (`PC-755`), `#7345` (`PC-4227`), `#7366` (`PC-3172`), and `#7368` (`PC-4850`). The patched `!wave` base builds on `PC-3172`'s `solve_fixed.cpp.gz` and extends it with an exact Maxwell-Jüttner sampler (`fix_mj`), Lorentz-boost Jacobian weight (`fix_jrel`), unpair control (`unpair`), Parseval vs filtered grid EM diagnostics, relativistic $T^{\mu\nu}$ moments, Harris force-balance error, `curl(B)_z` current-match check, and zone-split Ohm's law / quasi-neutrality / Swisdak $\sqrt{Q}$ closure diagnostics.

## Quick Verification

```sh
./verify.sh
```

Requires only Python 3 standard library (`PYTHONDONTWRITEBYTECODE=1`). Expected final verdict line:

```json
{"archive_runs_verified": 512, "archive_snaps_verified": 16896, "controls_verified": 35, "max_archive_divB": 2.25760853e-17, "max_archive_gauss": 3.49644695e-18, "max_boris_work_err": 3.09365e-20, "problem": "PC-005935", "scope": "partial_result_audited_kinetic_baseline_no_mhd_coupling", "verdict": "PASS"}
```

## Recompiling `solve_fixed.cpp`

```sh
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -march=znver3 -fopenmp solve_fixed.cpp -lfftw3 -lm -o solve_fixed
./solve_fixed --mode unit
```

## Repository Contents

- `proof.md` — full technical audit, derivations, archive scaling tables, 35-run ablation & closure benchmark, `fam03` caveats, literature comparison, and scope limits.
- `log.md` — chronological audit and verification log.
- `verify.py`, `verify.sh` — pure stdlib deterministic verification script and wrapper.
- `check_output.txt` — canonical output of `./verify.sh`.
- `data/` — lossless `gzip -9 -n` archive inputs (`problem.json.gz`, `problem_README.md.gz`, `solve.cpp.gz`, `results_0..3.json.gz`), patched solver (`solve_fixed.cpp.gz`), 35 controlled runs (`controls.json.gz`), and SHA-256 `manifest.json`.
- `manifest.json` — SHA-256 manifest of all repository files.

## License

Text and data are shared under CC BY 4.0 and code under Apache-2.0.
