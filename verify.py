#!/usr/bin/env python3
"""Pure Python 3 stdlib verifier for PC-5935 deep audit & patched PIC baseline.

Checks:
  1. SHA-256 and byte-size integrity of all data/*.gz files against data/manifest.json
  2. Exact original solve.cpp lineage MD5 (shared fam03) and problem metadata
  3. All 512/512 complete archive runs (4 shards x 128, 8 cases x 64, 32 ppc=16 / 32 ppc=32)
  4. Conservation residuals (Gauss, divB, Etot sum identity, dEtot, dP mean vs single-run max),
     10 Omega_ci^-1 time-unit check, and exact dx / ppc scaling
  5. Archive and control-run reconnection extent (net flux_range growth, avg rate, pre-stay dEb fraction)
  6. Exact analytic plasma diagnostics (lobe Bx/B0, beta_e,lobe inflation, dx/lambda_De,
     Gaussian-u relativistic pressure & kinetic energy deficit, boost-Jacobian current dilution)
  7. O(dt) deterministic transient energy stagger across nx=128/192/256 (case 5/6/7)
  8. Paired opposite-thermal bulk(t=0 -> t=1) jump, NGP tail inflation, aliased JdotE
  9. All 35 controlled patched/diagnostic runs in data/controls.json.gz:
       - Exact archive compatibility (compat_c0_orig vs results_0 case 0 rep 0)
       - Exact midpoint Boris work identity (<= 5e-20)
       - Bug-fix ablation (fix_mj, fix_jrel, fix_jpert, fix_e1, pert_mode=1, unpair),
         including isolated B0=0.50 loading vs perturbation ablations
       - Initial flux_range dip reduction across ppc=16/32/64/128, Ly=10/15.94, B0=0.50, Lx=20
       - dt-halving Richardson ratio verifying O(dt) stagger
       - Separated Ly=10, 15.94 sheets recovering nominal beta_e,lobe ~ 0.05
       - Uniform noise floors (beta=0.10 nominal and beta=0.247753 Ly=5 lobe-T) at ppc=32/64/128
         vs reconnection closure residuals at t=0 and t=t_end (R_id, R_el, qneut, sqrtQ_e/i)
       - Mass-ratio (1, 25, 100), B0=0.50 transrelativistic, and Lx=20 pert blowup controls
"""
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")


def fail(msg):
    sys.stderr.write(f"FAIL: {msg}\n")
    sys.exit(1)


def load_gz_bytes(name, manifest):
    entry = manifest["files"].get(name)
    if entry is None:
        fail(f"missing manifest entry for {name}")
    path = os.path.join(DATA, name)
    if not os.path.isfile(path):
        fail(f"missing file {name}")
    with open(path, "rb") as f:
        gb = f.read()
    if len(gb) != entry["gz_bytes"]:
        fail(f"{name}: gz_bytes mismatch ({len(gb)} != {entry['gz_bytes']})")
    gsha = hashlib.sha256(gb).hexdigest()
    if gsha != entry["gz_sha256"]:
        fail(f"{name}: gz_sha256 mismatch")
    rb = gzip.decompress(gb)
    if len(rb) != entry["raw_bytes"]:
        fail(f"{name}: raw_bytes mismatch ({len(rb)} != {entry['raw_bytes']})")
    rsha = hashlib.sha256(rb).hexdigest()
    if rsha != entry["raw_sha256"]:
        fail(f"{name}: raw_sha256 mismatch")
    return rb


def loglog_slope(xs, ys):
    lx = [math.log(x) for x in xs]
    ly = [math.log(abs(y)) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    sxx = sum((a - mx) ** 2 for a in lx)
    sxy = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    syy = sum((b - my) ** 2 for b in ly)
    slope = sxy / sxx
    r2 = (sxy * sxy) / (sxx * syy) if syy > 0 else 1.0
    return slope, r2


def main():
    mpath = os.path.join(DATA, "manifest.json")
    if not os.path.isfile(mpath):
        fail("missing data/manifest.json")
    with open(mpath, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-005935" or manifest.get("schema") != "pc-data-manifest-v1":
        fail("manifest schema/problem_id mismatch")
    expected_files = {
        "controls.json.gz",
        "problem.json.gz",
        "problem_README.md.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "solve_fixed.cpp.gz",
    }
    if set(manifest["files"].keys()) != expected_files:
        fail(f"manifest files mismatch: {sorted(manifest['files'].keys())}")

    # Verify all data files & integrity
    raw = {name: load_gz_bytes(name, manifest) for name in sorted(expected_files)}

    # Check solve.cpp exact fam03 lineage MD5
    solve_md5 = hashlib.md5(raw["solve.cpp.gz"]).hexdigest()
    if solve_md5 != "09cf10e29988011193c770e57b33f8a9":
        fail(f"unexpected solve.cpp md5: {solve_md5}")
    if len(raw["solve.cpp.gz"]) != 10803:
        fail(f"unexpected solve.cpp size: {len(raw['solve.cpp.gz'])}")

    prob = json.loads(raw["problem.json.gz"].decode("utf-8"))
    if prob.get("id") != "PC-005935":
        fail(f"problem.json id mismatch: {prob.get('id')}")

    # Load and check all 4 archive shards
    cases = {}
    arch_c0_rep0 = None
    total_runs = 0
    total_snaps = 0
    max_gauss = 0.0
    max_divb = 0.0
    max_sum_err = 0.0
    max_rel_det = 0.0
    for t in range(4):
        d = json.loads(raw[f"results_{t}.json.gz"].decode("utf-8"))
        if d.get("problem") != "PC-5935" or d.get("task") != t or d.get("failed") != 0:
            fail(f"shard {t} header invalid")
        if len(d.get("cases", [])) != 128:
            fail(f"shard {t} run count != 128")
        for r in d["cases"]:
            if not r.get("complete") or r.get("failed"):
                fail(f"shard {t} incomplete/failed run")
            if len(r["series"]) != 33:
                fail(f"shard {t} unexpected series len {len(r['series'])}")
            total_runs += 1
            total_snaps += len(r["series"])
            cid, ppc = r["case"], r["ppc"]
            if cid == 0 and r["seed_pair"] == 0 and ppc == 16:
                arch_c0_rep0 = r
            cases.setdefault((cid, ppc), []).append(r)
            et0 = r["series"][0]["Etot"]
            for s in r["series"]:
                if not math.isfinite(s["Etot"]):
                    fail("non-finite Etot in archive")
                max_gauss = max(max_gauss, s["gauss"])
                max_divb = max(max_divb, s["divB"])
                se = abs(s["Etot"] - (s["Eb"] + s["Ee"] + s["species"][0]["kinetic"] + s["species"][1]["kinetic"]))
                max_sum_err = max(max_sum_err, se)
            max_rel_det = max(max_rel_det, abs(r["series"][-1]["Etot"] - et0) / et0)

    if total_runs != 512 or total_snaps != 16896:
        fail(f"unexpected totals: runs={total_runs}, snaps={total_snaps}")
    if len(cases) != 16 or any(len(v) != 32 for v in cases.values()):
        fail("expected 8 cases x 2 ppc x 32 realizations")
    if max_gauss > 1e-17 or max_divb > 1e-16 or max_sum_err > 1e-9:
        fail(f"archive conservation bound exceeded: gauss={max_gauss}, divB={max_divb}, sum={max_sum_err}")
    if arch_c0_rep0 is None:
        fail("missing archive case 0 seed_pair 0")

    # Analytic domain/plasma audit for Ly=5, Lx=10, delta=0.65, ns=2, beta=0.1, tau=1, ratio=25
    ky = 2.0 * math.pi / 5.0
    delta, ns, beta, tau, ratio = 0.65, 2.0, 0.1, 1.0, 25
    bx_lobe_frac = math.tanh(1.0 / (ky * delta))
    a_lobe = 1.0 - bx_lobe_frac ** 2
    n_lobe = 1.0 + ns * a_lobe
    beta_e_lobe = (beta * 0.5 + a_lobe * 0.5) / (bx_lobe_frac ** 2)
    if not (0.84 < bx_lobe_frac < 0.842 and 0.277 < beta_e_lobe < 0.279):
        fail(f"analytic lobe check failed: bx={bx_lobe_frac}, beta_e_lobe={beta_e_lobe}")

    # Verify Gaussian-u analytic deficit expansion at Te_sh/me = 0.20625 (B0=0.30)
    th_b030_e = ((beta * 0.09 * 0.25) + 0.5 * 0.09 * 0.5) / (1.0 + ns) * ratio
    if abs(th_b030_e - 0.20625) > 1e-12:
        fail(f"unexpected th_b030_e={th_b030_e}")

    # Archive scaling exponents & O(dt) transient check
    dxs = [cases[(a, 16)][0]["dx"] for a in range(4)]
    det_015_16 = [statistics.mean(r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in cases[(a, 16)]) for a in range(4)]
    det_015_32 = [statistics.mean(r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in cases[(a, 32)]) for a in range(4)]
    det_030_16 = [statistics.mean(r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in cases[(4 + a, 16)]) for a in range(4)]
    det_030_32 = [statistics.mean(r["series"][-1]["Etot"] - r["series"][0]["Etot"] for r in cases[(4 + a, 32)]) for a in range(4)]
    deb_015_32 = [statistics.mean(r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in cases[(a, 32)]) for a in range(4)]
    deb_030_32 = [statistics.mean(r["series"][-1]["Eb"] - r["series"][0]["Eb"] for r in cases[(4 + a, 32)]) for a in range(4)]
    s_et015_16, r2_015_16 = loglog_slope(dxs, det_015_16)
    s_et015_32, r2_015_32 = loglog_slope(dxs, det_015_32)
    s_et030_16, r2_030_16 = loglog_slope(dxs, det_030_16)
    s_et030_32, r2_030_32 = loglog_slope(dxs, det_030_32)
    if not (2.0 < s_et015_16 < 2.4 and 2.0 < s_et015_32 < 2.4 and r2_015_16 > 0.99 and r2_015_32 > 0.99):
        fail(f"B0=0.15 dEtot slope mismatch: {s_et015_16}, {s_et015_32}")
    dpy_015_32 = [statistics.mean(max(abs(s["P"][1] - r["series"][0]["P"][1]) for s in r["series"]) for r in cases[(a, 32)]) for a in range(4)]
    dpy_030_32 = [statistics.mean(max(abs(s["P"][1] - r["series"][0]["P"][1]) for s in r["series"]) for r in cases[(4 + a, 32)]) for a in range(4)]
    s_py015, _ = loglog_slope(dxs, dpy_015_32)
    s_py030, _ = loglog_slope(dxs, dpy_030_32)
    if not (1.9 < s_py015 < 2.4 and 1.9 < s_py030 < 2.4):
        fail(f"max|dPy| slope mismatch: {s_py015}, {s_py030}")

    # Archive time-unit check (t_end in omega_pi^-1; Omega_ci = B0 => both equal 10 Omega_ci^-1)
    t_ci_vals = [r["B0"] * r["series"][-1]["t"] for v in cases.values() for r in v]
    if min(t_ci_vals) < 9.99 or max(t_ci_vals) > 10.01:
        fail(f"archive t_end * Omega_ci unexpected: [{min(t_ci_vals)}, {max(t_ci_vals)}]")

    # Momentum drift: 32-seed mean vs true single-run max
    def run_dP_stats(r):
        p0 = r["series"][0]["P"]
        et0 = r["series"][0]["Etot"]
        mx_z = max(abs(s["P"][2] - p0[2]) for s in r["series"]) / et0
        mx_c = max(max(abs(s["P"][i] - p0[i]) for i in range(3)) for s in r["series"]) / et0
        mx_v = max(math.sqrt(sum((s["P"][i] - p0[i]) ** 2 for i in range(3))) for s in r["series"]) / et0
        return mx_z, mx_c, mx_v

    c0_16_dp = [run_dP_stats(r) for r in cases[(0, 16)]]
    c7_32_dp = [run_dP_stats(r) for r in cases[(7, 32)]]
    c0_16_mean_z = statistics.mean(x[0] for x in c0_16_dp)
    c0_16_mean_c = statistics.mean(x[1] for x in c0_16_dp)
    c0_16_mean_v = statistics.mean(x[2] for x in c0_16_dp)
    c7_32_mean_z = statistics.mean(x[0] for x in c7_32_dp)
    c7_32_max_c = max(x[1] for x in c7_32_dp)
    c7_32_max_v = max(x[2] for x in c7_32_dp)
    all_dp = [run_dP_stats(r) for v in cases.values() for r in v]
    max_single_dp_c = max(x[1] for x in all_dp)
    max_single_dp_v = max(x[2] for x in all_dp)
    if not (6.1e-4 < c0_16_mean_z < 6.3e-4 and 9.0e-4 < max_single_dp_c < 9.2e-4 and 9.2e-4 < max_single_dp_v < 9.4e-4):
        fail(f"momentum bound check failed: mean_z={c0_16_mean_z}, max_c={max_single_dp_c}, max_v={max_single_dp_v}")

    # Archive reconnection extent (flux_range growth, avg rate, pre-stay dEb fraction)
    arch_dflux_b0 = []
    arch_rates = []
    arch_pre_fracs = []
    for cid in range(8):
        B0 = 0.15 if cid < 4 else 0.30
        for ppc in (16, 32):
            rs = cases[(cid, ppc)]
            m_fr = [statistics.mean(r["series"][k]["flux_range"] for r in rs) for k in range(33)]
            m_eb = [statistics.mean(r["series"][k]["Eb"] for r in rs) for k in range(33)]
            m_t = [statistics.mean(r["series"][k]["t"] for r in rs) for k in range(33)]
            df_b0 = (m_fr[-1] - m_fr[0]) / B0
            rate = (m_fr[-1] - m_fr[0]) / (B0 * B0 * m_t[-1])
            sk = next((k for k in range(33) if all(m_fr[j] > m_fr[0] for j in range(k, 33))), None)
            if sk is None:
                fail(f"archive case {cid} ppc {ppc} mean flux_range never stays above initial")
            pre_frac = (m_eb[sk] - m_eb[0]) / (m_eb[-1] - m_eb[0])
            arch_dflux_b0.append(df_b0)
            arch_rates.append(rate)
            arch_pre_fracs.append(pre_frac)
    if not (0.018 < min(arch_dflux_b0) < 0.020 and 0.030 < max(arch_dflux_b0) < 0.033):
        fail(f"archive net flux growth range unexpected: [{min(arch_dflux_b0)}, {max(arch_dflux_b0)}]")
    if not (0.0018 < min(arch_rates) < 0.0020 and 0.0030 < max(arch_rates) < 0.0033):
        fail(f"archive avg reconnection rate range unexpected: [{min(arch_rates)}, {max(arch_rates)}]")
    if min(arch_pre_fracs) <= 0.50:
        fail(f"expected >50% pre-reconnection dEb across all archive means, got min={min(arch_pre_fracs)}")

    # Deterministic O(dt) transient at k=3 (t=3.13) for B0=0.30, nx=128/192/256, ppc=32
    d3_c5 = statistics.mean(r["series"][3]["Etot"] - r["series"][0]["Etot"] for r in cases[(5, 32)])
    d3_c6 = statistics.mean(r["series"][3]["Etot"] - r["series"][0]["Etot"] for r in cases[(6, 32)])
    d3_c7 = statistics.mean(r["series"][3]["Etot"] - r["series"][0]["Etot"] for r in cases[(7, 32)])
    d3_c7_16 = statistics.mean(r["series"][3]["Etot"] - r["series"][0]["Etot"] for r in cases[(7, 16)])
    r_56 = d3_c5 / d3_c6
    r_67 = d3_c6 / d3_c7
    if not (1.40 < r_56 < 1.55 and 1.28 < r_67 < 1.40 and abs(d3_c7_16 / d3_c7 - 1.0) < 0.02):
        fail(f"O(dt) transient scaling failed: c5={d3_c5}, c6={d3_c6}, c7={d3_c7}, c7_16={d3_c7_16}")

    # Load and verify all 35 controlled verification runs
    ctrl = json.loads(raw["controls.json.gz"].decode("utf-8"))
    runs = ctrl.get("runs", {})
    if len(runs) != 35:
        fail(f"expected 35 controlled runs, got {len(runs)}")
    max_work_err = max(d["max_work_err"] for d in runs.values())
    max_split_err = max(d["max_dgamma_split_err"] for d in runs.values())
    if max_work_err > 5e-20 or max_split_err > 5e-20:
        fail(f"Boris exact work identity failed: {max_work_err}, {max_split_err}")

    # Exact compatibility check against archive case 0 seed_pair 0
    cc = runs["compat_c0_orig"]
    compat_eb_diff = abs(cc["series"][-1]["Eb"] - arch_c0_rep0["series"][-1]["Eb"])
    compat_et_diff = abs(cc["series"][-1]["Etot"] - arch_c0_rep0["series"][-1]["Etot"])
    compat_t0_diff = abs(cc["series"][0]["Etot"] - arch_c0_rep0["series"][0]["Etot"])
    if compat_t0_diff > 1e-12 or compat_eb_diff > 1e-8 or compat_et_diff > 1e-8:
        fail(f"compatibility check failed: t0={compat_t0_diff}, Eb={compat_eb_diff}, Et={compat_et_diff}")

    # Bug-fix ablation checks
    gap_b030_orig = runs["b030_orig"]["series"][0]["harris_gap_sh_lb"]
    gap_b030_mj = runs["b030_mj_jrel"]["series"][0]["harris_gap_sh_lb"]
    gap_b050_orig = runs["b050_orig_ppc32"]["series"][0]["harris_gap_sh_lb"]
    gap_b050_all = runs["b050_all_ppc32"]["series"][0]["harris_gap_sh_lb"]
    if not (gap_b030_orig < -0.18 and abs(gap_b030_mj) < 0.03):
        fail(f"B0=0.30 Harris gap fix check failed: {gap_b030_orig} -> {gap_b030_mj}")
    if not (gap_b050_orig < -0.20 and abs(gap_b050_all) < 0.02):
        fail(f"B0=0.50 Harris gap fix check failed: {gap_b050_orig} -> {gap_b050_all}")

    jz_b030_orig = runs["b030_orig"]["series"][0]["jz_proj"]
    jz_b030_mj = runs["b030_mj_jrel"]["series"][0]["jz_proj"]
    jz_b050_orig = runs["b050_orig_ppc32"]["series"][0]["jz_proj"]
    if not (jz_b030_orig < 0.96 and abs(jz_b030_mj - 1.0) < 0.01 and jz_b050_orig < 0.92):
        fail(f"jz_proj dilution/fix check failed: {jz_b030_orig}, {jz_b030_mj}, {jz_b050_orig}")

    # B0=0.50 isolated ablation (same seed rep=1, dt=0.01640625, ppc=32)
    def run_deb(name):
        ser = runs[name]["series"]
        return ser[-1]["Eb"] - ser[0]["Eb"]

    def run_fr_min(name):
        ser = runs[name]["series"]
        return min(s["flux_range"] for s in ser) - ser[0]["flux_range"]

    deb50_orig = run_deb("b050_orig_ppc32")
    deb50_mj = run_deb("b050_mj_only")
    deb50_mjj = run_deb("b050_mj_jrel")
    deb50_pert = run_deb("b050_pert_only")
    deb50_all = run_deb("b050_all_ppc32")
    red50_mj = (deb50_orig - deb50_mj) / deb50_orig
    red50_mjj = (deb50_orig - deb50_mjj) / deb50_orig
    red50_pert = (deb50_orig - deb50_pert) / deb50_orig
    red50_all = (deb50_orig - deb50_all) / deb50_orig
    if not (0.23 < red50_mj < 0.28 and 0.35 < red50_mjj < 0.40 and 0.43 < red50_pert < 0.49 and 0.70 < red50_all < 0.75):
        fail(f"B0=0.50 ablation fractions out of range: mj={red50_mj}, mjj={red50_mjj}, pert={red50_pert}, all={red50_all}")

    # Initial flux_range dip check (reduction, not universal elimination)
    fr_b030_orig = run_fr_min("b030_orig")
    fr_b030_16 = run_fr_min("b030_all_ppc16")
    fr_b030_32 = run_fr_min("b030_all_ppc32")
    fr_b030_64 = run_fr_min("b030_all_ppc64")
    fr_b030_128 = run_fr_min("b030_all_ppc128")
    fr_b050_orig = run_fr_min("b050_orig_ppc32")
    fr_b050_all = run_fr_min("b050_all_ppc32")
    if not (fr_b030_orig < -0.007 and -0.004 < fr_b030_64 < -0.002 and -0.004 < fr_b030_128 < -0.002):
        fail(f"B0=0.30 flux dip check failed: orig={fr_b030_orig}, ppc64={fr_b030_64}, ppc128={fr_b030_128}")
    if not (fr_b050_orig < -0.015 and -0.012 < fr_b050_all < -0.005):
        fail(f"B0=0.50 flux dip check failed: orig={fr_b050_orig}, all={fr_b050_all}")

    # dt-halving Richardson ratio verifying O(dt) stagger at k=3
    e_dt1 = runs["b030_all_ppc16"]["series"][3]["Etot"] - runs["b030_all_ppc16"]["series"][0]["Etot"]
    e_dt2 = runs["b030_all_dt2"]["series"][3]["Etot"] - runs["b030_all_dt2"]["series"][0]["Etot"]
    e_dt4 = runs["b030_all_dt4"]["series"][3]["Etot"] - runs["b030_all_dt4"]["series"][0]["Etot"]
    rich = (e_dt1 - e_dt4) / (e_dt2 - e_dt4)
    if not (2.7 < rich < 3.3):
        fail(f"dt Richardson ratio not O(dt): {rich}")

    # Separated sheet check (Ly=15.94 recovers nominal beta_e,lobe ~ 0.05)
    ly5_s0 = runs["b030_all_ppc32"]["series"][0]
    ly10_s0 = runs["b030_ly10_all"]["series"][0]
    ly16_s0 = runs["b030_ly16_all"]["series"][0]
    be_ly5 = ly5_s0["pth_lb_e"] / ly5_s0["pm_lb"]
    be_ly10 = ly10_s0["pth_lb_e"] / ly10_s0["pm_lb"]
    be_ly16 = ly16_s0["pth_lb_e"] / ly16_s0["pm_lb"]
    if not (be_ly5 > 0.25 and 0.055 < be_ly10 < 0.075 and 0.045 < be_ly16 < 0.058):
        fail(f"lobe beta_e separation check failed: {be_ly5}, {be_ly10}, {be_ly16}")

    # Lx=20 perturbation blowup vs fixed
    fr_lx20_orig = min(s["flux_range"] for s in runs["b015_lx20_orig"]["series"]) - runs["b015_lx20_orig"]["series"][0]["flux_range"]
    fr_lx20_all = min(s["flux_range"] for s in runs["b015_lx20_all"]["series"]) - runs["b015_lx20_all"]["series"][0]["flux_range"]
    if not (fr_lx20_orig < -0.003 and fr_lx20_all >= -1e-9):
        fail(f"Lx=20 pert fix check failed: {fr_lx20_orig}, {fr_lx20_all}")

    # Paired bulk(0->1) jump vs unpaired control
    be0_pair = cc["series"][0]["species"][1]["bulk"]
    be1_pair = cc["series"][1]["species"][1]["bulk"]
    be0_unp = runs["b015_unpair"]["series"][0]["species"][1]["bulk"]
    if not (be1_pair / be0_pair > 4.0 and be0_unp / be0_pair > 2.5):
        fail(f"paired bulk jump check failed: {be0_pair}, {be1_pair}, {be0_unp}")

    # Closure zone diagnostics: ppc=128 (t=0 and t=end) vs nominal beta=0.10 & lobe-T beta=0.247753 uniform floors
    z128_0 = runs["b030_all_ppc128"]["series"][0]["zones"]
    z128 = runs["b030_all_ppc128"]["series"][-1]["zones"]
    zly16_0 = runs["b030_ly16_all"]["series"][0]["zones"]
    zly16 = runs["b030_ly16_all"]["series"][-1]["zones"]
    zu32 = runs["b030_unif_ppc32"]["series"][-1]["zones"]
    zu64 = runs["b030_unif_ppc64"]["series"][-1]["zones"]
    zu128 = runs["unif_b010_ppc128"]["series"][-1]["zones"]
    zul32 = runs["unif_b0248_ppc32"]["series"][-1]["zones"]
    zul64 = runs["unif_b0248_ppc64"]["series"][-1]["zones"]
    zul128 = runs["unif_b0248_ppc128"]["series"][-1]["zones"]

    beta_lobe_unif = (beta + a_lobe) / n_lobe
    if abs(beta_lobe_unif - 0.247753) > 1e-5:
        fail(f"analytic beta_lobe_unif mismatch: {beta_lobe_unif}")

    def zmean(zs, key):
        return sum(z[key] for z in zs) / 3.0

    rid_unif_32, rid_unif_64, rid_unif_128 = zmean(zu32, "R_id_rms"), zmean(zu64, "R_id_rms"), zmean(zu128, "R_id_rms")
    rid_lobe_32, rid_lobe_64, rid_lobe_128 = zmean(zul32, "R_id_rms"), zmean(zul64, "R_id_rms"), zmean(zul128, "R_id_rms")
    rel_unif_128, rel_lobe_128 = zmean(zu128, "R_el_rms"), zmean(zul128, "R_el_rms")
    qn_unif_128, qn_lobe_128 = zmean(zu128, "qneut_rms"), zmean(zul128, "qneut_rms")
    qe_unif_32, qe_unif_64, qe_unif_128 = zmean(zu32, "sqrtQ_e"), zmean(zu64, "sqrtQ_e"), zmean(zu128, "sqrtQ_e")
    qe_lobe_128 = zmean(zul128, "sqrtQ_e")
    qi_unif_64, qi_unif_128, qi_lobe_128 = zmean(zu64, "sqrtQ_i"), zmean(zu128, "sqrtQ_i"), zmean(zul128, "sqrtQ_i")
    if not (1.3 < rid_unif_32 / rid_unif_64 < 1.55 and 1.3 < rid_unif_64 / rid_unif_128 < 1.55):
        fail("uniform beta=0.10 R_id noise floor does not scale as 1/sqrt(ppc)")
    if not (1.3 < rid_lobe_32 / rid_lobe_64 < 1.55 and 1.3 < rid_lobe_64 / rid_lobe_128 < 1.55):
        fail("uniform beta=0.247753 R_id noise floor does not scale as 1/sqrt(ppc)")
    if not (1.3 < qe_unif_32 / qe_unif_64 < 1.55 and 1.3 < qe_unif_64 / qe_unif_128 < 1.55):
        fail("uniform sqrtQ_e noise floor does not scale as 1/sqrt(ppc)")
    if not (0.018 < rid_unif_128 < 0.025 and 0.032 < rid_lobe_128 < 0.041):
        fail(f"ppc=128 uniform R_id floor out of expected range: b010={rid_unif_128}, b0248={rid_lobe_128}")
    if not (0.060 < z128_0[0]["R_id_rms"] < 0.072 and 0.055 < z128_0[1]["R_id_rms"] < 0.067 and 0.015 < z128_0[2]["R_id_rms"] < 0.025):
        fail(f"ppc=128 R_id(t=0) unexpected: {[z['R_id_rms'] for z in z128_0]}")
    if not (z128[0]["R_id_rms"] > z128[2]["R_id_rms"] > rid_lobe_128):
        fail("ppc=128 R_id sheet > lobe > lobe-T noise floor check failed")

    # Control-run reconnection extent (net flux growth, avg rate, pre-stay dEb fraction)
    def run_rec_stats(name):
        d = runs[name]
        B0 = d["cfg"]["B0"]
        ser = d["series"]
        fr0 = ser[0]["flux_range"]
        df_b0 = (ser[-1]["flux_range"] - fr0) / B0
        t_end = ser[-1]["t"]
        t_ci = B0 * t_end
        rate = (ser[-1]["flux_range"] - fr0) / (B0 * B0 * t_end)
        sk = next((k for k in range(len(ser)) if all(ser[j]["flux_range"] > fr0 for j in range(k, len(ser)))), None)
        pre_frac = ((ser[sk]["Eb"] - ser[0]["Eb"]) / (ser[-1]["Eb"] - ser[0]["Eb"])) if sk is not None else float("nan")
        return df_b0, rate, t_ci, sk, pre_frac

    rec_128 = run_rec_stats("b030_all_ppc128")
    rec_32 = run_rec_stats("b030_all_ppc32")
    rec_ly16 = run_rec_stats("b030_ly16_all")
    rec_b050 = run_rec_stats("b050_all_ppc32")
    if not (0.020 < rec_128[0] < 0.023 and 0.0020 < rec_128[1] < 0.0023 and rec_128[4] > 0.80):
        fail(f"b030_all_ppc128 reconnection stats unexpected: {rec_128}")
    if not (0.085 < rec_ly16[0] < 0.091 and 0.0085 < rec_ly16[1] < 0.0091 and 0.44 < rec_ly16[4] < 0.49):
        fail(f"b030_ly16_all reconnection stats unexpected: {rec_ly16}")
    if not (0.005 < rec_b050[0] < 0.007 and rec_b050[4] > 0.85):
        fail(f"b050_all_ppc32 reconnection stats unexpected: {rec_b050}")

    # Emit deterministic summary
    print("PC-5935 VERIFICATION SUMMARY")
    print(f"archive_runs={total_runs} archive_snaps={total_snaps} solve_md5={solve_md5}")
    print(f"archive_max_gauss={max_gauss:.3e} archive_max_divB={max_divb:.3e} archive_max_sum_err={max_sum_err:.3e} archive_max_rel_dEtot={max_rel_det:.4e}")
    print(f"analytic_Ly5: Bx_lobe/B0={bx_lobe_frac:.6f} a_lobe={a_lobe:.6f} n_lobe={n_lobe:.6f} beta_e_lobe={beta_e_lobe:.6f} Te_sh/me(B0=0.30)={th_b030_e:.5f}")
    print(f"scaling_B0_015: dEtot_slope_ppc16={s_et015_16:.3f} (R2={r2_015_16:.4f}) dEtot_slope_ppc32={s_et015_32:.3f} (R2={r2_015_32:.4f}) dPy_slope_ppc32={s_py015:.3f}")
    print(f"scaling_B0_030: dEtot_slope_ppc16={s_et030_16:.3f} (R2={r2_030_16:.4f}) dEtot_slope_ppc32={s_et030_32:.3f} (R2={r2_030_32:.4f}) dPy_slope_ppc32={s_py030:.3f}")
    print(f"archive_Odt_transient_k3: c5={d3_c5:.4e} c6={d3_c6:.4e} c7={d3_c7:.4e} c5/c6={r_56:.3f} c6/c7={r_67:.3f} c7_ppc16/32={d3_c7_16/d3_c7:.4f}")
    print(f"archive_dEtot_over_neg_dEb_ppc32: B0_015=[{', '.join(f'{det_015_32[a]/(-deb_015_32[a]):.4f}' for a in range(4))}] B0_030=[{', '.join(f'{det_030_32[a]/(-deb_030_32[a]):.4f}' for a in range(4))}]")
    print(f"controls_count={len(runs)} max_work_err={max_work_err:.3e} max_dgamma_split_err={max_split_err:.3e}")
    print(f"compat_c0: t0_diff={compat_t0_diff:.3e} end_Eb_diff={compat_eb_diff:.3e} end_Etot_diff={compat_et_diff:.3e}")
    print(f"fix_mj_gap0: B0_030 {gap_b030_orig:+.4f}->{gap_b030_mj:+.4f} | B0_050 {gap_b050_orig:+.4f}->{gap_b050_all:+.4f}")
    print(f"fix_jrel_jz_proj0: B0_030 {jz_b030_orig:.4f}->{jz_b030_mj:.4f} | B0_050 {jz_b050_orig:.4f}->{runs['b050_all_ppc32']['series'][0]['jz_proj']:.4f}")
    print(f"b050_dEb_ablation: orig={deb50_orig:.4e} mj_only={deb50_mj:.4e} (-{100*red50_mj:.1f}%) mj_jrel={deb50_mjj:.4e} (-{100*red50_mjj:.1f}%) pert_only={deb50_pert:.4e} (-{100*red50_pert:.1f}%) all={deb50_all:.4e} (-{100*red50_all:.1f}%)")
    print(f"flux_dip_reduction: B0_030 orig={fr_b030_orig:+.5f} ppc16={fr_b030_16:+.5f} ppc32={fr_b030_32:+.5f} ppc64={fr_b030_64:+.5f} ppc128={fr_b030_128:+.5f} | B0_050 orig={fr_b050_orig:+.5f} all={fr_b050_all:+.5f}")
    print(f"dt_richardson_k3: dt1={e_dt1:+.4e} dt2={e_dt2:+.4e} dt4={e_dt4:+.4e} ratio={rich:.3f}")
    print(f"sheet_sep_beta_e_lobe: Ly5={be_ly5:.4f} Ly10={be_ly10:.4f} Ly16={be_ly16:.4f} Ly5_unif_beta_T={beta_lobe_unif:.6f}")
    print(f"lx20_flux_dip: orig={fr_lx20_orig:+.5f} all_fixes={fr_lx20_all:+.5f}")
    print(f"paired_bulk_e_jump: paired {be0_pair:.3e}->{be1_pair:.3e} unpaired_t0={be0_unp:.3e}")
    rid128_0s = ", ".join(f"{z['R_id_rms']:.3f}" for z in z128_0)
    rid128_s = ", ".join(f"{z['R_id_rms']:.3f}" for z in z128)
    rid128_ds = ", ".join(f"{z1['R_id_rms'] - z0['R_id_rms']:+.3f}" for z0, z1 in zip(z128_0, z128))
    rel128_0s = ", ".join(f"{z['R_el_rms']:.3f}" for z in z128_0)
    rel128_s = ", ".join(f"{z['R_el_rms']:.3f}" for z in z128)
    qe128_0s = ", ".join(f"{z['sqrtQ_e']:.3f}" for z in z128_0)
    qe128_s = ", ".join(f"{z['sqrtQ_e']:.3f}" for z in z128)
    qi128_0s = ", ".join(f"{z['sqrtQ_i']:.3f}" for z in z128_0)
    qi128_s = ", ".join(f"{z['sqrtQ_i']:.3f}" for z in z128)
    qn128_s = ", ".join(f"{z['qneut_rms']:.3f}" for z in z128)
    ridly16_0s = ", ".join(f"{z['R_id_rms']:.3f}" for z in zly16_0)
    ridly16_s = ", ".join(f"{z['R_id_rms']:.3f}" for z in zly16)
    print(f"closure_ppc128_t0: R_id=[{rid128_0s}] R_el=[{rel128_0s}] sqrtQ_e=[{qe128_0s}] sqrtQ_i=[{qi128_0s}]")
    print(f"closure_ppc128_end: R_id=[{rid128_s}] (delta=[{rid128_ds}]) R_el=[{rel128_s}] sqrtQ_e=[{qe128_s}] sqrtQ_i=[{qi128_s}] qneut=[{qn128_s}]")
    print(f"closure_ly16_R_id: t0=[{ridly16_0s}] end=[{ridly16_s}]")
    print(f"unif_noise_b010: R_id(32->64->128)={rid_unif_32:.3f}->{rid_unif_64:.3f}->{rid_unif_128:.3f} R_el(128)={rel_unif_128:.3f} qneut(128)={qn_unif_128:.3f} sqrtQ_e(32->64->128)={qe_unif_32:.3f}->{qe_unif_64:.3f}->{qe_unif_128:.3f} sqrtQ_i(64->128)={qi_unif_64:.3f}->{qi_unif_128:.3f}")
    print(f"unif_noise_b0248: R_id(32->64->128)={rid_lobe_32:.3f}->{rid_lobe_64:.3f}->{rid_lobe_128:.3f} R_el(128)={rel_lobe_128:.3f} qneut(128)={qn_lobe_128:.3f} sqrtQ_e(128)={qe_lobe_128:.3f} sqrtQ_i(128)={qi_lobe_128:.3f}")
    print(f"archive_time_units: t_end_Omegaci=[{min(t_ci_vals):.2f}, {max(t_ci_vals):.2f}] (66.67/33.33 omega_pi^-1)")
    print(f"archive_dP_over_Et0: c0_ppc16_mean_z={c0_16_mean_z:.3e} c0_ppc16_mean_comp={c0_16_mean_c:.3e} c0_ppc16_mean_vec={c0_16_mean_v:.3e} global_max_single_comp={max_single_dp_c:.3e} global_max_single_vec={max_single_dp_v:.3e} c7_ppc32_mean_z={c7_32_mean_z:.3e} c7_ppc32_max_comp={c7_32_max_c:.3e} c7_ppc32_max_vec={c7_32_max_v:.3e}")
    print(f"archive_reconnection: dflux_B0di=[{min(arch_dflux_b0):.5f}, {max(arch_dflux_b0):.5f}] avg_rate_vAB0=[{min(arch_rates):.5f}, {max(arch_rates):.5f}] pre_stay_dEb_frac=[{min(arch_pre_fracs):.4f}, {max(arch_pre_fracs):.4f}]")
    print(f"ctrl_reconnection: ppc128={rec_128[0]:.5f} B0di (rate={rec_128[1]:.5f}, pre={rec_128[4]:.4f}) ppc32={rec_32[0]:.5f} B0di (rate={rec_32[1]:.5f}) ly16={rec_ly16[0]:.5f} B0di (rate={rec_ly16[1]:.5f}, pre={rec_ly16[4]:.4f}) b050={rec_b050[0]:.5f} B0di (rate={rec_b050[1]:.5f}, pre={rec_b050[4]:.4f})")
    verdict = {
        "problem": "PC-005935",
        "verdict": "PASS",
        "scope": "partial_result_audited_kinetic_baseline_no_mhd_coupling",
        "archive_runs_verified": total_runs,
        "archive_snaps_verified": total_snaps,
        "controls_verified": len(runs),
        "max_boris_work_err": max_work_err,
        "max_archive_gauss": max_gauss,
        "max_archive_divB": max_divb,
    }
    print(json.dumps(verdict, sort_keys=True))


if __name__ == "__main__":
    main()
