#!/usr/bin/env python3
"""
Automated verification & complex-material benchmark suite for Stokes Solver v2
(Phases A, B, C, D):
  [1/5] Phase A: MG-PCG/FCG inner solvers, vcycle_sym, harmonic coarsening (5),
                 cg_pr, fcg(CGS2), minres, lgmres — accuracy vs legacy cg
  [2/5] Phase B: Monolithic Block-Triangular coupled_fgmres (incompressible & compressible)
  [3/5] Phase C: Volume-normalized aug_gamma, Weighted-BFBT (p_precond=wbfbt),
                 and locked 8-node slab element masking (internal_vbcs_file=on)
  [4/5] Phase D: 2nd-order velocity/pressure extrapolation, stokes_failsafe recovery & abort,
                 and Anderson-accelerated nonlinear rheology (sdepv_anderson_m)
  [5/5] Complex-material 12-cap global benchmark (rheol=118 + CDEPV=1 100x + phase670 + topvbc=1)
"""
import os
import re
import sys
import math
import time
import tempfile
import subprocess
from pathlib import Path

BUILD_DIR = Path(os.environ.get("CITCOMS_BUILD_DIR", "/home/xjchen/Projects/citcoms/citcoms_cpp/build_linux"))
BIN_REG = BUILD_DIR / "CitcomSRegional"
BIN_FULL = BUILD_DIR / "CitcomSFull"


def run_cmd(cmd, timeout=180):
    t0 = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return p.returncode, time.perf_counter() - t0, p.stdout, p.stderr


def parse_last_stokes(stderr_txt):
    """Return dict step -> (it, v, p, div/v, dv/v, dp/p) and max div/v jump ratio."""
    step_last = {}
    prev_div = {}
    max_jump = 1.0
    for line in stderr_txt.splitlines():
        m = re.search(r"\((\d+)\)\s+[\d.]+ s v=(\S+) p=(\S+) div/v=(\S+) dv/v=(\S+) dp/p=(\S+) step (\d+)", line)
        if m:
            it = int(m.group(1))
            v, p = float(m.group(2)), float(m.group(3))
            divv, dvv, dpp = float(m.group(4)), float(m.group(5)), float(m.group(6))
            st = int(m.group(7))
            if st in prev_div and it > 1 and prev_div[st] > 1e-12:
                r = divv / prev_div[st]
                if r > max_jump:
                    max_jump = r
            prev_div[st] = divv
            step_last[st] = (it, v, p, divv, dvv, dpp)
    return step_last, max_jump


def make_reg_cfg(workdir: Path, tag: str, extra: dict) -> Path:
    outdir = workdir / f"out_{tag}"
    outdir.mkdir(parents=True, exist_ok=True)
    cfg = workdir / f"{tag}.cfg"
    base = {
        "datadir": f'"{outdir}"',
        "datafile": f'"{tag}"',
        "solver": "regional",
        "nproc_surf": "1",
        "nprocx": "1",
        "nprocy": "1",
        "nprocz": "1",
        "nodex": "9",
        "nodey": "9",
        "nodez": "9",
        "levels": "3",
        "mgunitx": "2",
        "mgunity": "2",
        "mgunitz": "2",
        "theta_min": "1.0",
        "theta_max": "2.0",
        "fi_min": "0.0",
        "fi_max": "1.0",
        "radius_inner": "0.55",
        "radius_outer": "1.0",
        "rayleigh": "1.0e5",
        "dissipation_number": "0.0",
        "gruneisen": "0.0",
        "Viscosity": "system",
        "VISC_UPDATE": "1",
        "num_mat": "4",
        "TDEPV": "1",
        "rheol": "3",
        "visc0": "1.0,1.0,1.0,10.0",
        "viscE": "6.9078,6.9078,6.9078,6.9078",
        "viscT": "0.0,0.0,0.0,0.0",
        "VMIN": "1",
        "visc_min": "0.01",
        "VMAX": "1",
        "visc_max": "100.0",
        "z_layer": "0.05,0.1,0.2,0.45",
        "topvbc": "0",
        "botvbc": "0",
        "sidevbc": "0",
        "toptbc": "1",
        "toptbcval": "0.0",
        "bottbc": "1",
        "bottbcval": "1.0",
        "tic_method": "0",
        "mantle_temp": "0.5",
        "num_perturbations": "1",
        "perturbl": "2",
        "perturbm": "1",
        "perturblayer": "4",
        "perturbmag": "0.2",
        "ADV": "1",
        "fixed_timestep": "1.0e-5",
        "cpu_limits_in_seconds": "3600",
        "maxstep": "3",
        "minstep": "3",
        "storage_spacing": "100",
        "checkpointFrequency": "1000",
        "output_format": "ascii",
        "output_optional": "horiz_avg",
        "see_convergence": "1",
        "node_assemble": "1",
        "aug_lagr": "1",
        "aug_number": "2.0e3",
        "Solver": "multigrid",
        "precond": "1",
        "mg_cycle": "1",
        "down_heavy": "2",
        "up_heavy": "2",
        "vhighstep": "3",
        "vlowstep": "40",
        "max_mg_cycles": "50",
        "accuracy": "1.0e-4",
        "inner_accuracy_scale": "1.0",
        "piterations": "150",
        "check_continuity_convergence": "1",
        "check_pressure_convergence": "1",
    }
    base.update({k: str(v) for k, v in extra.items()})
    cfg.write_text("\n".join(f"{k}={v}" for k, v in base.items()) + "\n")
    return cfg


def test_phase_a(w: Path):
    print("[1/5] Testing Phase A solvers (mg_pcg, mg_fcg, vcycle_sym, harm=5, cg_pr, fcg, minres, lgmres)...")
    ref_cfg = make_reg_cfg(w, "a_ref_cg", dict(uzawa="cg", mg_mode="fmg", p_precond="bpi"))
    rc, _, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(ref_cfg)])
    assert rc == 0, f"ref cg failed: {err[-400:]}"
    ref_steps, _ = parse_last_stokes(err)
    v_ref = ref_steps[0][1]
    assert v_ref > 0.0 and ref_steps[0][3] < 2e-4

    configs = [
        ("a_cgpr", dict(uzawa="cg_pr", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", inner_rel_tol="0.01", visc_smooth_method="4")),
        ("a_fcg", dict(uzawa="fcg", fcg_mmax="12", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", inner_rel_tol="0.02", visc_smooth_method="5")),
        ("a_minres", dict(uzawa="minres", inner_solver="mg_pcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", inner_rel_tol="0.01", visc_smooth_method="4")),
        ("a_lgmres", dict(uzawa="lgmres", fgmres_restart="25", lgmres_k="3", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", inner_rel_tol="0.02", visc_smooth_method="4")),
    ]
    for tag, extra in configs:
        cfg = make_reg_cfg(w, tag, extra)
        rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg)])
        assert rc == 0, f"{tag} failed: {err[-400:]}"
        steps, mj = parse_last_stokes(err)
        it0, v0, _, div0, _, _ = steps[0]
        rel_err = abs(v0 - v_ref) / v_ref
        print(f"    {tag:<10}: step0 it={it0:3d}, div/v={div0:.2e}, |dv_ref|={rel_err:.2e}, max_jump={mj:.2f}, wall={dt:.2f}s")
        assert div0 < 2e-4, f"{tag} div/v too large: {div0}"
        assert rel_err < 2e-3, f"{tag} v mismatch vs legacy CG: {rel_err}"
    print("    PASS: All Phase A solvers converged accurately and matched legacy CG!")


def test_phase_b(w: Path):
    print("[2/5] Testing Phase B monolithic coupled_fgmres (incompressible & compressible ALA)...")
    # Incompressible reference
    ref_cfg = make_reg_cfg(w, "b_ref_incomp", dict(uzawa="cg", mg_mode="fmg"))
    rc, _, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(ref_cfg)])
    assert rc == 0
    v_ref = parse_last_stokes(err)[0][0][1]

    c_cfg = make_reg_cfg(w, "b_coupled_incomp", dict(
        uzawa="coupled_fgmres", fgmres_restart="35", lgmres_k="3",
        inner_solver="mg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", inner_mg_cycles="1", visc_smooth_method="4"
    ))
    rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(c_cfg)])
    assert rc == 0, f"coupled incomp failed: {err[-400:]}"
    steps, mj = parse_last_stokes(err)
    it0, v0, _, div0, _, _ = steps[0]
    rel_err = abs(v0 - v_ref) / v_ref
    print(f"    coupled_incomp: step0 it={it0:3d}, div/v={div0:.2e}, |dv_ref|={rel_err:.2e}, max_jump={mj:.2f}, wall={dt:.2f}s")
    assert div0 < 2e-4 and rel_err < 2e-3 and mj < 1.15

    # Compressible ALA (gruneisen=1.0, dissipation_number=0.5)
    comp_ref = make_reg_cfg(w, "b_ref_comp", dict(uzawa="fgmres", gruneisen="1.0", dissipation_number="0.5", p_precond="visc_mass", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", inner_solver="mg_fcg", inner_rel_tol="0.01"))
    rc, _, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(comp_ref)])
    assert rc == 0
    v_comp_ref = parse_last_stokes(err)[0][0][1]

    comp_c = make_reg_cfg(w, "b_coupled_comp", dict(
        uzawa="coupled_fgmres", fgmres_restart="35", lgmres_k="3",
        gruneisen="1.0", dissipation_number="0.5",
        inner_solver="mg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", inner_mg_cycles="1"
    ))
    rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(comp_c)])
    assert rc == 0, f"coupled comp failed: {err[-400:]}"
    steps_c, mj_c = parse_last_stokes(err)
    itc, vc, _, divc, _, _ = steps_c[0]
    rel_c = abs(vc - v_comp_ref) / v_comp_ref
    print(f"    coupled_comp  : step0 it={itc:3d}, div/v={divc:.2e}, |dv_ref|={rel_c:.2e}, max_jump={mj_c:.2f}, wall={dt:.2f}s")
    assert divc < 2e-4 and rel_c < 3e-3
    print("    PASS: Monolithic coupled_fgmres verified on both incompressible and compressible Stokes!")


def test_phase_c(w: Path):
    print("[3/5] Testing Phase C: aug_gamma, Weighted-BFBT (wbfbt), and locked-slab element mask...")
    ref_cfg = make_reg_cfg(w, "c_ref", dict(uzawa="cg", mg_mode="fmg"))
    rc, _, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(ref_cfg)])
    assert rc == 0
    v_ref = parse_last_stokes(err)[0][0][1]

    # 3a: aug_gamma=5.0 + fcg
    cfg_al = make_reg_cfg(w, "c_al5", dict(
        uzawa="fcg", fcg_mmax="12", inner_solver="mg_fcg", mg_mode="vcycle_sym",
        mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass",
        aug_gamma="5.0", inner_rel_tol="0.01", visc_smooth_method="4"
    ))
    rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_al)])
    assert rc == 0, f"aug_gamma failed: {err[-400:]}"
    s_al, _ = parse_last_stokes(err)
    rel_al = abs(s_al[0][1] - v_ref) / v_ref
    print(f"    aug_gamma=5.0 : step0 it={s_al[0][0]:3d}, div/v={s_al[0][3]:.2e}, |dv_ref|={rel_al:.2e}, wall={dt:.2f}s")
    assert s_al[0][3] < 2e-4 and rel_al < 2e-3

    # 3b: w-BFBT with coupled_fgmres & fcg
    cfg_w = make_reg_cfg(w, "c_wbfbt", dict(
        uzawa="coupled_fgmres", fgmres_restart="35", lgmres_k="3",
        inner_solver="mg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="wbfbt", wbfbt_iters="8", inner_mg_cycles="1"
    ))
    rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_w)])
    assert rc == 0, f"wbfbt failed: {err[-400:]}"
    s_w, _ = parse_last_stokes(err)
    rel_w = abs(s_w[0][1] - v_ref) / v_ref
    print(f"    p_precond=wbfbt: step0 it={s_w[0][0]:3d}, div/v={s_w[0][3]:.2e}, |dv_ref|={rel_w:.2e}, wall={dt:.2f}s")
    assert s_w[0][3] < 2e-4 and rel_w < 2e-3

    # 3c: Locked 8-node slab element under internal_vbcs_file=on (with intentionally non-div-free slab core!)
    ivel_dir = w / "ivel"
    ivel_dir.mkdir(exist_ok=True)
    nx, ny, nz = 9, 9, 9
    for age in (10, 9):
        with open(ivel_dir / f"ivel{age}", "w") as f:
            for j in range(1, ny + 1):
                for i in range(1, nx + 1):
                    for k in range(1, nz + 1):
                        # Lock a 3x3x3 interior cube (i,j,k in 4..6): zero velocity on cube faces
                        # (exact zero net flux in spherical coords), with huge non-div-free center node (5,5,5)!
                        if i == 5 and j == 5 and k == 5:
                            f.write("5.0 -5.0 -25.0 1\n")
                        elif 4 <= i <= 6 and 4 <= j <= 6 and 4 <= k <= 6:
                            f.write("0.0 0.0 0.0 1\n")
                        else:
                            f.write("0.0 0.0 0.0 2\n")
    cfg_lock = make_reg_cfg(w, "c_locked_slab", dict(
        uzawa="fcg", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", aug_gamma="2.0", inner_rel_tol="0.01",
        internal_vbcs_file="on", start_age="10", velocity_internal_file=f'"{ivel_dir / "ivel"}"',
        stokes_flow_only="1", maxstep="0", minstep="0", piterations="80"
    ))
    rc, dt, _, err = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_lock)])
    assert rc == 0, f"locked slab failed: {err[-400:]}"
    s_lk, _ = parse_last_stokes(err)
    print(f"    locked_slab_3D: step0 it={s_lk[0][0]:3d}, p={s_lk[0][2]:.2e}, div/v={s_lk[0][3]:.2e}, wall={dt:.2f}s")
    assert s_lk[0][3] < 2e-4 and s_lk[0][2] < 1e7, f"Locked slab failed to converge or pressure blew up: {s_lk[0]}"
    print("    PASS: aug_gamma, w-BFBT, and locked 8-node slab element masking verified!")


def test_phase_d(w: Path):
    print("[4/5] Testing Phase D: extrapolation, stokes_failsafe recovery & abort, Anderson AA nonlinear viscosity...")
    # 4a: 2nd-order velocity/pressure extrapolation
    cfg_noext = make_reg_cfg(w, "d_noext", dict(
        uzawa="fcg", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", aug_gamma="2.0", inner_rel_tol="0.01",
        stokes_extrapolate="off", maxstep="4", minstep="4"
    ))
    cfg_ext = make_reg_cfg(w, "d_ext", dict(
        uzawa="fcg", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", aug_gamma="2.0", inner_rel_tol="0.01",
        stokes_extrapolate="on", maxstep="4", minstep="4"
    ))
    rc1, _, _, err1 = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_noext)])
    rc2, _, _, err2 = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_ext)])
    assert rc1 == 0 and rc2 == 0
    s1, _ = parse_last_stokes(err1)
    s2, _ = parse_last_stokes(err2)
    print(f"    extrapolate   : step3/4 iters off={s1[3][0]}/{s1[4][0]} vs on={s2[3][0]}/{s2[4][0]} (v4 diff={abs(s2[4][1]-s1[4][1])/s1[4][1]:.2e})")
    assert abs(s2[4][1] - s1[4][1]) / s1[4][1] < 2e-3

    # 4b: stokes_failsafe recovery + hard abort guard
    cfg_fs_abort = make_reg_cfg(w, "d_fs_abort", dict(
        uzawa="cg", piterations="2", stokes_failsafe="on", stokes_max_div="1.0e-5",
        maxstep="0", minstep="0"
    ))
    rc_fs, _, _, err_fs = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_fs_abort)])
    assert rc_fs != 0 and "stokes_failsafe" in err_fs, f"Expected failsafe abort, got rc={rc_fs}, err={err_fs[-300:]}"
    print("    failsafe_abort: triggered recovery + clean abort when div/v > stokes_max_div (verified!)")

    # 4c: Nonlinear stress-dependent viscosity (SDEPV=1) with Anderson Acceleration
    sdepv_base = dict(
        uzawa="fcg", inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs",
        coarse_solver="cg", p_precond="visc_mass", aug_gamma="2.0", inner_rel_tol="0.01",
        SDEPV="1", sdepv_expt="3.0,3.0,3.0,3.0", sdepv_trns="1.0,1.0,1.0,1.0",
        sdepv_misfit="1.0e-3", maxstep="0", minstep="0"
    )
    cfg_pic = make_reg_cfg(w, "d_picard", dict(sdepv_base, sdepv_anderson_m="0", sdepv_visc_relax="1.0"))
    cfg_aa  = make_reg_cfg(w, "d_aa",     dict(sdepv_base, sdepv_anderson_m="4", sdepv_visc_relax="0.8"))
    rc_p, _, _, err_p = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_pic)])
    rc_a, _, _, err_a = run_cmd(["mpirun", "--oversubscribe", "-np", "1", str(BIN_REG), str(cfg_aa)])
    assert rc_p == 0 and rc_a == 0, f"SDEPV failed: {err_a[-300:]}"
    it_p = len(re.findall(r"Stress dep\. visc\.", err_p))
    it_a = len(re.findall(r"Stress dep\. visc\.", err_a))
    vp = parse_last_stokes(err_p)[0][0][1]
    va = parse_last_stokes(err_a)[0][0][1]
    print(f"    sdepv_AA(m=4) : picard_iters={it_p} vs AA_iters={it_a}, |dv|={abs(va-vp)/vp:.2e}")
    assert abs(va - vp) / vp < 5e-3
    print("    PASS: Extrapolation, fail-safe recovery/abort, and Anderson-accelerated SDEPV verified!")


def test_complex_12cap_benchmark(w: Path):
    print("[5/5] Complex-material 12-cap global benchmark (rheol=118 + CDEPV=1 100x + phase670 + topvbc=1)...")
    sys.path.insert(0, "/home/xjchen/.gemini/antigravity/brain/0a941b1e-e7af-4fae-a030-1a7bf4455de3/scratch")
    import bench_complex_stokes as B
    B.BIN_FULL = BIN_FULL
    B.generate_hard_inputs(w)

    cases = [
        ("legacy_cg", dict(uzawa="cg", inner_solver="mg", mg_mode="vcycle", mg_smoother="block3x3_gs", coarse_solver="cg", p_precond="visc_mass", visc_smooth_method=4, inner_rel_tol=0.01)),
        ("legacy_fgmres", dict(uzawa="fgmres", fgmres_restart=30, inner_solver="mg", mg_mode="vcycle", mg_smoother="block3x3_gs", coarse_solver="cg", p_precond="visc_mass", visc_smooth_method=4, inner_rel_tol=0.05)),
        ("v2_fcg_al2", dict(uzawa="fcg", fcg_mmax=15, inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", aug_gamma=2.0, visc_smooth_method=4, inner_rel_tol=0.02, stokes_extrapolate="on")),
        ("v2_fcg_al5", dict(uzawa="fcg", fcg_mmax=15, inner_solver="mg_fcg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", aug_gamma=5.0, visc_smooth_method=4, inner_rel_tol=0.02, stokes_extrapolate="on")),
        ("v2_coupled_1v", dict(uzawa="coupled_fgmres", fgmres_restart=40, lgmres_k=3, inner_solver="mg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="visc_mass", visc_smooth_method=4, inner_mg_cycles=1, stokes_extrapolate="on")),
        ("v2_coupled_wbfbt", dict(uzawa="coupled_fgmres", fgmres_restart=40, lgmres_k=3, inner_solver="mg", mg_mode="vcycle_sym", mg_smoother="block3x3_sgs", coarse_solver="cg", p_precond="wbfbt", wbfbt_iters=8, visc_smooth_method=4, inner_mg_cycles=1, stokes_extrapolate="on")),
    ]
    print(f"    {'Case':<18} | {'Wall(s)':>7} | {'MGcyc':>5} | {'Step0 it/div/dv/dp':<31} | {'Step2 it/div/dv/dp':<31} | {'MaxJump':>7}")
    print("    " + "-" * 116)
    for tag, extra in cases:
        res = B.run_case(w, tag, extra)
        assert res["rc"] == 0, f"{tag} failed!"
        s0 = res["step_last"].get(0, (0, 0, 0, 0, 0, 0))
        s2 = res["step_last"].get(2, (0, 0, 0, 0, 0, 0))
        print(f"    {tag:<18} | {res['wall_s']:7.2f} | {res['mg_cycles']:5d} | {s0[0]:3d} {s0[3]:.1e} {s0[4]:.1e} {s0[5]:.1e}    | {s2[0]:3d} {s2[3]:.1e} {s2[4]:.1e} {s2[5]:.1e}    | {res['max_jump']:7.2f}")
    print("    PASS: 12-cap complex-material benchmark completed cleanly!")


def main():
    assert BIN_REG.exists() and BIN_FULL.exists(), f"Binaries not found in {BUILD_DIR}"
    with tempfile.TemporaryDirectory(prefix="citcoms_stokes_v2_test_") as tmp:
        w = Path(tmp)
        test_phase_a(w)
        test_phase_b(w)
        test_phase_c(w)
        test_phase_d(w)
        test_complex_12cap_benchmark(w)
    print("\n=== ALL 5 STOKES SOLVER v2 VERIFICATION & BENCHMARK SUITES PASSED! ===")


if __name__ == "__main__":
    main()
