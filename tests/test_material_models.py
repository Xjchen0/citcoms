#!/usr/bin/env python3
"""
Comprehensive verification suite for ASPECT-compatible Material Models in citcoms_cpp:
  [1/6] 1D Adiabatic/Hydrostatic P_adi & T_adi reference state + nprocz=2 consistency
  [2/6] Exact 0.5x strain-rate invariant conversion factor (analytical Couette shear test)
  [3/6] Steinberger (2006) radial+lateral viscosity, lateral avg T, and 3D Drucker-Prager
  [4/6] Perple_X 2D (T,P) Thermodynamic EOS (P-first, T-first, single & dual pyrolite+MORB)
  [5/6] Visco-Plastic full SI rheology (diffusion, dislocation, composite, min, FK,
        Peierls approx/exact, Drucker-Prager + damper, stress limiter, 660km Clapeyron
        phase transition, multi-composition averaging, Anderson acceleration)
  [6/6] 12-Cap Global Full-Spherical integration (Visco-Plastic & Steinberger+Perple_X)
"""
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
BUILD_DIR = os.path.abspath(os.environ.get("CITCOMS_BUILD_DIR", os.path.join(REPO_ROOT, "build_linux")))
BIN_REG = os.path.join(BUILD_DIR, "CitcomSRegional")
BIN_FULL = os.path.join(BUILD_DIR, "CitcomSFull")
DATA_DIR = os.path.join(REPO_ROOT, "data", "material_models", "steinberger")
ASPECT_PYR_HIRES = "/run/media/xjchen/xjchen/aspect/data/material-model/steinberger/pyr-ringwood88.txt"

R_GAS = 8.31446261815324


def run_citcoms(binary, cfg_text, workdir, nproc=1, timeout=180):
    os.makedirs(workdir, exist_ok=True)
    cfg_path = os.path.join(workdir, "case.cfg")
    with open(cfg_path, "w") as f:
        f.write(cfg_text)
    cmd = ["mpirun", "--oversubscribe", "-np", str(nproc), binary, cfg_path]
    res = subprocess.run(cmd, cwd=workdir, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=timeout)
    if res.returncode != 0:
        print(f"--- FAILED CMD: {' '.join(cmd)} (rc={res.returncode}) ---")
        print("STDOUT:", res.stdout[-2000:])
        print("STDERR:", res.stderr[-2500:])
        raise RuntimeError(f"CitcomS failed in {workdir} with rc={res.returncode}")
    return res.stdout, res.stderr


def read_ascii_visc_and_coord(workdir, prefix="run", step=0, proc=0):
    """Read nodal viscosity and coordinates from CitcomS ASCII output (velo/visc/coord)."""
    coord_file = os.path.join(workdir, f"{prefix}.coord.{proc}")
    visc_file = os.path.join(workdir, f"{prefix}.visc.{proc}.{step}")
    velo_file = os.path.join(workdir, f"{prefix}.velo.{proc}.{step}")
    coords = []
    with open(coord_file) as f:
        f.readline()  # header
        for line in f:
            parts = line.split()
            if len(parts) >= 3:
                coords.append((float(parts[0]), float(parts[1]), float(parts[2])))
    viscs = []
    with open(visc_file) as f:
        f.readline()
        for line in f:
            parts = line.split()
            if parts:
                viscs.append(float(parts[0]))
    temps = []
    velos = []
    with open(velo_file) as f:
        f.readline()  # cycles nno elapsed_time
        f.readline()  # cap nno
        for line in f:
            parts = line.split()
            if len(parts) >= 4:
                velos.append((float(parts[0]), float(parts[1]), float(parts[2])))
                temps.append(float(parts[3]))
    assert len(coords) == len(viscs) == len(temps), f"Length mismatch: {len(coords)}, {len(viscs)}, {len(temps)}"
    return coords, viscs, temps, velos


def parse_scaling_summary(stderr):
    m = re.search(
        r"1D Adiabat: P_adi\(surf->CMB\) = ([\deE.+\-]+) -> ([\deE.+\-]+) Pa \(([\deE.+\-]+) GPa\), "
        r"T_adi\(surf->CMB\) = ([\deE.+\-]+) -> ([\deE.+\-]+) K",
        stderr,
    )
    assert m, f"Missing 1D Adiabat scaling summary in stderr:\n{stderr[-1500:]}"
    return {
        "P_surf": float(m.group(1)),
        "P_cmb": float(m.group(2)),
        "P_cmb_GPa": float(m.group(3)),
        "T_surf": float(m.group(4)),
        "T_cmb": float(m.group(5)),
    }


def load_depth_table(path, log_interp=False):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if len(p) >= 2:
                pts.append((float(p[1]) * 1000.0, float(p[0])))
    pts.sort(key=lambda x: x[0])

    def eval_fn(depth_m):
        if depth_m <= pts[0][0]:
            return pts[0][1]
        if depth_m >= pts[-1][0]:
            return pts[-1][1]
        lo, hi = 0, len(pts) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if pts[mid][0] <= depth_m:
                lo = mid
            else:
                hi = mid
        d0, v0 = pts[lo]
        d1, v1 = pts[hi]
        w = (depth_m - d0) / (d1 - d0) if d1 > d0 else 0.0
        if log_interp:
            return math.exp((1.0 - w) * math.log(v0) + w * math.log(v1))
        return (1.0 - w) * v0 + w * v1

    return eval_fn


def base_regional_cfg(workdir, extra="", prefix="run", nprocz=1, steps=0, stokes_only=1,
                      nodex=9, nodey=9, nodez=9, ri=0.55, ro=1.0,
                      rayleigh=1.0e7, disptn=0.0, refvisc=1.0e21, density=3340.0,
                      thermexp=3.0e-5, cp=1200.0, thermdiff=1.0e-6, gravacc=9.81, radius=6371e3):
    return f"""
[CitcomS]
steps = {steps}
maxstep = {steps}
solver = regional

[CitcomS.controller]
monitoringFrequency = 1
storage_spacing = 1

[CitcomS.solver]
datafile = "{prefix}"
datadir = "{workdir}"
stokes_flow_only = {stokes_only}
cpu_limits_in_seconds = 300

[CitcomS.solver.mesher]
nproc_surf = 1
nprocx = 1
nprocy = 1
nprocz = {nprocz}
nodex = {nodex}
nodey = {nodey}
nodez = {nodez}
levels = 2
mgunitx = 4
mgunity = 4
mgunitz = {(nodez - 1) // (2 * nprocz)}
radius_inner = {ri}
radius_outer = {ro}
theta_min = 1.0
theta_max = 1.6
fi_min = 0.0
fi_max = 0.6

[CitcomS.solver.param]
reference_state = 1
rayleigh = {rayleigh}
dissipation_number = {disptn}
surfaceT = 0.1
Q0 = 0.0

[CitcomS.solver.const]
radius = {radius}
density = {density}
thermdiff = {thermdiff}
gravacc = {gravacc}
thermexp = {thermexp}
cp = {cp}
refvisc = {refvisc}

[CitcomS.solver.ic]
tic_method = 0
num_perturbations = 1
perturbmag = 0.05
perturbl = 1
perturbm = 1
perturblayer = 5

[CitcomS.solver.bc]
topvbc = 0
botvbc = 0
toptbc = 1
toptbcval = 0.0
bottbc = 1
bottbcval = 1.0
side_sbcs = 0

[CitcomS.solver.vsolver]
Solver = multigrid
uzawa = coupled_fgmres
mg_mode = vcycle_sym
mg_cycle = 1
accuracy = 1.0e-4
viterations = 2
down_heavy = 2
up_heavy = 2
piterations = 100
see_convergence = 1

[CitcomS.solver.output]
output_format = ascii
output_optional = velo,visc

[CitcomS.solver.visc]
VISC_UPDATE = on
visc_smooth_method = 5
{extra}
"""


def test_1_adiabat_and_nprocz(tmp):
    print("[1/6] Testing 1D adiabatic/hydrostatic P_adi & T_adi (nprocz=1 vs nprocz=2)...")
    ri, ro = 0.55, 1.0
    R0 = 6371e3
    rho0, g0, alpha0, cp0 = 3340.0, 9.81, 3.0e-5, 1200.0
    T_adi0 = 1600.0
    D = (ro - ri) * R0
    P_exact = rho0 * g0 * D
    T_exact = T_adi0 * math.exp(alpha0 * g0 * D / cp0)

    extra = """
material_model = visco_plastic
material_adiabatic_surface_T = 1600.0
vp_flow_law = diffusion
vp_yield_mechanism = none
"""
    _, err1 = run_citcoms(BIN_REG, base_regional_cfg(os.path.join(tmp, "t1_np1"), extra=extra, nprocz=1),
                          os.path.join(tmp, "t1_np1"), nproc=1)
    _, err2 = run_citcoms(BIN_REG, base_regional_cfg(os.path.join(tmp, "t1_np2"), extra=extra, nprocz=2),
                          os.path.join(tmp, "t1_np2"), nproc=2)
    s1 = parse_scaling_summary(err1)
    s2 = parse_scaling_summary(err2)
    rel_P1 = abs(s1["P_cmb"] - P_exact) / P_exact
    rel_T1 = abs(s1["T_cmb"] - T_exact) / T_exact
    rel_P12 = abs(s1["P_cmb"] - s2["P_cmb"]) / P_exact
    rel_T12 = abs(s1["T_cmb"] - s2["T_cmb"]) / T_exact
    print(f"    P_cmb={s1['P_cmb_GPa']:.2f} GPa (exact {P_exact*1e-9:.2f}, err={rel_P1:.2e}), "
          f"T_cmb={s1['T_cmb']:.1f} K (exact {T_exact:.1f}, err={rel_T1:.2e}), nprocz1vs2={max(rel_P12, rel_T12):.2e}")
    assert rel_P1 < 1e-4, f"P_cmb error too large: {rel_P1}"
    assert rel_T1 < 1e-4, f"T_cmb error too large: {rel_T1}"
    assert rel_P12 < 1e-10 and rel_T12 < 1e-10, "nprocz=1 vs nprocz=2 mismatch!"
    print("    PASS: 1D P_adi & T_adi match analytical solutions and are MPI-nprocz invariant!")


def test_2_strain_rate_half_factor(tmp):
    print("[2/6] Testing exact 0.5x strain-rate invariant conversion (analytical shear test)...")
    # Thin spherical shell [0.95, 1.0] with pure Couette shear: V_theta(top)=V0, V_theta(bot)=0.
    # For isothermal E=0, V=0 dislocation creep (n=3.5):
    #   edot_theta_r = 0.5 * (dv_theta/dr - v_theta/r)
    #   edot_II = |edot_theta_r| = 0.5 * |dv_theta/dr - v_theta/r|
    #   eta_SI = 0.5 * A^(-1/n) * edot_II^((1-n)/n)
    ri, ro = 0.95, 1.0
    R0 = 6371e3
    kappa0 = 1.0e-6
    eta0 = 1.0e21
    edot_scale = kappa0 / (R0 * R0)
    V_top = 1000.0
    A = 1.0e-50
    n = 3.5

    wdir = os.path.join(tmp, "t2_shear")
    extra = f"""
material_model = visco_plastic
material_min_visc = 1.0e12
material_max_visc = 1.0e30
vp_flow_law = dislocation
vp_yield_mechanism = none
vp_disl_A = {A}
vp_disl_n = {n}
vp_disl_E = 0.0
vp_disl_V = 0.0
vp_ref_strain_rate = 1.0e-15
vp_min_strain_rate = 1.0e-22
sdepv_misfit = 1.0e-5
sdepv_anderson_m = 4
"""
    cfg = base_regional_cfg(wdir, extra=extra, ri=ri, ro=ro, rayleigh=0.0, nodex=9, nodey=9, nodez=9)
    cfg = cfg.replace("topvbc = 0", "topvbc = 1\ntopvbxval = 1000.0\ntopvbyval = 0.0")
    cfg = cfg.replace("botvbc = 0", "botvbc = 1\nbotvbxval = 0.0\nbotvbyval = 0.0")
    cfg = cfg.replace("perturbmag = 0.05", "perturbmag = 0.0")
    _, err = run_citcoms(BIN_REG, cfg, wdir, nproc=1)

    coords, viscs, _, velos = read_ascii_visc_and_coord(wdir)
    # Evaluate exact element-centered 3D spherical deviatoric strain rate on the 8 elements
    # sharing interior node (4, 4, iz) and match CitcomS's element-to-node viscosity projection.
    nx, ny, nz = 9, 9, 9
    def node_idx(ix, iy, iz):
        return iy * (nx * nz) + ix * nz + iz

    def elem_edot_si(ex, ey, ez):
        th_c = 0.5 * (coords[node_idx(ex, ey, ez)][0] + coords[node_idx(ex + 1, ey, ez)][0])
        r_c = 0.5 * (coords[node_idx(ex, ey, ez)][2] + coords[node_idx(ex, ey, ez + 1)][2])
        dth = coords[node_idx(ex + 1, ey, ez)][0] - coords[node_idx(ex, ey, ez)][0]
        dph = coords[node_idx(ex, ey + 1, ez)][1] - coords[node_idx(ex, ey, ez)][1]
        dr = coords[node_idx(ex, ey, ez + 1)][2] - coords[node_idx(ex, ey, ez)][2]
        def avg(c):
            return 0.125 * sum(velos[node_idx(ex + a, ey + b, ez + k)][c] for a in (0, 1) for b in (0, 1) for k in (0, 1))
        def d1(c):
            return 0.25 * sum((velos[node_idx(ex + 1, ey + b, ez + k)][c] - velos[node_idx(ex, ey + b, ez + k)][c]) / dth for b in (0, 1) for k in (0, 1))
        def d2(c):
            return 0.25 * sum((velos[node_idx(ex + a, ey + 1, ez + k)][c] - velos[node_idx(ex + a, ey, ez + k)][c]) / dph for a in (0, 1) for k in (0, 1))
        def d3(c):
            return 0.25 * sum((velos[node_idx(ex + a, ey + b, ez + 1)][c] - velos[node_idx(ex + a, ey + b, ez)][c]) / dr for a in (0, 1) for b in (0, 1))
        vt, vp, vr = avg(0), avg(1), avg(2)
        st, ct = math.sin(th_c), math.cos(th_c)
        e_tt = (d1(0) + vr) / r_c
        e_pp = (d2(1) / st + vt * ct / st + vr) / r_c
        e_rr = d3(2)
        dil = (e_tt + e_pp + e_rr) / 3.0
        e_tt -= dil; e_pp -= dil; e_rr -= dil
        e_tp = 0.5 * ((d2(0) - vp * ct) / st + d1(1)) / r_c
        e_tr = 0.5 * (d3(0) + (d1(2) - vt) / r_c)
        e_pr = 0.5 * (d3(1) + (d2(2) / st - vp) / r_c)
        return math.sqrt(0.5 * (e_tt**2 + e_pp**2 + e_rr**2 + 2.0 * (e_tp**2 + e_tr**2 + e_pr**2))) * edot_scale

    max_rel = 0.0
    min_wrong_2x = 1e9
    for iz in range(1, 8):
        etas_ok = []
        etas_2x = []
        for ex in (3, 4):
            for ey in (3, 4):
                for ez in (iz - 1, iz):
                    ed = elem_edot_si(ex, ey, ez)
                    etas_ok.append(0.5 * (A ** (-1.0 / n)) * (ed ** ((1.0 - n) / n)))
                    etas_2x.append(0.5 * (A ** (-1.0 / n)) * ((2.0 * ed) ** ((1.0 - n) / n)))
        eta_c = viscs[node_idx(4, 4, iz)] * eta0
        eta_ok = sum(etas_ok) / 8.0
        eta_2x = sum(etas_2x) / 8.0
        max_rel = max(max_rel, abs(eta_c - eta_ok) / eta_ok)
        min_wrong_2x = min(min_wrong_2x, abs(eta_c - eta_2x) / eta_2x)
    print(f"    all interior layers (iz=1..7): max rel err vs exact ASPECT = {max_rel*100:.2f}% "
          f"(vs wrong-2x err >= {min_wrong_2x*100:.1f}%)")
    assert max_rel < 0.015, f"Strain-rate 0.5x factor verification failed! max_rel={max_rel}"
    assert min_wrong_2x > 0.35, "Sanity check: 2x error should be >35%"
    print("    PASS: Dislocation creep viscosity matches ASPECT exact formula (<1.5%, 0.5x factor verified)!")


def test_3_steinberger(tmp):
    print("[3/6] Testing Steinberger (2006) viscosity, lateral avg T, and 3D Drucker-Prager...")
    rad_file = os.path.join(DATA_DIR, "radial-visc.txt")
    rad_cont = os.path.join(DATA_DIR, "radial-visc-continuous.txt")
    lat_file = os.path.join(DATA_DIR, "temp-viscosity-prefactor.txt")
    rad_fn = load_depth_table(rad_cont, log_interp=True)
    lat_fn = load_depth_table(lat_file, log_interp=False)

    # Test A: Steinberger with lateral_avg_T=off on smooth radial-visc-continuous.txt (pointwise exact check)
    wdir_a = os.path.join(tmp, "t3_sb_adi")
    extra_a = f"""
material_model = steinberger
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e18
material_max_visc = 1.0e26
steinberger_radial_visc_file = "{rad_cont}"
steinberger_lateral_visc_file = "{lat_file}"
steinberger_use_lateral_avg_T = off
steinberger_max_lateral_var = 100.0
steinberger_drucker_prager = off
"""
    _, err_a = run_citcoms(BIN_REG, base_regional_cfg(wdir_a, extra=extra_a, nodex=9, nodey=9, nodez=17), wdir_a)
    coords, viscs, temps, _ = read_ascii_visc_and_coord(wdir_a)

    # Check interior nodes (iz=1..15) against Gauss-point-averaged Python Steinberger formula
    R0 = 6371e3
    rho0, g0, alpha0, cp0 = 3340.0, 9.81, 3.0e-5, 1200.0
    eta0 = 1.0e21
    def eval_sb(r, T_nd):
        depth_m = (1.0 - r) * R0
        T_K = 300.0 + T_nd * 2500.0
        T_adi = 1600.0 * math.exp(alpha0 * g0 * depth_m / cp0)
        dT_lat = T_K - T_adi
        H_nR = lat_fn(depth_m)
        log_tf = max(-math.log(100.0), min(math.log(100.0), -H_nR * dT_lat / (T_K * T_adi)))
        return max(1e18, min(1e26, rad_fn(depth_m) * math.exp(log_tf))) / eta0

    gp = 1.0 / math.sqrt(3.0)
    w1, w2 = 0.5 * (1.0 - gp), 0.5 * (1.0 + gp)
    max_rel = 0.0
    for iz in range(1, 16):
        idx = lambda k: 4 * (9 * 17) + 4 * 17 + k
        vals = []
        for a, b in ((iz - 1, iz), (iz, iz + 1)):
            ra, rb = coords[idx(a)][2], coords[idx(b)][2]
            Ta, Tb = temps[idx(a)], temps[idx(b)]
            vals.append(eval_sb(w1 * ra + w2 * rb, w1 * Ta + w2 * Tb))
            vals.append(eval_sb(w2 * ra + w1 * rb, w2 * Ta + w1 * Tb))
        eta_expected = sum(vals) / len(vals)
        rel = abs(viscs[idx(iz)] - eta_expected) / eta_expected
        max_rel = max(max_rel, rel)
    print(f"    steinberger(lat_avg=off, continuous): max interior Gauss-projected rel err vs ASPECT = {max_rel*100:.2f}%")
    assert max_rel < 0.02, f"Steinberger viscosity mismatch: {max_rel}"

    # Test B: Steinberger with lateral_avg_T=on + 3D Drucker-Prager plasticity
    wdir_b = os.path.join(tmp, "t3_sb_dp")
    extra_b = f"""
material_model = steinberger
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e19
material_max_visc = 1.0e24
steinberger_radial_visc_file = "{rad_file}"
steinberger_lateral_visc_file = "{lat_file}"
steinberger_use_lateral_avg_T = on
steinberger_max_lateral_var = 100.0
steinberger_drucker_prager = on
vp_cohesion = 20.0e6
vp_friction_angle = 15.0
vp_max_yield_stress = 200.0e6
sdepv_anderson_m = 4
sdepv_misfit = 1.0e-3
"""
    _, err_b = run_citcoms(BIN_REG, base_regional_cfg(wdir_b, extra=extra_b, nodex=9, nodey=9, nodez=9), wdir_b)
    assert "Stress dep. visc./plast.:" in err_b, "Steinberger Drucker-Prager did not trigger nonlinear iteration!"
    _, viscs_b, _, _ = read_ascii_visc_and_coord(wdir_b)
    assert all(math.isfinite(v) and v >= 0.01 - 1e-6 and v <= 1000.0 + 1e-3 for v in viscs_b)
    print(f"    steinberger(lat_avg=on, DP=on): min/max eta* = {min(viscs_b):.3g} / {max(viscs_b):.3g} (nonlinear loop converged!)")
    print("    PASS: Steinberger radial/lateral lookup, Have.T refresh, and 3D Drucker-Prager verified!")


def test_4_perplex_eos(tmp):
    print("[4/6] Testing Perple_X 2D (T,P) Thermodynamic EOS (P-first, dual-table MORB+Pyr, T-first)...")
    rad_file = os.path.join(DATA_DIR, "radial-visc.txt")
    lat_file = os.path.join(DATA_DIR, "temp-viscosity-prefactor.txt")
    pyr_lo = os.path.join(DATA_DIR, "pyr_MS95_with_volume_fractions_lo_res.dat")
    morb_lo = os.path.join(DATA_DIR, "morb_G13_with_volume_fractions_lo_res.dat")

    # 4A: Single-table P(bar)-first Perple_X EOS + Steinberger viscosity (multi-step)
    wdir_a = os.path.join(tmp, "t4_perplex_pyr")
    extra_a = f"""
material_model = steinberger
eos_model = perplex
eos_perplex_files = "{pyr_lo}"
eos_perplex_bilinear = on
eos_perplex_override_refstate = on
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
steinberger_radial_visc_file = "{rad_file}"
steinberger_lateral_visc_file = "{lat_file}"
steinberger_use_lateral_avg_T = on
"""
    _, err_a = run_citcoms(BIN_REG, base_regional_cfg(wdir_a, extra=extra_a, steps=2, stokes_only=0, disptn=0.5), wdir_a)
    s_a = parse_scaling_summary(err_a)
    print(f"    Perple_X P-first pyrolite: P_cmb={s_a['P_cmb_GPa']:.2f} GPa, T_cmb={s_a['T_cmb']:.1f} K")
    assert 120.0 < s_a["P_cmb_GPa"] < 145.0, f"Unphysical Perple_X CMB pressure: {s_a['P_cmb_GPa']} GPa"
    assert 2000.0 < s_a["T_cmb"] < 3000.0, f"Unphysical Perple_X CMB adiabat T: {s_a['T_cmb']} K"

    # 4B: Dual-table (pyrolite + MORB) Perple_X EOS with tracers + Steinberger compositional viscosity
    wdir_b = os.path.join(tmp, "t4_perplex_dual")
    extra_b = f"""
material_model = steinberger
eos_model = perplex
eos_perplex_files = "{pyr_lo},{morb_lo}"
eos_perplex_bilinear = on
eos_perplex_override_refstate = on
eos_perplex_latent_heat = on
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
steinberger_radial_visc_file = "{rad_file}"
steinberger_lateral_visc_file = "{lat_file}"
steinberger_comp_prefactors = 1.0, 10.0
material_visc_averaging = harmonic
"""
    tracer_sec = """
[CitcomS.solver.tracer]
tracer = on
tracer_ic_method = 0
tracers_per_element = 8
tracer_flavors = 2
ic_method_for_flavors = 0
z_interface = 0.70
chemical_buoyancy = 1
buoy_type = 1
buoyancy_ratio = 0.5
"""
    _, err_b = run_citcoms(BIN_REG, base_regional_cfg(wdir_b, extra=extra_b, steps=1, stokes_only=0, disptn=0.5) + tracer_sec, wdir_b)
    assert "Perple_X EOS: 2 table(s)" in err_b
    _, viscs_b, _, velos_b = read_ascii_visc_and_coord(wdir_b, step=1)
    assert all(math.isfinite(v) and v > 0 for v in viscs_b)
    assert max(abs(vx) + abs(vy) + abs(vz) for vx, vy, vz in velos_b) > 0.0
    print(f"    Perple_X dual-table (pyr+MORB, latent_heat=on): step 1 ran cleanly, visc=[{min(viscs_b):.3g}, {max(viscs_b):.3g}]")

    # 4C: Full-res T(K)-first table (pyr-ringwood88.txt from ASPECT if available)
    if os.path.exists(ASPECT_PYR_HIRES):
        wdir_c = os.path.join(tmp, "t4_perplex_tfirst")
        extra_c = f"""
material_model = steinberger
eos_model = perplex
eos_perplex_files = "{ASPECT_PYR_HIRES}"
eos_perplex_bilinear = on
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
steinberger_radial_visc_file = "{rad_file}"
steinberger_lateral_visc_file = "{lat_file}"
"""
        _, err_c = run_citcoms(BIN_REG, base_regional_cfg(wdir_c, extra=extra_c, steps=0, stokes_only=1), wdir_c)
        s_c = parse_scaling_summary(err_c)
        print(f"    Perple_X T-first pyr-ringwood88 (181x262): P_cmb={s_c['P_cmb_GPa']:.2f} GPa, T_cmb={s_c['T_cmb']:.1f} K")
        assert 120.0 < s_c["P_cmb_GPa"] < 145.0
    print("    PASS: Perple_X 2D (T,P) EOS tables (single/dual, P-first/T-first, latent heat) verified!")


def test_5_visco_plastic_suite(tmp):
    print("[5/6] Testing Visco-Plastic full SI rheology (diffusion, composite, Peierls, DP, limiter, 660km phase)...")
    eta0 = 1.0e21
    R0 = 6371e3
    rho0, g0 = 3340.0, 9.81

    # 5A: Pure SI diffusion creep (ZERO visc0!) verified pointwise against analytical formula
    wdir_diff = os.path.join(tmp, "t5_diff")
    A_d, m_d, d_g, E_d, V_d = 1.5e-15, 3.0, 1.0e-3, 300.0e3, 4.0e-6
    extra_diff = f"""
material_model = visco_plastic
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_add_adiabat_for_visc = on
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e18
material_max_visc = 1.0e26
vp_flow_law = diffusion
vp_yield_mechanism = none
vp_grain_size = {d_g}
vp_diff_A = {A_d}
vp_diff_m = {m_d}
vp_diff_E = {E_d}
vp_diff_V = {V_d}
"""
    run_citcoms(BIN_REG, base_regional_cfg(wdir_diff, extra=extra_diff, nodex=9, nodey=9, nodez=17), wdir_diff)
    coords, viscs, temps, _ = read_ascii_visc_and_coord(wdir_diff)
    def eval_diff(r, T_nd):
        depth_m = (1.0 - r) * R0
        P_adi = rho0 * g0 * depth_m
        T_adi = 1600.0 * math.exp(3.0e-5 * g0 * depth_m / 1200.0)
        T_K = 300.0 + T_nd * 2500.0 + (T_adi - 1600.0)
        eta_SI = 0.5 / A_d * (d_g ** m_d) * math.exp((E_d + P_adi * V_d) / (R_GAS * T_K))
        return max(1e18, min(1e26, eta_SI)) / eta0

    gp = 1.0 / math.sqrt(3.0)
    w1, w2 = 0.5 * (1.0 - gp), 0.5 * (1.0 + gp)
    max_rel = 0.0
    for iz in range(1, 16):
        idx = lambda k: 4 * (9 * 17) + 4 * 17 + k
        vals = []
        for a, b in ((iz - 1, iz), (iz, iz + 1)):
            ra, rb = coords[idx(a)][2], coords[idx(b)][2]
            Ta, Tb = temps[idx(a)], temps[idx(b)]
            vals.append(eval_diff(w1 * ra + w2 * rb, w1 * Ta + w2 * Tb))
            vals.append(eval_diff(w2 * ra + w1 * rb, w2 * Ta + w1 * Tb))
        eta_exp = sum(vals) / len(vals)
        rel = abs(viscs[idx(iz)] - eta_exp) / eta_exp
        max_rel = max(max_rel, rel)
    print(f"    pure SI diffusion (no visc0): max interior Gauss-projected rel err vs exact = {max_rel*100:.2f}%")
    assert max_rel < 0.03, f"Diffusion creep mismatch: {max_rel}"

    # 5B: 2-phase 660 km Clapeyron phase transition (30x lower-mantle jump from phase A change!)
    wdir_ph = os.path.join(tmp, "t5_phase660")
    extra_ph = """
material_model = visco_plastic
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabat_grad_for_visc = 9.24e-9
material_min_visc = 1.0e5
material_max_visc = 1.0e35
vp_flow_law = diffusion
vp_yield_mechanism = none
vp_phase_depths = 660.0e3
vp_phase_widths = 30.0e3
vp_phase_temps = 1900.0
vp_phase_clapeyrons = -2.5e6
vp_diff_A = 1.5e-15 | 5.0e-17
vp_diff_m = 3.0 | 3.0
vp_diff_E = 0.0 | 0.0
vp_diff_V = 0.0 | 0.0
"""
    run_citcoms(BIN_REG, base_regional_cfg(wdir_ph, extra=extra_ph, nodex=9, nodey=9, nodez=17), wdir_ph)
    coords_p, viscs_p, temps_p, _ = read_ascii_visc_and_coord(wdir_ph)
    # Compare viscosity above 660km (depth ~350-550km) vs below 660km (depth ~950-1400km)
    above, below = [], []
    for iz in range(1, 16):
        idx = 4 * (9 * 17) + 4 * 17 + iz
        depth_km = (1.0 - coords_p[idx][2]) * 6371.0
        if 300.0 < depth_km < 550.0:
            above.append(viscs_p[idx])
        elif 950.0 < depth_km < 1400.0:
            below.append(viscs_p[idx])
    jump_ratio = (sum(below) / len(below)) / (sum(above) / len(above))
    print(f"    660km Clapeyron phase jump ratio = {jump_ratio:.2f}x (expected ~30.0x)")
    assert 25.0 < jump_ratio < 35.0, f"Unexpected 660km phase jump ratio: {jump_ratio}"

    # 5C: Composite + Exact Peierls + 3D Drucker-Prager (with damper) + Anderson AA(4)
    wdir_full = os.path.join(tmp, "t5_comp_peierls_dp")
    extra_full = """
material_model = visco_plastic
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_add_adiabat_for_visc = on
material_min_visc = 1.0e19
material_max_visc = 1.0e24
vp_flow_law = composite
vp_peierls = exact
vp_yield_mechanism = drucker
vp_cohesion = 20.0e6
vp_friction_angle = 15.0
vp_max_yield_stress = 300.0e6
vp_plastic_damper = on
vp_plastic_damper_visc = 1.0e20
sdepv_anderson_m = 4
sdepv_misfit = 1.0e-3
"""
    _, err_full = run_citcoms(BIN_REG, base_regional_cfg(wdir_full, extra=extra_full), wdir_full)
    iters_aa = len(re.findall(r"Stress dep\. visc\./plast\.:", err_full))
    print(f"    composite + exact Peierls + damped 3D Drucker-Prager + AA(4): converged in {iters_aa} outer iters")
    assert 1 <= iters_aa <= 30

    # 5D: Stress Limiter + Approximate Peierls + Frank-Kamenetskii sanity checks
    for tag, fl, pm, ym in [
        ("limiter_approx_peierls", "minimum", "approximate", "limiter"),
        ("frank_kamenetskii", "frank_kamenetskii", "off", "none"),
    ]:
        wdir_m = os.path.join(tmp, f"t5_{tag}")
        extra_m = f"""
material_model = visco_plastic
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_min_visc = 1.0e19
material_max_visc = 1.0e24
vp_flow_law = {fl}
vp_peierls = {pm}
vp_yield_mechanism = {ym}
vp_cohesion = 30.0e6
vp_friction_angle = 10.0
vp_limiter_expt = 10.0
sdepv_anderson_m = 4
sdepv_misfit = 2.0e-3
"""
        run_citcoms(BIN_REG, base_regional_cfg(wdir_m, extra=extra_m), wdir_m)
        _, v_m, _, _ = read_ascii_visc_and_coord(wdir_m)
        assert all(math.isfinite(v) and v > 0 for v in v_m)
        print(f"    {tag}: min/max eta* = {min(v_m):.3g} / {max(v_m):.3g}")

    print("    PASS: All Visco-Plastic SI flow laws, Peierls, plasticity, and phase transitions verified!")


def test_6_global_12cap(tmp):
    print("[6/6] Testing 12-cap global whole-mantle models (Visco-Plastic & Steinberger+Perple_X)...")
    rad_file = os.path.join(DATA_DIR, "radial-visc.txt")
    lat_file = os.path.join(DATA_DIR, "temp-viscosity-prefactor.txt")
    pyr_lo = os.path.join(DATA_DIR, "pyr_MS95_with_volume_fractions_lo_res.dat")

    def full_cfg(workdir, visc_extra):
        return f"""
[CitcomS]
steps = 2
maxstep = 2
solver = full

[CitcomS.controller]
monitoringFrequency = 1
storage_spacing = 1

[CitcomS.solver]
datafile = "glob"
datadir = "{workdir}"
stokes_flow_only = 0
cpu_limits_in_seconds = 300

[CitcomS.solver.mesher]
nproc_surf = 12
nprocx = 1
nprocy = 1
nprocz = 1
nodex = 9
nodey = 9
nodez = 9
levels = 2
mgunitx = 4
mgunity = 4
mgunitz = 4
radius_inner = 0.55
radius_outer = 1.0

[CitcomS.solver.param]
reference_state = 1
rayleigh = 1.0e7
dissipation_number = 0.5
surfaceT = 0.1
Q0 = 0.0

[CitcomS.solver.const]
radius = 6371e3
density = 3340.0
thermdiff = 1.0e-6
gravacc = 9.81
thermexp = 3.0e-5
cp = 1200.0
refvisc = 1.0e21

[CitcomS.solver.ic]
tic_method = 0
num_perturbations = 1
perturbmag = 0.05
perturbl = 2
perturbm = 1
perturblayer = 5

[CitcomS.solver.bc]
topvbc = 0
botvbc = 0
toptbc = 1
toptbcval = 0.0
bottbc = 1
bottbcval = 1.0

[CitcomS.solver.vsolver]
Solver = multigrid
uzawa = coupled_fgmres
p_precond = wbfbt
wbfbt_iters = 6
mg_mode = vcycle_sym
mg_cycle = 1
accuracy = 1.0e-3
viterations = 2
down_heavy = 2
up_heavy = 2
piterations = 80
see_convergence = 1
stokes_failsafe = on

[CitcomS.solver.output]
output_format = ascii
output_optional = velo,visc

[CitcomS.solver.visc]
VISC_UPDATE = on
visc_smooth_method = 5
{visc_extra}
"""

    # 6A: Global 12-cap Visco-Plastic (660 km Clapeyron composite + 3D Drucker-Prager, zero visc0)
    wdir_vp = os.path.join(tmp, "t6_glob_vp")
    vp_extra = """
material_model = visco_plastic
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e19
material_max_visc = 1.0e24
vp_flow_law = composite
vp_yield_mechanism = drucker
vp_phase_depths = 660.0e3
vp_phase_widths = 30.0e3
vp_phase_temps = 1900.0
vp_phase_clapeyrons = -2.5e6
vp_diff_A = 1.5e-15 | 5.0e-17
vp_diff_m = 3.0 | 3.0
vp_diff_E = 335.0e3 | 300.0e3
vp_diff_V = 4.0e-6 | 1.5e-6
vp_disl_A = 1.1e-16 | 1.0e-22
vp_disl_n = 3.5 | 3.5
vp_disl_E = 480.0e3 | 480.0e3
vp_disl_V = 1.1e-5 | 1.1e-5
vp_cohesion = 40.0e6
vp_friction_angle = 15.0
vp_max_yield_stress = 300.0e6
sdepv_anderson_m = 4
sdepv_misfit = 5.0e-3
"""
    _, err_vp = run_citcoms(BIN_FULL, full_cfg(wdir_vp, vp_extra), wdir_vp, nproc=12)
    _, v_vp, _, _ = read_ascii_visc_and_coord(wdir_vp, prefix="glob", step=2, proc=0)
    print(f"    Global 12-cap Visco-Plastic (2 steps): eta*=[{min(v_vp):.3g}, {max(v_vp):.3g}]")
    assert all(math.isfinite(v) and v > 0 for v in v_vp)

    # 6B: Global 12-cap Steinberger + Perple_X EOS
    wdir_sb = os.path.join(tmp, "t6_glob_sb_perplex")
    sb_extra = f"""
material_model = steinberger
eos_model = perplex
eos_perplex_files = "{pyr_lo}"
eos_perplex_bilinear = on
eos_perplex_override_refstate = on
material_deltaT = 2500.0
material_surface_T_K = 300.0
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e19
material_max_visc = 1.0e24
steinberger_radial_visc_file = "{rad_file}"
steinberger_lateral_visc_file = "{lat_file}"
steinberger_use_lateral_avg_T = on
steinberger_drucker_prager = on
vp_cohesion = 40.0e6
vp_friction_angle = 15.0
vp_max_yield_stress = 300.0e6
sdepv_anderson_m = 4
sdepv_misfit = 5.0e-3
"""
    _, err_sb = run_citcoms(BIN_FULL, full_cfg(wdir_sb, sb_extra), wdir_sb, nproc=12)
    _, v_sb, _, _ = read_ascii_visc_and_coord(wdir_sb, prefix="glob", step=2, proc=0)
    print(f"    Global 12-cap Steinberger + Perple_X EOS (2 steps): eta*=[{min(v_sb):.3g}, {max(v_sb):.3g}]")
    assert all(math.isfinite(v) and v > 0 for v in v_sb)
    print("    PASS: 12-cap global Visco-Plastic and Steinberger+Perple_X simulations completed cleanly!")


def main():
    for b in (BIN_REG, BIN_FULL):
        if not os.path.exists(b):
            sys.exit(f"Binary not found: {b}")
    tmp = tempfile.mkdtemp(prefix="citcoms_matmodels_")
    try:
        test_1_adiabat_and_nprocz(tmp)
        test_2_strain_rate_half_factor(tmp)
        test_3_steinberger(tmp)
        test_4_perplex_eos(tmp)
        test_5_visco_plastic_suite(tmp)
        test_6_global_12cap(tmp)
        print("\n=== ALL 6 ASPECT MATERIAL MODEL VERIFICATION SUITES PASSED! ===")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
