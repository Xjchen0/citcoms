# Modernized Stokes & Multigrid Solver Engine

← Back to [README](../README.md) | Physical Rheologies: **[Physical Material Models & Perple_X EOS](material_models.md)**

---

## 1. Zero-Drift Optimizations (Always On)

These structural improvements preserve 100% numerical equivalence with legacy CitcomS while reducing communication and memory overhead:
- **MPI Allreduce Fusion**: Fuses 5 consecutive Uzawa norm reductions into 1 (`global_stokes_norms`) and 2 upward multigrid reductions into 1 (`global_vdot2`).
- **Persistent Solver Workspaces**: Eliminates per-step heap allocations across `multi_grid`, `conj_grad`, and outer Stokes solvers.
- **O(1) Static Stiffness Assembly LUT**: Precomputes `Node_map` indices for `construct_node_ks()`, replacing inner linear scans.
- **SIMD-Friendly Kernels**: Register-accumulated `gauss_seidel` and `n_assemble_del2_u`, single-pass outer-element `assemble_div_u`/`assemble_c_u`, and cached advection-diffusion spherical metrics.

---

## 2. Recommended Configurations for Complex Material Models (Opt-in)

Legacy `.cfg` files without these keys preserve 100% original defaults (`uzawa=cg`, `inner_solver=mg`, `mg_mode=fmg`, `mg_smoother=scalar_gs`, `coarse_solver=gs`, `p_precond=bpi`, `inner_rel_tol=0.0`).

### Recipe A: High-Precision Augmented-Lagrangian Flexible CG (Recommended for Strong Viscosity Contrasts $10^4\text{–}10^6$, `rheol=118` + `CDEPV=1`, 4D Assimilation)
Volume-normalized `aug_gamma` keeps the augmented-Lagrangian penalty mesh-independent across all resolutions (`48³`, `65×129×129`, etc.), while `inner_solver=mg_fcg` eliminates isolated viscosity-jump eigenmodes inside the velocity solve and CGS2 `uzawa=fcg` prevents CG wandering:

```ini
Solver=multigrid
node_assemble=1
precond=1
aug_lagr=on
aug_gamma=5.0                    # Mesh-independent dimensionless AL penalty (2.0-10.0)
uzawa=fcg                        # CGS2 Flexible CG (no restart cliff, tolerates inexact MG)
fcg_mmax=15
inner_solver=mg_fcg              # Krylov-accelerated linear V-cycle for K*u=f
inner_rel_tol=0.02
p_precond=visc_mass              # Exact Schur inverse approximation under aug_gamma
mg_mode=vcycle_sym               # Strictly linear symmetric V-cycle
mg_smoother=block3x3_sgs         # Exact-adjoint 3x3 coupled nodal symmetric Gauss-Seidel
coarse_solver=cg                 # Automatic >=40-iter coarse PCG solve
visc_smooth_method=4             # 4 = geometric mean (or 5 = harmonic mean for weak shear zones)
stokes_extrapolate=on            # Guarded 2nd-order (V, P) initial-guess extrapolation
stokes_failsafe=on               # Auto coupled_fgmres recovery & hard abort before thermal blowup
```

### Recipe B: Monolithic Block-Triangular Coupled FGMRES (Ultra-Low V-Cycle Count, Zero Momentum Drift, Incompressible & Compressible ALA)
Solves the full coupled saddle-point system $[K, G; D, 0]$ directly using only **1–2 V-cycles per outer iteration**, explicitly minimizing both momentum and continuity residuals simultaneously with zero hidden momentum drift:

```ini
Solver=multigrid
node_assemble=1
precond=1
aug_lagr=on
aug_number=2.0e3
uzawa=coupled_fgmres             # Monolithic Block-Triangular Coupled FGMRES + LGMRES(k)
fgmres_restart=40
lgmres_k=3                       # Retain 3 error-approximation vectors across restarts
p_precond=visc_mass              # Or wbfbt (Weighted-BFBT) for extreme lateral viscosity jumps
wbfbt_iters=8
mg_mode=vcycle_sym
mg_smoother=block3x3_sgs
coarse_solver=cg
inner_mg_cycles=1                # Only 1 linear V-cycle per outer step (or 2 with inner_solver=mg_fcg)
visc_smooth_method=4
stokes_extrapolate=on
stokes_failsafe=on
```

> **Precision Tip for Complex Rheologies**: For models with extreme viscosity contrasts ($> 10^4$), strong `aug_gamma`, or strain-rate-dependent plasticity (`SDEPV`/`PDEPV`), compile with `-DCITCOMS_DOUBLE_MATRIX=ON` so stiffness and divergence matrices (`Eqn_k`, `elt_del`) use 64-bit `double` instead of 32-bit `float`.

---

## 3. Complete Solver Parameter Reference Table

| Parameter | Options (Default First) | Description |
|---|---|---|
| `uzawa` | `cg`, `cg_pr`, `fcg`, `minres`, `fgmres`, `lgmres`, `coupled_fgmres`, `bicg` | Outer Stokes solver: `cg_pr` (Polak-Ribière+ self-healing CG), `fcg` (CGS2 Flexible CG), `minres` (monotonic Preconditioned MINRES), `fgmres`/`lgmres` (jump-guarded Schur FGMRES with LGMRES error augmentation), `coupled_fgmres` (Monolithic Block-Triangular Saddle-Point FGMRES for BA/EBA/ALA) |
| `inner_solver` | `mg`, `mg_pcg`, `mg_fcg` | Inner velocity solver for $K u = f$: standalone MG (`mg`), V-cycle-preconditioned PCG (`mg_pcg`), or FCG(5) (`mg_fcg`, eliminates isolated high-contrast eigenmodes) |
| `inner_rel_tol` | `0.0` (disabled) | Relative inner momentum tolerance $\text{tol} \cdot \lVert r_0 \rVert_2$; recommended `0.01`–`0.02` with `fcg`/`cg_pr`/`minres` |
| `fcg_mmax` | `10` | CGS2 truncation window $m_{\max}$ for Flexible CG (`uzawa=fcg`) |
| `fgmres_restart` | `30` | Restart dimension $m$ for `fgmres` / `lgmres` / `coupled_fgmres` |
| `lgmres_k` | `0` (`3` for `lgmres` / `coupled_fgmres`) | Number of cycle error-approximation vectors retained across restarts (LGMRES) |
| `residual_refresh_every` | `0` (auto) | Periodic true physical divergence refresh interval for `fcg` / `cg_pr` |
| `inner_mg_cycles` | `0` (tolerance-driven) | Fixed inner MG/Krylov cycle cap (`1`–`2` recommended with `coupled_fgmres`) |
| `p_precond` | `bpi`, `visc_mass`, `wbfbt` | Pressure Schur preconditioner: diagonal `bpi`, viscosity mass `visc_mass`, or matrix-free **Weighted-BFBT** (`wbfbt`: $L_p^{-1}(G^T D_w^{-1} K D_w^{-1} G)L_p^{-1}$) |
| `wbfbt_iters` | `8` | Inner Jacobi-PCG iterations for $L_p^{-1}$ in `p_precond=wbfbt` |
| `aug_gamma` | `0.0` (uses `aug_number`) | Mesh-independent dimensionless augmented-Lagrangian penalty ($\eta_e \cdot \text{aug\_gamma} / V_e$); automatically enables `aug_lagr=on` |
| `mg_mode` | `fmg`, `vcycle`, `vcycle_sym` | Multigrid cycle mode (`vcycle_sym` removes nonlinear upward scaling for strictly linear symmetric preconditioning) |
| `mg_smoother` | `scalar_gs`, `block3x3_gs`, `block3x3_sgs`, `chebyshev` | Multigrid velocity smoother (`block3x3_sgs` uses exact-adjoint forward/backward sweeps; `chebyshev` is MPI-rank-count invariant) |
| `coarse_solver` | `gs`, `cg` | Coarsest-level solver at `levmin` (`cg` auto-scales to $\ge 40$ iterations with relative early exit) |
| `visc_smooth_method` | `0`, `1`, `2`, `3`, `4`, `5` | `4` = geometric-mean element coarsening; `5` = harmonic-mean element coarsening (preserves weak plate boundaries & shear channels) |
| `stokes_extrapolate` | `off`, `on` | Guarded 2nd-order velocity & pressure initial-guess extrapolation across timesteps (reverts automatically on abrupt BC jumps) |
| `stokes_failsafe` | `off`, `on` | Auto-triggers `coupled_fgmres` recovery if primary Stokes solver stalls, and aborts cleanly if `div/v > stokes_max_div` before energy step |
| `stokes_max_div` | `0.5` | Hard physical divergence ceiling enforced by `stokes_failsafe=on` |
| `sdepv_anderson_m` | `0` (legacy Picard) | Log-viscosity Anderson Acceleration window ($m = 3\text{–}5$) for nonlinear strain-rate/plasticity iterations |
| `sdepv_visc_relax` | `1.0` | Log-viscosity under-relaxation factor $\omega \in (0, 1]$ for nonlinear viscosity iterations |

> **4D Internal Velocity Assimilation (`internal_vbcs_file=on`)**: Fully Dirichlet-locked interior slab elements (all 8 corner nodes constrained in `VBX|VBY|VBZ`) are automatically detected and masked out of the pressure preconditioner and divergence norm, preventing unbounded pressure growth and convergence deadlocks.
