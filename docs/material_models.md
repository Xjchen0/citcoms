# Physical Material Models & Perple_X EOS (ASPECT-Compatible)

← Back to [README](../README.md) | Recommended Solvers: **[Modern Stokes & Multigrid Solvers](stokes_solvers.md)**

---

`citcoms_cpp` provides opt-in, SI-unit physical material models adapted from **ASPECT** so that mantle viscosity, yielding, and thermodynamic density can emerge directly from laboratory creep laws, hydrostatic/adiabatic pressure, temperature, strain rate, phase transitions, and Perple_X tables — without requiring artificial depth-layer prefactors (`visc0`).

All legacy CitcomS configurations (`material_model=legacy`, `eos_model=legacy`) remain 100% unchanged by default.

---

## 1. Non-Dimensional ↔ SI Scaling Bridge

CitcomS solves dimensionless conservation equations while laboratory flow laws and Perple_X tables use SI units. The material model layer handles all conversions automatically and prints a startup scaling table on rank 0:

| Quantity | CitcomS Variable | SI Conversion Used Internally |
| :--- | :--- | :--- |
| Depth | $`r^* \in [r_i^*, r_o^*]`$ | $`z = (r_o^* - r^*) R_0`$, where $`R_0 = \text{radius}`$ (m) |
| Temperature contrast | `ref_temperature` (from `rayleigh`) | $`\Delta T = \text{material\_deltaT}`$ if $>0$, else `ref_temperature` |
| Surface temperature | `surfaceT` ($`T_{\text{surf}}^*`$) | $`T_{\text{surf,K}} = \text{material\_surface\_T\_K}`$ if $\ge 0$, else $`T_{\text{surf}}^* \Delta T`$ |
| Absolute temperature | $`T^*`$ (`E->T`) | $`T_{\text{K}} = T_{\text{surf,K}} + T^* \Delta T + \Delta T_{\text{adi,corr}}(r)`$ |
| 1D Hydrostatic pressure | `E->refstate.P_adi` | Integrated downward from $`P_{\text{surf}}`$ via $`\mathrm{d}P/\mathrm{d}z = \rho(r) g(r)`$ |
| 1D Adiabatic temperature | `E->refstate.T_adi` | Integrated downward from `material_adiabatic_surface_T` via $`\mathrm{d}\ln T/\mathrm{d}z = \alpha g / C_p`$ |
| Dynamic pressure | $`P^*`$ (`E->P`) | $`P_{\text{dyn}} = P^* \cdot \eta_0 \kappa_0 / R_0^2`$ |
| Effective strain rate | `strain_rate_2_inv(..., 1)` ($`= 2\dot{\varepsilon}_{II}^*`$) | $`\dot{\varepsilon}_{II} = \max\left(\frac{1}{2}\,\text{EEDOT}\cdot \kappa_0 / R_0^2,\; \dot{\varepsilon}_{\min}\right)`$ |
| Effective viscosity | `E->EVI` ($`\eta^*`$) | $`\eta^* = \eta_{\text{SI}} / \eta_0`$, where $`\eta_0 = \text{refvisc}`$ ($\text{Pa}\cdot\text{s}$) |

> **Boussinesq (`dissipation_number=0`) Note**: In Boussinesq runs, `E->T` represents potential temperature without an adiabatic gradient. Set `material_add_adiabat_for_visc=on` (uses the integrated $`T_{\text{adi}}(r) - T_{\text{adi}}(r_o)`$) or `material_adiabat_grad_for_visc=9.24e-9` (K/Pa) so realistic activation volumes $V_a > 0$ see realistic deep-mantle temperatures. In EBA/ALA runs (`dissipation_number > 0`), leave both off because `E->T` already includes adiabatic heating.

---

## 2. Steinberger & Calderwood (2006) Model (`material_model=steinberger`)

Separates a 1D geoid/mineral-physics radial viscosity profile $\eta_r(z)$ from 3D lateral thermal perturbations, compositional prefactors, and optional 3D Drucker-Prager yielding:

$$\eta_{\text{visc}}(z, T, C) = \eta_r(z) \cdot \operatorname{clamp}\!\left(\exp\!\left[-\frac{(H/nR)(z)\,\Delta T_{\text{lat}}}{T_{\text{K}}\,T_{\text{adi}}(z)}\right],\; \frac{1}{\Delta\eta_{\max}},\; \Delta\eta_{\max}\right) \cdot \eta_{\text{comp}}(C)$$

- Radial viscosity (`steinberger_radial_visc_file`) uses **log-linear interpolation** over arbitrary depth spacing; lateral enthalpy (`steinberger_lateral_visc_file`) uses linear interpolation.
- When `steinberger_use_lateral_avg_T=on` (default), `E->Have.T` is refreshed immediately inside every viscosity evaluation so $`\Delta T_{\text{lat}} = T_{\text{K}} - \bar{T}_{\text{K}}(r)`$ is always up to date; when `off`, $`\Delta T_{\text{lat}} = T_{\text{K}} - T_{\text{adi}}(r)`$.
- Bundled standard tables live in `data/material_models/steinberger/` (`radial-visc.txt`, `radial-visc-continuous.txt`, `radial-visc-simple.txt`, `temp-viscosity-prefactor.txt`).

---

## 3. Visco-Plastic SI Physical Rheology (`material_model=visco_plastic`)

Eliminates forced `visc0` depth prefactors completely. Effective viscosity is computed directly in SI units from mineral-physics flow laws:

- **Diffusion creep** ($n=1$): $`\eta_{\text{diff}} = \frac{1}{2} A_{\text{diff}}^{-1} d^{m_{\text{diff}}} \exp\!\left(\frac{E_{\text{diff}} + P V_{\text{diff}}}{R T_{\text{K}}}\right)`$
- **Dislocation creep** ($n>1$): $`\eta_{\text{disl}} = \frac{1}{2} A_{\text{disl}}^{-1/n} \dot{\varepsilon}_{II}^{(1-n)/n} \exp\!\left(\frac{E_{\text{disl}} + P V_{\text{disl}}}{n R T_{\text{K}}}\right)`$
- **Flow law combination** (`vp_flow_law`): `composite` ($`(\eta_{\text{diff}}^{-1} + \eta_{\text{disl}}^{-1})^{-1}`$), `diffusion`, `dislocation`, `minimum` ($`\min(\eta_{\text{diff}}, \eta_{\text{disl}})`$), or `frank_kamenetskii`.
- **Optional Peierls creep** (`vp_peierls=off | approximate | exact`): combined in harmonic series with $`\eta_{\text{visc}}`$; `exact` solves the implicit Peierls equation in log-stress space via Newton-Raphson.
- **Plasticity / Yielding** (`vp_yield_mechanism=drucker | limiter | none`):
  - **3D Drucker-Prager** (middle-circumscribing Mohr-Coulomb): $`\sigma_y = \min\!\left(\frac{6 C \cos\phi + 6 P \sin\phi}{\sqrt{3}(3 + \sin\phi)}\,f_y,\; \sigma_{y,\max}\right)`$, $`\eta_y = \frac{\sigma_y}{2\dot{\varepsilon}_{II}}`$, with optional stabilizing viscous damper (`vp_plastic_damper=on`, `vp_plastic_damper_visc`).
  - **Stress Limiter** (`vp_yield_mechanism=limiter`): $`\eta_{\text{lim}} = \frac{\sigma_y}{2\dot{\varepsilon}_{\text{ref}}}\left(\frac{\dot{\varepsilon}_{II}}{\dot{\varepsilon}_{\text{ref}}}\right)^{1/n_y - 1}`$, $`\eta_{\text{eff}} = (\eta_{\text{visc}}^{-1} + \eta_{\text{lim}}^{-1})^{-1}`$.
- **Smooth $P\text{-}T$ Clapeyron Phase Transitions** (physical replacement for `visc0`):
  - Define 0 or more transitions via `vp_phase_depths`, `vp_phase_widths`, `vp_phase_temps`, `vp_phase_clapeyrons` (Pa/K).
  - Specify multi-composition and multi-phase parameter arrays using `,` between compositions (`background, comp1, ...`) and `|` between phases (`phase0 | phase1 | ...`). A single entry broadcasts automatically.
  - Prefactors ($A$) and min/max viscosities use logarithmic phase averaging; activation energies/volumes, exponents, and plasticity parameters use linear phase averaging.
- **Multi-Composition Averaging** (`material_visc_averaging`): `harmonic` (default), `arithmetic`, `geometric`, or `maximum_composition`.
- **Optional Strain Weakening**: When `vp_strain_weakening=on` and `track_strain=on`, linearly weakens cohesion, friction angle, and pre-yield viscosity across `[vp_sw_start, vp_sw_end]`.

---

## 4. Perple_X 2D $(T, P)$ Thermodynamic EOS (`eos_model=perplex`)

Can be paired with `steinberger`, `visco_plastic`, or `legacy` viscosity:

- Reads standard ASPECT/Perple_X 2D grid tables (`T(K)`-first or `P(bar)`-first, with automatic `NaN` fallback and bilinear or nearest-neighbor interpolation).
- Supports 1 background table (e.g., pyrolite) or $1 + N_{\text{comp}}$ tables (e.g., pyrolite + MORB, converting tracer mass fractions to volume fractions via $v_j \propto m_j / \rho_j$).
- Integrates a self-consistent 1D adiabatic profile $(P_{\text{adi}}, T_{\text{adi}}, \rho_{\text{adi}}, \alpha_{\text{adi}}, C_{p,\text{adi}})$ along the global radial mesh and optionally overrides `E->refstate` (`eos_perplex_override_refstate=on`).
- Computes nodal buoyancy directly from tabulated density:
  $$B^*(\mathbf{x}) = -\mathrm{Ra}\,\frac{\rho(T_{\text{K}}, P_{\text{adi}}, C) - \rho_{\text{adi}}(r)}{\rho_0 \alpha_0 \Delta T}$$
  automatically capturing thermal expansion, chemical density contrasts, and 410/660/post-perovskite phase transitions.
- Bundled lo-res tables in `data/material_models/steinberger/`: `pyr_MS95_with_volume_fractions_lo_res.dat` and `morb_G13_with_volume_fractions_lo_res.dat`.

---

## 5. Parameter Reference (`[CitcomS.solver.visc]`)

> Only file/path parameters use quotes (`"..."`); numeric, boolean, and keyword parameters do not require quotes.

### Core & Scaling Parameters
| Parameter | Default | Units / Options | Description |
| :--- | :--- | :--- | :--- |
| `material_model` | `legacy` | `legacy`, `steinberger`, `visco_plastic` | Active rheology engine |
| `eos_model` | `legacy` | `legacy`, `perplex` | Active equation of state |
| `material_deltaT` | `0.0` | K (`0` = auto `ref_temperature`) | Temperature contrast $\Delta T$ |
| `material_surface_T_K` | `-1.0` | K (`<0` = auto `surfaceT * Delta_T`) | Absolute surface temperature |
| `material_adiabatic_surface_T` | `1600.0` | K | Surface potential temperature for 1D adiabat |
| `material_surface_pressure` | `0.0` | Pa | Surface hydrostatic pressure |
| `material_adiabat_grad_for_visc` | `0.0` | K/Pa | Optional linear adiabat added to $T_{\text{K}}$ for Boussinesq viscosity |
| `material_add_adiabat_for_visc` | `off` | `on` / `off` | Add $T_{\text{adi}}(r) - T_{\text{adi}}(r_o)$ when `dissipation_number=0` |
| `material_min_visc` / `material_max_visc` | `1e19` / `1e24` | $\text{Pa}\cdot\text{s}$ | Global SI viscosity cutoffs |
| `material_visc_averaging` | `harmonic` | `harmonic`, `arithmetic`, `geometric`, `maximum_composition` | Multi-composition viscosity averaging |
| `sdepv_iter_max` | `50` | integer | Maximum nonlinear Picard/Anderson iterations |

### Steinberger & Perple_X Parameters
| Parameter | Default | Description |
| :--- | :--- | :--- |
| `steinberger_radial_visc_file` | `"data/material_models/steinberger/radial-visc.txt"` | 1D radial viscosity table (`visc [Pa*s] depth [km]`) |
| `steinberger_lateral_visc_file` | `"data/material_models/steinberger/temp-viscosity-prefactor.txt"` | 1D enthalpy table (`H/nR [K] depth [km]`) |
| `steinberger_use_lateral_avg_T` | `on` | Use live `E->Have.T` (`on`) vs `T_adi` (`off`) for $\Delta T_{\text{lat}}$ |
| `steinberger_max_lateral_var` | `100.0` | Clamp thermal prefactor to `[1/M, M]` |
| `steinberger_comp_prefactors` | `1.0` | Comma-separated viscosity multipliers per composition |
| `steinberger_drucker_prager` | `off` | Apply 3D Drucker-Prager yielding (uses `vp_cohesion`, `vp_friction_angle`, etc.) |
| `eos_perplex_files` | `""` | Comma-separated path(s) to Perple_X 2D tables |
| `eos_perplex_bilinear` | `on` | Bilinear (`on`) vs nearest-neighbor (`off`) table lookup |
| `eos_perplex_override_refstate` | `on` | Populate `E->refstate.{rho, alpha, cp}` from Perple_X adiabat |
| `eos_perplex_latent_heat` | `off` | Derive $\alpha$ and $C_p$ from enthalpy derivatives $(\partial H/\partial P)_T, (\partial H/\partial T)_P$ |

### Visco-Plastic Parameters
| Parameter | Default | Units / Format | Description |
| :--- | :--- | :--- | :--- |
| `vp_flow_law` | `composite` | `composite`, `diffusion`, `dislocation`, `minimum`, `frank_kamenetskii` | Viscous creep law |
| `vp_yield_mechanism` | `drucker` | `drucker`, `limiter`, `none` | Plastic yield / stress limiter |
| `vp_peierls` | `off` | `off`, `approximate`, `exact` | Peierls creep mechanism |
| `vp_min_strain_rate` / `vp_ref_strain_rate` | `1e-20` / `1e-15` | $\text{s}^{-1}$ | Floor and step-0 initial-guess strain rates |
| `vp_grain_size` | `1e-3` | m | Fixed grain size $d$ for diffusion creep |
| `vp_phase_depths` / `vp_phase_widths` | `""` | m (comma list) | Phase transition depths and half-widths |
| `vp_phase_temps` / `vp_phase_clapeyrons` | `""` | K / (Pa/K) | Transition reference temperatures and Clapeyron slopes |
| `vp_diff_A`, `vp_diff_m`, `vp_diff_E`, `vp_diff_V` | `1.5e-15`, `3.0`, `375e3`, `6e-6` | SI (`comp,comp` & `ph\|ph`) | Diffusion creep parameters |
| `vp_disl_A`, `vp_disl_n`, `vp_disl_E`, `vp_disl_V` | `1.1e-16`, `3.5`, `530e3`, `1.4e-5` | SI (`comp,comp` & `ph\|ph`) | Dislocation creep parameters |
| `vp_peierls_A`, `n`, `E`, `V`, `stress`, `p`, `q`, `gamma`, `cutoff` | ASPECT defaults | SI (`comp,comp` & `ph\|ph`) | Peierls creep parameters |
| `vp_cohesion`, `vp_friction_angle`, `vp_max_yield_stress`, `vp_yield_prefactor` | `1e20`, `0.0`, `1e12`, `1.0` | Pa, deg, Pa, — | 3D Drucker-Prager / Limiter parameters |
| `vp_limiter_expt` | `10.0` | — | Stress limiter exponent $n_y$ |
| `vp_plastic_damper` / `vp_plastic_damper_visc` | `off` / `0.0` | $\text{Pa}\cdot\text{s}$ | Viscous plastic damper |
| `vp_use_dynamic_pressure_creep` / `_plastic` | `off` / `off` | `on` / `off` | Include $P_{\text{dyn}}$ in creep/plasticity |
| `vp_allow_neg_pressure` | `off` | `on` / `off` | Allow negative pressure in plasticity |
| `vp_strain_weakening`, `vp_sw_start`, `vp_sw_end`, `vp_sw_*_factor` | `off` | — | Linear finite-strain weakening (requires `track_strain=on`) |

---

## 6. Example Production Configurations

### Example A: Whole-Mantle Visco-Plastic (Zero `visc0`, 660 km Clapeyron Phase Transition)
```ini
[CitcomS.solver.visc]
VISC_UPDATE = on
visc_smooth_method = 5
material_model = visco_plastic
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
sdepv_misfit = 1.0e-3

[CitcomS.solver.vsolver]
uzawa = coupled_fgmres
p_precond = wbfbt
wbfbt_iters = 8
mg_mode = vcycle_sym
mg_cycle = 1
stokes_extrapolate = on
stokes_failsafe = on
```

### Example B: Steinberger (2006) + Perple_X 2D $(T, P)$ Thermodynamic EOS
```ini
[CitcomS.solver.visc]
VISC_UPDATE = on
visc_smooth_method = 5
material_model = steinberger
eos_model = perplex
eos_perplex_files = "data/material_models/steinberger/pyr_MS95_with_volume_fractions_lo_res.dat"
eos_perplex_bilinear = on
eos_perplex_override_refstate = on
material_adiabatic_surface_T = 1600.0
material_min_visc = 1.0e19
material_max_visc = 1.0e24
steinberger_radial_visc_file = "data/material_models/steinberger/radial-visc.txt"
steinberger_lateral_visc_file = "data/material_models/steinberger/temp-viscosity-prefactor.txt"
steinberger_use_lateral_avg_T = on
steinberger_drucker_prager = on
vp_cohesion = 40.0e6
vp_friction_angle = 15.0
vp_max_yield_stress = 300.0e6
sdepv_anderson_m = 4
```

---

## 7. Attribution & References

The material model formulations, Perple_X reader conventions, and reference data tables are adapted from **ASPECT** (GPL-2.0-or-later). If you use these features, please cite:

- Kronbichler, M., Heister, T., & Bangerth, W. (2012). *High accuracy mantle convection simulation through modern numerical methods*. Geophys. J. Int., 191(1), 12–29.
- Heister, T., Dannberg, J., Gassmöller, R., & Bangerth, W. (2017). *High accuracy mantle convection simulation through modern numerical methods – II: realistic models and problems*. Geophys. J. Int., 210(2), 833–851.
- Glerum, A., Thieulot, C., Fraters, M., Blom, C., & Spakman, W. (2018). *Nonlinear viscoplasticity in ASPECT: benchmarking and applications to subduction*. Solid Earth, 9(2), 267–294.
- Steinberger, B., & Calderwood, A. R. (2006). *Models of large-scale viscous flow in the Earth's mantle with constraints from mineral physics and surface observations*. Geophys. J. Int., 167(3), 1461–1481.
- Hirth, G., & Kohlstedt, D. (2003). *Rheology of the upper mantle and the mantle wedge: A view from the experimentalists*. In Inside the Subduction Factory (pp. 83–105), AGU.
- Billen, M. I., & Hirth, G. (2007). *Rheologic controls on slab dynamics*. Geochem. Geophys. Geosyst., 8(8), Q08012.
