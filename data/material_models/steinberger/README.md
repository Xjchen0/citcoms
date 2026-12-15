# Steinberger & Perple_X Reference Data Tables

These data tables are redistributed from **ASPECT** (`data/material-model/steinberger/`, licensed under **GPL-2.0-or-later**) for use with `citcoms_cpp`'s `material_model = steinberger` and `eos_model = perplex`.

## Included Files

- `radial-visc.txt`: Reference 1D radial mantle viscosity profile $\eta_r(z)$ ($\text{Pa}\cdot\text{s}$ vs. depth in km) from Steinberger & Calderwood (2006).
- `radial-visc-continuous.txt`: Smooth/continuous variant of the 1D radial mantle viscosity profile.
- `radial-visc-simple.txt`: Simplified 1D radial mantle viscosity profile.
- `temp-viscosity-prefactor.txt`: Depth-dependent activation enthalpy profile $(H / nR)(z)$ (K vs. depth in km) for lateral thermal viscosity perturbations.
- `pyr_MS95_with_volume_fractions_lo_res.dat`: Low-resolution Perple_X 2D $(P, T)$ thermodynamic lookup table for pyrolite composition (McDonough & Sun 1995; Stixrude & Lithgow-Bertelloni 2011).
- `morb_G13_with_volume_fractions_lo_res.dat`: Low-resolution Perple_X 2D $(P, T)$ thermodynamic lookup table for MORB composition (Gale et al. 2013; Stixrude & Lithgow-Bertelloni 2011).

## References

- Steinberger, B., & Calderwood, A. R. (2006). *Models of large-scale viscous flow in the Earth's mantle with constraints from mineral physics and surface observations*. Geophys. J. Int., 167(3), 1461–1481.
- Kronbichler, M., Heister, T., & Bangerth, W. (2012). *High accuracy mantle convection simulation through modern numerical methods*. Geophys. J. Int., 191(1), 12–29.
- Connolly, J. A. D. (2005). *Computation of phase equilibria by linear programming: A tool for geodynamic modeling and its application to subduction zone decarbonation*. Earth Planet. Sci. Lett., 236(1–2), 524–541.
- Stixrude, L., & Lithgow-Bertelloni, C. (2011). *Thermodynamics of mantle minerals – II. Phase equilibria*. Geophys. J. Int., 184(3), 1180–1213.
