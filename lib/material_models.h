/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 *
 * ASPECT-compatible Material Models (Steinberger 2006, Visco-Plastic, Perple_X EOS)
 * for CitcomS C++17.
 *
 * Algorithms and formulations adapted from ASPECT (GPL-2.0-or-later):
 *   - Steinberger & Calderwood (2006), Geophys. J. Int., 167, 1461-1481
 *   - Kronbichler et al. (2012), Heister et al. (2017), Glerum et al. (2018)
 *   - Hirth & Kohlstedt (2003), Billen & Hirth (2007), Thieulot (2011)
 *
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

#ifndef CITCOMS_MATERIAL_MODELS_H
#define CITCOMS_MATERIAL_MODELS_H

struct All_variables;

/* Material model selector */
enum MaterialModelType {
    MAT_MODEL_LEGACY = 0,
    MAT_MODEL_STEINBERGER = 1,
    MAT_MODEL_VISCO_PLASTIC = 2
};

/* Equation of state selector */
enum EosModelType {
    EOS_MODEL_LEGACY = 0,
    EOS_MODEL_PERPLEX = 1
};

/* Opaque C++ state allocated and owned by Material_models.cpp */
struct MaterialModelState;

/* Lifecycle & input parsing */
void material_model_input(struct All_variables *E);
void material_model_free(struct All_variables *E);

/* Query helpers */
int material_model_is_active(const struct All_variables *E);
int material_model_is_nonlinear(const struct All_variables *E);
int material_model_eos_is_perplex(const struct All_variables *E);

/* Phase 1 & Phase 4: 1D hydrostatic/adiabatic reference state (P_adi [Pa], T_adi [K])
 * and optional Perple_X adiabatic refstate override */
void material_model_compute_refstate(struct All_variables *E);

/* Phase 2 & Phase 3: Compute dimensionless element-Gauss-point viscosity E->EVI[levmax] */
void material_model_compute_viscosity(struct All_variables *E, float **evisc);

/* Phase 4: Compute dimensionless nodal buoyancy from Perple_X 2D (T,P) tables
 * Returns 1 if handled by Perple_X EOS, 0 if legacy buoyancy should be used. */
int material_model_compute_buoyancy_perplex(struct All_variables *E, double **buoy);

#endif /* CITCOMS_MATERIAL_MODELS_H */
