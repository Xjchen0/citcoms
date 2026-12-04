/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 *
 *<LicenseText>
 *
 * CitcomS by Louis Moresi, Shijie Zhong, Lijie Han, Eh Tan,
 * Clint Conrad, Michael Gurnis, and Eun-seo Choi.
 * Copyright (C) 1994-2005, California Institute of Technology.
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 *
 *</LicenseText>
 *
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */


/*   Functions which solve for the velocity and pressure fields using Uzawa-type iteration loop.  */

#include <math.h>
#include <string.h>
#include <sys/types.h>
#include <stdlib.h>
#include <algorithm>
#include <vector>
#include <mpi.h>
#include "element_definitions.h"
#include "global_defs.h"

namespace {
inline double* ensure_buf(std::vector<double>& vec, size_t n) {
    if (vec.size() < n) {
        vec.resize(n);
    }
    return vec.data();
}

inline void mask_locked_p_residual(struct All_variables *E, double **rp, int lev) {
    if (!has_locked_p_elements(lev)) return;
    const int caps = E->sphere.caps_per_proc;
    for (int m = 1; m <= caps; m++) {
        int np = 0;
        const unsigned char *mask = get_locked_p_mask(lev, m, &np);
        if (!mask) continue;
        double * __restrict__ rm = rp[m];
        for (int e = 1; e <= np; e++) {
            if (mask[e]) rm[e] = 0.0;
        }
    }
}

/* Matrix-free pressure-Poisson operator L_p(q) = G^T D_w^{-1} G q for w-BFBT */
static void apply_Lp_operator(struct All_variables *E, double **q_in, double **Lq_out, int lev) {
    const int caps = E->sphere.caps_per_proc;
    const int neq = E->lmesh.NEQ[lev];
    static std::vector<double> ws_u[NCS];
    double *u[NCS];
    for (int m = 1; m <= caps; m++)
        u[m] = ensure_buf(ws_u[m], (size_t)(neq + 1));

    assemble_grad_p(E, q_in, u, lev);
    for (int m = 1; m <= caps; m++) {
        int bi_neq = 0;
        const double * __restrict__ dwi = get_exact_BI_ptr(lev, m, &bi_neq);
        double * __restrict__ um = u[m];
        if (dwi && bi_neq == neq) {
            for (int j = 0; j < neq; j++) um[j] *= dwi[j];
        } else {
            const double * __restrict__ bi = E->BI[lev][m];
            for (int j = 0; j < neq; j++) um[j] *= bi[j];
        }
    }
    assemble_div_u(E, u, Lq_out, lev);
    mask_locked_p_residual(E, Lq_out, lev);
}

/* Project out constant pressure nullspace on active (unlocked) elements */
static void project_p_zero_mean(struct All_variables *E, double **p_vec, int lev) {
    const int caps = E->sphere.caps_per_proc;
    const int npno = E->lmesh.NPNO[lev];
    const int has_lock = has_locked_p_elements(lev);
    double loc[2] = {0.0, 0.0}, glob[2] = {0.0, 0.0};
    for (int m = 1; m <= caps; m++) {
        int np_m = 0;
        const unsigned char *mask = has_lock ? get_locked_p_mask(lev, m, &np_m) : nullptr;
        const double * __restrict__ pm = p_vec[m];
        const struct COORD * __restrict__ ecom = E->ECO[lev][m];
        double s = 0.0, v = 0.0;
        for (int e = 1; e <= npno; e++) {
            if (mask && mask[e]) continue;
            const double area = ecom[e].area;
            s += pm[e] * area;
            v += area;
        }
        loc[0] += s;
        loc[1] += v;
    }
    MPI_Allreduce(loc, glob, 2, MPI_DOUBLE, MPI_SUM, E->parallel.world);
    if (glob[1] <= 1e-32) return;
    const double mean = glob[0] / glob[1];
    for (int m = 1; m <= caps; m++) {
        int np_m = 0;
        const unsigned char *mask = has_lock ? get_locked_p_mask(lev, m, &np_m) : nullptr;
        double * __restrict__ pm = p_vec[m];
        for (int e = 1; e <= npno; e++) {
            if (mask && mask[e]) pm[e] = 0.0;
            else pm[e] -= mean;
        }
    }
}

/* Approximate inverse L_p^{-1} via Jacobi-preconditioned CG (E->BPI is exact diag(L_p)^{-1}) */
static void solve_Lp_pcg(struct All_variables *E, double **b_in, double **x_out, int lev, int max_iters) {
    const int caps = E->sphere.caps_per_proc;
    const int npno = E->lmesh.NPNO[lev];
    static std::vector<double> ws_r[NCS], ws_z[NCS], ws_p[NCS], ws_Ap[NCS];
    double *r[NCS], *z[NCS], *p[NCS], *Ap[NCS];
    for (int m = 1; m <= caps; m++) {
        r[m]  = ensure_buf(ws_r[m],  (size_t)(npno + 1));
        z[m]  = ensure_buf(ws_z[m],  (size_t)(npno + 1));
        p[m]  = ensure_buf(ws_p[m],  (size_t)(npno + 1));
        Ap[m] = ensure_buf(ws_Ap[m], (size_t)(npno + 1));
        memcpy(&r[m][1], &b_in[m][1], (size_t)npno * sizeof(double));
        for (int e = 1; e <= npno; e++) x_out[m][e] = 0.0;
    }
    mask_locked_p_residual(E, r, lev);

    double rz0 = 0.0;
    {
        double loc = 0.0;
        for (int m = 1; m <= caps; m++) {
            const double * __restrict__ bpi = E->BPI[lev][m];
            const double * __restrict__ rm = r[m];
            double * __restrict__ zm = z[m];
            double * __restrict__ pm = p[m];
            for (int e = 1; e <= npno; e++) {
                const double zv = bpi[e] * rm[e];
                zm[e] = zv;
                pm[e] = zv;
                loc += rm[e] * zv;
            }
        }
        MPI_Allreduce(&loc, &rz0, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
    }
    if (rz0 <= 1e-32) return;
    double rz_old = rz0;
    const double tol_rz = 1e-6 * rz0;

    for (int it = 0; it < max_iters; it++) {
        apply_Lp_operator(E, p, Ap, lev);
        const double pAp = global_pdot(E, p, Ap, lev);
        if (pAp <= 1e-32) break;
        const double alpha = rz_old / pAp;

        double loc_rz = 0.0, rz_new = 0.0;
        for (int m = 1; m <= caps; m++) {
            double * __restrict__ xm = x_out[m];
            double * __restrict__ rm = r[m];
            double * __restrict__ zm = z[m];
            const double * __restrict__ pm  = p[m];
            const double * __restrict__ Apm = Ap[m];
            const double * __restrict__ bpi = E->BPI[lev][m];
            for (int e = 1; e <= npno; e++) {
                xm[e] += alpha * pm[e];
                rm[e] -= alpha * Apm[e];
                const double zv = bpi[e] * rm[e];
                zm[e] = zv;
                loc_rz += rm[e] * zv;
            }
        }
        MPI_Allreduce(&loc_rz, &rz_new, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
        if (rz_new <= tol_rz) break;
        const double beta = rz_new / rz_old;
        for (int m = 1; m <= caps; m++) {
            double * __restrict__ pm = p[m];
            const double * __restrict__ zm = z[m];
            for (int e = 1; e <= npno; e++)
                pm[e] = zm[e] + beta * pm[e];
        }
        rz_old = rz_new;
    }
    project_p_zero_mean(E, x_out, lev);
}

/* Unified pressure Schur preconditioner action: z_out = sign_val * M_p^{-1} r_in.
 * Supports "bpi" (legacy), "visc_mass" (diagonal viscosity-scaled mass), and
 * "wbfbt" (Weighted-BFBT: L_p^{-1} (G^T D_w^{-1} K D_w^{-1} G) L_p^{-1}). */
static void apply_pressure_precond(struct All_variables *E,
                                   double **r_in, double **z_out,
                                   int lev, double sign_val, int zero_mean)
{
    const int caps = E->sphere.caps_per_proc;
    const int npno = E->lmesh.NPNO[lev];
    const int neq  = E->lmesh.NEQ[lev];

    if (strcmp(E->control.p_precond, "wbfbt") == 0) {
        const int iters = (E->control.wbfbt_iters > 0) ? E->control.wbfbt_iters : 8;
        static std::vector<double> ws_q1[NCS], ws_r2[NCS], ws_u1[NCS], ws_u2[NCS];
        double *q1[NCS], *r2[NCS], *u1[NCS], *u2[NCS];
        for (int m = 1; m <= caps; m++) {
            q1[m] = ensure_buf(ws_q1[m], (size_t)(npno + 1));
            r2[m] = ensure_buf(ws_r2[m], (size_t)(npno + 1));
            u1[m] = ensure_buf(ws_u1[m], (size_t)(neq + 1));
            u2[m] = ensure_buf(ws_u2[m], (size_t)(neq + 1));
        }

        /* 1. q1 = L_p^{-1} r_in */
        solve_Lp_pcg(E, r_in, q1, lev, iters);

        /* 2. u1 = D_w^{-1} G q1 */
        assemble_grad_p(E, q1, u1, lev);
        for (int m = 1; m <= caps; m++) {
            int bi_neq = 0;
            const double * __restrict__ dwi = get_exact_BI_ptr(lev, m, &bi_neq);
            double * __restrict__ u1m = u1[m];
            if (dwi && bi_neq == neq) {
                for (int j = 0; j < neq; j++) u1m[j] *= dwi[j];
            } else {
                const double * __restrict__ bi = E->BI[lev][m];
                for (int j = 0; j < neq; j++) u1m[j] *= bi[j];
            }
        }

        /* 3. u2 = D_w^{-1} K u1 */
        assemble_del2_u(E, u1, u2, lev, 1);
        for (int m = 1; m <= caps; m++) {
            int bi_neq = 0;
            const double * __restrict__ dwi = get_exact_BI_ptr(lev, m, &bi_neq);
            double * __restrict__ u2m = u2[m];
            if (dwi && bi_neq == neq) {
                for (int j = 0; j < neq; j++) u2m[j] *= dwi[j];
            } else {
                const double * __restrict__ bi = E->BI[lev][m];
                for (int j = 0; j < neq; j++) u2m[j] *= bi[j];
            }
        }

        /* 4. r2 = G^T u2 */
        assemble_div_u(E, u2, r2, lev);
        mask_locked_p_residual(E, r2, lev);

        /* 5. z_out = sign_val * L_p^{-1} r2 */
        solve_Lp_pcg(E, r2, z_out, lev, iters);
        if (sign_val != 1.0) {
            for (int m = 1; m <= caps; m++)
                for (int e = 1; e <= npno; e++)
                    z_out[m][e] *= sign_val;
        }
        mask_locked_p_residual(E, z_out, lev);
        return;
    }

    /* Fast diagonal path: bpi or visc_mass */
    for (int m = 1; m <= caps; m++) {
        const double * __restrict__ bpi = E->BPI[lev][m];
        const double * __restrict__ rm  = r_in[m];
        double * __restrict__ zm        = z_out[m];
        for (int e = 1; e <= npno; e++)
            zm[e] = sign_val * bpi[e] * rm[e];
    }
    if (zero_mean) {
        project_p_zero_mean(E, z_out, lev);
    }
}
} // namespace

void myerror(struct All_variables *E, const char *message);

static void solve_Ahat_p_fhat(struct All_variables *E,
                              double **V, double **P, double **F,
                              double imp, int *steps_max);
static void solve_Ahat_p_fhat_CG(struct All_variables *E,
                                 double **V, double **P, double **F,
                                 double imp, int *steps_max);
static void solve_Ahat_p_fhat_CG_PR(struct All_variables *E,
                                    double **V, double **P, double **F,
                                    double imp, int *steps_max);
static void solve_Ahat_p_fhat_FCG(struct All_variables *E,
                                  double **V, double **P, double **F,
                                  double imp, int *steps_max);
static void solve_Ahat_p_fhat_MINRES(struct All_variables *E,
                                     double **V, double **P, double **F,
                                     double imp, int *steps_max);
static void solve_Ahat_p_fhat_FGMRES(struct All_variables *E,
                                     double **V, double **P, double **F,
                                     double imp, int *steps_max);
static void solve_Ahat_p_fhat_CoupledFGMRES(struct All_variables *E,
                                            double **V, double **P, double **F,
                                            double imp, int *steps_max);
static void solve_Ahat_p_fhat_BiCG(struct All_variables *E,
                                    double **V, double **P, double **F,
                                    double imp, int *steps_max);
static void solve_Ahat_p_fhat_iterCG(struct All_variables *E,
                                      double **V, double **P, double **F,
                                      double imp, int *steps_max);
static void initial_vel_residual(struct All_variables *E,
                                 double **V, double **P, double **F,
                                 double imp);


/* Master loop for pressure and (hence) velocity field */

void solve_constrained_flow_iterative(struct All_variables *E)
{
    /* modern c++: void v_from_vector() prototype in header */
    /* modern c++: void v_from_vector_pseudo_surf() prototype in header */
    /* modern c++: void p_to_nodes() prototype in header */

    const int caps = E->sphere.caps_per_proc;
    const int neq = E->lmesh.neq;
    const int npno = E->lmesh.npno;
    const int lev = E->mesh.levmax;

    /* Optional 2nd-order velocity & pressure initial-guess extrapolation
     * (guarded by divergence check so abrupt plate reorganizations stay safe) */
    static std::vector<double> ext_U1[NCS], ext_U2[NCS], ext_P1[NCS], ext_P2[NCS];
    static std::vector<double> ext_Ubak[NCS], ext_Pbak[NCS], ext_div[NCS];
    static int ext_count = 0;
    static int ext_last_cycle = -999;
    static double ext_t1 = 0.0, ext_t2 = 0.0;

    if (E->control.stokes_extrapolate && E->monitor.visc_iter_count == 0) {
        const double t_cur = E->monitor.elapsed_time;
        if (ext_count >= 2 && E->monitor.solution_cycles == ext_last_cycle + 1 &&
            t_cur > ext_t1 && ext_t1 > ext_t2 &&
            ext_U1[1].size() == (size_t)neq && ext_P1[1].size() == (size_t)(npno + 1)) {
            double fac = (t_cur - ext_t1) / (ext_t1 - ext_t2);
            if (fac > 1.5) fac = 1.5;
            if (fac > 0.0) {
                double *div_ptr[NCS];
                for (int m = 1; m <= caps; m++) {
                    ext_Ubak[m].assign(E->U[m], E->U[m] + neq);
                    ext_Pbak[m].assign(E->P[m], E->P[m] + npno + 1);
                    div_ptr[m] = ensure_buf(ext_div[m], (size_t)(npno + 1));
                }
                assemble_div_u(E, E->U, div_ptr, lev);
                mask_locked_p_residual(E, div_ptr, lev);
                const double div_old = global_div_norm2(E, div_ptr);

                for (int m = 1; m <= caps; m++) {
                    for (int i = 0; i < neq; i++)
                        E->U[m][i] = ext_U1[m][i] + fac * (ext_U1[m][i] - ext_U2[m][i]);
                    for (int e = 1; e <= npno; e++)
                        E->P[m][e] = ext_P1[m][e] + fac * (ext_P1[m][e] - ext_P2[m][e]);
                }
                velocities_conform_bcs(E, E->U);

                assemble_div_u(E, E->U, div_ptr, lev);
                mask_locked_p_residual(E, div_ptr, lev);
                const double div_new = global_div_norm2(E, div_ptr);

                /* If extrapolation worsens divergence significantly (e.g. BC jump), revert cleanly */
                if (div_old > 1e-30 && div_new > 1.25 * div_old) {
                    for (int m = 1; m <= caps; m++) {
                        memcpy(E->U[m], ext_Ubak[m].data(), (size_t)neq * sizeof(double));
                        memcpy(E->P[m], ext_Pbak[m].data(), (size_t)(npno + 1) * sizeof(double));
                    }
                }
            }
        }
    }

    int cycles = E->control.p_iterations;

    /* Solve for velocity and pressure, correct for bc's */
    solve_Ahat_p_fhat(E,E->U,E->P,E->F,E->control.accuracy,&cycles);

    if (E->control.stokes_extrapolate && E->monitor.visc_iter_count == 0) {
        if (E->monitor.solution_cycles != ext_last_cycle + 1) {
            ext_count = 0;
        }
        for (int m = 1; m <= caps; m++) {
            if (ext_count >= 1) {
                ext_U2[m] = ext_U1[m];
                ext_P2[m] = ext_P1[m];
            }
            ext_U1[m].assign(E->U[m], E->U[m] + neq);
            ext_P1[m].assign(E->P[m], E->P[m] + npno + 1);
        }
        ext_t2 = ext_t1;
        ext_t1 = E->monitor.elapsed_time;
        ext_last_cycle = E->monitor.solution_cycles;
        if (ext_count < 2) ext_count++;
    }

    if(E->control.pseudo_free_surf)
        v_from_vector_pseudo_surf(E);
    else
        v_from_vector(E);

    p_to_nodes(E,E->P,E->NP,E->mesh.levmax);

    return;
}


/* ========================================================================= */

static double momentum_eqn_residual(struct All_variables *E,
                                    double **V, double **P, double **F)
{
    /* Compute the norm of (F - grad(P) - K*V)
     * This norm is ~= E->monitor.momentum_residual */
    /* modern c++: void assemble_del2_u() prototype in header */
    /* modern c++: void assemble_grad_p() prototype in header */
    /* modern c++: void strip_bcs_from_residual() prototype in header */
    /* modern c++: double global_v_norm2() prototype in header */

    int i, m;
    double *r1[NCS], *r2[NCS];
    double res;
    const int lev = E->mesh.levmax;
    const int neq = E->lmesh.neq;

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        r1[m] = (double *)malloc((neq+1)*sizeof(double));
        r2[m] = (double *)malloc((neq+1)*sizeof(double));
    }

    /* r2 = F - grad(P) - K*V */
    assemble_grad_p(E, P, E->u1, lev);
    assemble_del2_u(E, V, r1, lev, 1);
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(i=0; i<neq; i++)
            r2[m][i] = F[m][i] - E->u1[m][i] - r1[m][i];

    strip_bcs_from_residual(E, r2, lev);

    res = sqrt(global_v_norm2(E, r2));

    for(m=1; m<=E->sphere.caps_per_proc; m++) {
        free(r1[m]);
        free(r2[m]);
    }
    return(res);
}


static void print_convergence_progress(struct All_variables *E,
                                       int count, double time0,
                                       double v_norm, double p_norm,
                                       double dv, double dp,
                                       double div)
{
    double t; /* funcs moved to header: CPU_time0() */
    t = CPU_time0() - time0;

    fprintf(E->fp, "(%03d) %5.1f s v=%e p=%e "
            "div/v=%.2e dv/v=%.2e dp/p=%.2e step %d\n",
            count, t, v_norm, p_norm, div, dv, dp,
            E->monitor.solution_cycles);
    fprintf(stderr, "(%03d) %5.1f s v=%e p=%e "
            "div/v=%.2e dv/v=%.2e dp/p=%.2e step %d\n",
            count, t, v_norm, p_norm, div, dv, dp,
            E->monitor.solution_cycles);
    fflush(stderr);
    return;
}


static int keep_iterating(struct All_variables *E,
                          double acc, int converging)
{
    const int required_converging_loops = 2;

    if(E->control.check_continuity_convergence)
        return (E->monitor.incompressibility > acc) ||
	    (converging < required_converging_loops);
    else
        return (E->monitor.incompressibility > acc) &&
	    (converging < required_converging_loops);
}


static void solve_Ahat_p_fhat(struct All_variables *E,
                               double **V, double **P, double **F,
                               double imp, int *steps_max)
{
    const int orig_steps_max = *steps_max;

    if(strcmp(E->control.uzawa, "coupled_fgmres") == 0) {
        solve_Ahat_p_fhat_CoupledFGMRES(E, V, P, F, imp, steps_max);
    }
    else if(strcmp(E->control.uzawa, "fgmres") == 0 ||
            strcmp(E->control.uzawa, "lgmres") == 0) {
        solve_Ahat_p_fhat_FGMRES(E, V, P, F, imp, steps_max);
    }
    else if(E->control.inv_gruneisen == 0) {
        if(strcmp(E->control.uzawa, "fcg") == 0)
            solve_Ahat_p_fhat_FCG(E, V, P, F, imp, steps_max);
        else if(strcmp(E->control.uzawa, "cg_pr") == 0)
            solve_Ahat_p_fhat_CG_PR(E, V, P, F, imp, steps_max);
        else if(strcmp(E->control.uzawa, "minres") == 0)
            solve_Ahat_p_fhat_MINRES(E, V, P, F, imp, steps_max);
        else
            solve_Ahat_p_fhat_CG(E, V, P, F, imp, steps_max);
    }
    else {
        if(strcmp(E->control.uzawa, "cg") == 0 ||
           strcmp(E->control.uzawa, "cg_pr") == 0 ||
           strcmp(E->control.uzawa, "fcg") == 0 ||
           strcmp(E->control.uzawa, "minres") == 0)
            solve_Ahat_p_fhat_iterCG(E, V, P, F, imp, steps_max);
        else if(strcmp(E->control.uzawa, "bicg") == 0)
            solve_Ahat_p_fhat_BiCG(E, V, P, F, imp, steps_max);
        else
            myerror(E, "Error: unknown Uzawa iteration\n");
    }

    /* Optional Stokes fail-safe recovery & hard divergence cutoff:
     * Prevents severely unconverged velocities (e.g. div/v ~ 0.9) from corrupting
     * the advection-diffusion energy equation and blowing up maxT. */
    if (E->control.stokes_failsafe) {
        const double max_div = (E->control.stokes_max_div > 0.0) ? E->control.stokes_max_div : 0.5;
        const int stalled = (*steps_max >= orig_steps_max && orig_steps_max > 0 &&
                             E->monitor.incompressibility > citcom_max(imp * 20.0, 0.25 * max_div));
        if (stalled || E->monitor.incompressibility > max_div) {
            const int caps = E->sphere.caps_per_proc;
            const int neq = E->lmesh.neq;
            const int npno = E->lmesh.npno;
            const double div_before = E->monitor.incompressibility;

            std::vector<double> bak_V[NCS], bak_P[NCS];
            for (int m = 1; m <= caps; m++) {
                bak_V[m].assign(V[m], V[m] + neq);
                bak_P[m].assign(P[m], P[m] + npno + 1);
            }

            if (E->parallel.me == 0) {
                fprintf(stderr,
                        "Warning [stokes_failsafe]: primary solver '%s' ended at step %d with div/v=%.3e (%d/%d iters); "
                        "running coupled_fgmres recovery pass...\n",
                        E->control.uzawa, E->monitor.solution_cycles, div_before, *steps_max, orig_steps_max);
                fprintf(E->fp,
                        "Warning [stokes_failsafe]: primary solver '%s' ended at step %d with div/v=%.3e (%d/%d iters); "
                        "running coupled_fgmres recovery pass...\n",
                        E->control.uzawa, E->monitor.solution_cycles, div_before, *steps_max, orig_steps_max);
            }

            const int saved_inner_mg = E->control.inner_mg_cycles;
            const int saved_lgk = E->control.lgmres_k;
            char saved_inner_solver[32];
            strncpy(saved_inner_solver, E->control.inner_solver, sizeof(saved_inner_solver) - 1);
            saved_inner_solver[sizeof(saved_inner_solver) - 1] = '\0';

            strcpy(E->control.inner_solver, "mg_fcg");
            E->control.inner_mg_cycles = 2;
            if (E->control.lgmres_k < 3) E->control.lgmres_k = 3;

            int rec_steps = orig_steps_max;
            solve_Ahat_p_fhat_CoupledFGMRES(E, V, P, F, imp, &rec_steps);

            strcpy(E->control.inner_solver, saved_inner_solver);
            E->control.inner_mg_cycles = saved_inner_mg;
            E->control.lgmres_k = saved_lgk;

            if (E->monitor.incompressibility > div_before) {
                for (int m = 1; m <= caps; m++) {
                    memcpy(V[m], bak_V[m].data(), (size_t)neq * sizeof(double));
                    memcpy(P[m], bak_P[m].data(), (size_t)(npno + 1) * sizeof(double));
                }
                E->monitor.incompressibility = div_before;
            }

            if (E->monitor.incompressibility > max_div) {
                if (E->parallel.me == 0) {
                    fprintf(stderr,
                            "FATAL [stokes_failsafe]: Stokes failed to converge at step %d (div/v=%.3e > stokes_max_div=%.3e). "
                            "Aborting cleanly before energy step to prevent thermal blowup.\n",
                            E->monitor.solution_cycles, E->monitor.incompressibility, max_div);
                    fprintf(E->fp,
                            "FATAL [stokes_failsafe]: Stokes failed to converge at step %d (div/v=%.3e > stokes_max_div=%.3e). "
                            "Aborting cleanly before energy step to prevent thermal blowup.\n",
                            E->monitor.solution_cycles, E->monitor.incompressibility, max_div);
                    fflush(E->fp);
                }
                parallel_process_termination();
            }
        }
    }

    return;
}


/* Solve incompressible Stokes flow using
 * conjugate gradient (CG) iterations
 */

static void solve_Ahat_p_fhat_CG(struct All_variables *E,
                                 double **V, double **P, double **FF,
                                 double imp, int *steps_max)
{
    int m, j, count, valid, lev, npno, neq;

    double *r1[NCS], *r2[NCS], *z1[NCS], *s1[NCS], *s2[NCS], *cu[NCS];
    double *F[NCS];
    double *shuffle[NCS];
    double alpha, delta, r0dotz0, r1dotz1;
    double v_res;
    double inner_imp;
    /* modern c++: double global_pdot() prototype in header */
    /* modern c++: global_v_norm2(), global_p_norm2(), global_div_norm2() prototypes in header */

    double time0; /* funcs moved to header: CPU_time0() */
    double v_norm, p_norm;
    double dvelocity, dpressure;
    int converging;
    /* modern c++: void assemble_c_u() prototype in header */
    /* modern c++: void assemble_div_u() prototype in header */
    /* modern c++: void assemble_del2_u() prototype in header */
    /* modern c++: void assemble_grad_p() prototype in header */
    /* modern c++: void strip_bcs_from_residual() prototype in header */
    /* modern c++: int solve_del2_u() prototype in header */
    /* modern c++: void parallel_process_termination() prototype in header */
    /* modern c++: void v_from_vector() prototype in header */
    /* modern c++: void v_from_vector_pseudo_surf() prototype in header */
    /* modern c++: void assign_v_to_vector() prototype in header */

    inner_imp = imp * E->control.inner_accuracy_scale; /* allow for different innner loop accuracy */

    npno = E->lmesh.npno;
    neq = E->lmesh.neq;
    lev = E->mesh.levmax;

    static std::vector<double> ws_F[NCS], ws_r1[NCS], ws_r2[NCS], ws_z1[NCS], ws_s1[NCS], ws_s2[NCS], ws_cu[NCS];
    for (m=1; m<=E->sphere.caps_per_proc; m++)   {
        F[m]  = ensure_buf(ws_F[m],  (size_t)neq);
        r1[m] = ensure_buf(ws_r1[m], (size_t)(npno+1));
        r2[m] = ensure_buf(ws_r2[m], (size_t)(npno+1));
        z1[m] = ensure_buf(ws_z1[m], (size_t)(npno+1));
        s1[m] = ensure_buf(ws_s1[m], (size_t)(npno+1));
        s2[m] = ensure_buf(ws_s2[m], (size_t)(npno+1));
        cu[m] = ensure_buf(ws_cu[m], (size_t)(npno+1));
    }

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    /* copy the original force vector since we need to keep it intact
       between iterations */
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(j=0;j<neq;j++)
            F[m][j] = FF[m][j];


    /* calculate the contribution of compressibility in the continuity eqn */
    if(E->control.inv_gruneisen != 0) {
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(j=1;j<=npno;j++)
                cu[m][j] = 0.0;

        assemble_c_u(E, V, cu, lev);
    }


    /* calculate the initial velocity residual */
    /* In the compressible case, the initial guess of P might be bad.
     * Do not correct V with it. */
    if(E->control.inv_gruneisen == 0)
        initial_vel_residual(E, V, P, F, inner_imp*v_res);


    /* initial residual r1 = div(V) */
    assemble_div_u(E, V, r1, lev);


    /* add the contribution of compressibility to the initial residual */
    if(E->control.inv_gruneisen != 0)
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(j=1;j<=npno;j++) {
                r1[m][j] += cu[m][j];
            }
    mask_locked_p_residual(E, r1, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r1)
                                        / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    if (E->control.print_convergence && E->parallel.me==0)  {
        print_convergence_progress(E, count, time0,
                                   v_norm, p_norm,
                                   dvelocity, dpressure,
                                   E->monitor.incompressibility);
    }

  
    r0dotz0 = 0;

    while( (count < *steps_max) && keep_iterating(E, imp, converging) ) {
        /* require two consecutive converging iterations to quit the while-loop */

        /* preconditioner M_p^{-1} (bpi / visc_mass / wbfbt) */
        apply_pressure_precond(E, r1, z1, lev, 1.0, 0);


        /* r1dotz1 = <r1, z1> */
        r1dotz1 = global_pdot(E, r1, z1, lev);
        assert(r1dotz1 != 0.0  /* Division by zero in head of incompressibility iteration */);

        /* update search direction */
        if(count == 0)
            for (m=1; m<=E->sphere.caps_per_proc; m++)
                for(j=1; j<=npno; j++)
                    s2[m][j] = z1[m][j];
        else {
            /* s2 = z1 + s1 * <r1,z1>/<r0,z0> */
            delta = r1dotz1 / r0dotz0;
            for(m=1; m<=E->sphere.caps_per_proc; m++)
                for(j=1; j<=npno; j++)
                    s2[m][j] = z1[m][j] + delta * s1[m][j];
        }

        /* solve K*u1 = grad(s2) for u1 */
        assemble_grad_p(E, s2, F, lev);
        valid = solve_del2_u(E, E->u1, F, inner_imp*v_res, lev);
        if(!valid && (E->parallel.me==0)) {
            fputs("Warning: solver not converging! 1\n", stderr);
            fputs("Warning: solver not converging! 1\n", E->fp);
        }
        strip_bcs_from_residual(E, E->u1, lev);


        /* F = div(u1) */
        assemble_div_u(E, E->u1, F, lev);


        /* alpha = <r1, z1> / <s2, F> */
        alpha = r1dotz1 / global_pdot(E, s2, F, lev);


        /* r2 = r1 - alpha * div(u1) */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                r2[m][j] = r1[m][j] - alpha * F[m][j];


        /* P = P + alpha * s2 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                P[m][j] += alpha * s2[m][j];


        /* V = V - alpha * u1 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=0; j<neq; j++)
                V[m][j] -= alpha * E->u1[m][j];


        /* compute velocity, pressure, delta, and incompressibility residuals in 1 fused MPI_Allreduce */
        assemble_div_u(E, V, z1, lev);
        if(E->control.inv_gruneisen != 0)
            for(m=1;m<=E->sphere.caps_per_proc;m++)
                for(j=1;j<=npno;j++) {
                    z1[m][j] += cu[m][j];
            }
        mask_locked_p_residual(E, z1, lev);

        {
            double norms[5];
            global_stokes_norms(E, V, P, E->u1, s2, z1, norms);
            E->monitor.vdotv = norms[0];
            E->monitor.pdotp = norms[1];
            v_norm = sqrt(norms[0]);
            p_norm = sqrt(norms[1]);
            dvelocity = alpha * sqrt(norms[2] / (1e-32 + norms[0]));
            dpressure = alpha * sqrt(norms[3] / (1e-32 + norms[1]));
            E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
        }

        count++;


        if (E->control.print_convergence && E->parallel.me==0)  {
            print_convergence_progress(E, count, time0,
                                       v_norm, p_norm,
                                       dvelocity, dpressure,
                                       E->monitor.incompressibility);
        }

	if(!valid){
            /* reset consecutive converging iterations */
            converging = 0;
	}else{
            /* how many consecutive converging iterations? */
            if(E->control.check_pressure_convergence) {
                /* check dv and dp */
                if(dvelocity < imp && dpressure < imp)
                    converging++;
                else
                    converging = 0;
            }else{
                /* check dv only */
                if(dvelocity < imp)
                    converging++;
                else
                    converging = 0;
            }
	  
	}

        /* shift array pointers */
        for(m=1; m<=E->sphere.caps_per_proc; m++) {
            shuffle[m] = s1[m];
            s1[m] = s2[m];
            s2[m] = shuffle[m];

            shuffle[m] = r1[m];
            r1[m] = r2[m];
            r2[m] = shuffle[m];
        }

        /* shift <r0, z0> = <r1, z1> */
        r0dotz0 = r1dotz1;
	if((E->sphere.caps == 12) && (E->control.inner_remove_rigid_rotation)){
	  /* allow for removal of net rotation at each iterative step
	     (expensive) */
	  if(E->control.pseudo_free_surf) /* move from U to V */
	    v_from_vector_pseudo_surf(E);
	  else
	    v_from_vector(E);
	  remove_rigid_rot(E);	/* correct V */
	  assign_v_to_vector(E); /* assign V to U */
	}
    } /* end loop for conjugate gradient */

    assemble_div_u(E, V, z1, lev);
    if(E->control.inv_gruneisen != 0)
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(j=1;j<=npno;j++) {
                z1[m][j] += cu[m][j];
            }


    /* Persistent workspace retained across timesteps */
    *steps_max=count;

    return;
}


/* =========================================================================
 * Polak-Ribiere+ Preconditioned Conjugate Gradient (uzawa=cg_pr)
 * - Uses beta_PR+ = max(0, <r_k - r_{k-1}, z_k> / <r_{k-1}, z_{k-1}>) which
 *   automatically restarts to preconditioned steepest descent whenever
 *   inexact inner solves pollute S-conjugacy (eliminating CG wandering).
 * - Syncs recursive residual r1 with exact physical div(V) periodically and
 *   refreshes momentum balance if curvature degenerates.
 * - Tracks and restores best-iterate (V_best, P_best) on max-iteration exit.
 * ========================================================================= */
static void solve_Ahat_p_fhat_CG_PR(struct All_variables *E,
                                    double **V, double **P, double **FF,
                                    double imp, int *steps_max)
{
    int m, j, count, valid, lev, npno, neq;
    double *r1[NCS], *r_prev[NCS], *z1[NCS], *s1[NCS], *s2[NCS], *w_cur[NCS], *cu[NCS], *F[NCS];
    double *V_best[NCS], *P_best[NCS];
    double alpha, beta_pr, r0dotz0, r1dotz1, v_res, inner_imp, time0;
    double v_norm, p_norm, dvelocity, dpressure;
    int converging;

    inner_imp = imp * E->control.inner_accuracy_scale;
    npno = E->lmesh.npno;
    neq  = E->lmesh.neq;
    lev  = E->mesh.levmax;

    const int caps = E->sphere.caps_per_proc;
    const int refresh_every = (E->control.residual_refresh_every > 0) ? E->control.residual_refresh_every : 25;

    static std::vector<double> ws_F[NCS], ws_r1[NCS], ws_rp[NCS], ws_z1[NCS];
    static std::vector<double> ws_s1[NCS], ws_s2[NCS], ws_w[NCS], ws_cu[NCS];
    static std::vector<double> ws_Vb[NCS], ws_Pb[NCS];

    for (m = 1; m <= caps; m++) {
        F[m]      = ensure_buf(ws_F[m],  (size_t)neq);
        r1[m]     = ensure_buf(ws_r1[m], (size_t)(npno + 1));
        r_prev[m] = ensure_buf(ws_rp[m], (size_t)(npno + 1));
        z1[m]     = ensure_buf(ws_z1[m], (size_t)(npno + 1));
        s1[m]     = ensure_buf(ws_s1[m], (size_t)(npno + 1));
        s2[m]     = ensure_buf(ws_s2[m], (size_t)(npno + 1));
        w_cur[m]  = ensure_buf(ws_w[m],  (size_t)(npno + 1));
        cu[m]     = ensure_buf(ws_cu[m], (size_t)(npno + 1));
        V_best[m] = ensure_buf(ws_Vb[m], (size_t)neq);
        P_best[m] = ensure_buf(ws_Pb[m], (size_t)(npno + 1));
    }

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    for (m = 1; m <= caps; m++)
        memcpy(F[m], FF[m], (size_t)neq * sizeof(double));

    if (E->control.inv_gruneisen != 0) {
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                cu[m][j] = 0.0;
        assemble_c_u(E, V, cu, lev);
    }

    if (E->control.inv_gruneisen == 0)
        initial_vel_residual(E, V, P, F, inner_imp * v_res);

    assemble_div_u(E, V, r1, lev);
    if (E->control.inv_gruneisen != 0)
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                r1[m][j] += cu[m][j];
    mask_locked_p_residual(E, r1, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r1) / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    double best_div = E->monitor.incompressibility;
    int have_best = 1;
    for (m = 1; m <= caps; m++) {
        memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
        memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
    }

    if (E->control.print_convergence && E->parallel.me == 0) {
        print_convergence_progress(E, count, time0, v_norm, p_norm,
                                   dvelocity, dpressure, E->monitor.incompressibility);
    }

    r0dotz0 = 0.0;
    int need_restart = 1;

    while ((count < *steps_max) && keep_iterating(E, imp, converging)) {
        apply_pressure_precond(E, r1, z1, lev, 1.0, 0);

        if (need_restart || count == 0 || r0dotz0 <= 1e-30) {
            r1dotz1 = global_pdot(E, r1, z1, lev);
            if (r1dotz1 <= 1e-32) break;
            for (m = 1; m <= caps; m++)
                memcpy(&s2[m][1], &z1[m][1], (size_t)npno * sizeof(double));
            need_restart = 0;
        } else {
            /* Fused 2-double reduction: r1dotz1 = <r1, z1>, pr_num = <r1 - r_prev, z1> */
            double loc2[2] = {0.0, 0.0}, glob2[2] = {0.0, 0.0};
            for (m = 1; m <= caps; m++) {
                const double * __restrict__ rm  = r1[m];
                const double * __restrict__ rpm = r_prev[m];
                const double * __restrict__ zm  = z1[m];
                double s_rz = 0.0, s_pr = 0.0;
                for (j = 1; j <= npno; j++) {
                    s_rz += rm[j] * zm[j];
                    s_pr += (rm[j] - rpm[j]) * zm[j];
                }
                loc2[0] += s_rz;
                loc2[1] += s_pr;
            }
            MPI_Allreduce(loc2, glob2, 2, MPI_DOUBLE, MPI_SUM, E->parallel.world);
            r1dotz1 = glob2[0];
            if (r1dotz1 <= 1e-32) break;
            beta_pr = glob2[1] / r0dotz0;
            if (beta_pr < 0.0) beta_pr = 0.0;
            for (m = 1; m <= caps; m++) {
                double * __restrict__ s2m = s2[m];
                const double * __restrict__ s1m = s1[m];
                const double * __restrict__ zm  = z1[m];
                for (j = 1; j <= npno; j++)
                    s2m[j] = zm[j] + beta_pr * s1m[j];
            }
        }

        /* Inner momentum solve: K * u1 = grad(s2) */
        assemble_grad_p(E, s2, F, lev);
        valid = solve_del2_u(E, E->u1, F, inner_imp * v_res, lev);
        if (!valid && (E->parallel.me == 0)) {
            fputs("Warning: solver not converging! 1\n", stderr);
            fputs("Warning: solver not converging! 1\n", E->fp);
        }
        strip_bcs_from_residual(E, E->u1, lev);

        assemble_div_u(E, E->u1, w_cur, lev);

        /* Fused 2-double reduction: d_k = <s2, w_cur> and num_k = <s2, r1> */
        double loc2[2] = {0.0, 0.0}, glob2[2] = {0.0, 0.0};
        for (m = 1; m <= caps; m++) {
            const double * __restrict__ sm = s2[m];
            const double * __restrict__ wm = w_cur[m];
            const double * __restrict__ rm = r1[m];
            double sd = 0.0, sn = 0.0;
            for (j = 1; j <= npno; j++) {
                sd += sm[j] * wm[j];
                sn += sm[j] * rm[j];
            }
            loc2[0] += sd;
            loc2[1] += sn;
        }
        MPI_Allreduce(loc2, glob2, 2, MPI_DOUBLE, MPI_SUM, E->parallel.world);
        const double d_k = glob2[0];
        const double num_k = glob2[1];

        if (d_k <= 1e-30 || num_k <= 0.0) {
            /* Curvature/descent lost: refresh momentum balance & true divergence, restart direction */
            if (E->control.inv_gruneisen == 0) {
                for (m = 1; m <= caps; m++)
                    memcpy(F[m], FF[m], (size_t)neq * sizeof(double));
                initial_vel_residual(E, V, P, F, inner_imp * v_res);
            }
            assemble_div_u(E, V, r1, lev);
            if (E->control.inv_gruneisen != 0)
                for (m = 1; m <= caps; m++)
                    for (j = 1; j <= npno; j++)
                        r1[m][j] += cu[m][j];
            mask_locked_p_residual(E, r1, lev);
            need_restart = 1;
            converging = 0;
            count++;
            continue;
        }

        alpha = num_k / d_k;

        for (m = 1; m <= caps; m++) {
            memcpy(&r_prev[m][1], &r1[m][1], (size_t)npno * sizeof(double));
            memcpy(&s1[m][1], &s2[m][1], (size_t)npno * sizeof(double));
            double * __restrict__ Pm = P[m];
            double * __restrict__ rm = r1[m];
            const double * __restrict__ sm = s2[m];
            const double * __restrict__ wm = w_cur[m];
            for (j = 1; j <= npno; j++) {
                Pm[j] += alpha * sm[j];
                rm[j] -= alpha * wm[j];
            }
            double * __restrict__ Vm = V[m];
            const double * __restrict__ um = E->u1[m];
            for (j = 0; j < neq; j++)
                Vm[j] -= alpha * um[j];
        }
        r0dotz0 = r1dotz1;

        /* Compute true physical divergence z1 = div(V) for norms & periodic sync */
        assemble_div_u(E, V, z1, lev);
        if (E->control.inv_gruneisen != 0)
            for (m = 1; m <= caps; m++)
                for (j = 1; j <= npno; j++)
                    z1[m][j] += cu[m][j];
        mask_locked_p_residual(E, z1, lev);

        {
            double norms[5];
            global_stokes_norms(E, V, P, E->u1, s2, z1, norms);
            E->monitor.vdotv = norms[0];
            E->monitor.pdotp = norms[1];
            v_norm = sqrt(norms[0]);
            p_norm = sqrt(norms[1]);
            dvelocity = fabs(alpha) * sqrt(norms[2] / (1e-32 + norms[0]));
            dpressure = fabs(alpha) * sqrt(norms[3] / (1e-32 + norms[1]));
            E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
        }

        count++;

        /* Periodically sync r1 to exact true div(V) at zero extra assembly cost
         * (without throwing away conjugate direction; PR+ resets automatically if needed) */
        if ((count % refresh_every) == 0) {
            for (m = 1; m <= caps; m++)
                memcpy(&r1[m][1], &z1[m][1], (size_t)npno * sizeof(double));
        }

        if (valid && E->monitor.incompressibility < best_div) {
            best_div = E->monitor.incompressibility;
            have_best = 1;
            for (m = 1; m <= caps; m++) {
                memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
            }
        }

        if (E->control.print_convergence && E->parallel.me == 0) {
            print_convergence_progress(E, count, time0, v_norm, p_norm,
                                       dvelocity, dpressure, E->monitor.incompressibility);
        }

        if (!valid) {
            converging = 0;
        } else {
            if (E->control.check_pressure_convergence) {
                if (dvelocity < imp && dpressure < imp)
                    converging++;
                else
                    converging = 0;
            } else {
                if (dvelocity < imp)
                    converging++;
                else
                    converging = 0;
            }
        }

        if ((E->sphere.caps == 12) && (E->control.inner_remove_rigid_rotation)) {
            if (E->control.pseudo_free_surf)
                v_from_vector_pseudo_surf(E);
            else
                v_from_vector(E);
            remove_rigid_rot(E);
            assign_v_to_vector(E);
        }
    }

    /* Restore best iterate if max steps ended worse than best achieved */
    if (have_best && keep_iterating(E, imp, converging) && E->monitor.incompressibility > best_div * 1.05) {
        for (m = 1; m <= caps; m++) {
            memcpy(V[m], V_best[m], (size_t)neq * sizeof(double));
            memcpy(&P[m][1], &P_best[m][1], (size_t)npno * sizeof(double));
        }
        E->monitor.incompressibility = best_div;
    }

    *steps_max = count;
    return;
}


/* =========================================================================
 * Solve Stokes Schur complement using Truncated Flexible Conjugate Gradient
 * (Notay's FCG(m_max)) with CGS2 2-pass S-orthogonalization, fused multi-dot
 * MPI_Allreduce, momentum-balance curvature guard, and best-iterate tracking.
 * Tolerates variable/inexact/asymmetric inner Multigrid solves without
 * losing S-conjugacy or stalling/rebounding div/v.
 * ========================================================================= */
static void solve_Ahat_p_fhat_FCG(struct All_variables *E,
                                  double **V, double **P, double **FF,
                                  double imp, int *steps_max)
{
    int m, j, count, valid, lev, npno, neq;
    double *r1[NCS], *z1[NCS], *s2[NCS], *w_cur[NCS], *cu[NCS], *F[NCS];
    double *V_best[NCS], *P_best[NCS];
    double alpha, v_res, inner_imp, time0;
    double v_norm, p_norm, dvelocity, dpressure;
    int converging;

    inner_imp = imp * E->control.inner_accuracy_scale;
    npno = E->lmesh.npno;
    neq  = E->lmesh.neq;
    lev  = E->mesh.levmax;

    const int caps = E->sphere.caps_per_proc;
    const int mmax = (E->control.fcg_mmax > 0) ? E->control.fcg_mmax : 10;
    const int refresh_every = (E->control.residual_refresh_every > 0) ? E->control.residual_refresh_every : 20;

    static std::vector<double> ws_F[NCS], ws_r1[NCS], ws_z1[NCS], ws_s2[NCS], ws_w[NCS], ws_cu[NCS];
    static std::vector<double> ws_hist_s[NCS], ws_hist_w[NCS], ws_Vb[NCS], ws_Pb[NCS];
    static std::vector<double> hist_d, local_g, glob_g;

    for (m = 1; m <= caps; m++) {
        F[m]      = ensure_buf(ws_F[m],  (size_t)neq);
        r1[m]     = ensure_buf(ws_r1[m], (size_t)(npno + 1));
        z1[m]     = ensure_buf(ws_z1[m], (size_t)(npno + 1));
        s2[m]     = ensure_buf(ws_s2[m], (size_t)(npno + 1));
        w_cur[m]  = ensure_buf(ws_w[m],  (size_t)(npno + 1));
        cu[m]     = ensure_buf(ws_cu[m], (size_t)(npno + 1));
        V_best[m] = ensure_buf(ws_Vb[m], (size_t)neq);
        P_best[m] = ensure_buf(ws_Pb[m], (size_t)(npno + 1));
        ensure_buf(ws_hist_s[m], (size_t)mmax * (size_t)(npno + 1));
        ensure_buf(ws_hist_w[m], (size_t)mmax * (size_t)(npno + 1));
    }
    hist_d.resize((size_t)mmax, 0.0);
    local_g.resize((size_t)mmax, 0.0);
    glob_g.resize((size_t)mmax, 0.0);

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    for (m = 1; m <= caps; m++)
        memcpy(F[m], FF[m], (size_t)neq * sizeof(double));

    if (E->control.inv_gruneisen != 0) {
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                cu[m][j] = 0.0;
        assemble_c_u(E, V, cu, lev);
    }

    if (E->control.inv_gruneisen == 0)
        initial_vel_residual(E, V, P, F, inner_imp * v_res);

    assemble_div_u(E, V, r1, lev);
    if (E->control.inv_gruneisen != 0)
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                r1[m][j] += cu[m][j];
    mask_locked_p_residual(E, r1, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r1) / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    double best_div = E->monitor.incompressibility;
    int have_best = 1;
    for (m = 1; m <= caps; m++) {
        memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
        memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
    }

    if (E->control.print_convergence && E->parallel.me == 0) {
        print_convergence_progress(E, count, time0, v_norm, p_norm,
                                   dvelocity, dpressure, E->monitor.incompressibility);
    }

    int hist_len = 0;
    int hist_head = 0;

    while ((count < *steps_max) && keep_iterating(E, imp, converging)) {
        /* 1. Precondition residual: z1 = M_p^{-1} r1 */
        apply_pressure_precond(E, r1, z1, lev, 1.0, 0);

        /* 2. Truncated CGS2 (2-pass) S-orthogonalization against last hist_len search directions */
        for (m = 1; m <= caps; m++)
            memcpy(&s2[m][1], &z1[m][1], (size_t)npno * sizeof(double));

        if (hist_len > 0) {
            for (int pass = 0; pass < 2; pass++) {
                for (int h = 0; h < hist_len; h++)
                    local_g[h] = 0.0;
                for (m = 1; m <= caps; m++) {
                    const double * __restrict__ sm = s2[m];
                    const double *hw_base = ws_hist_w[m].data();
                    for (int h = 0; h < hist_len; h++) {
                        const double * __restrict__ hw = hw_base + (size_t)h * (size_t)(npno + 1);
                        double acc = 0.0;
                        for (j = 1; j <= npno; j++)
                            acc += sm[j] * hw[j];
                        local_g[h] += acc;
                    }
                }
                MPI_Allreduce(local_g.data(), glob_g.data(), hist_len, MPI_DOUBLE, MPI_SUM, E->parallel.world);

                for (m = 1; m <= caps; m++) {
                    double * __restrict__ sm = s2[m];
                    const double *hs_base = ws_hist_s[m].data();
                    for (int h = 0; h < hist_len; h++) {
                        const double coeff = glob_g[h] / hist_d[h];
                        const double * __restrict__ hs = hs_base + (size_t)h * (size_t)(npno + 1);
                        for (j = 1; j <= npno; j++)
                            sm[j] -= coeff * hs[j];
                    }
                }
            }
        }

        /* 3. Inner velocity solve: K * u1 = grad(s2) */
        assemble_grad_p(E, s2, F, lev);
        valid = solve_del2_u(E, E->u1, F, inner_imp * v_res, lev);
        if (!valid && (E->parallel.me == 0)) {
            fputs("Warning: solver not converging! 1\n", stderr);
            fputs("Warning: solver not converging! 1\n", E->fp);
        }
        strip_bcs_from_residual(E, E->u1, lev);

        /* 4. Schur image: w_cur = div(u1) */
        assemble_div_u(E, E->u1, w_cur, lev);

        /* 5. Fused 2-double Allreduce for d_k = <s2, w_cur> and num_k = <s2, r1> */
        double loc2[2] = {0.0, 0.0}, glob2[2] = {0.0, 0.0};
        for (m = 1; m <= caps; m++) {
            const double * __restrict__ sm = s2[m];
            const double * __restrict__ wm = w_cur[m];
            const double * __restrict__ rm = r1[m];
            double sd = 0.0, sn = 0.0;
            for (j = 1; j <= npno; j++) {
                sd += sm[j] * wm[j];
                sn += sm[j] * rm[j];
            }
            loc2[0] += sd;
            loc2[1] += sn;
        }
        MPI_Allreduce(loc2, glob2, 2, MPI_DOUBLE, MPI_SUM, E->parallel.world);
        double d_k = glob2[0];
        double num_k = glob2[1];

        /* Guard against loss of positive curvature or non-descent from extreme inexactness */
        if (d_k <= 1e-30 || num_k <= 0.0) {
            hist_len = 0;
            hist_head = 0;
            if (E->control.inv_gruneisen == 0) {
                for (m = 1; m <= caps; m++)
                    memcpy(F[m], FF[m], (size_t)neq * sizeof(double));
                initial_vel_residual(E, V, P, F, inner_imp * v_res);
            }
            assemble_div_u(E, V, r1, lev);
            if (E->control.inv_gruneisen != 0)
                for (m = 1; m <= caps; m++)
                    for (j = 1; j <= npno; j++)
                        r1[m][j] += cu[m][j];
            mask_locked_p_residual(E, r1, lev);
            converging = 0;
            count++;
            continue;
        }

        alpha = num_k / d_k;

        /* 6. Update P, V, and recursive residual r1 */
        for (m = 1; m <= caps; m++) {
            double * __restrict__ Pm = P[m];
            double * __restrict__ rm = r1[m];
            const double * __restrict__ sm = s2[m];
            const double * __restrict__ wm = w_cur[m];
            for (j = 1; j <= npno; j++) {
                Pm[j] += alpha * sm[j];
                rm[j] -= alpha * wm[j];
            }
            double * __restrict__ Vm = V[m];
            const double * __restrict__ um = E->u1[m];
            for (j = 0; j < neq; j++)
                Vm[j] -= alpha * um[j];
        }

        /* 7. Store (s2, w_cur, d_k) in circular FCG history */
        for (m = 1; m <= caps; m++) {
            double *hs = ws_hist_s[m].data() + (size_t)hist_head * (size_t)(npno + 1);
            double *hw = ws_hist_w[m].data() + (size_t)hist_head * (size_t)(npno + 1);
            memcpy(&hs[1], &s2[m][1], (size_t)npno * sizeof(double));
            memcpy(&hw[1], &w_cur[m][1], (size_t)npno * sizeof(double));
        }
        hist_d[hist_head] = d_k;
        hist_head = (hist_head + 1) % mmax;
        if (hist_len < mmax)
            hist_len++;

        /* 8. Periodic true residual refresh (eliminates recursive residual drift) */
        const int do_refresh = (((count + 1) % refresh_every) == 0);
        if (do_refresh) {
            assemble_div_u(E, V, r1, lev);
            if (E->control.inv_gruneisen != 0)
                for (m = 1; m <= caps; m++)
                    for (j = 1; j <= npno; j++)
                        r1[m][j] += cu[m][j];
            mask_locked_p_residual(E, r1, lev);
        }

        /* 9. Evaluate all 5 norms in 1 fused MPI_Allreduce */
        {
            double norms[5];
            global_stokes_norms(E, V, P, E->u1, s2, r1, norms);
            E->monitor.vdotv = norms[0];
            E->monitor.pdotp = norms[1];
            v_norm = sqrt(norms[0]);
            p_norm = sqrt(norms[1]);
            dvelocity = fabs(alpha) * sqrt(norms[2] / (1e-32 + norms[0]));
            dpressure = fabs(alpha) * sqrt(norms[3] / (1e-32 + norms[1]));
            E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
        }

        count++;

        if (!valid) {
            converging = 0;
        } else {
            if (E->control.check_pressure_convergence) {
                if (dvelocity < imp && dpressure < imp)
                    converging++;
                else
                    converging = 0;
            } else {
                if (dvelocity < imp)
                    converging++;
                else
                    converging = 0;
            }
        }

        /* Before exiting on convergence, verify true physical divergence residual once */
        if (!do_refresh && !keep_iterating(E, imp, converging)) {
            assemble_div_u(E, V, r1, lev);
            if (E->control.inv_gruneisen != 0)
                for (m = 1; m <= caps; m++)
                    for (j = 1; j <= npno; j++)
                        r1[m][j] += cu[m][j];
            mask_locked_p_residual(E, r1, lev);
            E->monitor.incompressibility = sqrt(global_div_norm2(E, r1) / (1e-32 + E->monitor.vdotv));
        }

        if (valid && E->monitor.incompressibility < best_div) {
            best_div = E->monitor.incompressibility;
            have_best = 1;
            for (m = 1; m <= caps; m++) {
                memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
            }
        }

        if (E->control.print_convergence && E->parallel.me == 0) {
            print_convergence_progress(E, count, time0, v_norm, p_norm,
                                       dvelocity, dpressure, E->monitor.incompressibility);
        }

        if ((E->sphere.caps == 12) && (E->control.inner_remove_rigid_rotation)) {
            if (E->control.pseudo_free_surf)
                v_from_vector_pseudo_surf(E);
            else
                v_from_vector(E);
            remove_rigid_rot(E);
            assign_v_to_vector(E);
        }
    }

    if (have_best && keep_iterating(E, imp, converging) && E->monitor.incompressibility > best_div * 1.05) {
        for (m = 1; m <= caps; m++) {
            memcpy(V[m], V_best[m], (size_t)neq * sizeof(double));
            memcpy(&P[m][1], &P_best[m][1], (size_t)npno * sizeof(double));
        }
        E->monitor.incompressibility = best_div;
    }

    *steps_max = count;
    return;
}


/* =========================================================================
 * Preconditioned MINRES (Paige-Saunders) on the symmetric Schur complement
 * S * dP = r0 (uzawa=minres).
 * - Strictly minimizes ||M^{-1/2} (r0 - S dP)||_2 at every iteration.
 * - Naturally robust against constant-pressure and Q1P0 checkerboard
 *   near-nullspaces where CG can oscillate, using O(1) fixed memory.
 * ========================================================================= */
static void solve_Ahat_p_fhat_MINRES(struct All_variables *E,
                                     double **V, double **P, double **FF,
                                     double imp, int *steps_max)
{
    int m, j, count, valid, lev, npno, neq;
    double *F[NCS], *cu[NCS];
    double *v_prev[NCS], *v_cur[NCS], *v_next[NCS];
    double *z_prev[NCS], *z_cur[NCS], *z_next[NCS];
    double *wp_prev2[NCS], *wp_prev[NCS], *wp_cur[NCS];
    double *wv_prev2[NCS], *wv_prev[NCS], *wv_cur[NCS];
    double *u_cur[NCS], *V_best[NCS], *P_best[NCS];
    double v_res, inner_imp, time0;
    double v_norm, p_norm, dvelocity, dpressure;
    int converging;

    inner_imp = imp * E->control.inner_accuracy_scale;
    npno = E->lmesh.npno;
    neq  = E->lmesh.neq;
    lev  = E->mesh.levmax;
    const int caps = E->sphere.caps_per_proc;

    static std::vector<double> ws_F[NCS], ws_cu[NCS], ws_u[NCS], ws_Vb[NCS], ws_Pb[NCS];
    static std::vector<double> ws_vp[NCS], ws_vc[NCS], ws_vn[NCS];
    static std::vector<double> ws_zp[NCS], ws_zc[NCS], ws_zn[NCS];
    static std::vector<double> ws_wpp2[NCS], ws_wpp[NCS], ws_wpc[NCS];
    static std::vector<double> ws_wvp2[NCS], ws_wvp[NCS], ws_wvc[NCS];

    for (m = 1; m <= caps; m++) {
        F[m]        = ensure_buf(ws_F[m],    (size_t)neq);
        cu[m]       = ensure_buf(ws_cu[m],   (size_t)(npno + 1));
        u_cur[m]    = ensure_buf(ws_u[m],    (size_t)neq);
        V_best[m]   = ensure_buf(ws_Vb[m],   (size_t)neq);
        P_best[m]   = ensure_buf(ws_Pb[m],   (size_t)(npno + 1));
        v_prev[m]   = ensure_buf(ws_vp[m],   (size_t)(npno + 1));
        v_cur[m]    = ensure_buf(ws_vc[m],   (size_t)(npno + 1));
        v_next[m]   = ensure_buf(ws_vn[m],   (size_t)(npno + 1));
        z_prev[m]   = ensure_buf(ws_zp[m],   (size_t)(npno + 1));
        z_cur[m]    = ensure_buf(ws_zc[m],   (size_t)(npno + 1));
        z_next[m]   = ensure_buf(ws_zn[m],   (size_t)(npno + 1));
        wp_prev2[m] = ensure_buf(ws_wpp2[m], (size_t)(npno + 1));
        wp_prev[m]  = ensure_buf(ws_wpp[m],  (size_t)(npno + 1));
        wp_cur[m]   = ensure_buf(ws_wpc[m],  (size_t)(npno + 1));
        wv_prev2[m] = ensure_buf(ws_wvp2[m], (size_t)neq);
        wv_prev[m]  = ensure_buf(ws_wvp[m],  (size_t)neq);
        wv_cur[m]   = ensure_buf(ws_wvc[m],  (size_t)neq);
    }

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    for (m = 1; m <= caps; m++)
        memcpy(F[m], FF[m], (size_t)neq * sizeof(double));

    if (E->control.inv_gruneisen != 0) {
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                cu[m][j] = 0.0;
        assemble_c_u(E, V, cu, lev);
    }

    if (E->control.inv_gruneisen == 0)
        initial_vel_residual(E, V, P, F, inner_imp * v_res);

    assemble_div_u(E, V, v_cur, lev);
    if (E->control.inv_gruneisen != 0)
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                v_cur[m][j] += cu[m][j];
    mask_locked_p_residual(E, v_cur, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, v_cur) / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    double best_div = E->monitor.incompressibility;
    int have_best = 1;
    for (m = 1; m <= caps; m++) {
        memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
        memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
    }

    if (E->control.print_convergence && E->parallel.me == 0) {
        print_convergence_progress(E, count, time0, v_norm, p_norm,
                                   dvelocity, dpressure, E->monitor.incompressibility);
    }

    /* Initialize Lanczos vectors */
    for (m = 1; m <= caps; m++) {
        for (j = 1; j <= npno; j++) {
            v_prev[m][j]   = 0.0;
            z_prev[m][j]   = 0.0;
            wp_prev2[m][j] = 0.0;
            wp_prev[m][j]  = 0.0;
            wp_cur[m][j]   = 0.0;
        }
        memset(wv_prev2[m], 0, (size_t)neq * sizeof(double));
        memset(wv_prev[m],  0, (size_t)neq * sizeof(double));
        memset(wv_cur[m],   0, (size_t)neq * sizeof(double));
    }
    mask_locked_p_residual(E, v_cur, lev);
    apply_pressure_precond(E, v_cur, z_cur, lev, 1.0, 0);

    double beta1 = global_pdot(E, v_cur, z_cur, lev);
    if (beta1 <= 1e-32) {
        *steps_max = 0;
        return;
    }
    beta1 = sqrt(beta1);
    double beta_cur = beta1;
    double beta_prev = 0.0;
    double eta = beta1;
    double c_old = 1.0, s_old = 0.0;
    double c_cur = 1.0, s_cur = 0.0;

    while ((count < *steps_max) && keep_iterating(E, imp, converging)) {
        const double inv_beta = 1.0 / beta_cur;
        for (m = 1; m <= caps; m++) {
            for (j = 1; j <= npno; j++)
                z_next[m][j] = z_cur[m][j] * inv_beta; /* normalized q_k = M^{-1} v_k / beta_k */
        }

        /* Inner momentum solve: K * u_cur = grad(q_k) */
        assemble_grad_p(E, z_next, F, lev);
        valid = solve_del2_u(E, u_cur, F, inner_imp * v_res, lev);
        if (!valid && (E->parallel.me == 0)) {
            fputs("Warning: solver not converging! 1\n", stderr);
            fputs("Warning: solver not converging! 1\n", E->fp);
        }
        strip_bcs_from_residual(E, u_cur, lev);

        /* v_next = S * q_k = div(u_cur) */
        assemble_div_u(E, u_cur, v_next, lev);

        /* alpha_k = <q_k, v_next> */
        const double alpha_k = global_pdot(E, z_next, v_next, lev);

        /* 3-term Lanczos update: v_{k+1} = v_next - (alpha_k/beta_k)*v_k - (beta_k/beta_{k-1})*v_{k-1} */
        const double c1 = alpha_k * inv_beta;
        const double c2 = (count > 0 && beta_prev > 1e-32) ? (beta_cur / beta_prev) : 0.0;
        for (m = 1; m <= caps; m++) {
            double * __restrict__ vn = v_next[m];
            const double * __restrict__ vc = v_cur[m];
            const double * __restrict__ vp = v_prev[m];
            for (j = 1; j <= npno; j++)
                vn[j] = vn[j] - c1 * vc[j] - c2 * vp[j];
        }
        mask_locked_p_residual(E, v_next, lev);
        apply_pressure_precond(E, v_next, z_next, lev, 1.0, 0);
        const double glob_b2 = global_pdot(E, v_next, z_next, lev);
        const double beta_next = (glob_b2 > 0.0) ? sqrt(glob_b2) : 0.0;

        /* Apply previous two Givens rotations to column k of tridiagonal T_k */
        const double delta1 = c_cur * alpha_k - c_old * s_cur * beta_cur;
        const double gamma1 = hypot(delta1, beta_next);
        const double eps_k  = s_old * beta_cur;
        const double delta2 = s_cur * alpha_k + c_old * c_cur * beta_cur;

        if (gamma1 <= 1e-30) break;

        const double c_new = delta1 / gamma1;
        const double s_new = beta_next / gamma1;
        const double tau   = c_new * eta;
        const double inv_g = 1.0 / gamma1;

        /* Update Lanczos search vectors (wp_cur, wv_cur) and solution (P, V) */
        for (m = 1; m <= caps; m++) {
            double * __restrict__ wpc = wp_cur[m];
            const double * __restrict__ wpp  = wp_prev[m];
            const double * __restrict__ wpp2 = wp_prev2[m];
            const double * __restrict__ zc   = z_cur[m];
            double * __restrict__ Pm = P[m];
            for (j = 1; j <= npno; j++) {
                const double qj = zc[j] * inv_beta;
                const double wj = (qj - delta2 * wpp[j] - eps_k * wpp2[j]) * inv_g;
                wpc[j] = wj;
                Pm[j] += tau * wj;
            }

            double * __restrict__ wvc = wv_cur[m];
            const double * __restrict__ wvp  = wv_prev[m];
            const double * __restrict__ wvp2 = wv_prev2[m];
            const double * __restrict__ um   = u_cur[m];
            double * __restrict__ Vm = V[m];
            for (j = 0; j < neq; j++) {
                const double wj = (um[j] - delta2 * wvp[j] - eps_k * wvp2[j]) * inv_g;
                wvc[j] = wj;
                Vm[j] -= tau * wj;
            }
        }

        /* Compute true physical divergence & norms in 1 fused MPI_Allreduce */
        assemble_div_u(E, V, E->u1, lev); /* reuse E->u1 (size neq >= npno+1) as temp div buffer */
        if (E->control.inv_gruneisen != 0)
            for (m = 1; m <= caps; m++)
                for (j = 1; j <= npno; j++)
                    E->u1[m][j] += cu[m][j];
        mask_locked_p_residual(E, E->u1, lev);

        {
            double norms[5];
            global_stokes_norms(E, V, P, wv_cur, wp_cur, E->u1, norms);
            E->monitor.vdotv = norms[0];
            E->monitor.pdotp = norms[1];
            v_norm = sqrt(norms[0]);
            p_norm = sqrt(norms[1]);
            dvelocity = fabs(tau) * sqrt(norms[2] / (1e-32 + norms[0]));
            dpressure = fabs(tau) * sqrt(norms[3] / (1e-32 + norms[1]));
            E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
        }

        count++;

        if (valid && E->monitor.incompressibility < best_div) {
            best_div = E->monitor.incompressibility;
            have_best = 1;
            for (m = 1; m <= caps; m++) {
                memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
            }
        }

        if (E->control.print_convergence && E->parallel.me == 0) {
            print_convergence_progress(E, count, time0, v_norm, p_norm,
                                       dvelocity, dpressure, E->monitor.incompressibility);
        }

        if (!valid) {
            converging = 0;
        } else {
            if (E->control.check_pressure_convergence) {
                if (dvelocity < imp && dpressure < imp)
                    converging++;
                else
                    converging = 0;
            } else {
                if (dvelocity < imp)
                    converging++;
                else
                    converging = 0;
            }
        }

        /* Rotate Lanczos & MINRES buffers */
        eta = -s_new * eta;
        c_old = c_cur; s_old = s_cur;
        c_cur = c_new; s_cur = s_new;
        beta_prev = beta_cur;
        beta_cur = beta_next;

        for (m = 1; m <= caps; m++) {
            double *tmp;
            tmp = v_prev[m]; v_prev[m] = v_cur[m]; v_cur[m] = v_next[m]; v_next[m] = tmp;
            tmp = z_prev[m]; z_prev[m] = z_cur[m]; z_cur[m] = z_next[m]; z_next[m] = tmp;
            tmp = wp_prev2[m]; wp_prev2[m] = wp_prev[m]; wp_prev[m] = wp_cur[m]; wp_cur[m] = tmp;
            tmp = wv_prev2[m]; wv_prev2[m] = wv_prev[m]; wv_prev[m] = wv_cur[m]; wv_cur[m] = tmp;
        }

        if (beta_cur <= 1e-30) break;
    }

    if (have_best && keep_iterating(E, imp, converging) && E->monitor.incompressibility > best_div * 1.05) {
        for (m = 1; m <= caps; m++) {
            memcpy(V[m], V_best[m], (size_t)neq * sizeof(double));
            memcpy(&P[m][1], &P_best[m][1], (size_t)npno * sizeof(double));
        }
        E->monitor.incompressibility = best_div;
    }

    *steps_max = count;
    return;
}


/* =========================================================================
 * Solve Stokes Schur complement using Right-Preconditioned Restarted
 * Flexible GMRES / LGMRES(m, k) in CitcomS's element-volume-weighted W-norm
 * <a, b>_W = sum_e (a_e * b_e / V_e).
 * - Safe bounded inner tolerance (prevents near-convergence relaxation blowup).
 * - Noise-aware Hessenberg back-substitution + wild-jump rejection.
 * - Optional LGMRES(m, k) error-approximation augmentation across restarts
 *   (zero extra inner MG solves per augmented vector!).
 * - True physical divergence verification before exit + best-iterate restore.
 * ========================================================================= */
static void solve_Ahat_p_fhat_FGMRES(struct All_variables *E,
                                     double **V, double **P, double **FF,
                                     double imp, int *steps_max)
{
    int m, j, count, valid, lev, npno, neq;
    double *F[NCS], *r0[NCS], *w_vec[NCS], *dP_step[NCS], *dV_step[NCS];
    double *V_best[NCS], *P_best[NCS], *V_cyc0[NCS], *P_cyc0[NCS];
    double v_res, inner_imp, time0;
    double v_norm, p_norm, dvelocity, dpressure;
    int converging;

    inner_imp = imp * E->control.inner_accuracy_scale;
    npno = E->lmesh.npno;
    neq  = E->lmesh.neq;
    lev  = E->mesh.levmax;

    const int caps = E->sphere.caps_per_proc;
    const int m_res = (E->control.fgmres_restart >= 2) ? E->control.fgmres_restart : 30;
    const int lg_k_max = citcom_min(citcom_max(E->control.lgmres_k, 0), citcom_max(0, m_res - 2));
    const int compressible = (E->control.inv_gruneisen != 0);
    const double inv_vol = 1.0 / E->mesh.volume;

    static std::vector<double> ws_F[NCS], ws_r0[NCS], ws_w[NCS], ws_dP[NCS], ws_dV[NCS];
    static std::vector<double> ws_Vb[NCS], ws_Zb[NCS], ws_Ub[NCS];
    static std::vector<double> ws_Vbest[NCS], ws_Pbest[NCS], ws_Vcyc0[NCS], ws_Pcyc0[NCS];
    static std::vector<double> ws_lgZ[NCS], ws_lgU[NCS];
    static std::vector<double> H, cs, sn, g, y, y_prev, loc_h, glob_h;

    for (m = 1; m <= caps; m++) {
        F[m]       = ensure_buf(ws_F[m],     (size_t)neq);
        r0[m]      = ensure_buf(ws_r0[m],    (size_t)(npno + 1));
        w_vec[m]   = ensure_buf(ws_w[m],     (size_t)(npno + 1));
        dP_step[m] = ensure_buf(ws_dP[m],    (size_t)(npno + 1));
        dV_step[m] = ensure_buf(ws_dV[m],    (size_t)neq);
        V_best[m]  = ensure_buf(ws_Vbest[m], (size_t)neq);
        P_best[m]  = ensure_buf(ws_Pbest[m], (size_t)(npno + 1));
        V_cyc0[m]  = ensure_buf(ws_Vcyc0[m], (size_t)neq);
        P_cyc0[m]  = ensure_buf(ws_Pcyc0[m], (size_t)(npno + 1));
        ensure_buf(ws_Vb[m], (size_t)(m_res + 1) * (size_t)(npno + 1));
        ensure_buf(ws_Zb[m], (size_t)m_res * (size_t)(npno + 1));
        ensure_buf(ws_Ub[m], (size_t)m_res * (size_t)neq);
        if (lg_k_max > 0) {
            ensure_buf(ws_lgZ[m], (size_t)lg_k_max * (size_t)(npno + 1));
            ensure_buf(ws_lgU[m], (size_t)lg_k_max * (size_t)neq);
        }
    }

    const int ldH = m_res + 1;
    H.assign((size_t)ldH * (size_t)m_res, 0.0);
    cs.assign((size_t)m_res, 0.0);
    sn.assign((size_t)m_res, 0.0);
    g.assign((size_t)(m_res + 1), 0.0);
    y.assign((size_t)m_res, 0.0);
    y_prev.assign((size_t)m_res, 0.0);
    loc_h.resize((size_t)(m_res + 1), 0.0);
    glob_h.resize((size_t)(m_res + 1), 0.0);

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    for (m = 1; m <= caps; m++)
        memcpy(F[m], FF[m], (size_t)neq * sizeof(double));

    initial_vel_residual(E, V, P, F, inner_imp * v_res);

    if (compressible)
        assemble_div_rho_u(E, V, r0, lev);
    else
        assemble_div_u(E, V, r0, lev);
    mask_locked_p_residual(E, r0, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r0) / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    double best_div = E->monitor.incompressibility;
    int have_best = 1;
    for (m = 1; m <= caps; m++) {
        memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
        memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
    }

    if (E->control.print_convergence && E->parallel.me == 0) {
        print_convergence_progress(E, count, time0, v_norm, p_norm,
                                   dvelocity, dpressure, E->monitor.incompressibility);
    }

    int lg_len = 0;
    int lg_head = 0;

    /* Outer restart loop */
    while ((count < *steps_max) && keep_iterating(E, imp, converging)) {
        const int is_restart = (count > 0);
        if (is_restart) {
            /* Refresh momentum balance (K*V + grad(P) = FF) across restarts */
            for (m = 1; m <= caps; m++)
                memcpy(F[m], FF[m], (size_t)neq * sizeof(double));
            initial_vel_residual(E, V, P, F, inner_imp * v_res);

            /* Recompute exact true physical divergence residual */
            if (compressible)
                assemble_div_rho_u(E, V, r0, lev);
            else
                assemble_div_u(E, V, r0, lev);
            mask_locked_p_residual(E, r0, lev);

            E->monitor.vdotv = global_v_norm2(E, V);
            E->monitor.incompressibility = sqrt(global_div_norm2(E, r0) / (1e-32 + E->monitor.vdotv));

            if (E->monitor.incompressibility < best_div) {
                best_div = E->monitor.incompressibility;
                have_best = 1;
                for (m = 1; m <= caps; m++) {
                    memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                    memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
                }
            }

            /* Reset consecutive convergence counter across restart boundary */
            converging = 0;
        }

        /* Save cycle start (V_cyc0, P_cyc0) for LGMRES error approximation */
        if (lg_k_max > 0) {
            for (m = 1; m <= caps; m++) {
                memcpy(V_cyc0[m], V[m], (size_t)neq * sizeof(double));
                memcpy(&P_cyc0[m][1], &P[m][1], (size_t)npno * sizeof(double));
            }
        }

        /* beta = ||r0||_W */
        double loc_beta2 = 0.0, glob_beta2 = 0.0;
        for (m = 1; m <= caps; m++) {
            const double * __restrict__ rm = r0[m];
            const struct COORD * __restrict__ ecom = E->eco[m];
            double s = 0.0;
            for (j = 1; j <= npno; j++)
                s += (rm[j] * rm[j]) / ecom[j].area;
            loc_beta2 += s;
        }
        MPI_Allreduce(&loc_beta2, &glob_beta2, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
        double beta = sqrt(glob_beta2);
        if (beta <= 1e-32)
            break;

        /* v_0 = r0 / beta */
        const double inv_beta = 1.0 / beta;
        for (m = 1; m <= caps; m++) {
            double * __restrict__ v0 = ws_Vb[m].data();
            const double * __restrict__ rm = r0[m];
            for (j = 1; j <= npno; j++)
                v0[j] = rm[j] * inv_beta;
        }

        std::fill(g.begin(), g.end(), 0.0);
        std::fill(y_prev.begin(), y_prev.end(), 0.0);
        g[0] = beta;

        const int n_aug = (lg_k_max > 0) ? lg_len : 0;
        const int m_arnoldi = m_res - n_aug;
        double prev_dv = 1.0;
        int cyc_steps = 0;

        /* Inner Arnoldi + optional LGMRES augmentation cycle k = 0 .. m_res - 1 */
        for (int k = 0; k < m_res && count < *steps_max && keep_iterating(E, imp, converging); k++) {
            double *Zk_ptrs[NCS];
            double *Uk_ptrs[NCS];
            const int use_aug = (n_aug > 0 && k >= m_arnoldi);

            if (use_aug) {
                /* LGMRES augmented error direction: Z_k and U_k are already paired (K*U_k = G*Z_k)
                 * with ZERO extra inner MG solves! */
                const int aug_idx = (lg_head - 1 - (k - m_arnoldi) + lg_k_max * 4) % lg_k_max;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ zk = ws_Zb[m].data() + (size_t)k * (size_t)(npno + 1);
                    double * __restrict__ uk = ws_Ub[m].data() + (size_t)k * (size_t)neq;
                    const double * __restrict__ lz = ws_lgZ[m].data() + (size_t)aug_idx * (size_t)(npno + 1);
                    const double * __restrict__ lu = ws_lgU[m].data() + (size_t)aug_idx * (size_t)neq;
                    memcpy(&zk[1], &lz[1], (size_t)npno * sizeof(double));
                    memcpy(uk, lu, (size_t)neq * sizeof(double));
                    Zk_ptrs[m] = zk;
                    Uk_ptrs[m] = uk;
                }
                valid = 1;
            } else {
                double *Vk_ptrs[NCS];
                for (m = 1; m <= caps; m++) {
                    Vk_ptrs[m] = ws_Vb[m].data() + (size_t)k * (size_t)(npno + 1);
                    Zk_ptrs[m] = ws_Zb[m].data() + (size_t)k * (size_t)(npno + 1);
                    Uk_ptrs[m] = ws_Ub[m].data() + (size_t)k * (size_t)neq;
                }
                apply_pressure_precond(E, Vk_ptrs, Zk_ptrs, lev, 1.0, 0);

                /* Safe bounded inner tolerance: never allow 1/|g[k]| to explode near
                 * convergence (prevents hidden momentum drift & jump on restart). */
                const double floor_scale = citcom_max(fabs(g[k]), 0.1 * beta);
                const double gk_scale = (floor_scale > 1e-30) ? floor_scale : 1e-30;
                const double scaled_acc = (inner_imp * v_res) / gk_scale;
                assemble_grad_p(E, Zk_ptrs, F, lev);
                valid = solve_del2_u(E, Uk_ptrs, F, scaled_acc, lev);
                if (!valid && (E->parallel.me == 0)) {
                    fputs("Warning: solver not converging! 1\n", stderr);
                    fputs("Warning: solver not converging! 1\n", E->fp);
                }
                strip_bcs_from_residual(E, Uk_ptrs, lev);
            }

            /* Schur action: w = div(U_k) or div(rho * U_k) */
            if (compressible)
                assemble_div_rho_u(E, Uk_ptrs, w_vec, lev);
            else
                assemble_div_u(E, Uk_ptrs, w_vec, lev);

            /* CGS2 orthogonalization in W-norm (2 fused Allreduces, O(eps) orthogonality) */
            double *Hk = &H[(size_t)k * (size_t)ldH];
            for (int i = 0; i <= k; i++) Hk[i] = 0.0;

            for (int pass = 0; pass < 2; pass++) {
                for (int i = 0; i <= k; i++) loc_h[i] = 0.0;
                for (m = 1; m <= caps; m++) {
                    const double * __restrict__ wm = w_vec[m];
                    const struct COORD * __restrict__ ecom = E->eco[m];
                    const double *vb_base = ws_Vb[m].data();
                    for (int i = 0; i <= k; i++) {
                        const double * __restrict__ vi = vb_base + (size_t)i * (size_t)(npno + 1);
                        double acc = 0.0;
                        for (j = 1; j <= npno; j++)
                            acc += (wm[j] * vi[j]) / ecom[j].area;
                        loc_h[i] += acc;
                    }
                }
                MPI_Allreduce(loc_h.data(), glob_h.data(), k + 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
                for (int i = 0; i <= k; i++) Hk[i] += glob_h[i];

                for (m = 1; m <= caps; m++) {
                    double * __restrict__ wm = w_vec[m];
                    const double *vb_base = ws_Vb[m].data();
                    for (int i = 0; i <= k; i++) {
                        const double hij = glob_h[i];
                        const double * __restrict__ vi = vb_base + (size_t)i * (size_t)(npno + 1);
                        for (j = 1; j <= npno; j++)
                            wm[j] -= hij * vi[j];
                    }
                }
            }

            /* h_{k+1, k} = ||w||_W */
            double loc_w2 = 0.0, glob_w2 = 0.0;
            for (m = 1; m <= caps; m++) {
                const double * __restrict__ wm = w_vec[m];
                const struct COORD * __restrict__ ecom = E->eco[m];
                double s = 0.0;
                for (j = 1; j <= npno; j++)
                    s += (wm[j] * wm[j]) / ecom[j].area;
                loc_w2 += s;
            }
            MPI_Allreduce(&loc_w2, &glob_w2, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
            double h_next = sqrt(glob_w2);
            Hk[k + 1] = h_next;

            if (h_next > 1e-32 && (k + 1) < m_res) {
                const double inv_h = 1.0 / h_next;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ vnext = ws_Vb[m].data() + (size_t)(k + 1) * (size_t)(npno + 1);
                    const double * __restrict__ wm = w_vec[m];
                    for (j = 1; j <= npno; j++)
                        vnext[j] = wm[j] * inv_h;
                }
            }

            /* Apply previous Givens rotations to Hk */
            for (int i = 0; i < k; i++) {
                const double tmp = cs[i] * Hk[i] + sn[i] * Hk[i + 1];
                Hk[i + 1] = -sn[i] * Hk[i] + cs[i] * Hk[i + 1];
                Hk[i] = tmp;
            }

            /* Compute new Givens rotation for (Hk[k], Hk[k+1]) */
            const double denom = hypot(Hk[k], Hk[k + 1]);
            if (denom > 1e-32) {
                cs[k] = Hk[k] / denom;
                sn[k] = Hk[k + 1] / denom;
            } else {
                cs[k] = 1.0;
                sn[k] = 0.0;
            }
            Hk[k] = cs[k] * Hk[k] + sn[k] * Hk[k + 1];
            Hk[k + 1] = 0.0;

            /* Noise-aware ill-conditioned Hessenberg guard: abort cycle cleanly
             * BEFORE mutating (P, V) if H[k,k] drops into inner-MG noise floor. */
            const double h00 = fabs(H[0]);
            const double noise_floor = (E->control.inner_rel_tol > 0.0)
                                       ? citcom_max(1e-8, 1e-5 * E->control.inner_rel_tol)
                                       : 1e-8;
            const double diag_tol = (h00 > 1e-30) ? (noise_floor * h00) : 1e-32;
            if (k > 0 && fabs(Hk[k]) <= diag_tol) {
                break;
            }

            const double gk_new = cs[k] * g[k];
            g[k + 1] = -sn[k] * g[k];
            g[k] = gk_new;

            /* Back-substitute (k+1)x(k+1) upper triangular H * y = g */
            for (int i = k; i >= 0; i--) {
                double rhs = g[i];
                for (int col = i + 1; col <= k; col++)
                    rhs -= H[(size_t)col * (size_t)ldH + (size_t)i] * y[col];
                const double diag = H[(size_t)i * (size_t)ldH + (size_t)i];
                y[i] = (fabs(diag) > diag_tol) ? (rhs / diag) : 0.0;
            }

            /* Assemble candidate incremental step (dP_step, dV_step) BEFORE updating (P, V) */
            for (m = 1; m <= caps; m++) {
                double * __restrict__ dPm = dP_step[m];
                double * __restrict__ dVm = dV_step[m];
                for (j = 1; j <= npno; j++) dPm[j] = 0.0;
                for (j = 0; j < neq; j++)   dVm[j] = 0.0;

                const double *zb_base = ws_Zb[m].data();
                const double *ub_base = ws_Ub[m].data();
                for (int i = 0; i <= k; i++) {
                    const double dy = y[i] - y_prev[i];
                    if (dy == 0.0) continue;
                    const double * __restrict__ zi = zb_base + (size_t)i * (size_t)(npno + 1);
                    const double * __restrict__ ui = ub_base + (size_t)i * (size_t)neq;
                    for (j = 1; j <= npno; j++) dPm[j] += dy * zi[j];
                    for (j = 0; j < neq; j++)   dVm[j] += dy * ui[j];
                }
            }

            /* Evaluate candidate step norm BEFORE committing to (P, V) to reject wild jumps */
            double loc4[4] = {0.0, 0.0, 0.0, 0.0};
            double glob4[4] = {0.0, 0.0, 0.0, 0.0};
            const int nno = E->lmesh.nno;
            for (m = 1; m <= caps; m++) {
                const double * __restrict__ Vm  = V[m];
                const double * __restrict__ dVm = dV_step[m];
                const double * __restrict__ nmass = E->NMass[m];
                const struct ID * __restrict__ idm = E->id[m];
                double sv = 0.0, sdv = 0.0;
                for (j = 1; j <= nno; j++) {
                    const int e1 = idm[j].doff[1], e2 = idm[j].doff[2], e3 = idm[j].doff[3];
                    const double w = nmass[j];
                    const double v1 = Vm[e1] - dVm[e1];
                    const double v2 = Vm[e2] - dVm[e2];
                    const double v3 = Vm[e3] - dVm[e3];
                    sv  += (v1*v1 + v2*v2 + v3*v3) * w;
                    sdv += (dVm[e1]*dVm[e1] + dVm[e2]*dVm[e2] + dVm[e3]*dVm[e3]) * w;
                }
                loc4[0] += sv;
                loc4[2] += sdv;

                const double * __restrict__ Pm  = P[m];
                const double * __restrict__ dPm = dP_step[m];
                const struct COORD * __restrict__ ecom = E->eco[m];
                double sp = 0.0, sdp = 0.0;
                for (j = 1; j <= npno; j++) {
                    const double area = ecom[j].area;
                    const double pv = Pm[j] + dPm[j];
                    sp  += pv * pv * area;
                    sdp += dPm[j] * dPm[j] * area;
                }
                loc4[1] += sp;
                loc4[3] += sdp;
            }
            MPI_Allreduce(loc4, glob4, 4, MPI_DOUBLE, MPI_SUM, E->parallel.world);

            const double cand_vdotv = glob4[0] * inv_vol;
            const double cand_pdotp = glob4[1] * inv_vol;
            const double cand_dv = sqrt((glob4[2] * inv_vol) / (1e-32 + cand_vdotv));
            const double cand_dp = sqrt((glob4[3] * inv_vol) / (1e-32 + cand_pdotp));

            /* Wild-jump rejection guard: if near convergence and Hessenberg blowup
             * tries to spike dV by >15x, reject step cleanly and trigger restart. */
            if (k >= 2 && prev_dv < 0.02 && cand_dv > 15.0 * citcom_max(prev_dv, imp) && cand_dv > 0.05) {
                break;
            }

            /* Commit safe step to (P, V) */
            for (m = 1; m <= caps; m++) {
                double * __restrict__ Pm = P[m];
                double * __restrict__ Vm = V[m];
                const double * __restrict__ dPm = dP_step[m];
                const double * __restrict__ dVm = dV_step[m];
                for (j = 1; j <= npno; j++) Pm[j] += dPm[j];
                for (j = 0; j < neq; j++)   Vm[j] -= dVm[j];
            }
            for (int i = 0; i <= k; i++) y_prev[i] = y[i];

            E->monitor.vdotv = cand_vdotv;
            E->monitor.pdotp = cand_pdotp;
            v_norm = sqrt(cand_vdotv);
            p_norm = sqrt(cand_pdotp);
            dvelocity = cand_dv;
            dpressure = cand_dp;
            prev_dv = cand_dv;
            const double div_norm2 = (g[k + 1] * g[k + 1]) * inv_vol;
            E->monitor.incompressibility = sqrt(div_norm2 / (1e-32 + cand_vdotv));

            count++;
            cyc_steps++;

            if (!valid || (is_restart && k == 0)) {
                converging = 0;
            } else {
                if (E->control.check_pressure_convergence) {
                    if (dvelocity < imp && dpressure < imp)
                        converging++;
                    else
                        converging = 0;
                } else {
                    if (dvelocity < imp)
                        converging++;
                    else
                        converging = 0;
                }
            }

            /* Before exiting on convergence, verify true physical divergence residual */
            if (!keep_iterating(E, imp, converging)) {
                if (compressible)
                    assemble_div_rho_u(E, V, r0, lev);
                else
                    assemble_div_u(E, V, r0, lev);
                mask_locked_p_residual(E, r0, lev);
                E->monitor.incompressibility = sqrt(global_div_norm2(E, r0) / (1e-32 + E->monitor.vdotv));
            }

            if (valid && E->monitor.incompressibility < best_div) {
                best_div = E->monitor.incompressibility;
                have_best = 1;
                for (m = 1; m <= caps; m++) {
                    memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                    memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
                }
            }

            if (E->control.print_convergence && E->parallel.me == 0) {
                print_convergence_progress(E, count, time0, v_norm, p_norm,
                                           dvelocity, dpressure, E->monitor.incompressibility);
            }

            if (h_next <= 1e-32)
                break; /* Happy breakdown: exact solution reached in subspace */
        } /* end inner Arnoldi cycle */

        /* Save cycle error approximation (dP_cyc, -dV_cyc) for LGMRES augmentation */
        if (lg_k_max > 0 && cyc_steps > 0) {
            double loc_z2 = 0.0, glob_z2 = 0.0;
            for (m = 1; m <= caps; m++) {
                const double * __restrict__ Pm  = P[m];
                const double * __restrict__ P0m = P_cyc0[m];
                const struct COORD * __restrict__ ecom = E->eco[m];
                double sz = 0.0;
                for (j = 1; j <= npno; j++) {
                    const double dp = Pm[j] - P0m[j];
                    sz += dp * dp * ecom[j].area;
                }
                loc_z2 += sz;
            }
            MPI_Allreduce(&loc_z2, &glob_z2, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
            const double zn = sqrt(glob_z2);
            if (zn > 1e-30) {
                const double inv_zn = 1.0 / zn;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ lz = ws_lgZ[m].data() + (size_t)lg_head * (size_t)(npno + 1);
                    double * __restrict__ lu = ws_lgU[m].data() + (size_t)lg_head * (size_t)neq;
                    const double * __restrict__ Pm  = P[m];
                    const double * __restrict__ P0m = P_cyc0[m];
                    const double * __restrict__ Vm  = V[m];
                    const double * __restrict__ V0m = V_cyc0[m];
                    for (j = 1; j <= npno; j++) lz[j] = (Pm[j] - P0m[j]) * inv_zn;
                    for (j = 0; j < neq; j++)   lu[j] = (V0m[j] - Vm[j]) * inv_zn;
                }
                lg_head = (lg_head + 1) % lg_k_max;
                if (lg_len < lg_k_max) lg_len++;
            }
        }
    } /* end outer restart loop */

    /* Final true physical divergence verification & best-iterate safeguard */
    if (compressible)
        assemble_div_rho_u(E, V, r0, lev);
    else
        assemble_div_u(E, V, r0, lev);
    mask_locked_p_residual(E, r0, lev);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r0) / (1e-32 + E->monitor.vdotv));

    if (have_best && keep_iterating(E, imp, converging) && E->monitor.incompressibility > best_div * 1.05) {
        for (m = 1; m <= caps; m++) {
            memcpy(V[m], V_best[m], (size_t)neq * sizeof(double));
            memcpy(&P[m][1], &P_best[m][1], (size_t)npno * sizeof(double));
        }
        E->monitor.incompressibility = best_div;
    }

    *steps_max = count;
    return;
}


/* =========================================================================
 * Monolithic Block-Triangular Coupled Saddle-Point FGMRES / LGMRES
 * (uzawa=coupled_fgmres).
 * Solves the full coupled Stokes saddle-point system directly in (V, P):
 *     [ K   G ] [ dV ]   [ F - K*V0 - G*P0 ]
 *     [ D   0 ] [ dP ] = [     -D*V0       ]
 * Right-preconditioned by the Upper Block-Triangular preconditioner:
 *     P_BT^{-1} (v_u, v_p) = (z_u, z_p)
 *       1) z_p = -S_tilde^{-1} v_p  (zero-mean projected)
 *       2) z_u = K_tilde^{-1} (v_u - G * z_p)  (only 1-2 V-cycles!)
 * Benefits:
 * - Zero hidden momentum drift: explicitly minimizes dimensionless weighted
 *   joint residual sqrt((||r_u||/||F||)^2 + (div/v)^2).
 * - Requires only 1-2 V-cycles per outer step (vs 5-16 in nested Uzawa).
 * - Unified handling of incompressible (BA/EBA) and compressible (ALA/TALA).
 * ========================================================================= */
static void solve_Ahat_p_fhat_CoupledFGMRES(struct All_variables *E,
                                            double **V, double **P, double **FF,
                                            double imp, int *steps_max)
{
    int m, j, count, lev, npno, neq, nno;
    double *ru0[NCS], *rp0[NCS], *wu[NCS], *wp[NCS], *Gzp[NCS], *rhs_u[NCS];
    double *dV_step[NCS], *dP_step[NCS], *V_best[NCS], *P_best[NCS], *V_cyc0[NCS], *P_cyc0[NCS];
    double v_res, time0, v_norm, p_norm, dvelocity, dpressure;
    int converging;

    npno = E->lmesh.npno;
    neq  = E->lmesh.neq;
    nno  = E->lmesh.nno;
    lev  = E->mesh.levmax;

    const int caps = E->sphere.caps_per_proc;
    const int m_res = (E->control.fgmres_restart >= 2) ? E->control.fgmres_restart : 40;
    const int lg_k_max = citcom_min(citcom_max(E->control.lgmres_k, 0), citcom_max(0, m_res - 2));
    const int compressible = (E->control.inv_gruneisen != 0);
    const double inv_vol = 1.0 / E->mesh.volume;

    static std::vector<double> ws_ru0[NCS], ws_rp0[NCS], ws_wu[NCS], ws_wp[NCS], ws_Gzp[NCS], ws_rhsu[NCS];
    static std::vector<double> ws_dV[NCS], ws_dP[NCS], ws_Vbest[NCS], ws_Pbest[NCS], ws_Vcyc0[NCS], ws_Pcyc0[NCS];
    static std::vector<double> ws_Vu[NCS], ws_Vp[NCS], ws_Zu[NCS], ws_Zp[NCS];
    static std::vector<double> ws_lgZu[NCS], ws_lgZp[NCS];
    static std::vector<double> H, cs, sn, g, y, y_prev, loc_h, glob_h;

    for (m = 1; m <= caps; m++) {
        ru0[m]     = ensure_buf(ws_ru0[m],   (size_t)(neq + 1));
        rp0[m]     = ensure_buf(ws_rp0[m],   (size_t)(npno + 1));
        wu[m]      = ensure_buf(ws_wu[m],    (size_t)(neq + 1));
        wp[m]      = ensure_buf(ws_wp[m],    (size_t)(npno + 1));
        Gzp[m]     = ensure_buf(ws_Gzp[m],   (size_t)(neq + 1));
        rhs_u[m]   = ensure_buf(ws_rhsu[m],  (size_t)(neq + 1));
        dV_step[m] = ensure_buf(ws_dV[m],    (size_t)(neq + 1));
        dP_step[m] = ensure_buf(ws_dP[m],    (size_t)(npno + 1));
        V_best[m]  = ensure_buf(ws_Vbest[m], (size_t)(neq + 1));
        P_best[m]  = ensure_buf(ws_Pbest[m], (size_t)(npno + 1));
        V_cyc0[m]  = ensure_buf(ws_Vcyc0[m], (size_t)(neq + 1));
        P_cyc0[m]  = ensure_buf(ws_Pcyc0[m], (size_t)(npno + 1));
        ensure_buf(ws_Vu[m], (size_t)(m_res + 1) * (size_t)(neq + 1));
        ensure_buf(ws_Vp[m], (size_t)(m_res + 1) * (size_t)(npno + 1));
        ensure_buf(ws_Zu[m], (size_t)m_res * (size_t)(neq + 1));
        ensure_buf(ws_Zp[m], (size_t)m_res * (size_t)(npno + 1));
        if (lg_k_max > 0) {
            ensure_buf(ws_lgZu[m], (size_t)lg_k_max * (size_t)(neq + 1));
            ensure_buf(ws_lgZp[m], (size_t)lg_k_max * (size_t)(npno + 1));
        }
    }

    const int ldH = m_res + 1;
    H.assign((size_t)ldH * (size_t)m_res, 0.0);
    cs.assign((size_t)m_res, 0.0);
    sn.assign((size_t)m_res, 0.0);
    g.assign((size_t)(m_res + 1), 0.0);
    y.assign((size_t)m_res, 0.0);
    y_prev.assign((size_t)m_res, 0.0);
    loc_h.resize((size_t)(m_res + 1), 0.0);
    glob_h.resize((size_t)(m_res + 1), 0.0);

    time0 = CPU_time0();
    count = 0;
    v_res = (E->monitor.fdotf > 1e-30) ? E->monitor.fdotf : 1.0;

    /* Helper lambda: compute exact coupled residual ru = strip(FF - K*V - G*P), rp = -D*V */
    auto compute_coupled_residual = [&](double **ru_out, double **rp_out,
                                        double *mom_rel_out, double *div_norm2_out) {
        assemble_grad_p(E, P, Gzp, lev);
        assemble_del2_u(E, V, wu, lev, 1);
        for (m = 1; m <= caps; m++) {
            double * __restrict__ rum = ru_out[m];
            const double * __restrict__ fm = FF[m];
            const double * __restrict__ gm = Gzp[m];
            const double * __restrict__ km = wu[m];
            for (j = 0; j < neq; j++)
                rum[j] = fm[j] - gm[j] - km[j];
        }
        strip_bcs_from_residual(E, ru_out, lev);

        if (compressible)
            assemble_div_rho_u(E, V, rp_out, lev);
        else
            assemble_div_u(E, V, rp_out, lev);
        mask_locked_p_residual(E, rp_out, lev);
        for (m = 1; m <= caps; m++)
            for (j = 1; j <= npno; j++)
                rp_out[m][j] = -rp_out[m][j];

        const double ru_norm = sqrt(global_vdot(E, ru_out, ru_out, lev));
        const double rp_div2 = global_div_norm2(E, rp_out);
        if (mom_rel_out) *mom_rel_out = ru_norm / v_res;
        if (div_norm2_out) *div_norm2_out = rp_div2;
    };

    /* Cold-start warm-up if V is initially zero: 1 V-cycle establishes physical ||V|| scale */
    double v_ref2 = global_v_norm2(E, V);
    if (v_ref2 <= 1e-24) {
        double mom_tmp = 0.0, div_tmp = 0.0;
        compute_coupled_residual(ru0, rp0, &mom_tmp, &div_tmp);
        apply_mg_precond(E, dV_step, ru0, lev);
        for (m = 1; m <= caps; m++)
            for (j = 0; j < neq; j++)
                V[m][j] += dV_step[m][j];
        v_ref2 = global_v_norm2(E, V);
    }
    if (v_ref2 <= 1e-24) v_ref2 = 1.0;

    /* Dimensionless balanced inner-product weights:
     * W_u * ||r_u||^2 = (||r_u|| / ||F||)^2,  W_p * ||r_p||_W^2 = (||div(V)||_L2 / ||V_ref||_L2)^2 */
    const double W_u = 1.0 / (v_res * v_res);
    const double W_p = inv_vol / v_ref2;

    double mom_rel = 1.0, div_n2 = 0.0;
    compute_coupled_residual(ru0, rp0, &mom_rel, &div_n2);
    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.pdotp = global_p_norm2(E, P);
    E->monitor.incompressibility = sqrt(div_n2 / (1e-32 + E->monitor.vdotv));
    E->monitor.momentum_residual = mom_rel * v_res;

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;

    double best_score = sqrt(mom_rel * mom_rel + E->monitor.incompressibility * E->monitor.incompressibility);
    double best_div = E->monitor.incompressibility;
    int have_best = 1;
    for (m = 1; m <= caps; m++) {
        memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
        memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
    }

    if (E->control.print_convergence && E->parallel.me == 0) {
        print_convergence_progress(E, count, time0, v_norm, p_norm,
                                   dvelocity, dpressure, E->monitor.incompressibility);
    }

    const double mom_tol = citcom_max(imp * 2.0, 1.0e-3);
    int lg_len = 0, lg_head = 0;

    /* Helper: coupled W-norm squared of (au, ap) */
    auto coupled_norm = [&](double **au, double **ap) -> double {
        double loc = 0.0, glob = 0.0;
        for (m = 1; m <= caps; m++) {
            const double * __restrict__ aum = au[m];
            const unsigned int * __restrict__ nm = E->NODE[lev][m];
            const struct ID * __restrict__ idm = E->ID[lev][m];
            double su = 0.0;
            for (int n = 1; n <= nno; n++) {
                if (!(nm[n] & OFFSIDE)) {
                    const int e1 = idm[n].doff[1], e2 = idm[n].doff[2], e3 = idm[n].doff[3];
                    su += aum[e1]*aum[e1] + aum[e2]*aum[e2] + aum[e3]*aum[e3];
                }
            }
            const double * __restrict__ apm = ap[m];
            const struct COORD * __restrict__ ecom = E->eco[m];
            double sp = 0.0;
            for (j = 1; j <= npno; j++)
                sp += (apm[j] * apm[j]) / ecom[j].area;
            loc += W_u * su + W_p * sp;
        }
        MPI_Allreduce(&loc, &glob, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
        return sqrt(glob);
    };

    /* Outer restart loop */
    while ((count < *steps_max) && (keep_iterating(E, imp, converging) || mom_rel > mom_tol)) {
        const int is_restart = (count > 0);
        if (is_restart) {
            compute_coupled_residual(ru0, rp0, &mom_rel, &div_n2);
            E->monitor.vdotv = global_v_norm2(E, V);
            E->monitor.incompressibility = sqrt(div_n2 / (1e-32 + E->monitor.vdotv));
            E->monitor.momentum_residual = mom_rel * v_res;
            const double sc = sqrt(mom_rel * mom_rel + E->monitor.incompressibility * E->monitor.incompressibility);
            if (sc < best_score) {
                best_score = sc;
                best_div = E->monitor.incompressibility;
                have_best = 1;
                for (m = 1; m <= caps; m++) {
                    memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                    memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
                }
            }
            if (!keep_iterating(E, imp, converging) && mom_rel <= mom_tol)
                break;
            converging = 0;
        }

        if (lg_k_max > 0) {
            for (m = 1; m <= caps; m++) {
                memcpy(V_cyc0[m], V[m], (size_t)neq * sizeof(double));
                memcpy(&P_cyc0[m][1], &P[m][1], (size_t)npno * sizeof(double));
            }
        }

        const double beta = coupled_norm(ru0, rp0);
        if (beta <= 1e-30) break;

        const double inv_beta = 1.0 / beta;
        for (m = 1; m <= caps; m++) {
            double * __restrict__ vu0 = ws_Vu[m].data();
            double * __restrict__ vp0 = ws_Vp[m].data();
            const double * __restrict__ rum = ru0[m];
            const double * __restrict__ rpm = rp0[m];
            for (j = 0; j < neq; j++)    vu0[j] = rum[j] * inv_beta;
            for (j = 1; j <= npno; j++)  vp0[j] = rpm[j] * inv_beta;
        }

        std::fill(g.begin(), g.end(), 0.0);
        std::fill(y_prev.begin(), y_prev.end(), 0.0);
        g[0] = beta;

        const int n_aug = (lg_k_max > 0) ? lg_len : 0;
        const int m_arnoldi = m_res - n_aug;
        int cyc_steps = 0;

        for (int k = 0; k < m_res && count < *steps_max && (keep_iterating(E, imp, converging) || mom_rel > mom_tol); k++) {
            double *Zuk_ptrs[NCS], *Zpk_ptrs[NCS];
            const int use_aug = (n_aug > 0 && k >= m_arnoldi);

            if (use_aug) {
                const int aug_idx = (lg_head - 1 - (k - m_arnoldi) + lg_k_max * 4) % lg_k_max;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ zuk = ws_Zu[m].data() + (size_t)k * (size_t)(neq + 1);
                    double * __restrict__ zpk = ws_Zp[m].data() + (size_t)k * (size_t)(npno + 1);
                    const double * __restrict__ lzu = ws_lgZu[m].data() + (size_t)aug_idx * (size_t)(neq + 1);
                    const double * __restrict__ lzp = ws_lgZp[m].data() + (size_t)aug_idx * (size_t)(npno + 1);
                    memcpy(zuk, lzu, (size_t)neq * sizeof(double));
                    memcpy(&zpk[1], &lzp[1], (size_t)npno * sizeof(double));
                    Zuk_ptrs[m] = zuk;
                    Zpk_ptrs[m] = zpk;
                }
                assemble_grad_p(E, Zpk_ptrs, Gzp, lev);
            } else {
                /* Upper Block-Triangular Preconditioner P_BT^{-1} (v_u, v_p):
                 * Step 1: z_p = -M_p^{-1} v_p (bpi / visc_mass / wbfbt), zero-mean projected */
                double *Vpk_ptrs[NCS];
                for (m = 1; m <= caps; m++) {
                    Vpk_ptrs[m] = ws_Vp[m].data() + (size_t)k * (size_t)(npno + 1);
                    Zpk_ptrs[m] = ws_Zp[m].data() + (size_t)k * (size_t)(npno + 1);
                    Zuk_ptrs[m] = ws_Zu[m].data() + (size_t)k * (size_t)(neq + 1);
                }
                apply_pressure_precond(E, Vpk_ptrs, Zpk_ptrs, lev, -1.0, 1);

                /* Step 2: rhs_u = v_u - G * z_p, then z_u = K_tilde^{-1} rhs_u */
                assemble_grad_p(E, Zpk_ptrs, Gzp, lev);
                for (m = 1; m <= caps; m++) {
                    const double * __restrict__ vuk = ws_Vu[m].data() + (size_t)k * (size_t)(neq + 1);
                    const double * __restrict__ gzpm = Gzp[m];
                    double * __restrict__ rhsm = rhs_u[m];
                    for (j = 0; j < neq; j++)
                        rhsm[j] = vuk[j] - gzpm[j];
                }
                strip_bcs_from_residual(E, rhs_u, lev);

                const int req_mg = E->control.inner_mg_cycles;
                if (req_mg == 1 || (req_mg == 0 && E->control.inner_rel_tol <= 0.0 &&
                                    strcmp(E->control.inner_solver, "mg") == 0)) {
                    apply_mg_precond(E, Zuk_ptrs, rhs_u, lev);
                    if (E->control.print_convergence && E->parallel.me == 0) {
                        fprintf(E->fp, " *  residual (001) = coupled_vcycle\n");
                    }
                } else {
                    const int saved_inner = E->control.inner_mg_cycles;
                    const double saved_rel = E->control.inner_rel_tol;
                    if (req_mg > 0) {
                        E->control.inner_mg_cycles = req_mg;
                        E->control.inner_rel_tol = (saved_rel > 0.0) ? saved_rel : 1.0e-12;
                    } else if (saved_rel <= 0.0) {
                        E->control.inner_mg_cycles = 2;
                        E->control.inner_rel_tol = 1.0e-12;
                    }
                    const double rhs_n = sqrt(global_vdot(E, rhs_u, rhs_u, lev));
                    const double acc_u = (E->control.inner_rel_tol > 0.0)
                                         ? (E->control.inner_rel_tol * rhs_n)
                                         : (0.1 * rhs_n);
                    solve_del2_u(E, Zuk_ptrs, rhs_u, acc_u, lev);
                    E->control.inner_mg_cycles = saved_inner;
                    E->control.inner_rel_tol = saved_rel;
                }
                strip_bcs_from_residual(E, Zuk_ptrs, lev);
            }

            /* Coupled saddle-point matvec: w_u = K*z_u + G*z_p (reusing Gzp!), w_p = D*z_u */
            assemble_del2_u(E, Zuk_ptrs, wu, lev, 1);
            for (m = 1; m <= caps; m++) {
                double * __restrict__ wum = wu[m];
                const double * __restrict__ gzpm = Gzp[m];
                for (j = 0; j < neq; j++)
                    wum[j] += gzpm[j];
            }
            strip_bcs_from_residual(E, wu, lev);

            if (compressible)
                assemble_div_rho_u(E, Zuk_ptrs, wp, lev);
            else
                assemble_div_u(E, Zuk_ptrs, wp, lev);
            mask_locked_p_residual(E, wp, lev);

            /* CGS2 orthogonalization in coupled W-inner product (2 fused MPI_Allreduce) */
            double *Hk = &H[(size_t)k * (size_t)ldH];
            for (int i = 0; i <= k; i++) Hk[i] = 0.0;

            for (int pass = 0; pass < 2; pass++) {
                for (int i = 0; i <= k; i++) loc_h[i] = 0.0;
                for (m = 1; m <= caps; m++) {
                    const double * __restrict__ wum = wu[m];
                    const double * __restrict__ wpm = wp[m];
                    const unsigned int * __restrict__ nm = E->NODE[lev][m];
                    const struct ID * __restrict__ idm = E->ID[lev][m];
                    const struct COORD * __restrict__ ecom = E->eco[m];
                    const double *vu_base = ws_Vu[m].data();
                    const double *vp_base = ws_Vp[m].data();
                    for (int i = 0; i <= k; i++) {
                        const double * __restrict__ vui = vu_base + (size_t)i * (size_t)(neq + 1);
                        const double * __restrict__ vpi = vp_base + (size_t)i * (size_t)(npno + 1);
                        double su = 0.0, sp = 0.0;
                        for (int n = 1; n <= nno; n++) {
                            if (!(nm[n] & OFFSIDE)) {
                                const int e1 = idm[n].doff[1], e2 = idm[n].doff[2], e3 = idm[n].doff[3];
                                su += wum[e1]*vui[e1] + wum[e2]*vui[e2] + wum[e3]*vui[e3];
                            }
                        }
                        for (j = 1; j <= npno; j++)
                            sp += (wpm[j] * vpi[j]) / ecom[j].area;
                        loc_h[i] += W_u * su + W_p * sp;
                    }
                }
                MPI_Allreduce(loc_h.data(), glob_h.data(), k + 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
                for (int i = 0; i <= k; i++) Hk[i] += glob_h[i];

                for (m = 1; m <= caps; m++) {
                    double * __restrict__ wum = wu[m];
                    double * __restrict__ wpm = wp[m];
                    const double *vu_base = ws_Vu[m].data();
                    const double *vp_base = ws_Vp[m].data();
                    for (int i = 0; i <= k; i++) {
                        const double hij = glob_h[i];
                        const double * __restrict__ vui = vu_base + (size_t)i * (size_t)(neq + 1);
                        const double * __restrict__ vpi = vp_base + (size_t)i * (size_t)(npno + 1);
                        for (j = 0; j < neq; j++)    wum[j] -= hij * vui[j];
                        for (j = 1; j <= npno; j++)  wpm[j] -= hij * vpi[j];
                    }
                }
            }

            const double h_next = coupled_norm(wu, wp);
            Hk[k + 1] = h_next;

            if (h_next > 1e-32 && (k + 1) < m_res) {
                const double inv_h = 1.0 / h_next;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ vun = ws_Vu[m].data() + (size_t)(k + 1) * (size_t)(neq + 1);
                    double * __restrict__ vpn = ws_Vp[m].data() + (size_t)(k + 1) * (size_t)(npno + 1);
                    const double * __restrict__ wum = wu[m];
                    const double * __restrict__ wpm = wp[m];
                    for (j = 0; j < neq; j++)    vun[j] = wum[j] * inv_h;
                    for (j = 1; j <= npno; j++)  vpn[j] = wpm[j] * inv_h;
                }
            }

            /* Apply previous Givens rotations */
            for (int i = 0; i < k; i++) {
                const double tmp = cs[i] * Hk[i] + sn[i] * Hk[i + 1];
                Hk[i + 1] = -sn[i] * Hk[i] + cs[i] * Hk[i + 1];
                Hk[i] = tmp;
            }
            const double denom = hypot(Hk[k], Hk[k + 1]);
            if (denom > 1e-32) {
                cs[k] = Hk[k] / denom;
                sn[k] = Hk[k + 1] / denom;
            } else {
                cs[k] = 1.0;
                sn[k] = 0.0;
            }
            Hk[k] = cs[k] * Hk[k] + sn[k] * Hk[k + 1];
            Hk[k + 1] = 0.0;

            const double h00 = fabs(H[0]);
            const double diag_tol = (h00 > 1e-30) ? (1e-10 * h00) : 1e-32;
            if (k > 0 && fabs(Hk[k]) <= diag_tol)
                break;

            const double gk_new = cs[k] * g[k];
            g[k + 1] = -sn[k] * g[k];
            g[k] = gk_new;

            for (int i = k; i >= 0; i--) {
                double rhs = g[i];
                for (int col = i + 1; col <= k; col++)
                    rhs -= H[(size_t)col * (size_t)ldH + (size_t)i] * y[col];
                const double diag = H[(size_t)i * (size_t)ldH + (size_t)i];
                y[i] = (fabs(diag) > diag_tol) ? (rhs / diag) : 0.0;
            }

            /* Incremental update: V += sum dy_i * Z_{u,i}, P += sum dy_i * Z_{p,i} */
            for (m = 1; m <= caps; m++) {
                double * __restrict__ dVm = dV_step[m];
                double * __restrict__ dPm = dP_step[m];
                for (j = 0; j < neq; j++)    dVm[j] = 0.0;
                for (j = 1; j <= npno; j++)  dPm[j] = 0.0;

                const double *zu_base = ws_Zu[m].data();
                const double *zp_base = ws_Zp[m].data();
                for (int i = 0; i <= k; i++) {
                    const double dy = y[i] - y_prev[i];
                    if (dy == 0.0) continue;
                    const double * __restrict__ zui = zu_base + (size_t)i * (size_t)(neq + 1);
                    const double * __restrict__ zpi = zp_base + (size_t)i * (size_t)(npno + 1);
                    for (j = 0; j < neq; j++)    dVm[j] += dy * zui[j];
                    for (j = 1; j <= npno; j++)  dPm[j] += dy * zpi[j];
                }

                double * __restrict__ Vm = V[m];
                double * __restrict__ Pm = P[m];
                for (j = 0; j < neq; j++)    Vm[j] += dVm[j];
                for (j = 1; j <= npno; j++)  Pm[j] += dPm[j];
            }
            for (int i = 0; i <= k; i++) y_prev[i] = y[i];

            /* Compute exact div(V) + all 5 physical norms in 1 fused Allreduce */
            if (compressible)
                assemble_div_rho_u(E, V, wp, lev);
            else
                assemble_div_u(E, V, wp, lev);
            mask_locked_p_residual(E, wp, lev);
            {
                double norms[5];
                global_stokes_norms(E, V, P, dV_step, dP_step, wp, norms);
                E->monitor.vdotv = norms[0];
                E->monitor.pdotp = norms[1];
                v_norm = sqrt(norms[0]);
                p_norm = sqrt(norms[1]);
                dvelocity = sqrt(norms[2] / (1e-32 + norms[0]));
                dpressure = sqrt(norms[3] / (1e-32 + norms[1]));
                E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
            }

            /* Estimate momentum residual upper bound from exact joint residual |g[k+1]| */
            const double joint_res = fabs(g[k + 1]);
            mom_rel = joint_res;

            count++;
            cyc_steps++;

            if (is_restart && k == 0) {
                converging = 0;
            } else {
                if (E->control.check_pressure_convergence) {
                    if (dvelocity < imp && dpressure < imp)
                        converging++;
                    else
                        converging = 0;
                } else {
                    if (dvelocity < imp)
                        converging++;
                    else
                        converging = 0;
                }
            }

            /* Before exiting, verify exact momentum residual */
            if (!keep_iterating(E, imp, converging)) {
                compute_coupled_residual(ru0, rp0, &mom_rel, &div_n2);
                E->monitor.incompressibility = sqrt(div_n2 / (1e-32 + E->monitor.vdotv));
                E->monitor.momentum_residual = mom_rel * v_res;
            }

            const double cur_score = sqrt(mom_rel * mom_rel + E->monitor.incompressibility * E->monitor.incompressibility);
            if (cur_score < best_score) {
                best_score = cur_score;
                best_div = E->monitor.incompressibility;
                have_best = 1;
                for (m = 1; m <= caps; m++) {
                    memcpy(V_best[m], V[m], (size_t)neq * sizeof(double));
                    memcpy(&P_best[m][1], &P[m][1], (size_t)npno * sizeof(double));
                }
            }

            if (E->control.print_convergence && E->parallel.me == 0) {
                print_convergence_progress(E, count, time0, v_norm, p_norm,
                                           dvelocity, dpressure, E->monitor.incompressibility);
            }

            if (h_next <= 1e-32) break;
        } /* end inner Arnoldi cycle */

        /* Save cycle error approximation (dV_cyc, dP_cyc) for LGMRES augmentation */
        if (lg_k_max > 0 && cyc_steps > 0) {
            double loc_n2 = 0.0, glob_n2 = 0.0;
            for (m = 1; m <= caps; m++) {
                const double * __restrict__ Vm = V[m], * __restrict__ V0m = V_cyc0[m];
                const double * __restrict__ Pm = P[m], * __restrict__ P0m = P_cyc0[m];
                const unsigned int * __restrict__ nm = E->NODE[lev][m];
                const struct ID * __restrict__ idm = E->ID[lev][m];
                const struct COORD * __restrict__ ecom = E->eco[m];
                double su = 0.0, sp = 0.0;
                for (int n = 1; n <= nno; n++) {
                    if (!(nm[n] & OFFSIDE)) {
                        const int e1 = idm[n].doff[1], e2 = idm[n].doff[2], e3 = idm[n].doff[3];
                        const double d1 = Vm[e1]-V0m[e1], d2 = Vm[e2]-V0m[e2], d3 = Vm[e3]-V0m[e3];
                        su += d1*d1 + d2*d2 + d3*d3;
                    }
                }
                for (j = 1; j <= npno; j++) {
                    const double dp = Pm[j] - P0m[j];
                    sp += dp * dp * ecom[j].area;
                }
                loc_n2 += su + sp;
            }
            MPI_Allreduce(&loc_n2, &glob_n2, 1, MPI_DOUBLE, MPI_SUM, E->parallel.world);
            const double zn = sqrt(glob_n2);
            if (zn > 1e-30) {
                const double inv_zn = 1.0 / zn;
                for (m = 1; m <= caps; m++) {
                    double * __restrict__ lzu = ws_lgZu[m].data() + (size_t)lg_head * (size_t)(neq + 1);
                    double * __restrict__ lzp = ws_lgZp[m].data() + (size_t)lg_head * (size_t)(npno + 1);
                    const double * __restrict__ Vm = V[m], * __restrict__ V0m = V_cyc0[m];
                    const double * __restrict__ Pm = P[m], * __restrict__ P0m = P_cyc0[m];
                    for (j = 0; j < neq; j++)    lzu[j] = (Vm[j] - V0m[j]) * inv_zn;
                    for (j = 1; j <= npno; j++)  lzp[j] = (Pm[j] - P0m[j]) * inv_zn;
                }
                lg_head = (lg_head + 1) % lg_k_max;
                if (lg_len < lg_k_max) lg_len++;
            }
        }
    } /* end outer restart loop */

    /* Final true coupled verification & best-iterate safeguard */
    compute_coupled_residual(ru0, rp0, &mom_rel, &div_n2);
    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(div_n2 / (1e-32 + E->monitor.vdotv));
    E->monitor.momentum_residual = mom_rel * v_res;

    const double end_score = sqrt(mom_rel * mom_rel + E->monitor.incompressibility * E->monitor.incompressibility);
    if (have_best && (keep_iterating(E, imp, converging) || mom_rel > mom_tol) && end_score > best_score * 1.05) {
        for (m = 1; m <= caps; m++) {
            memcpy(V[m], V_best[m], (size_t)neq * sizeof(double));
            memcpy(&P[m][1], &P_best[m][1], (size_t)npno * sizeof(double));
        }
        E->monitor.incompressibility = best_div;
    }

    *steps_max = count;
    return;
}

/* Solve compressible Stokes flow using
 * bi-conjugate gradient stablized (BiCG-stab) iterations
 */

static void solve_Ahat_p_fhat_BiCG(struct All_variables *E,
                                   double **V, double **P, double **FF,
                                   double imp, int *steps_max)
{
    /* modern c++: void assemble_div_rho_u() prototype in header */
    /* modern c++: void assemble_del2_u() prototype in header */
    /* modern c++: void assemble_grad_p() prototype in header */
    /* modern c++: void strip_bcs_from_residual() prototype in header */
    /* modern c++: int solve_del2_u() prototype in header */
    /* modern c++: void parallel_process_termination() prototype in header */

    /* modern c++: double global_pdot() prototype in header */
    /* modern c++: global_v_norm2(), global_p_norm2(), global_div_norm2() prototypes in header */
    /* modern c++: double CPU_time0() prototype in header */

    int npno, neq;
    int m, j, count, lev;
    int valid;

    double alpha, beta, omega,inner_imp;
    double r0dotrt, r1dotrt;
    double v_norm, p_norm;
    double dvelocity, dpressure;
    int converging;

    double *F[NCS];
    double *r1[NCS], *r2[NCS], *pt[NCS], *p1[NCS], *p2[NCS];
    double *rt[NCS], *v0[NCS], *s0[NCS], *st[NCS], *t0[NCS];
    double *u0[NCS];
    double *shuffle[NCS];

    double time0, v_res;
    
    inner_imp = imp * E->control.inner_accuracy_scale; /* allow for different innner loop accuracy */

    npno = E->lmesh.npno;
    neq = E->lmesh.neq;
    lev = E->mesh.levmax;

    static std::vector<double> ws_F[NCS], ws_r1[NCS], ws_r2[NCS], ws_pt[NCS], ws_p1[NCS], ws_p2[NCS];
    static std::vector<double> ws_rt[NCS], ws_v0[NCS], ws_s0[NCS], ws_st[NCS], ws_t0[NCS], ws_u0[NCS];
    for (m=1; m<=E->sphere.caps_per_proc; m++)   {
        F[m]  = ensure_buf(ws_F[m],  (size_t)neq);
        r1[m] = ensure_buf(ws_r1[m], (size_t)(npno+1));
        r2[m] = ensure_buf(ws_r2[m], (size_t)(npno+1));
        pt[m] = ensure_buf(ws_pt[m], (size_t)(npno+1));
        p1[m] = ensure_buf(ws_p1[m], (size_t)(npno+1));
        p2[m] = ensure_buf(ws_p2[m], (size_t)(npno+1));
        rt[m] = ensure_buf(ws_rt[m], (size_t)(npno+1));
        v0[m] = ensure_buf(ws_v0[m], (size_t)(npno+1));
        s0[m] = ensure_buf(ws_s0[m], (size_t)(npno+1));
        st[m] = ensure_buf(ws_st[m], (size_t)(npno+1));
        t0[m] = ensure_buf(ws_t0[m], (size_t)(npno+1));
        u0[m] = ensure_buf(ws_u0[m], (size_t)neq);
    }

    time0 = CPU_time0();
    count = 0;
    v_res = E->monitor.fdotf;

    /* copy the original force vector since we need to keep it intact
       between iterations */
    for(m=1;m<=E->sphere.caps_per_proc;m++)
        for(j=0;j<neq;j++)
            F[m][j] = FF[m][j];


    /* calculate the initial velocity residual */
    initial_vel_residual(E, V, P, F, inner_imp*v_res);


    /* initial residual r1 = div(rho_ref*V) */
    assemble_div_rho_u(E, V, r1, lev);

    E->monitor.vdotv = global_v_norm2(E, V);
    E->monitor.incompressibility = sqrt(global_div_norm2(E, r1)
                                        / (1e-32 + E->monitor.vdotv));

    v_norm = sqrt(E->monitor.vdotv);
    p_norm = sqrt(E->monitor.pdotp);
    dvelocity = 1.0;
    dpressure = 1.0;
    converging = 0;


    if (E->control.print_convergence && E->parallel.me==0)  {
        print_convergence_progress(E, count, time0,
                                   v_norm, p_norm,
                                   dvelocity, dpressure,
                                   E->monitor.incompressibility);
    }


    /* initial conjugate residual rt = r1 */
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(j=1; j<=npno; j++)
            rt[m][j] = r1[m][j];


    valid = 1;
    r0dotrt = alpha = omega = 0;

    while( (count < *steps_max) && keep_iterating(E, imp, converging) ) {
        /* require two consecutive converging iterations to quit the while-loop */

        /* r1dotrt = <r1, rt> */
        r1dotrt = global_pdot(E, r1, rt, lev);
        if(r1dotrt == 0.0) {
            /* XXX: can we resume the computation when BiCGstab failed? */
            fprintf(E->fp, "BiCGstab method failed!!\n");
            fprintf(stderr, "BiCGstab method failed!!\n");
            parallel_process_termination();
        }


        /* update search direction */
        if(count == 0)
            for (m=1; m<=E->sphere.caps_per_proc; m++)
                for(j=1; j<=npno; j++)
                    p2[m][j] = r1[m][j];
        else {
            /* p2 = r1 + <r1,rt>/<r0,rt> * alpha/omega * (p1 - omega*v0) */
            beta = (r1dotrt / r0dotrt) * (alpha / omega);
            for(m=1; m<=E->sphere.caps_per_proc; m++)
                for(j=1; j<=npno; j++)
                    p2[m][j] = r1[m][j] + beta
                        * (p1[m][j] - omega * v0[m][j]);
        }


        /* preconditioner BPI ~= inv(K), pt = BPI*p2 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                pt[m][j] = E->BPI[lev][m][j] * p2[m][j];


        /* solve K*u0 = grad(pt) for u1 */
        assemble_grad_p(E, pt, F, lev);
        valid = solve_del2_u(E, u0, F, inner_imp*v_res, lev);
        if(!valid && (E->parallel.me==0)) {
            fputs("Warning: solver not converging! 1\n", stderr);
            fputs("Warning: solver not converging! 1\n", E->fp);
        }
        strip_bcs_from_residual(E, u0, lev);


        /* v0 = div(rho_ref*u0) */
        assemble_div_rho_u(E, u0, v0, lev);


        /* alpha = r1dotrt / <rt, v0> */
        alpha = r1dotrt / global_pdot(E, rt, v0, lev);


        /* s0 = r1 - alpha * v0 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                s0[m][j] = r1[m][j] - alpha * v0[m][j];


        /* preconditioner BPI ~= inv(K), st = BPI*s0 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                st[m][j] = E->BPI[lev][m][j] * s0[m][j];


        /* solve K*u1 = grad(st) for u1 */
        assemble_grad_p(E, st, F, lev);
        valid = solve_del2_u(E, E->u1, F, inner_imp*v_res, lev);
        if(!valid && (E->parallel.me==0)) {
            fputs("Warning: solver not converging! 2\n", stderr);
            fputs("Warning: solver not converging! 2\n", E->fp);
        }
        strip_bcs_from_residual(E, E->u1, lev);


        /* t0 = div(rho_ref * u1) */
        assemble_div_rho_u(E, E->u1, t0, lev);


        /* omega = <t0, s0> / <t0, t0> */
        omega = global_pdot(E, t0, s0, lev) / global_pdot(E, t0, t0, lev);


        /* r2 = s0 - omega * t0 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                r2[m][j] = s0[m][j] - omega * t0[m][j];


        /* P = P + alpha * pt + omega * st */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                s0[m][j] = alpha * pt[m][j] + omega * st[m][j];

        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=1; j<=npno; j++)
                P[m][j] += s0[m][j];


        /* V = V - alpha * u0 - omega * u1 */
        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=0; j<neq; j++)
                F[m][j] = alpha * u0[m][j] + omega * E->u1[m][j];

        for(m=1; m<=E->sphere.caps_per_proc; m++)
            for(j=0; j<neq; j++)
                V[m][j] -= F[m][j];


        /* compute velocity, pressure, delta, and incompressibility residuals in 1 fused MPI_Allreduce */
        assemble_div_rho_u(E, V, t0, lev);
        {
            double norms[5];
            global_stokes_norms(E, V, P, F, s0, t0, norms);
            E->monitor.vdotv = norms[0];
            E->monitor.pdotp = norms[1];
            v_norm = sqrt(norms[0]);
            p_norm = sqrt(norms[1]);
            dvelocity = sqrt(norms[2] / (1e-32 + norms[0]));
            dpressure = sqrt(norms[3] / (1e-32 + norms[1]));
            E->monitor.incompressibility = sqrt(norms[4] / (1e-32 + norms[0]));
        }




        count++;

        if(E->control.print_convergence && E->parallel.me==0) {
            print_convergence_progress(E, count, time0,
                                       v_norm, p_norm,
                                       dvelocity, dpressure,
                                       E->monitor.incompressibility);
        }

	if(!valid){
            /* reset consecutive converging iterations */
            converging = 0;
	}else{
            /* how many consecutive converging iterations? */
            if(E->control.check_pressure_convergence) {
                /* check dv and dp */
                if(dvelocity < imp && dpressure < imp)
                    converging++;
                else
                    converging = 0;
            }else{
                /* check dv only */
                if(dvelocity < imp)
                    converging++;
                else
                    converging = 0;
            }
	  
	}

	/* shift array pointers */
        for(m=1; m<=E->sphere.caps_per_proc; m++) {
            shuffle[m] = p1[m];
            p1[m] = p2[m];
            p2[m] = shuffle[m];

            shuffle[m] = r1[m];
            r1[m] = r2[m];
            r2[m] = shuffle[m];
        }

        /* shift <r0, rt> = <r1, rt> */
        r0dotrt = r1dotrt;

    } /* end loop for conjugate gradient */


    /* Persistent workspace retained across timesteps */
    *steps_max=count;

    return;

}


/* Solve compressible Stokes flow using
 * conjugate gradient (CG) iterations with an outer iteration
 */

static void solve_Ahat_p_fhat_iterCG(struct All_variables *E,
                                     double **V, double **P, double **F,
                                     double imp, int *steps_max)
{
    int m, i;
    int cycles, num_of_loop;
    double relative_err_v, relative_err_p;
    double *old_v[NCS], *old_p[NCS],*diff_v[NCS],*diff_p[NCS];
    double div_res;
    const int npno = E->lmesh.npno;
    const int neq = E->lmesh.neq;
    const int lev = E->mesh.levmax;

    /* modern c++: global_v_norm2(), global_p_norm2() prototypes in header */
    /* modern c++: double global_div_norm2() prototype in header */
    /* modern c++: void assemble_div_rho_u() prototype in header */
    
    for (m=1;m<=E->sphere.caps_per_proc;m++)   {
    	old_v[m] = (double *)malloc(neq*sizeof(double));
    	diff_v[m] = (double *)malloc(neq*sizeof(double));
    	old_p[m] = (double *)malloc((npno+1)*sizeof(double));
    	diff_p[m] = (double *)malloc((npno+1)*sizeof(double));
    }

    cycles = E->control.p_iterations;

    initial_vel_residual(E, V, P, F,
                         imp * E->control.inner_accuracy_scale * E->monitor.fdotf);

    div_res = 1.0;
    relative_err_v = 1.0;
    relative_err_p = 1.0;
    num_of_loop = 0;

    while((relative_err_v >= imp || relative_err_p >= imp) &&
          (div_res > imp) &&
          (num_of_loop <= E->control.compress_iter_maxstep)) {

        for (m=1;m<=E->sphere.caps_per_proc;m++) {
            for(i=0;i<neq;i++) old_v[m][i] = V[m][i];
            for(i=1;i<=npno;i++) old_p[m][i] = P[m][i];
        }

        if (strcmp(E->control.uzawa, "fcg") == 0)
            solve_Ahat_p_fhat_FCG(E, V, P, F, imp, &cycles);
        else if (strcmp(E->control.uzawa, "cg_pr") == 0)
            solve_Ahat_p_fhat_CG_PR(E, V, P, F, imp, &cycles);
        else if (strcmp(E->control.uzawa, "minres") == 0)
            solve_Ahat_p_fhat_MINRES(E, V, P, F, imp, &cycles);
        else
            solve_Ahat_p_fhat_CG(E, V, P, F, imp, &cycles);

        /* compute norm of div(rho*V) */
        assemble_div_rho_u(E, V, E->u1, lev);
        div_res = sqrt(global_div_norm2(E, E->u1) / (1e-32 + E->monitor.vdotv));

        for (m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=0;i<neq;i++) diff_v[m][i] = V[m][i] - old_v[m][i];

        relative_err_v = sqrt( global_v_norm2(E,diff_v) /
                               (1.0e-32 + E->monitor.vdotv) );

        for (m=1;m<=E->sphere.caps_per_proc;m++)
            for(i=1;i<=npno;i++) diff_p[m][i] = P[m][i] - old_p[m][i];

        relative_err_p = sqrt( global_p_norm2(E,diff_p) /
                               (1.0e-32 + E->monitor.pdotp) );

        if(E->parallel.me == 0) {
            fprintf(stderr, "itercg -- div(rho*v)/v=%.2e dv/v=%.2e and dp/p=%.2e loop %d\n\n", div_res, relative_err_v, relative_err_p, num_of_loop);
            fprintf(E->fp, "itercg -- div(rho*v)/v=%.2e dv/v=%.2e and dp/p=%.2e loop %d\n\n", div_res, relative_err_v, relative_err_p, num_of_loop);
        }

        num_of_loop++;

    } /* end of while */

    for (m=1;m<=E->sphere.caps_per_proc;m++)   {
    	free((void *) old_v[m]);
    	free((void *) old_p[m]);
	free((void *) diff_v[m]);
	free((void *) diff_p[m]);
    }

    return;
}


static void initial_vel_residual(struct All_variables *E,
                                 double **V, double **P, double **F,
                                 double acc)
{
    /* modern c++: void assemble_del2_u() prototype in header */
    /* modern c++: void assemble_grad_p() prototype in header */
    /* modern c++: void strip_bcs_from_residual() prototype in header */
    /* modern c++: int solve_del2_u() prototype in header */

    int neq = E->lmesh.neq;
    int lev = E->mesh.levmax;
    int i, m, valid;

    /* F = F - grad(P) - K*V */
    assemble_grad_p(E, P, E->u1, lev);
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(i=0; i<neq; i++)
            F[m][i] = F[m][i] - E->u1[m][i];

    assemble_del2_u(E, V, E->u1, lev, 1);
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(i=0; i<neq; i++)
            F[m][i] = F[m][i] - E->u1[m][i];

    strip_bcs_from_residual(E, F, lev);


    /* solve K*u1 = F for u1 (always use full tolerance-driven solve for initial velocity residual) */
    {
        const int saved_inner_mg = E->control.inner_mg_cycles;
        E->control.inner_mg_cycles = 0;
        valid = solve_del2_u(E, E->u1, F, acc, lev);
        E->control.inner_mg_cycles = saved_inner_mg;
    }
    if(!valid && (E->parallel.me==0)) {
        fputs("Warning: solver not converging! 0\n", stderr);
        fputs("Warning: solver not converging! 0\n", E->fp);
    }
    strip_bcs_from_residual(E, E->u1, lev);


    /* V = V + u1 */
    for(m=1; m<=E->sphere.caps_per_proc; m++)
        for(i=0; i<neq; i++)
            V[m][i] += E->u1[m][i];

    return;
}
