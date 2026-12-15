/*
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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
 *~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */
#include <math.h>
#include <sys/types.h>
#include <vector>
#include <algorithm>
#include <mpi.h>
#include "element_definitions.h"
#include "global_defs.h"
#include "material_models.h"
#include "drive_solvers.h"

namespace {
/* Solve small r x r linear system A * x = b (r <= 10) by Gaussian elimination with partial pivoting */
bool solve_small_linear(int r, std::vector<double> A, std::vector<double> b, std::vector<double>& x) {
    x.assign((size_t)r, 0.0);
    for (int col = 0; col < r; col++) {
        int piv = col;
        double maxv = fabs(A[(size_t)col * r + col]);
        for (int row = col + 1; row < r; row++) {
            double v = fabs(A[(size_t)row * r + col]);
            if (v > maxv) { maxv = v; piv = row; }
        }
        if (maxv <= 1e-30) return false;
        if (piv != col) {
            for (int j = col; j < r; j++) std::swap(A[(size_t)col * r + j], A[(size_t)piv * r + j]);
            std::swap(b[col], b[piv]);
        }
        const double diag = A[(size_t)col * r + col];
        for (int row = col + 1; row < r; row++) {
            const double fac = A[(size_t)row * r + col] / diag;
            A[(size_t)row * r + col] = 0.0;
            for (int j = col + 1; j < r; j++)
                A[(size_t)row * r + j] -= fac * A[(size_t)col * r + j];
            b[row] -= fac * b[col];
        }
    }
    for (int row = r - 1; row >= 0; row--) {
        double rhs = b[row];
        for (int j = row + 1; j < r; j++) rhs -= A[(size_t)row * r + j] * x[j];
        x[row] = rhs / A[(size_t)row * r + row];
    }
    return true;
}
} // namespace

/* modern c++: double global_vdot() prototype in header */
/* modern c++: double vnorm_nonnewt() prototype in header */
int need_visc_update(struct All_variables *);
int need_to_iterate(struct All_variables *);


/************************************************************/

void general_stokes_solver_setup(struct All_variables *E)
{
  int i, m;
  /* modern c++: void construct_node_maps() prototype in header */

  if (E->control.NMULTIGRID || E->control.NASSEMBLE)
    construct_node_maps(E);
  else
    for (i=E->mesh.gridmin;i<=E->mesh.gridmax;i++)
      for (m=1;m<=E->sphere.caps_per_proc;m++)
	E->elt_k[i][m]=(struct EK *)malloc((E->lmesh.NEL[i]+1)*sizeof(struct EK));

  return;
}




void general_stokes_solver(struct All_variables *E)
{
  /* modern c++: void solve_constrained_flow_iterative() prototype in header */
  /* modern c++: void construct_stiffness_B_matrix() prototype in header */
  /* modern c++: void velocities_conform_bcs() prototype in header */
  /* modern c++: void assemble_forces() prototype in header */
  /* modern c++: void sphere_harmonics_layer() prototype in header */
  /* modern c++: void get_system_viscosity() prototype in header */
  /* modern c++: void remove_rigid_rot() prototype in header */

  double Udot_mag, dUdot_mag;
  int m,i;

  double *oldU[NCS], *delta_U[NCS];

  const int neq = E->lmesh.neq;

  E->monitor.visc_iter_count = 0; /* first solution */

  velocities_conform_bcs(E,E->U);

  /* Update viscosity & stiffness BEFORE assemble_forces so -K_fb(eta)*u_b
   * uses the current step's viscosity rather than the previous step's.
   * Also rebuild stiffness/diagonal when internal_vbcs_file dynamically updates
   * interior VBX/VBY/VBZ boundary flags. */
  if(need_visc_update(E)){
    get_system_viscosity(E,1,E->EVI[E->mesh.levmax],E->VI[E->mesh.levmax]);
    construct_stiffness_B_matrix(E);
  } else if (E->control.internal_vbcs_file) {
    construct_stiffness_B_matrix(E);
  }
  assemble_forces(E,0);

  solve_constrained_flow_iterative(E);

  
  if (need_to_iterate(E)) {
    /* outer iterations for velocity dependent viscosity */

    for (m=1;m<=E->sphere.caps_per_proc;m++)  {
      delta_U[m] = (double *)malloc(neq*sizeof(double));
      oldU[m] = (double *)malloc(neq*sizeof(double));
      for(i=0;i<neq;i++)
	oldU[m][i]=0.0;
    }

    const int aa_m = E->viscosity.sdepv_anderson_m;
    const double visc_omega = (E->viscosity.sdepv_visc_relax > 0.0 && E->viscosity.sdepv_visc_relax <= 1.0)
                              ? E->viscosity.sdepv_visc_relax : 1.0;
    const int use_visc_aa = (aa_m > 0 || visc_omega < 1.0);
    const int levmax = E->mesh.levmax;
    const int caps = E->sphere.caps_per_proc;
    const int n_gint = E->lmesh.NEL[levmax] * vpoints[E->mesh.nsd];

    std::vector<double> x_cur[NCS], f_cur[NCS], x_prev[NCS], f_prev[NCS];
    std::vector<std::vector<double>> dx_hist[NCS], df_hist[NCS];
    int aa_len = 0, aa_head = 0, aa_have_prev = 0;

    if (use_visc_aa) {
      for (m = 1; m <= caps; m++) {
        x_cur[m].resize((size_t)(n_gint + 1), 0.0);
        f_cur[m].resize((size_t)(n_gint + 1), 0.0);
        x_prev[m].resize((size_t)(n_gint + 1), 0.0);
        f_prev[m].resize((size_t)(n_gint + 1), 0.0);
        for (i = 1; i <= n_gint; i++) {
          double v = (double)E->EVI[levmax][m][i];
          x_cur[m][i] = log((v > 1e-30) ? v : 1e-30);
        }
        if (aa_m > 0) {
          dx_hist[m].assign((size_t)aa_m, std::vector<double>((size_t)(n_gint + 1), 0.0));
          df_hist[m].assign((size_t)aa_m, std::vector<double>((size_t)(n_gint + 1), 0.0));
        }
      }
    }

    Udot_mag=dUdot_mag=0.0;

    E->monitor.visc_iter_count++;
    while (1) {    
      E->viscosity.sdepv_start_from_newtonian = FALSE;

      for (m=1;m<=E->sphere.caps_per_proc;m++)
	for (i=0;i<neq;i++) {
	  delta_U[m][i] = E->U[m][i] - oldU[m][i];
	  oldU[m][i] = E->U[m][i];
	}

      Udot_mag  = sqrt(global_vdot(E,oldU,oldU,E->mesh.levmax));
      dUdot_mag = vnorm_nonnewt(E,delta_U,oldU,E->mesh.levmax);


      if(E->parallel.me==0){
	fprintf(stderr,"Stress dep. visc./plast.: DUdot = %.4e (%.4e) for iteration %d\n",
		dUdot_mag,Udot_mag,E->monitor.visc_iter_count);
	fprintf(E->fp,"Stress dep. visc./plast.: DUdot = %.4e (%.4e) for iteration %d\n",
		dUdot_mag,Udot_mag,E->monitor.visc_iter_count);
	fflush(E->fp);
      }
      const int max_visc_iters = (E->viscosity.sdepv_iter_max > 0) ? E->viscosity.sdepv_iter_max : 50;
      if ((E->monitor.visc_iter_count > max_visc_iters) || 
	  (dUdot_mag < E->viscosity.sdepv_misfit))
	break;
      
      get_system_viscosity(E,1,E->EVI[E->mesh.levmax],E->VI[E->mesh.levmax]);

      /* Optional Anderson Acceleration + log-viscosity under-relaxation on EVI */
      if (use_visc_aa) {
        for (m = 1; m <= caps; m++) {
          for (i = 1; i <= n_gint; i++) {
            double v = (double)E->EVI[levmax][m][i];
            double gval = log((v > 1e-30) ? v : 1e-30);
            f_cur[m][i] = gval - x_cur[m][i];
          }
        }
        if (aa_m > 0 && aa_have_prev) {
          for (m = 1; m <= caps; m++) {
            for (i = 1; i <= n_gint; i++) {
              dx_hist[m][aa_head][i] = x_cur[m][i] - x_prev[m][i];
              df_hist[m][aa_head][i] = f_cur[m][i] - f_prev[m][i];
            }
          }
          aa_head = (aa_head + 1) % aa_m;
          if (aa_len < aa_m) aa_len++;
        }

        std::vector<double> gamma_aa;
        bool solved_aa = false;
        if (aa_m > 0 && aa_len > 0) {
          const int r = aa_len;
          std::vector<double> loc_buf((size_t)(r * r + r), 0.0);
          std::vector<double> glob_buf((size_t)(r * r + r), 0.0);
          for (m = 1; m <= caps; m++) {
            for (int a = 0; a < r; a++) {
              const double *dfa = df_hist[m][a].data();
              double rhs_a = 0.0;
              for (i = 1; i <= n_gint; i++) rhs_a += dfa[i] * f_cur[m][i];
              loc_buf[(size_t)(r * r + a)] += rhs_a;
              for (int b = a; b < r; b++) {
                const double *dfb = df_hist[m][b].data();
                double s = 0.0;
                for (i = 1; i <= n_gint; i++) s += dfa[i] * dfb[i];
                loc_buf[(size_t)(a * r + b)] += s;
              }
            }
          }
          MPI_Allreduce(loc_buf.data(), glob_buf.data(), r * r + r, MPI_DOUBLE, MPI_SUM, E->parallel.world);
          std::vector<double> Gmat((size_t)(r * r), 0.0), rhs_v((size_t)r, 0.0);
          double trace_g = 0.0;
          for (int a = 0; a < r; a++) {
            rhs_v[a] = glob_buf[(size_t)(r * r + a)];
            trace_g += glob_buf[(size_t)(a * r + a)];
            for (int b = a; b < r; b++) {
              Gmat[(size_t)(a * r + b)] = glob_buf[(size_t)(a * r + b)];
              Gmat[(size_t)(b * r + a)] = glob_buf[(size_t)(a * r + b)];
            }
          }
          const double reg = 1e-10 * (trace_g / (double)r + 1e-30);
          for (int a = 0; a < r; a++) Gmat[(size_t)(a * r + a)] += reg;
          solved_aa = solve_small_linear(r, Gmat, rhs_v, gamma_aa);
        }

        const double log_min = (E->viscosity.MIN && E->viscosity.min_value > 0.0f) ? log((double)E->viscosity.min_value) : -70.0;
        const double log_max = (E->viscosity.MAX && E->viscosity.max_value > 0.0f) ? log((double)E->viscosity.max_value) : 70.0;
        for (m = 1; m <= caps; m++) {
          x_prev[m] = x_cur[m];
          f_prev[m] = f_cur[m];
          for (i = 1; i <= n_gint; i++) {
            double x_next = x_cur[m][i] + visc_omega * f_cur[m][i];
            if (solved_aa) {
              for (int a = 0; a < aa_len; a++) {
                x_next -= gamma_aa[a] * (dx_hist[m][a][i] + visc_omega * df_hist[m][a][i]);
              }
            }
            if (x_next < log_min) x_next = log_min;
            if (x_next > log_max) x_next = log_max;
            x_cur[m][i] = x_next;
            E->EVI[levmax][m][i] = (float)exp(x_next);
          }
        }
        visc_from_gint_to_nodes(E, E->EVI[levmax], E->VI[levmax], levmax);
        aa_have_prev = 1;
      }

      construct_stiffness_B_matrix(E);
      /* Re-assemble RHS so prescribed-velocity terms -K_fb(eta_new)*u_b match the updated stiffness */
      assemble_forces(E,0);
      solve_constrained_flow_iterative(E);
      
      E->monitor.visc_iter_count++;

    } /*end while*/

    for (m=1;m<=E->sphere.caps_per_proc;m++)  {
      free((void *) oldU[m]);
      free((void *) delta_U[m]);
    }

  } /*end if we need iterations */

  /* remove the rigid rotation component from the velocity solution
   * only when no velocity boundary condition (top/bottom/internal) is prescribed */
  if((E->sphere.caps == 12) &&
     (E->control.remove_rigid_rotation || E->control.remove_angular_momentum) &&
     (E->mesh.topvbc != 1) && (E->mesh.botvbc != 1) &&
     (!E->control.internal_vbcs_file)) {
      remove_rigid_rot(E);
  }

  return;
}

int need_visc_update(struct All_variables *E)
{
  if(E->viscosity.update_allowed){
    /* always update */
    return 1;
  }else{
    /* deal with first time called */
    if(E->control.restart){	
      /* restart step - when this function is called, the cycle has
	 already been incremented */
      if(E->monitor.solution_cycles ==  E->monitor.solution_cycles_init + 1)
	return 1;
      else
	return 0;
    }else{
      /* regular step */
      if(E->monitor.solution_cycles == 0)
	return 1;
      else
	return 0;
    }
  }
}
int need_to_iterate(struct All_variables *E){
  if((E->control.force_iteration) && (E->monitor.solution_cycles == 0)){
    return 1;
  }else{
#ifdef CITCOM_ALLOW_ANISOTROPIC_VISC
  /* anisotropic viscosity */
  if(E->viscosity.allow_anisotropic_viscosity){
    if(E->viscosity.anivisc_start_from_iso) /* first step will be
					       solved isotropically at
					       first  */
      return 1;
    else
      return (E->viscosity.SDEPV || E->viscosity.PDEPV || E->viscosity.adjust_N0 || material_model_is_nonlinear(E))?(1):(0);
  }else{
#endif
  /* regular operation */
  return ((E->viscosity.SDEPV || E->viscosity.PDEPV || E->viscosity.adjust_N0 || material_model_is_nonlinear(E))?(1):(0));
#ifdef CITCOM_ALLOW_ANISOTROPIC_VISC
  }
#endif
  }
}
void general_stokes_solver_pseudo_surf(struct All_variables *E)
{
  /* modern c++: void solve_constrained_flow_iterative() prototype in header */
  /* modern c++: void construct_stiffness_B_matrix() prototype in header */
  /* modern c++: void velocities_conform_bcs() prototype in header */
  /* modern c++: void assemble_forces() prototype in header */
  /* modern c++: void get_system_viscosity() prototype in header */
  /* modern c++: void std_timestep() prototype in header */
  /* modern c++: void remove_rigid_rot() prototype in header */
  void get_STD_freesurf(struct All_variables *, float**);

  double Udot_mag, dUdot_mag;
  int m,count,i;

  double *oldU[NCS], *delta_U[NCS];

  const int neq = E->lmesh.neq;

  velocities_conform_bcs(E,E->U);

  E->monitor.stop_topo_loop = 0;
  E->monitor.topo_loop = 0;
  if(E->monitor.solution_cycles==0) std_timestep(E);
  while(E->monitor.stop_topo_loop == 0) {
	  if(need_visc_update(E)){
	    get_system_viscosity(E,1,E->EVI[E->mesh.levmax],E->VI[E->mesh.levmax]);
	    construct_stiffness_B_matrix(E);
	  }
	  assemble_forces(E,0);
	  solve_constrained_flow_iterative(E);

	  if (E->viscosity.SDEPV || E->viscosity.PDEPV || material_model_is_nonlinear(E)) {

		  for (m=1;m<=E->sphere.caps_per_proc;m++)  {
			  delta_U[m] = (double *)malloc(neq*sizeof(double));
			  oldU[m] = (double *)malloc(neq*sizeof(double));
			  for(i=0;i<neq;i++)
				  oldU[m][i]=0.0;
		  }

		  Udot_mag=dUdot_mag=0.0;
		  count=1;

		  while (1) {

			  for (m=1;m<=E->sphere.caps_per_proc;m++)
				  for (i=0;i<neq;i++) {
					  delta_U[m][i] = E->U[m][i] - oldU[m][i];
					  oldU[m][i] = E->U[m][i];
				  }

			  Udot_mag  = sqrt(global_vdot(E,oldU,oldU,E->mesh.levmax));
			  dUdot_mag = vnorm_nonnewt(E,delta_U,oldU,E->mesh.levmax);

			  if(E->parallel.me==0){
                              fprintf(stderr,"Stress dep. visc./plast.: DUdot = %.4e (%.4e) for iteration %d\n",
                                      dUdot_mag,Udot_mag,count);
                              fprintf(E->fp,"Stress dep. visc./plast.: DUdot = %.4e (%.4e) for iteration %d\n",
                                      dUdot_mag,Udot_mag,count);
				  fflush(E->fp);
			  }

			  const int max_visc_iters = (E->viscosity.sdepv_iter_max > 0) ? E->viscosity.sdepv_iter_max : 50;
			  if (count>max_visc_iters || dUdot_mag<E->viscosity.sdepv_misfit)
				  break;

			  get_system_viscosity(E,1,E->EVI[E->mesh.levmax],E->VI[E->mesh.levmax]);
			  construct_stiffness_B_matrix(E);
			  assemble_forces(E,0);
			  solve_constrained_flow_iterative(E);

			  count++;

		  } /*end while */
		  for (m=1;m<=E->sphere.caps_per_proc;m++)  {
			  free((void *) oldU[m]);
			  free((void *) delta_U[m]);
		  }

	  } /*end if SDEPV or PDEPV */
	  E->monitor.topo_loop++;
  }

  /* remove the rigid rotation component from the velocity solution
   * only when no velocity boundary condition (top/bottom/internal) is prescribed */
  if((E->sphere.caps == 12) &&
     (E->control.remove_rigid_rotation || E->control.remove_angular_momentum) &&
     (E->mesh.topvbc != 1) && (E->mesh.botvbc != 1) &&
     (!E->control.internal_vbcs_file)) {
      remove_rigid_rot(E);
  }

  get_STD_freesurf(E,E->slice.freesurf);

  return;
}
