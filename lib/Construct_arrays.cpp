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
#include <string.h>
#include <sys/types.h>
#include <stdint.h>
#include <vector>
#include "element_definitions.h"
#include "global_defs.h"

namespace {
/* Persistent 3x3 symmetric nodal block inverses: 6 doubles per node
 * [inv00, inv01, inv02, inv11, inv12, inv22] indexed at (node * 6). */
std::vector<double> g_bi_block[MAX_LEVELS][NCS];
int g_bi_block_nno[MAX_LEVELS][NCS] = {{0}};
double g_cheb_lmax[MAX_LEVELS] = {0.0};
std::vector<double> g_exact_BI[MAX_LEVELS][NCS];
int g_exact_BI_neq[MAX_LEVELS][NCS] = {{0}};
} // namespace

const double *get_block3x3_BI_ptr(int level, int cap, int *nno_out)
{
    if (level < 0 || level >= MAX_LEVELS || cap < 1 || cap >= NCS) {
        if (nno_out) *nno_out = 0;
        return nullptr;
    }
    if (nno_out) *nno_out = g_bi_block_nno[level][cap];
    return g_bi_block[level][cap].empty() ? nullptr : g_bi_block[level][cap].data();
}

const double *get_exact_BI_ptr(int level, int cap, int *neq_out)
{
    if (level < 0 || level >= MAX_LEVELS || cap < 1 || cap >= NCS) {
        if (neq_out) *neq_out = 0;
        return nullptr;
    }
    if (neq_out) *neq_out = g_exact_BI_neq[level][cap];
    return g_exact_BI[level][cap].empty() ? nullptr : g_exact_BI[level][cap].data();
}

/* Save exact global 1/K_dd (zeroed on Dirichlet VBX/VBY/VBZ DOFs) before
 * rebuild_BI_on_boundary() overwrites OFFSIDE entries for Gauss-Seidel.
 * Used by Weighted-BFBT (p_precond=wbfbt) for exact D_w^{-1} = diag(K)^{-1}. */
void build_exact_BI(struct All_variables *E)
{
    if (strcmp(E->control.p_precond, "wbfbt") != 0)
        return;

    const int level = E->mesh.levmax;
    const int nno = E->lmesh.NNO[level];
    const int neq = E->lmesh.NEQ[level];

    for (int m = 1; m <= E->sphere.caps_per_proc; m++) {
        g_exact_BI[level][m].assign((size_t)(neq + 1), 0.0);
        g_exact_BI_neq[level][m] = neq;
        double * __restrict__ dst = g_exact_BI[level][m].data();
        const double * __restrict__ src = E->BI[level][m];
        const unsigned int * __restrict__ nf = E->NODE[level][m];
        const struct ID * __restrict__ idm = E->ID[level][m];
        for (int i = 1; i <= nno; i++) {
            const unsigned int f = nf[i];
            const int e1 = idm[i].doff[1];
            const int e2 = idm[i].doff[2];
            const int e3 = idm[i].doff[3];
            dst[e1] = (f & VBX) ? 0.0 : src[e1];
            dst[e2] = (f & VBY) ? 0.0 : src[e2];
            dst[e3] = (f & VBZ) ? 0.0 : src[e3];
        }
    }
}

double get_chebyshev_lmax(int level)
{
    if (level < 0 || level >= MAX_LEVELS) return 0.0;
    return g_cheb_lmax[level];
}

void set_chebyshev_lmax(int level, double lmax)
{
    if (level >= 0 && level < MAX_LEVELS)
        g_cheb_lmax[level] = lmax;
}

void invalidate_chebyshev_lmax(void)
{
    for (int i = 0; i < MAX_LEVELS; i++)
        g_cheb_lmax[i] = 0.0;
}

/* ======================================================================
 * Build exact global 3x3 symmetric nodal block inverses K_ii^{-1} at each
 * multigrid level. Must be called AFTER construct_node_ks() and BEFORE
 * rebuild_BI_on_boundary(), while E->BI still stores exact global 1/K_dd
 * on all nodes (interior and OFFSIDE boundary).
 * ====================================================================== */
void build_block3x3_BI(struct All_variables *E)
{
    if (strcmp(E->control.mg_smoother, "block3x3_gs") != 0 &&
        strcmp(E->control.mg_smoother, "block3x3_sgs") != 0 &&
        strcmp(E->control.mg_smoother, "chebyshev") != 0) {
        return;
    }

    const int dims = E->mesh.nsd;
    const int max_eqn = 14 * dims;

    for (int level = E->mesh.gridmax; level >= E->mesh.gridmin; level--) {
        const int nno = E->lmesh.NNO[level];
        const int neq = E->lmesh.NEQ[level];

        /* Pack local nodal off-diagonals (K12, K13, K23) into E->temp and
         * exchange across MPI boundaries so boundary nodes also get exact
         * global 3x3 blocks (required by Chebyshev smoother). */
        for (int m = 1; m <= E->sphere.caps_per_proc; m++) {
            for (int j = 0; j <= neq; j++)
                E->temp[m][j] = 0.0;

            const higher_precision *ek1 = E->Eqn_k1[level][m];
            const higher_precision *ek2 = E->Eqn_k2[level][m];
            const higher_precision *ek3 = E->Eqn_k3[level][m];
            const struct ID *ID_m = E->ID[level][m];

            for (int i = 1; i <= nno; i++) {
                const size_t row_off = (size_t)(i - 1) * max_eqn;
                const int eqn1 = ID_m[i].doff[1];
                const int eqn2 = ID_m[i].doff[2];
                const int eqn3 = ID_m[i].doff[3];
                E->temp[m][eqn1] = 0.5 * ((double)ek1[row_off + 1] + (double)ek2[row_off + 0]); /* K12 */
                E->temp[m][eqn2] = 0.5 * ((double)ek1[row_off + 2] + (double)ek3[row_off + 0]); /* K13 */
                E->temp[m][eqn3] = 0.5 * ((double)ek2[row_off + 2] + (double)ek3[row_off + 1]); /* K23 */
            }
        }

        (E->solver.exchange_id_d)(E, E->temp, level);

        for (int m = 1; m <= E->sphere.caps_per_proc; m++) {
            g_bi_block[level][m].resize((size_t)(nno + 1) * 6, 0.0);
            g_bi_block_nno[level][m] = nno;

            double * __restrict__ blk = g_bi_block[level][m].data();
            const double * __restrict__ BI_m = E->BI[level][m];
            const double * __restrict__ off_m = E->temp[m];
            const unsigned int * __restrict__ NODE_m = E->NODE[level][m];
            const struct ID * __restrict__ ID_m = E->ID[level][m];

            for (int i = 1; i <= nno; i++) {
                const unsigned int nf = NODE_m[i];
                const int free1 = ((nf & VBX) == 0);
                const int free2 = ((nf & VBY) == 0);
                const int free3 = ((nf & VBZ) == 0);

                const int eqn1 = ID_m[i].doff[1];
                const int eqn2 = ID_m[i].doff[2];
                const int eqn3 = ID_m[i].doff[3];

                const double k11 = free1 ? (1.0 / BI_m[eqn1]) : 1.0;
                const double k22 = free2 ? (1.0 / BI_m[eqn2]) : 1.0;
                const double k33 = free3 ? (1.0 / BI_m[eqn3]) : 1.0;
                const double k12 = (free1 && free2) ? off_m[eqn1] : 0.0;
                const double k13 = (free1 && free3) ? off_m[eqn2] : 0.0;
                const double k23 = (free2 && free3) ? off_m[eqn3] : 0.0;

                const double c00 = k22 * k33 - k23 * k23;
                const double c01 = k13 * k23 - k12 * k33;
                const double c02 = k12 * k23 - k13 * k22;
                const double c11 = k11 * k33 - k13 * k13;
                const double c12 = k12 * k13 - k11 * k23;
                const double c22 = k11 * k22 - k12 * k12;

                const double det = k11 * c00 + k12 * c01 + k13 * c02;
                const double diag_prod = k11 * k22 * k33;

                double *b = blk + (size_t)i * 6;
                if (det > 1.0e-12 * diag_prod && c00 > 0.0 && c11 > 0.0 && c22 > 0.0) {
                    const double inv_det = 1.0 / det;
                    b[0] = free1 ? (c00 * inv_det) : 0.0;
                    b[1] = (free1 && free2) ? (c01 * inv_det) : 0.0;
                    b[2] = (free1 && free3) ? (c02 * inv_det) : 0.0;
                    b[3] = free2 ? (c11 * inv_det) : 0.0;
                    b[4] = (free2 && free3) ? (c12 * inv_det) : 0.0;
                    b[5] = free3 ? (c22 * inv_det) : 0.0;
                } else {
                    /* Safe diagonal fallback if block is nearly singular */
                    b[0] = free1 ? BI_m[eqn1] : 0.0;
                    b[1] = 0.0;
                    b[2] = 0.0;
                    b[3] = free2 ? BI_m[eqn2] : 0.0;
                    b[4] = 0.0;
                    b[5] = free3 ? BI_m[eqn3] : 0.0;
                }
            }
        }
    }
}

int layers_r(struct All_variables *,float );
int layers(struct All_variables *,int ,int );


/*========================================================
  Function to make the IEN array for a mesh of given
  dimension. IEN is an externally defined structure array

  NOTE: this is not really general enough for new elements:
  it should be done through a pre-calculated lookup table.
  ======================================================== */

void construct_ien(struct All_variables *E)
{
  int lev,p,q,r,rr,j;
  int element,start;
  int elz,elx,ely,nox,noz;

  const int dims=E->mesh.nsd;
  const int ends=enodes[dims];

  for (lev=E->mesh.levmax;lev>=E->mesh.levmin;lev--)  {
    for (j=1;j<=E->sphere.caps_per_proc;j++)  {

      elx = E->lmesh.ELX[lev];
      elz = E->lmesh.ELZ[lev];
      ely = E->lmesh.ELY[lev];
      nox = E->lmesh.NOX[lev];
      noz = E->lmesh.NOZ[lev];
      //noy = E->lmesh.NOY[lev];
      //nel=E->lmesh.NEL[lev];
      //nno=E->lmesh.NNO[lev];

      for(r=1;r<=ely;r++)
        for(q=1;q<=elx;q++)
          for(p=1;p<=elz;p++)     {
             element = (r-1)*elx*elz + (q-1)*elz  + p;
             start = (r-1)*noz*nox + (q-1)*noz + p;
             for(rr=1;rr<=ends;rr++)
               E->IEN[lev][j][element].node[rr]= start
                  + offset[rr].vector[0]
                  + offset[rr].vector[1]*noz
                  + offset[rr].vector[2]*noz*nox;
	     }

      }     /* end for cap j */
    }     /* end loop for lev */


/* if(E->control.verbose)  { */
/*   for (lev=E->mesh.levmax;lev>=E->mesh.levmin;lev--)  { */
/*     fprintf(E->fp_out,"output_IEN_arrays me=%d lev=%d \n",E->parallel.me,lev); */
/*   for (j=1;j<=E->sphere.caps_per_proc;j++) { */
/*     fprintf(E->fp_out,"output_IEN_arrays me=%d %d %d\n",E->parallel.me,j,E->sphere.capid[j]); */
/*     for (i=1;i<=E->lmesh.NEL[lev];i++) */
/*        fprintf(E->fp_out,"%d %d %d %d %d %d %d %d %d\n",i,E->IEN[lev][j][i].node[1],E->IEN[lev][j][i].node[2],E->IEN[lev][j][i].node[3],E->IEN[lev][j][i].node[4],E->IEN[lev][j][i].node[5],E->IEN[lev][j][i].node[6],E->IEN[lev][j][i].node[7],E->IEN[lev][j][i].node[8]); */
/*     } */
/*     } */
/*   fflush (E->fp_out); */
/*   } */

  return;
}


/*  determine surface things */

void construct_surface( struct All_variables *E)
{
  int i, j, e, element;

  for (j=1;j<=E->sphere.caps_per_proc;j++)  {
    e = 0;
    for(element=1;element<=E->lmesh.nel;element++)
      if ( element%E->lmesh.elz==0) { /* top */
        e ++;
        E->sien[j][e].node[1] = E->ien[j][element].node[5]/E->lmesh.noz;
        E->sien[j][e].node[2] = E->ien[j][element].node[6]/E->lmesh.noz;
        E->sien[j][e].node[3] = E->ien[j][element].node[7]/E->lmesh.noz;
        E->sien[j][e].node[4] = E->ien[j][element].node[8]/E->lmesh.noz;
        E->surf_element[j][e] = element;
        }

    E->lmesh.snel = e;
    for (i=1;i<=E->lmesh.nsf;i++)
      E->surf_node[j][i] = i*E->lmesh.noz;

  }     /* end for cap j */

  if(E->control.verbose) {
    for (j=1;j<=E->sphere.caps_per_proc;j++) {
      for(e=1;e<=E->lmesh.snel;e++) {
        fprintf(E->fp_out, "sien sel=%d node=%d %d %d %d\n",
		e, E->sien[j][e].node[1], E->sien[j][e].node[2], E->sien[j][e].node[3], E->sien[j][e].node[4]);
      }
    }
  }
}


/*============================================
  Function to make the ID array for above case
  ============================================ */

void construct_id(struct All_variables *E)
{
    int i,j,k;
    int eqn_count,node,nno;
    int neq, gneq;
    unsigned int type,doff;
    int lev;
    /* modern c++: void get_bcs_id_for_residual() prototype in header */

    const int dims=E->mesh.nsd,dofs=E->mesh.dof;
    const int ends=enodes[dims];

  for(lev=E->mesh.gridmax;lev>=E->mesh.gridmin;lev--)  {
    for(j=1;j<=E->sphere.caps_per_proc;j++)  {
      eqn_count = 0;

      for(node=1;node<=E->lmesh.NNO[lev];node++)
        for(doff=1;doff<=dims;doff++)  {
          E->ID[lev][j][node].doff[doff] = eqn_count;
          eqn_count ++;
          }

      E->lmesh.NEQ[lev] = eqn_count;

      i = 0;
      for(node=1;node<=E->lmesh.NNO[lev];node++) {
        if (E->NODE[lev][j][node] & SKIP)
        for(doff=1;doff<=dims;doff++)  {
	  i++;
          E->parallel.Skip_id[lev][j][i] = E->ID[lev][j][node].doff[doff];
          }
        }

      E->parallel.Skip_neq[lev][j] = i;

      /* global # of unskipped eqn */
      neq = E->lmesh.NEQ[lev] - E->parallel.Skip_neq[lev][j];
      MPI_Allreduce(&neq, &gneq, 1, MPI_INT, MPI_SUM, E->parallel.world);
      E->mesh.NEQ[lev] = gneq;

      get_bcs_id_for_residual(E,lev,j);

      }       /* end for j */
    }      /* end for lev */

    E->lmesh.neq = E->lmesh.NEQ[E->mesh.levmax];
    E->mesh.neq = E->mesh.NEQ[E->mesh.levmax];

/*     if (E->control.verbose) { */
/*       fprintf(E->fp_out,"output_ID_arrays \n"); */
/*       for(j=1;j<=E->sphere.caps_per_proc;j++)    */
/*         for (i=1;i<=E->lmesh.nno;i++) */
/*           fprintf(E->fp_out,"%d %d %d %d %d\n",eqn_count,i,E->ID[lev][j][i].doff[1],E->ID[lev][j][i].doff[2],E->ID[lev][j][i].doff[3]); */
/*       fflush(E->fp_out); */
/*       } */


    return;
    }



void get_bcs_id_for_residual(struct All_variables *E, int level, int m)
{

    int i,j;

    const int nno=E->lmesh.NNO[level];

   j = 0;
   for(i=1;i<=nno;i++) {
      if ( (E->NODE[level][m][i] & VBX) != 0 )  {
	j++;
        E->zero_resid[level][m][j] = E->ID[level][m][i].doff[1];
	}
      if ( (E->NODE[level][m][i] & VBY) != 0 )  {
	j++;
        E->zero_resid[level][m][j] = E->ID[level][m][i].doff[2];
	}
      if ( (E->NODE[level][m][i] & VBZ) != 0 )  {
	j++;
        E->zero_resid[level][m][j] = E->ID[level][m][i].doff[3];
	}
      }

    E->num_zero_resid[level][m] = j;

    return;
}

/*==========================================================
  Function to construct  the LM array from the ID and IEN arrays
  ========================================================== */

void construct_lm(struct All_variables *E)
{
  int i,j,a,e;
  int lev,eqn_no;
  int nel, nel2;

  const int dims=E->mesh.nsd,dofs=E->mesh.dof;
  const int ends=enodes[dims];

  return;
}


/* =====================================================
   Function to build the local node matrix indexing maps
   ===================================================== */

void construct_node_maps(struct All_variables *E)
{
    double time1; /* funcs moved to header: CPU_time0() */

    int ii,noz,noxz,m,n,nn,lev,i,j,k,jj,kk,ia,ja,is,ie,js,je,ks,ke,doff;
    int neq,nno,dims2,matrix,nox,noy;

    const int dims=E->mesh.nsd,dofs=E->mesh.dof;
    const int ends=enodes[dims];
    int max_eqn;

  dims2 = dims-1;
  for(lev=E->mesh.gridmax;lev>=E->mesh.gridmin;lev--){
    for (m=1;m<=E->sphere.caps_per_proc;m++)             {
      neq=E->lmesh.NEQ[lev];
      nno=E->lmesh.NNO[lev];
      noxz = E->lmesh.NOX[lev]*E->lmesh.NOZ[lev];
      noz = E->lmesh.NOZ[lev];
      noy = E->lmesh.NOY[lev];
      nox = E->lmesh.NOX[lev];
      max_eqn = 14*dims;
      matrix = max_eqn*nno;
      
      E->Node_map[lev][m]=(int *) malloc (matrix*sizeof(int));
      
      for(i=0;i<matrix;i++)
	E->Node_map[lev][m][i] = neq;  /* neq indicates an invalid eqn # */
      
      for (ii=1;ii<=noy;ii++){
	for (jj=1;jj<=nox;jj++){
	  for (kk=1;kk<=noz;kk++)  {
	    nn = kk + (jj-1)*noz+ (ii-1)*noxz;
	    for(doff=1;doff<=dims;doff++)
	      E->Node_map[lev][m][(nn-1)*max_eqn+doff-1] = E->ID[lev][m][nn].doff[doff];
	    
	    ia = 0;
	    is=1; ie=dims2;
	    js=1; je=dims;
	    ks=1; ke=dims;
	    if (kk==1  ) ks=2;
	    if (kk==noz) ke=2;
	    if (jj==1  ) js=2;
	    if (jj==nox) je=2;
	    if (ii==1  ) is=2;
	    if (ii==noy) ie=2;
	    for (i=is;i<=ie;i++)
	      for (j=js;j<=je;j++)
		for (k=ks;k<=ke;k++)  {
		  ja = nn-((2-i)*noxz + (2-j)*noz + 2-k);
		  if (ja<nn)   {
		    ia++;
		    for (doff=1;doff<=dims;doff++)
		      E->Node_map[lev][m][(nn-1)*max_eqn+ia*dims+doff-1]=E->ID[lev][m][ja].doff[doff];
		  }
		}
	  }
	}
      }
      
      E->Eqn_k1[lev][m] = (higher_precision *)malloc(matrix*sizeof(higher_precision));
      E->Eqn_k2[lev][m] = (higher_precision *)malloc(matrix*sizeof(higher_precision));
      E->Eqn_k3[lev][m] = (higher_precision *)malloc(matrix*sizeof(higher_precision));
      
      E->mesh.matrix_size[lev] = matrix;
      
      if(E->control.verbose) {
	fprintf(E->fp_out, "output Node_map lev=%d m=%d\n", lev, m);
	fprintf(E->fp_out, "neq=%d nno=%d max_eqn=%d matrix=%d\n", neq, nno, max_eqn, matrix);
	for(i=0;i<matrix;i++)
	  fprintf(E->fp_out, "%d %d\n", i, E->Node_map[lev][m][i]);
      }
    }
  }         /* end for level and m */

  return;
}


void construct_node_ks(struct All_variables *E)
{
    int m,level,i,j,k,e;
    int node,node1,eqn1,eqn2,eqn3,loc0,loc1,loc2,loc3,found,element,index,pp,qq;
    int neq,nel,max_eqn;

    double elt_K[24*24];
    double w1,w2,w3,ww1,ww2,ww3,zero;

    higher_precision *B1,*B2,*B3;

    /* modern c++: void get_elt_k() prototype in header */
    /* modern c++: void get_aug_k() prototype in header */
    /* modern c++: void build_diagonal_of_K() prototype in header */
    /* modern c++: void parallel_process_termination() prototype in header */

    const int dims=E->mesh.nsd,dofs=E->mesh.dof;
    const int ends=enodes[dims];
    const int lms=loc_mat_size[E->mesh.nsd];

    zero = 0.0;
    max_eqn = 14*dims;

    /* Precomputed O(1) lookup table from (level, cap, element, i, j) -> Node_map offset for eqn1.
     * Since Node_map is static and stores doff[1..3] consecutively at (idx, idx+1, idx+2),
     * this eliminates 3x O(42) linear searches per (element, i, j) on every stiffness rebuild. */
    static std::vector<uint8_t> ks_lut[MAX_LEVELS][NCS];
    static int ks_lut_nel[MAX_LEVELS][NCS] = {{0}};

   for(level=E->mesh.gridmax;level>=E->mesh.gridmin;level--)   {

      for(m=1;m<=E->sphere.caps_per_proc;m++)     {

        neq=E->lmesh.NEQ[level];
        nel=E->lmesh.NEL[level];

        if (ks_lut_nel[level][m] != nel) {
            ks_lut[level][m].assign((size_t)nel * 64, (uint8_t)255);
            for (element = 1; element <= nel; element++) {
                uint8_t *lut_el = &ks_lut[level][m][(size_t)(element - 1) * 64];
                for (i = 1; i <= ends; i++) {
                    node = E->IEN[level][m][element].node[i];
                    loc0 = (node - 1) * max_eqn;
                    for (j = 1; j <= ends; j++) {
                        node1 = E->IEN[level][m][element].node[j];
                        if (node1 <= node) {
                            eqn1 = E->ID[level][m][node1].doff[1];
                            eqn2 = E->ID[level][m][node1].doff[2];
                            eqn3 = E->ID[level][m][node1].doff[3];
                            found = 0;
                            for (k = 0; k < max_eqn; k += dims) {
                                if (E->Node_map[level][m][loc0 + k] == eqn1 &&
                                    E->Node_map[level][m][loc0 + k + 1] == eqn2 &&
                                    E->Node_map[level][m][loc0 + k + 2] == eqn3) {
                                    lut_el[(i - 1) * 8 + (j - 1)] = (uint8_t)k;
                                    found = 1;
                                    break;
                                }
                            }
                            assert(found /* static Node_map LUT build */);
                        }
                    }
                }
            }
            ks_lut_nel[level][m] = nel;
        }

        //nno=E->lmesh.NNO[level];
	for(i=0;i<neq;i++)
	    E->BI[level][m][i] = zero;
        for(i=0;i<E->mesh.matrix_size[level];i++) {
            E->Eqn_k1[level][m][i] = zero;
            E->Eqn_k2[level][m][i] = zero;
            E->Eqn_k3[level][m][i] = zero;
            }

        higher_precision * __restrict__ ek1 = E->Eqn_k1[level][m];
        higher_precision * __restrict__ ek2 = E->Eqn_k2[level][m];
        higher_precision * __restrict__ ek3 = E->Eqn_k3[level][m];
        const unsigned int * __restrict__ node_flags = E->NODE[level][m];
        const uint8_t * __restrict__ lut_base = ks_lut[level][m].data();

        for(element=1;element<=nel;element++) {

	    get_elt_k(E,element,elt_K,level,m,0);

	    if (E->control.augmented_Lagr)
	         get_aug_k(E,element,elt_K,level,m);

            build_diagonal_of_K(E,element,elt_K,level,m);

            const uint8_t * __restrict__ lut_el = lut_base + (size_t)(element - 1) * 64;
            const int * __restrict__ enodes_arr = E->IEN[level][m][element].node;

	    for(i=1;i<=ends;i++) {  /* i, is the node we are storing to */
	       node=enodes_arr[i];

	       pp=(i-1)*dims;
	       w1=w2=w3=1.0;

	       loc0=(node-1)*max_eqn;

	       if(node_flags[node] & VBX) w1=0.0;
	       if(node_flags[node] & VBZ) w3=0.0;
	       if(node_flags[node] & VBY) w2=0.0;

	       const uint8_t * __restrict__ lut_row = lut_el + (i - 1) * 8;
	       const int p0 = pp * lms;
	       const int p1 = (pp + 1) * lms;
	       const int p2 = (pp + 2) * lms;

	       for(j=1;j<=ends;j++) { /* j is the node we are receiving from */
	         const uint8_t idx = lut_row[j - 1];
	         if (idx != 255)  {
	            node1 = enodes_arr[j];
		    ww1=ww2=ww3=1.0;
		    qq=(j-1)*dims;

		    if(node_flags[node1] & VBX) ww1=0.0;
		    if(node_flags[node1] & VBZ) ww3=0.0;
		    if(node_flags[node1] & VBY) ww2=0.0;

		    const int base = loc0 + (int)idx;
		    /* direction 1 */
		    ek1[base]     += (higher_precision)(w1*ww1*elt_K[p0+qq]);
		    ek2[base]     += (higher_precision)(w2*ww1*elt_K[p1+qq]);
		    ek3[base]     += (higher_precision)(w3*ww1*elt_K[p2+qq]);
		    /* direction 2 */
		    ek1[base + 1] += (higher_precision)(w1*ww2*elt_K[p0+qq+1]);
		    ek2[base + 1] += (higher_precision)(w2*ww2*elt_K[p1+qq+1]);
		    ek3[base + 1] += (higher_precision)(w3*ww2*elt_K[p2+qq+1]);
		    /* direction 3 */
		    ek1[base + 2] += (higher_precision)(w1*ww3*elt_K[p0+qq+2]);
		    ek2[base + 2] += (higher_precision)(w2*ww3*elt_K[p1+qq+2]);
		    ek3[base + 2] += (higher_precision)(w3*ww3*elt_K[p2+qq+2]);
		    }   /* end if node1 <= node */
		  }   /* end for j */
		}      /* end for i */
	    }            /* end for element */
	}           /* end for m */

     (E->solver.exchange_id_d)(E, E->BI[level], level);

     for(m=1;m<=E->sphere.caps_per_proc;m++)     {
        neq=E->lmesh.NEQ[level];

        for(j=0;j<neq;j++)                 {
            if(E->BI[level][m][j] ==0.0)  fprintf(stderr,"me= %d level %d, equation %d/%d has zero diagonal term\n",E->parallel.me,level,j,neq);
	    assert( E->BI[level][m][j] != 0 /* diagonal of matrix = 0, not acceptable */);
            E->BI[level][m][j]  = (double) 1.0/E->BI[level][m][j];
	    }
	}           /* end for m */


    }     /* end for level */

    return;
}

void rebuild_BI_on_boundary(struct All_variables *E)
{
    int m,level,i,j;
    int eqn1,eqn2,eqn3;

    higher_precision *B1,*B2,*B3;
    int *C;

    const int dims=E->mesh.nsd,dofs=E->mesh.dof;

    const int max_eqn = dims*14;

   for(level=E->mesh.gridmax;level>=E->mesh.gridmin;level--)   {
     for (m=1;m<=E->sphere.caps_per_proc;m++)  {
        for(j=0;j<=E->lmesh.NEQ[level];j++)
            E->temp[m][j]=0.0;

        for(i=1;i<=E->lmesh.NNO[level];i++)  {
            eqn1=E->ID[level][m][i].doff[1];
            eqn2=E->ID[level][m][i].doff[2];
            eqn3=E->ID[level][m][i].doff[3];

            C=E->Node_map[level][m] + (i-1)*max_eqn;
            B1=E->Eqn_k1[level][m]+(i-1)*max_eqn;
            B2=E->Eqn_k2[level][m]+(i-1)*max_eqn;
            B3=E->Eqn_k3[level][m]+(i-1)*max_eqn;

            for(j=3;j<max_eqn;j++) {
                E->temp[m][eqn1] += fabs(B1[j]);
                E->temp[m][eqn2] += fabs(B2[j]);
                E->temp[m][eqn3] += fabs(B3[j]);
                }

            for(j=0;j<max_eqn;j++)
                E->temp[m][C[j]] += fabs(B1[j]) + fabs(B2[j]) + fabs(B3[j]);

            }
        }

     (E->solver.exchange_id_d)(E, E->temp, level);

     for (m=1;m<=E->sphere.caps_per_proc;m++)  {
        for(i=0;i<E->lmesh.NEQ[level];i++)  {
            E->temp[m][i] = E->temp[m][i] - 1.0/E->BI[level][m][i];
            }
        for(i=1;i<=E->lmesh.NNO[level];i++)
          if (E->NODE[level][m][i] & OFFSIDE)   {
            eqn1=E->ID[level][m][i].doff[1];
            eqn2=E->ID[level][m][i].doff[2];
            eqn3=E->ID[level][m][i].doff[3];
            E->BI[level][m][eqn1] = (double) 1.0/E->temp[m][eqn1];
            E->BI[level][m][eqn2] = (double) 1.0/E->temp[m][eqn2];
            E->BI[level][m][eqn3] = (double) 1.0/E->temp[m][eqn3];
            }
        }


    }     /* end for level */

 return;
}


/* ============================================
   Function to set up the boundary condition
   masks and other indicators.
   ============================================  */

void construct_masks(struct All_variables *E) /* Add lid/edge masks/nodal weightings */
{
  int i,j,k,l,node,el,elt;
  int lev;

  for(lev=E->mesh.gridmax;lev>=E->mesh.gridmin;lev--)
    for (j=1;j<=E->sphere.caps_per_proc;j++)           {
      //elz = E->lmesh.ELZ[lev];
      //ely = E->lmesh.ELY[lev];
      //noy = E->lmesh.NOY[lev];
      //noz = E->lmesh.NOZ[lev];
      //nno = E->lmesh.NNO[lev];

        if (E->parallel.me_loc[3]==0 )
          for (i=1;i<=E->parallel.NUM_NNO[lev][j].bound[5];i++)   {
            node = E->parallel.NODE[lev][j][i].bound[5];
 	    E->NODE[lev][j][node] = E->NODE[lev][j][node] | TZEDGE;
	    }
        if ( E->parallel.me_loc[3]==E->parallel.nprocz-1 )
          for (i=1;i<=E->parallel.NUM_NNO[lev][j].bound[6];i++)   {
  	    node = E->parallel.NODE[lev][j][i].bound[6];
	    E->NODE[lev][j][node] = E->NODE[lev][j][node] | TZEDGE;
	    }

      }    /* end for j & lev */

/*   if (E->control.verbose) { */
/*     for(lev=E->mesh.gridmax;lev>=E->mesh.gridmin;lev--)  */
/*       for (j=1;j<=E->sphere.caps_per_proc;j++)           { */
/*         for (i=1;i<=E->parallel.NUM_NNO[lev][j].bound[5];i++)   {  */
/* 	  node = E->parallel.NODE[lev][j][i].bound[5]; */
/* 	  fprintf(E->fp_out,"bound=5  NODE[lev=%1d][node=%3d]=%d\n",lev,node,E->NODE[lev][j][node]); */
/* 	} */
/*         for (i=1;i<=E->parallel.NUM_NNO[lev][j].bound[6];i++)   {  */
/* 	  node = E->parallel.NODE[lev][j][i].bound[6]; */
/* 	  fprintf(E->fp_out,"bound=6  NODE[lev=%1d][node=%3d]=%d\n",lev,node,E->NODE[lev][j][node]); */
/* 	} */
/*       } */
/*     fflush(E->fp_out); */
/*   } */

  return;
  }


/*   ==========================================
     build the sub-element reference matrices
     ==========================================   */

void construct_sub_element(struct All_variables *E)
{
    int i,j,k,l,m;
     int lev,nnn,elx,elz,ely,elzu,elxu,elt,eltu;


  for(lev=E->mesh.levmax-1;lev>=E->mesh.levmin;lev--)
     for (m=1;m<=E->sphere.caps_per_proc;m++)       {
          elx = E->lmesh.ELX[lev];
	  elz = E->lmesh.ELZ[lev];
	  ely = E->lmesh.ELY[lev];
          //nox = E->lmesh.NOX[lev];
          //noy = E->lmesh.NOY[lev];
          //noz = E->lmesh.NOZ[lev];
	  elz = E->lmesh.ELZ[lev];
	  ely = E->lmesh.ELY[lev];
	  elxu = 2 * elx;
	  elzu = 2 * elz;
          if (!E->control.NMULTIGRID)  {
             elzu = 1;
             if (lev == E->mesh.levmax-1)
                 elzu = E->lmesh.ELZ[E->mesh.levmax];
             }

	  for(i=1;i<=elx;i++)
	    for(j=1;j<=elz;j++)
	      for(k=1;k<=ely;k++)    {
		  elt = j + (i-1)*elz +(k-1)*elz*elx;
		  eltu = (j*2-1) + elzu *2*(i-1) + elxu*elzu*2*(k-1);

		  for(l=1;l<=enodes[E->mesh.nsd];l++)   {
		      E->EL[lev][m][elt].sub[l] = eltu
                                 + offset[l].vector[0]
                                 + offset[l].vector[1] * elzu
                                 + offset[l].vector[2] * elzu * elxu;
		      }
		  }

	  }


   return;
   }


void construct_elt_ks(struct All_variables *E)
{
    int e,el,lev,j,k,ii,m;
    /* modern c++: void get_elt_k() prototype in header */
    /* modern c++: void get_aug_k() prototype in header */
    /* modern c++: void build_diagonal_of_K() prototype in header */

    const int dims=E->mesh.nsd;
    const int n=loc_mat_size[E->mesh.nsd];

/*     if(E->parallel.me==0) */
/* 	fprintf(stderr,"storing elt k matrices\n"); */

    for(lev=E->mesh.gridmin;lev<=E->mesh.gridmax;lev++)  {

      for(m=1;m<=E->sphere.caps_per_proc;m++)     {

	for(el=1;el<=E->lmesh.NEL[lev];el++)    {

	    get_elt_k(E,el,E->elt_k[lev][m][el].k,lev,m,0);

	    if (E->control.augmented_Lagr)
	        get_aug_k(E,el,E->elt_k[lev][m][el].k,lev,m);

            build_diagonal_of_K(E,el,E->elt_k[lev][m][el].k,lev,m);

	    }
	}        /* end for m */

      (E->solver.exchange_id_d)(E, E->BI[lev], lev);    /*correct BI   */

      for(m=1;m<=E->sphere.caps_per_proc;m++)

            for(j=0;j<E->lmesh.NEQ[lev];j++) {
	       if(E->BI[lev][m][j] ==0.0)  fprintf(stderr,"me= %d level %d, equation %d/%d has zero diagonal term\n",E->parallel.me,lev,j,E->lmesh.NEQ[lev]);
               assert( E->BI[lev][m][j] != 0 /* diagonal of matrix = 0, not acceptable */);
               E->BI[lev][m][j]  = (double) 1.0/E->BI[lev][m][j];
	       }

    }       /* end for level */

  return;
}



void construct_elt_gs(struct All_variables *E)
{
    int m,el,lev,a;
  /* modern c++: void get_elt_g() prototype in header */

  const int dims=E->mesh.nsd,dofs=E->mesh.dof;
  const int ends=enodes[dims];

/*   if(E->control.verbose && E->parallel.me==0) */
/*       fprintf(stderr,"storing elt g matrices\n"); */

  for(lev=E->mesh.gridmin;lev<=E->mesh.gridmax;lev++)
    for(m=1;m<=E->sphere.caps_per_proc;m++)
      for(el=1;el<=E->lmesh.NEL[lev];el++)
        get_elt_g(E,el,E->elt_del[lev][m][el].g,lev,m);


  return;
}


/*==============================================
  For compressible cases, construct c matrix,
  where  c = \frac{d rho_r}{dr} / rho_r * u_r
  ==============================================*/

void construct_elt_cs(struct All_variables *E)
{
    int m, el, lev;
    /* modern c++: void get_elt_c() prototype in header */

/*     if(E->control.verbose && E->parallel.me==0) */
/*         fprintf(stderr,"storing elt c matrices\n"); */

    for(lev=E->mesh.gridmin;lev<=E->mesh.gridmax;lev++)
        for(m=1;m<=E->sphere.caps_per_proc;m++)
            for(el=1;el<=E->lmesh.NEL[lev];el++) {
                get_elt_c(E,el,E->elt_c[lev][m][el].c,lev,m);
            }


    return;
}


/* ==============================================================
 routine for constructing stiffness and node_maps
 ============================================================== */

void construct_stiffness_B_matrix(struct All_variables *E)
{
  /* modern c++: void build_diagonal_of_K() prototype in header */
  /* modern c++: void build_diagonal_of_Ahat() prototype in header */
  /* modern c++: void project_viscosity() prototype in header */
  /* modern c++: void construct_node_maps() prototype in header */
  /* modern c++: void construct_node_ks() prototype in header */
  /* modern c++: void construct_elt_ks() prototype in header */
  /* modern c++: void rebuild_BI_on_boundary() prototype in header */

  if (E->control.NMULTIGRID)
    project_viscosity(E);

  if (E->control.NMULTIGRID || E->control.NASSEMBLE) {
    construct_node_ks(E);
  }
  else {
    construct_elt_ks(E);
  }

  build_exact_BI(E);
  build_diagonal_of_Ahat(E);

  if (E->control.NMULTIGRID || (E->control.NASSEMBLE && !E->control.CONJ_GRAD)) {
    build_block3x3_BI(E);
    invalidate_chebyshev_lmax();
    rebuild_BI_on_boundary(E);
  }


  return;
}

/* took this apart to allow call from other subroutines */

/* 


determine viscosity layer number based on radial coordinate r

if E->viscosity.z... set to Earth values, and old, num_mat=4 style is
used then

1: lithosphere 2: 100-410 3: 410-660 and 4: lower mantle

if z_layer is used, the layer numbers will refer to those read in with
z_layer

*/
int layers_r(struct All_variables *E,float r)
{
  int llayers, i;
  /* 
     the z-values, as read in, are non-dimensionalized depth
     convert to radii

  */
  llayers = 0;
  for(i = 0;i < E->viscosity.num_mat;i++)
    if(r > (E->sphere.ro - E->viscosity.zbase_layer[i])){
      i++;
      break;
    }
  llayers = i;
  
  return (llayers);
}

/* determine layer number of node "node" of cap "m" */
int layers(struct All_variables *E,int m,int node)
{
  return(layers_r(E,E->sx[m][3][node]));
}


/* ==============================================================
 construct array mat




 ============================================================== */
void construct_mat_group(struct All_variables *E)
{
  int m,i,j,k,kk,el,lev,a,nodea,els,llayer;
  void read_visc_layer_file(struct All_variables *E);

  const int dims=E->mesh.nsd,dofs=E->mesh.dof;
  const int ends=enodes[dims];

  if(E->viscosity.layer_control) {
      read_visc_layer_file(E);

      /* assign the global nz to mat group */
      for (m=1;m<=E->sphere.caps_per_proc;m++)
          for(el=1;el<=E->lmesh.nel;el++) {
              int nz;
              nz = ((el-1) % E->lmesh.elz) + 1;
              E->mat[m][el] = E->mesh.elz - (nz + E->lmesh.ezs) + 1;
          }
  } else {
    /* depends on depth layers */
    for (m=1;m<=E->sphere.caps_per_proc;m++) {
      for(el=1;el<=E->lmesh.nel;el++) {
	E->mat[m][el] = 1;
	nodea = E->ien[m][el].node[2];
	llayer = layers(E,m,nodea);
	if (llayer)  {
	  E->mat[m][el] = llayer;
	}
	//fprintf(stderr,"el: %i z: %g layer: %i/%i\n",el, E->sx[m][3][nodea], E->mat[m][el],E->viscosity.num_mat);
      }
    }
  }
  return;
}


