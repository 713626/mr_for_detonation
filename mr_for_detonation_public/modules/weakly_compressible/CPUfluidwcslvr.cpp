//-----------------------------------------------------------------------------------------------
//								Function in class CPUFluid by Felix
//								Weakly compressible solver part
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string.h>
#include <cmath>
#include <float.h>
#include "glbcls.h"
#include "glbfunc.h"
#include "parallelfunc.h"
#include "global_io.h"
#include "Reconstruction.h"

using namespace std;

//-------------------------------------------------------------------------------------------------
// CPUFluid constructor
//-------------------------------------------------------------------------------------------------
CPUFluid::CPUFluid(Initialization &Ini)
{
	//the interpolation method
	interpolation_method = INTERPOLATION_method;
	//the numerical flux method
	flux_method		= FLUX_method;

	//interpolation method
	switch(interpolation_method) {
	  case 1:
	  CurrentInterpolation_P = weno5_P;
	  CurrentInterpolation_M = weno5_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 2:
	  CurrentInterpolation_P = weno3_P;
	  CurrentInterpolation_M = weno3_M;
	  stencil_P = 1; stencil_size = 4;
	  break;

	  case 3:
	  CurrentInterpolation_P = wenoZ_P;
	  CurrentInterpolation_M = wenoZ_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 4:
	  CurrentInterpolation_P = houc5_P;
	  CurrentInterpolation_M = houc5_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 5:
	  CurrentInterpolation_P = weno5u_P;
	  CurrentInterpolation_M = weno5u_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 6:
	  CurrentInterpolation_P = weno4u_P;
	  CurrentInterpolation_M = weno4u_M;
	  stencil_P = 1; stencil_size = 4;
	  break;

	  case 7:
	  CurrentInterpolation_P = weno_P;
	  CurrentInterpolation_M = weno_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 8:
	  CurrentInterpolation_P = weno_cu6_M1_P;
	  CurrentInterpolation_M = weno_cu6_M1_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 9:
	  CurrentInterpolation_P = weno_cu6_M2_P;
	  CurrentInterpolation_M = weno_cu6_M2_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 10:
	  CurrentInterpolation_P = WENO5_P;
	  CurrentInterpolation_M = WENO5_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 11:
	  CurrentInterpolation_P = wenoCU6_P;
	  CurrentInterpolation_M = wenoCU6_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 12:// WENO-CU6M1 for physically consistent weakly compressible flows
	  CurrentInterpolation_P = weno_CU6M1_P;
	  CurrentInterpolation_M = weno_CU6M1_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 13:// WENO-CU6M1 with new, improved weighting
	  CurrentInterpolation_P = weno_CU6M1_nw_P;
	  CurrentInterpolation_M = weno_CU6M1_nw_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 14:// WENO-CU6M1 for compressible flows
	  CurrentInterpolation_P = weno_CU6M1_P_compr;
	  CurrentInterpolation_M = weno_CU6M1_M_compr;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  case 15:// WENO-CU6M2 for compressible flows
	  CurrentInterpolation_P = weno_CU6M2_P;
	  CurrentInterpolation_M = weno_CU6M2_M;
	  stencil_P = 2; stencil_size = 6;
	  break;

	  default:// fall back to 5th order WENO scheme (bcs: robust)
	    CurrentInterpolation_P = WENO5_P;
	    CurrentInterpolation_M = WENO5_M;
	    stencil_P = 2; stencil_size = 6;
	    break;


	}

	//Lax-Friedrichs flux type
	switch(flux_method) {
	  case 100:
	  Roe_type = 0.0; LLF_type = 1.0; GLF_type = 0.0;
	  break;

	  case 200:
	  Roe_type = 0.0; LLF_type = 0.0; GLF_type = 1.0;
	  break;

	  case 300:
	  Roe_type = 1.0; LLF_type = 0.0; GLF_type = 0.0;
	  break;

	  case 31://physical space Roe-Pike solver no entropy fix is implemented
	    Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
	    solver_type=3; solver_variant=1;
	    break;

	  case 32: // Roe-Pike solver
	     Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
	    solver_type=3; solver_variant=2;
	  break;

          case 33:// most simple Roe-like solver
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=3; solver_variant=3;
          break;

          case 41:// HLL solver with Davis estimate:
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=4; solver_variant=1;
          break;

          case 42:// HLL solver with David Einfeld and Roe estimate:
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=4; solver_variant=2;
          break;

          case 43:// HLL solver with Einfeldt estimate for wavespeeds
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=4; solver_variant=3;
          break;

          case 45:// HLL solver with Davis estimate for Rusanov
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=4; solver_variant=4;
          break;

          case 51:// Rusanov solver with Davis estimate:
            Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=5; solver_variant=1;
          break;

          case 52:// Rusanov solver with David Einfeld and Roe estimate:
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=5; solver_variant=2;
          break;

          case 53:// Rusanov solver with Einfeldt estimate for wavespeeds
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=5; solver_variant=3;
          break;

          case 54:// Rusanov solver with Davis estimate for Rusanov
             Roe_type = 0.0; LLF_type = 0.0; GLF_type = 0.0;
            solver_type=5; solver_variant=4;
          break;

          default:
              Error_FLUXM();
        }
}
//-------------------------------------------------------------------------------------------------
// initialize variables from a fluidnode
//-------------------------------------------------------------------------------------------------
void CPUFluid::initial(Node *node, Fluidnode *fnode)
{
	fluidnode = fnode;

	//default values
	Mtrl_kind = fluidnode->material->Mtrl_kind;
	gamma	= fluidnode->material->gamma;
	A	= fluidnode->material->A;
	B	= fluidnode->material->B;
	rho0	= fluidnode->material->rho0;
	ass2	= fluidnode->material->ass2;
	ass = sqrt(ass2);

	R_0	= fluidnode->material->R_0;
	lambda_0 = fluidnode->material->lambda_0;
	Di = fluidnode->material->Di;

	//get domain dimensions
	dx = node->dx;
	dy = node->dy;
	dz = node->dz;
	// and time
	dt = node->dt;

	//read state of all the grid points
	//give initial value for the states
	fcells = fluidnode->cells;
	for(int i=0; i<Xmax; i++)
	  for(int j=0; j<Ymax; j++)
	    for(int k=0; k<Zmax; k++)
	      {
		p_Cell cell = fcells[i][j][k];
		rho[i][j][k]	= cell->rho;
		u[i][j][k]		= cell->u;
		v[i][j][k]		= cell->v;
		w[i][j][k]		= cell->w;
		p[i][j][k]		= cell->p;
		c[i][j][k]		= cell->c;
		H[i][j][k]		= cell->H;
		for(int n=0; n<Emax; n++)
		  U[n][i][j][k]  = cell->U[n];
	      }

	FLAG=0;
	if(node->level==Lmax && node->fluidtype==2)
	  FLAG=1;

	if(FLAG==1)
	{
		p_LScell (*lscells)[Ymax][Zmax]	= node->lsnode->lscells;

		for(int i=0; i<Xmax; i++)
			for(int j=0; j<Ymax; j++)
				for(int k=0; k<Zmax; k++)
				{
					phi[i][j][k] = lscells[i][j][k]->phi;
				}
	}

	//initialize U, States, Fluxes
	for(int i=0; i<Xmax; i++)
		for(int j=0; j<Ymax; j++)
			for(int k=0; k<Zmax; k++)
			{
				//interval values
				for(int n=0; n<Emax; n++)
				{
					LU[n][i][j][k] = 0.0; //incremental of one time step
					F_x_wall[n][i][j][k] = 0.0; //numerical flux in x direction
					F_y_wall[n][i][j][k] = 0.0; //numerical flux in y direction
					F_z_wall[n][i][j][k] = 0.0; //numerical flux in z direction
					F_x[n][i][j][k] = 0.0; //numerical flux in x direction
					F_y[n][i][j][k] = 0.0; //numerical flux in y direction
					F_z[n][i][j][k] = 0.0; //numerical flux in z direction
				}
			}

	for (int i=0; i<6; i++){
		BCs[i] = fluidnode->BCs[i];
	}
}
//-------------------------------------------------------------------------------------------------
//	Update Flux for all cells
//-------------------------------------------------------------------------------------------------
void CPUFluid::Renew_FG(Node* node)
{
	if(FLAG==1)
	{
		p_LScell (*lscells)[Ymax][Zmax] = node->lsnode->lscells;
		Real Rgn_ind	= fluidnode->material->Rgn_ind;
		for(int i=0; i<Xmax; i++)
			for(int j=0; j<Ymax; j++)
				for(int k=0; k<Zmax; k++)
				{
					if((lscells[i][j][k]->phi_1*Rgn_ind > 0.0) || lscells[i][j][k]->tag_bnd_xt == 1)
					{
						GetFxyz(i,j,k,U);
					}
				}
	}
	else
	{
		for(int i=0; i<Xmax; i++)
			for(int j=0; j<Ymax; j++)
				for(int k=0; k<Zmax; k++)
				{
					GetFxyz(i,j,k,U);
				}
	}
}
//-------------------------------------------------------------------------------------------------
// Obtain fluxes at a grid point
//-------------------------------------------------------------------------------------------------
void CPUFluid::GetFxyz(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax])
{
	F_x[0][i][j][k] = U[1][i][j][k];
	F_x[1][i][j][k] = U[1][i][j][k]*u[i][j][k] + p[i][j][k];
	F_x[2][i][j][k] = U[1][i][j][k]*v[i][j][k];
	F_x[3][i][j][k] = U[1][i][j][k]*w[i][j][k];

	F_y[0][i][j][k] = U[2][i][j][k];
	F_y[1][i][j][k] = U[2][i][j][k]*u[i][j][k];
	F_y[2][i][j][k] = U[2][i][j][k]*v[i][j][k] + p[i][j][k];
	F_y[3][i][j][k] = U[2][i][j][k]*w[i][j][k];


	F_z[0][i][j][k] = U[3][i][j][k];
	F_z[1][i][j][k] = U[3][i][j][k]*u[i][j][k];
	F_z[2][i][j][k] = U[3][i][j][k]*v[i][j][k];
	F_z[3][i][j][k] = U[3][i][j][k]*w[i][j][k] + p[i][j][k];
	if(Mtrl_kind!=3)
	  {
	  F_x[4][i][j][k] = (U[4][i][j][k] + p[i][j][k])*u[i][j][k];
	  F_y[4][i][j][k] = (U[4][i][j][k] + p[i][j][k])*v[i][j][k];
	  F_z[4][i][j][k] = (U[4][i][j][k] + p[i][j][k])*w[i][j][k];
	  }
	else
	  {
	    F_x[4][i][j][k] = 0.0;
	    F_y[4][i][j][k] = 0.0;
	    F_z[4][i][j][k] = 0.0;
	  }

}
//-------------------------------------------------------------------------------------------------
// March one sub-time step with 2nd Runge_kutta
// flag; 1 first, 2 second sub-time step
//-------------------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------
// --------	    Weakly compressible solver part 0       -------------------
// ----------------------------------------------------------------------------
void CPUFluid::Step_rk2(Node *node)
{
//  Renew_FG(node);
  Eno_LU(U, node);

	if(FLAG==0)
	{
	    for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
		for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
		    for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
			p_Cell cell = fcells[i][j][k];
			for(int n=0; n<Emax; n++) {
			    cell->LU[n] += dt*LU[n][i][j][k];
			  }
		      }
		  }
	      }
	  }
	else
	{
		p_LScell (*lscells)[Ymax][Zmax] = node->lsnode->lscells;
		Real Rgn_ind	= fluidnode->material->Rgn_ind;
		for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
			for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
				for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++)
				{
					p_Cell cell = fcells[i][j][k];
					for(int n=0; n<Emax; n++)
						cell->LU[n] += dt*LU[n][i][j][k];
				}
			}
		}
	}

	for(int n=0; n<Emax; n++)
	{
		#if DIM_Z
		for(int i=0; i<X_inner; i++)
			for(int j=0; j<Y_inner; j++)
			{				
				fluidnode->flux_z[0][n][i][j] +=  0.5*F_z_wall[n][i+Bwidth_X][j+Bwidth_Y][     Bwidth_Z-1];
				fluidnode->flux_z[1][n][i][j] += -0.5*F_z_wall[n][i+Bwidth_X][j+Bwidth_Y][Zmax-Bwidth_Z-1];
			}
		#endif

		#if DIM_X
		for(int j=0; j<Y_inner; j++)
			for(int k=0; k<Z_inner; k++)
			{
				fluidnode->flux_x[0][n][j][k] +=  0.5*F_x_wall[n][	   Bwidth_X-1][j+Bwidth_Y][k+Bwidth_Z];
				fluidnode->flux_x[1][n][j][k] += -0.5*F_x_wall[n][Xmax-Bwidth_X-1][j+Bwidth_Y][k+Bwidth_Z];
			}
		#endif

		#if DIM_Y
		for(int i=0; i<X_inner; i++)
			for(int k=0; k<Z_inner; k++)
			{
				fluidnode->flux_y[0][n][i][k] +=  0.5*F_y_wall[n][i+Bwidth_X][	   Bwidth_Y-1][k+Bwidth_Z];
				fluidnode->flux_y[1][n][i][k] += -0.5*F_y_wall[n][i+Bwidth_X][Ymax-Bwidth_Y-1][k+Bwidth_Z];
			}
		#endif
	}
}
// ------------------------------------------------------------------
// --------	   compute advective fluxes part 0     --------------
// ------------------------------------------------------------------
void CPUFluid::Eno_LU(Real UI[Emax][Xmax][Ymax][Zmax], Node *node)
{
  // Explanation about the correct indexing:
  // in the direction in which the specific flux is (e.g. F in x direction), we compute the flux
  //from the downwindcell+ current cell-> i=3 for F_x, j=3 for F_y and so on.

    if(FLAG==0)
    {
        //proceed at x direction and get Fx-flux terms at node wall
        for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
            for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
                for(int i=Bwidth_X-1; i<X_inner+Bwidth_X; i++){
                      CharacteristicF_x_FVM( i, j, k, UI);
                  }
              }
          }
        //proceed at y direction and get Fy-flux terms at node wall
        for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
            for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
                for(int j=Bwidth_Y-1; j<Y_inner+Bwidth_Y; j++){
                    CharacteristicF_y_FVM(i, j, k, UI);
                  }
              }
          }
        //proceed at z direction and get Fz-flux terms at node wall
        for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
            for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
                for(int k=Bwidth_Z-1; k<Z_inner+Bwidth_Z; k++){
                    CharacteristicF_z_FVM(i, j, k, UI);
                  }
              }
          }
        //get LU
        Real LU0;
        for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
                for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
                        for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
                                for(int n=0; n<Emax; n++) {
                                        LU0 = 0.0;
                                        #if DIM_X
                                        LU0 += (F_x_wall[n][i-1][j][k] - F_x_wall[n][i][j][k])/dx;
                                        #endif
                                        #if DIM_Y
                                        LU0 += (F_y_wall[n][i][j-1][k] - F_y_wall[n][i][j][k])/dy;
                                        #endif
                                        #if DIM_Z
                                        LU0 += (F_z_wall[n][i][j][k-1] - F_z_wall[n][i][j][k])/dz;
                                        #endif
                                        LU[n][i][j][k] = LU0;
                                }

			}
		}
	}
      }
    else
      {
              p_LScell (*lscells)[Ymax][Zmax] = node->lsnode->lscells;
              Real Rgn_ind	= fluidnode->material->Rgn_ind;
              //proceed at x direction and get Fx-flux terms at node wall
              #if DIM_X
//              GetLocalEigen(1.0, 0.0, 0.0, node);
              for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
                      for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
                              for(int i=Bwidth_X-1; i<X_inner+Bwidth_X; i++){
                                      for(int n=0; n<Emax; n++)
                                              F_x_wall[n][i][j][k] = 0.0;
                                      if((phi[i][j][k]*Rgn_ind > 0.0) || lscells[i][j][k]->tag_bnd_xt == 1)
                                              CharacteristicF_x_FVM(i, j, k, UI);
                              }
                      }
              }
              #endif

	      //proceed at y direction and get Fy-flux terms at node wall
	      #if DIM_Y
//	      GetLocalEigen(0.0, 1.0, 0.0, node);
	      for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
		      for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
			      for(int j=Bwidth_Y-1; j<Y_inner+Bwidth_Y; j++){
				      for(int n=0; n<Emax; n++)
					      F_y_wall[n][i][j][k] = 0.0;
				      if((phi[i][j][k]*Rgn_ind > 0.0) || lscells[i][j][k]->tag_bnd_xt == 1)
					      CharacteristicF_y_FVM(i, j, k, UI);
			      }
		      }
	      }
	      #endif

	      //proceed at z direction and get Fz-flux terms at node wall
	      #if DIM_Z
//	      GetLocalEigen(0.0, 0.0, 1.0, node);
	      for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
		      for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
			      for(int k=Bwidth_Z-1; k<Z_inner+Bwidth_Z; k++){
				      for(int n=0; n<Emax; n++)
					      F_z_wall[n][i][j][k] = 0.0;
				      if((phi[i][j][k]*Rgn_ind > 0.0) || lscells[i][j][k]->tag_bnd_xt == 1)
					      CharacteristicF_z_FVM(i, j, k, UI);
			      }
		      }
	      }
	      #endif

	      //get LU
	      Real LU0;
	      for(int i=Bwidth_X; i<X_inner+Bwidth_X; i++){
		      for(int j=Bwidth_Y; j<Y_inner+Bwidth_Y; j++){
			      for(int k=Bwidth_Z; k<Z_inner+Bwidth_Z; k++){
				      //for(int n=0; n<Emax; n++)  LU[n][i][j][k] = 0.0;
				      Real xBm_swth, xBp_swth, yBm_swth, yBp_swth, zBm_swth, zBp_swth;
				      //controlled by level set
				      p_LScell Tcell = lscells[i][j][k];
				      if((phi[i][j][k]*Rgn_ind > 0.0) || lscells[i][j][k]->tag_bnd_hlf == 1)
				      {
					      #if DIM_X
					      xBm_swth = Rgn_ind > 0.5 ? lscells[i-1][j][k]->x_swth : 1.0 - lscells[i-1][j][k]->x_swth;
					      xBp_swth = Rgn_ind > 0.5 ? Tcell->x_swth   : 1.0 - Tcell->x_swth;
					      #endif

					      #if DIM_Y
					      yBm_swth = Rgn_ind > 0.5 ? lscells[i][j-1][k]->y_swth : 1.0 - lscells[i][j-1][k]->y_swth;
					      yBp_swth = Rgn_ind > 0.5 ? Tcell->y_swth   : 1.0 - Tcell->y_swth;
					      #endif

					      #if DIM_Z
					      zBm_swth = Rgn_ind > 0.5 ? lscells[i][j][k-1]->z_swth : 1.0 - lscells[i][j][k-1]->z_swth;
					      zBp_swth = Rgn_ind > 0.5 ? Tcell->z_swth   : 1.0 - Tcell->z_swth;
					      #endif

					      for(int n=0; n<Emax; n++){
						      LU0 = 0.0;
						      #if DIM_X
						      LU0 += (xBm_swth*F_x_wall[n][i-1][j][k] - xBp_swth*F_x_wall[n][i][j][k])/dx;
						      #endif
						      #if DIM_Y
						      LU0 += (yBm_swth*F_y_wall[n][i][j-1][k] - yBp_swth*F_y_wall[n][i][j][k])/dy;
						      #endif
						      #if DIM_Z
						      LU0 += (zBm_swth*F_z_wall[n][i][j][k-1] - zBp_swth*F_z_wall[n][i][j][k])/dz;
						      #endif
						      LU[n][i][j][k] = LU0;
					      }

					      //exchange of mass on interface
					      LU[0][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[0][0] : -lscells[i][j][k]->exchange[0][1];
					      //exchange of momentum on interface
					      LU[1][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[1][0] : -lscells[i][j][k]->exchange[1][1];
					      LU[2][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[2][0] : -lscells[i][j][k]->exchange[2][1];
					      LU[3][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[3][0] : -lscells[i][j][k]->exchange[3][1];
					      //exchange of energy on interface
					      LU[4][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[4][0] : -lscells[i][j][k]->exchange[4][1];
					      //exchange of lambda on interface
					      LU[5][i][j][k] += Rgn_ind > 0.5 ? lscells[i][j][k]->exchange[5][0] : -lscells[i][j][k]->exchange[5][1];

					      #if AXISYMMETRIC
					      Real r0 = (i - Bwidth_X + offset_x + 0.5)*dx;
					      p_Cell c_cell = fcells[i][j][k];
					      Real mm = c_cell->Cnsrv_U[0]*c_cell->u/r0;
					      LU[0][i][j][k] -= mm;
					      LU[1][i][j][k] -= mm*c_cell->u;
					      LU[2][i][j][k] -= mm*c_cell->v;
					      LU[3][i][j][k] -= mm*c_cell->w;
					      //exchange of energy on interface
					      LU[4][i][j][k] -= mm*(c_cell->U[4]+c_cell->p)/c_cell->rho;

					      #endif
				      }
			      }
		      }
	      }
      }


}

// ------------------------------------------------------------------
// --------	   compute advective fluxes  part 1     -------------
// ------------------------------------------------------------------
void CPUFluid::CharacteristicF_x_FVM( int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax])
{
   Real **UI_average;
    UI_average = new Real*[Emax];
    for ( int a = 0 ; a < Emax ; a++ )
        UI_average[a] = new Real[stencil_size] ;

  for(int b=0;b<4;b++)// copy all cell average values to UI_average which will later be needed to reconstruct the
  {
      for(int a=0;a<stencil_size;a++)
      {
          UI_average[b][a] = UI[b][i-stencil_P+a][j][k];// U[0][i-stencil_P+a][j];
      }
  }
  for(int a=0;a<stencil_size;a++)
    UI_average[4][a]=0.0;
// 1. compute the density at i+1/2 and i-1/2
// 2. compute (rho*u, rho*v) with weno
   Real *UI_pp = new Real [Emax];
   Real *UI_mm = new Real [Emax];

// Reconstruct the vector of conservative variables at the upwind cell i+1/2 cellphase + and -
//neighboring relationship
//////////////////////////////////////////////
//                yBb
//           ----------
//           |        +|-
//      xBl  |        +|-  xBr
//           |        +|-
//           ----------
//                yBf
//////////////////////////////////////////////




     for(int m=0;m<4;m++)
     {
      UI_pp[m]=(*CurrentInterpolation_P)(&UI_average[m][stencil_P], dx);// UI+_(i+1/2)
      UI_mm[m]=(*CurrentInterpolation_M)(&UI_average[m][stencil_P], dx);// UI-_(i+1/2)
     }
     UI_pp[4]=0.0;
     UI_mm[4]=0.0;

     Real * F_temp = new Real [Emax];
   for(int a=0;a<Emax;a++)
       F_temp[a]=0.0;

   Roe_Flux_wc(UI_pp, UI_mm,  F_temp, 1,0,0);

     for(int m=0;m<Emax;m++)
       F_x_wall[m][i][j][k]=F_temp[m];

  for (int a=0; a<Emax; a++)
      delete UI_average[a] ;

  delete UI_pp;
  delete UI_mm;
  delete UI_average ;
  delete F_temp;
}
void CPUFluid::CharacteristicF_y_FVM( int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax])
{

   Real **UI_average;
    UI_average = new Real*[Emax];
    for ( int a = 0 ; a < Emax ; a++ )
        UI_average[a] = new Real[stencil_size] ;

  for(int b=0;b<4;b++)// copy all cell average values to UI_average which will later be needed to reconstruct the
  {
      for(int a=0;a<stencil_size;a++)
        {
          UI_average[b][a] = UI[b][i][j-stencil_P+a][k];// U[0][i][j-stencil_P+a];
        }
    }
  for(int a=0;a<stencil_size;a++)
    UI_average[4][a]=0.0;
// 1. compute the density at i+1/2 and i-1/2
// 2. compute (rho*u, rho*v) with weno
   Real *UI_pp = new Real [Emax];
   Real *UI_mm = new Real [Emax];

// Reconstruct the vector of conservative variables at the upwind cell i+1/2 cellphase + and -
//neighboring relationship
//////////////////////////////////////////////
//                yBb
//           ----------
//           |        +|-
//      xBl  |        +|-  xBr
//           |        +|-
//           ----------
//                yBf
//////////////////////////////////////////////


     for(int m=0;m<4;m++)
     {
      UI_pp[m]=(*CurrentInterpolation_P)(&UI_average[m][stencil_P], dy);// UI+_(i+1/2)
      UI_mm[m]=(*CurrentInterpolation_M)(&UI_average[m][stencil_P], dy);// UI-_(i+1/2)
     }
     UI_pp[4]=0.0;
     UI_mm[4]=0.0;

     Real * F_temp = new Real [Emax];
   for(int a=0;a<Emax;a++)
       F_temp[a]=0.0;


            Roe_Flux_wc(UI_pp, UI_mm,  F_temp, 0,1,0);

     for(int m=0;m<Emax;m++)
       F_y_wall[m][i][j][k]=F_temp[m];

  for (int a=0; a<Emax; a++)
      delete UI_average[a] ;

  delete UI_pp;
  delete UI_mm;
  delete UI_average ;
  delete F_temp;
}
void CPUFluid::CharacteristicF_z_FVM( int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax])
{

   Real **UI_average;
    UI_average = new Real*[Emax];
    for ( int a = 0 ; a < Emax ; a++ )
        UI_average[a] = new Real[stencil_size] ;

  for(int b=0;b<4;b++)// copy all cell average values to UI_average which will later be needed to reconstruct the
  {
      for(int a=0;a<stencil_size;a++)
       {
         UI_average[b][a] = UI[b][i][j][k-stencil_P+a];// U[0][i][j-stencil_P+a][k];
       }
  }
  for(int a=0;a<stencil_size;a++)
    UI_average[4][a]=0.0;
// 1. compute the density at i+1/2 and i-1/2
// 2. compute (rho*u, rho*v) with weno
   Real *UI_pp = new Real [Emax];
   Real *UI_mm = new Real [Emax];

// Reconstruct the vector of conservative variables at the upwind cell i+1/2 cellphase + and -
//neighboring relationship
//////////////////////////////////////////////
//                yBb
//           ----------
//           |        +|-
//      xBl  |        +|-  xBr
//           |        +|-
//           ----------
//                yBf
//////////////////////////////////////////////



     for(int m=0;m<4;m++)
     {
      UI_pp[m]=(*CurrentInterpolation_P)(&UI_average[m][stencil_P], dz);// UI+_(i+1/2)
      UI_mm[m]=(*CurrentInterpolation_M)(&UI_average[m][stencil_P], dz);// UI-_(i+1/2)
     }

         UI_pp[4]=0.0;
         UI_mm[4]=0.0;

     Real * F_temp = new Real [Emax];
   for(int a=0;a<Emax;a++)
       F_temp[a]=0.0;

            Roe_Flux_wc(UI_pp, UI_mm,  F_temp, 0,0,1);

     for(int m=0;m<Emax;m++)
       F_z_wall[m][i][j][k]=F_temp[m];

  for (int a=0; a<Emax; a++)
      delete UI_average[a] ;

  delete UI_pp;
  delete UI_mm;
  delete UI_average ;
  delete F_temp;
}


//--------------------------------------------------------------------------------
// Roe-Pike Riemann solver only for artificial compressibility method
//--------------------------------------------------------------------------------
void CPUFluid::Roe_Flux_wc(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx,int ny, int nz)
{
  Real t1x,t1y,t1z;
  Real t2x,t2y,t2z;

  Real *U_prim_L= new Real[Emax];
  Real *U_prim_R= new Real[Emax];
  Real *alpha= new Real[Emax];
  Real *eigen= new Real[Emax];
  Real *d_eigen= new Real[Emax];
  Real **K;
    K = new Real*[Emax];
    for ( int a = 0 ; a < 4 ; a++ ) K[a] = new Real[Emax] ;


  Real rho_L,u_L,v_L, w_L, vnL,vt1L,vt2L,p_L,rho_L_1,  rho_R,rho_R_1,u_R,v_R,w_R,vnR,vt1R,vt2R,p_R;
  Real rho_LR_1,rho_roe,u_roe,v_roe, w_roe, vn,vt1,vt2,d_rho,d_p,dv_n ,dv_t1,dv_t2;

//Tangent vector
  t1x = -ny+nz;
  t1y =  nx;
  t1z =  0.0;

// The other one is chosen as a vector orthogonal to both n and l
// defined by (t2x,t2y,t2z) = n x t1 / |n x t1|

// nx=1 -> t1y=1,t2z=1
// ny=1 -> t1x=-1,t2z=1
// nz=1 -> t1x=-1,t2y=-1
  t2x = ny*t1z - nz*t1y;
  t2y = nz*t1x - nx*t1z;
  t2z = nx*t1y - ny*t1x;

  Real abs_n_cross_t1 = sqrt(t2x*t2x + t2y*t2y + t2z*t2z);
  abs_n_cross_t1=1.0/abs_n_cross_t1;
  t2x = t2x* abs_n_cross_t1;
  t2y = t2y* abs_n_cross_t1;
  t2z = t2z* abs_n_cross_t1;

//     t1x = -ny-nz;
//   t1y =  nx;
//   t1z =  0.0;
//
// // The other one is chosen as a vector orthogonal to both n and l
// // defined by (t2x,t2y,t2z) = n x t1 / |n x t1|
//
// // nx=1 -> t1y=1,t2z=1
// // ny=1 -> t1x=-1,t2z=1
// // nz=1 -> t1x=-1,t2y=-1
//   t2x = ny*t1z - nz*t1y;
//   t2y = nz*t1x - nx*t1z;
//   t2z = nx*t1y - ny*t1x;
//
//   Real abs_n_cross_t1 = sqrt(t2x*t2x + t2y*t2y + t2z*t2z);
//   abs_n_cross_t1=1.0/abs_n_cross_t1;
//   t2x = t2x* abs_n_cross_t1;
//   t2y = t2y* abs_n_cross_t1;
//   t2z = t2z* abs_n_cross_t1;


//Primitive and other variables.
//Left state
  rho_L = UI_L[0];
  rho_L_1= 1.0/rho_L;
  u_L = UI_L[1]*rho_L_1;
  v_L= UI_L[2]*rho_L_1;
  w_L= UI_L[3]*rho_L_1;
  vnL = u_L*nx+v_L*ny+ w_L*nz ;
  vt1L = u_L*t1x+v_L*t1y+w_L*t1z;// formerly vt. now we have two tangential velocities in 3d
  vt2L = u_L*t2x + v_L*t2y + w_L*t2z;
  p_L = ass2*rho_L;

  //Right state
  rho_R = UI_R[0];
  rho_R_1= 1.0/rho_R;
  u_R = UI_R[1]*rho_R_1;
  v_R= UI_R[2]*rho_R_1;
  w_R= UI_R[3]*rho_R_1;
  vnR = u_R*nx+v_R*ny+ w_R*nz;
  vt1R = u_R*t1x + v_R*t1y + w_R*t1z;// formerly vt. now we have two tangential velocities in 3d
  vt2R = u_R*t2x + v_R*t2y + w_R*t2z;
  p_R = ass2*rho_R;


  // Roe Averages
  // see torro page 361
  rho_roe = sqrt(rho_L*rho_R);
  rho_LR_1 = 1.0/(sqrt(rho_L)+sqrt(rho_R));
  u_roe = (sqrt(rho_L)*u_L +sqrt(rho_R)*u_R)*rho_LR_1;
  v_roe = (sqrt(rho_L)*v_L + sqrt(rho_R)*v_R)*rho_LR_1;
  w_roe = (sqrt(rho_L)*w_L + sqrt(rho_R)*w_R)*rho_LR_1;
  vn = u_roe*nx + v_roe*ny + w_roe*nz;
  vt1 = u_roe*t1x + v_roe*t1y + w_roe*t1z;
  vt2 = u_roe*t2x + v_roe*t2y + w_roe*t2z;


    //wave speeds
  eigen[0]= fabs(vn - ass);
  eigen[1]= fabs(vn);
  eigen[2]= fabs(vn);
  eigen[3]= fabs(vn);
  eigen[4]= fabs(vn + ass);


  //wave strengths

  d_rho = rho_R - rho_L;
  d_p =   p_R - p_L;
  dv_n =  vnR - vnL;
  dv_t1 =  vt1R - vt1L;
  dv_t2 =  vt2R - vt2L;

  alpha[0] = (d_p - rho_roe*ass*dv_n)/(2.0*ass2);
  alpha[1] =  0.0;//d_rho - d_p/(ass2);
  alpha[2] = rho_roe*dv_t1;
  alpha[3] = rho_roe*dv_t2;
  alpha[4] = (d_p +  rho_roe*ass*dv_n )/(2.0*ass2);
  // Right Eigenvector

  K[0][0]=1.0;
  K[1][0]=u_roe - ass*nx;
  K[2][0]=v_roe - ass*ny;
  K[3][0]=w_roe - ass*nz;

  K[0][1]=1.0;
  K[1][1]=u_roe;
  K[2][1]=v_roe;
  K[3][1]=w_roe;

  K[0][2]=0.0;
  K[1][2]=t1x;
  K[2][2]=t1y;
  K[3][2]=t1z;

  K[0][3]=0.0;
  K[1][3]=t2x;
  K[2][3]=t2y;
  K[3][3]=t2z;


  K[0][4]=1.0;
  K[1][4]=u_roe + ass*nx;
  K[2][4]=v_roe + ass*ny;
  K[3][4]=w_roe + ass*nz;
  //Dissipation Term

  Real *diss = new Real [Emax];
  Real *FL = new Real [Emax];
  Real *FR = new Real [Emax];


  for(int a=0;a<Emax;a++)
    diss[a]=0.0;

  for(int a=0;a<4;a++)
    for(int b=0;b<Emax;b++)
      diss[a] = diss[a] + eigen[b]*alpha[b]*K[a][b];

    FL[0] = rho_L*vnL;
    FL[1] = rho_L*vnL *u_L + p_L*nx;
    FL[2] = rho_L*vnL *v_L + p_L*ny;
    FL[3] = rho_L*vnL *w_L + p_L*nz;
    FL[4] = 0.0;

    FR[0] = rho_R*vnR;
    FR[1] = rho_R*vnR *u_R + p_R*nx;
    FR[2] = rho_R*vnR *v_R + p_R*ny;
    FR[3] = rho_R*vnR *w_R + p_R*nz;
    FR[4] = 0.0;

    for(int a=0;a<Emax;a++){
      *(Flux+a)=0.5*(FL[a]+FR[a]-diss[a]);
    }

  for(int a=0; a<4; a++) delete K[a] ;
  delete U_prim_L;
  delete U_prim_R;
  delete alpha;
  delete eigen;
  delete d_eigen;
  delete diss;
  delete FL;
  delete FR;
  delete K;
}
