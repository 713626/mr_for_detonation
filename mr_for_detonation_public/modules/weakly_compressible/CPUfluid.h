//-------------------------------------------------------------------------------------------------
//								CPUFluid for weakly compressible flows by Felix
//-------------------------------------------------------------------------------------------------
#ifndef CPUFLUID_H
#define CPUFLUID_H

#include "glbcls.h"
typedef void (CPUFluid::*Characteristic_FP)(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);
class CPUFluid{

	int FLAG;
	Real phi[Xmax][Ymax][Zmax];

	BConditions BCs[6];		//boundary condition indicators
	Real dx, dy, dz, dt;	//spatial step

	int interpolation_method, flux_method;	//flux method: 1 global Lax-Friedrischs, 2 local Lax-Friedrischs, 3 Roe
	int stencil_P, stencil_size;			//stencil span used for weno interpolation
	Real Roe_type, LLF_type, GLF_type;		//artificial_viscosity types
	// which solver (HHL, pseudo Roe, Roe-Pike ...), and variant of it(e.g. solver specific possibilities (e.g. wave speed estimates)
	int solver_type, solver_variant;

	//Cell average variables and states
	Real U[Emax][Xmax][Ymax][Zmax], rho[Xmax][Ymax][Zmax], p[Xmax][Ymax][Zmax];
	Real u[Xmax][Ymax][Zmax], v[Xmax][Ymax][Zmax], w[Xmax][Ymax][Zmax];
	Real LU[Emax][Xmax][Ymax][Zmax];
	Real c[Xmax][Ymax][Zmax], H[Xmax][Ymax][Zmax];		//sound and  speed enthalpy

	//Fluxes calculated on cell averages
	Real F_x[Emax][Xmax][Ymax][Zmax], F_y[Emax][Xmax][Ymax][Zmax], F_z[Emax][Xmax][Ymax][Zmax];
	//Fluxes on the cell wall
	Real F_x_wall[Emax][Xmax][Ymax][Zmax], F_y_wall[Emax][Xmax][Ymax][Zmax], F_z_wall[Emax][Xmax][Ymax][Zmax];
	Real Fd_x_wall[Emax][Xmax][Ymax][Zmax], Fd_y_wall[Emax][Xmax][Ymax][Zmax], Fd_z_wall[Emax][Xmax][Ymax][Zmax];//diffusive or viscous fluxes.

	Fluidnode *fluidnode;			//point to fluidnode
	p_Cell (*fcells)[Ymax][Zmax];	//point to Matrix in fluidnode

	Real gamma, A, B, rho0, _Gamma; //EOS Parameters
	int Mtrl_kind;			//material marker; 0: gas, 1: water, 2:stiff gas
	Real mu_0, R_0, lambda_0;	//dynamic viscosity, gas constant and heat conductivity
	Real ass, ass2, Di;
	//Fluxes calculated on cell averages
	Real F_x[Emax][Xmax][Ymax][Zmax], F_y[Emax][Xmax][Ymax][Zmax], F_z[Emax][Xmax][Ymax][Zmax];
	//Fluxes on the cell wall
	Real F_x_wall[Emax][Xmax][Ymax][Zmax], F_y_wall[Emax][Xmax][Ymax][Zmax], F_z_wall[Emax][Xmax][Ymax][Zmax];

	Real eigen_block[18];	//eigenvalues for global Lax Friedrischs types
	Real eigen_local[Emax][Xmax][Ymax][Zmax]; //eigenvalues for local Lax Friedrischs types
	bool useReactiveFlux3D;
	bool gudnovFluxComputedX_;
	bool gudnovFluxComputedY_;
	bool gudnovFluxComputedZ_;

	Fluidnode *fluidnode;			//point to fluidnode
	p_Cell (*fcells)[Ymax][Zmax];	//point to Matrix in fluidnode

	Real gamma, A, B, rho0, gammap; //EOS Parameters
	int Mtrl_kind;			//material marker; 0: gas, 1: water, 2:stiff gas
	Real R_0, lambda_0;		//dynamic viscosity, gas constant and heat conductivity
	Real ass, ass2, Di, Rindex;


	//function pointers
	Interpolation_FP CurrentInterpolation_P, CurrentInterpolation_M;
	//function pointers
	Interpolation_FP CurrentInterpolation_P, CurrentInterpolation_M;
	Characteristic_FP CurrentCharacteristicF_x, CurrentCharacteristicF_y, CurrentCharacteristicF_z;

	void GetFxyz(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]); //get cell center fluxes
	void Renew_FG(Node* node);			//Update Flux for all cells

	//-------------------------------------------------------------------------------------------------
	// initialize variables from a fluidnode
	//-------------------------------------------------------------------------------------------------
	void CharacteristicF_x_FVM(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);
	void CharacteristicF_y_FVM(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);
	void CharacteristicF_z_FVM(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);

	void Eno_LU(Real UI[Emax][Xmax][Ymax][Zmax], Node *node);	//Get LU with weno scheme

	void GetLocalEigen(Real AA, Real BB, Real CC, Node* node);	//get local maximum eigenvalues

	//get Roe average
	void RoeAverage_x(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_x_znd(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_x_G(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_y_G(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_x_znd_1d(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_y_znd(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_y(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	void RoeAverage_z(int i, int j, int k, Real eigen_l[Emax][Emax], Real eigen_r[Emax][Emax], Real eigen_value[Emax]);
	//Obtain flux from cell wall
	void CharacteristicF_x(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);
	void CharacteristicF_y(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);
	void CharacteristicF_z(int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax]);

	int  HLLCF(Real U_l[Emax], Real U_r[Emax], Real AA, Real BB, Real F_HLLC[Emax]);
	int  HLLCG(Real U_l[Emax], Real U_r[Emax], Real AA, Real BB, Real G_HLLC[Emax]);
	void GetFlux(Real UI[Emax], Real p, Real u, Real v, Real AA, Real BB, Real FI[Emax]);
	void GetStates(Real UI[Emax], Real &rho, Real &rho1, Real &u, Real &v, 
				   Real &p, Real &c, Real &e, Real &lambda);
	int  HLLCF(Real U_l[Emax], Real U_r[Emax], Real AA, Real BB, Real CC, Real F_HLLC[Emax]);
	int  HLLCG(Real U_l[Emax], Real U_r[Emax], Real AA, Real BB, Real CC, Real G_HLLC[Emax]);
	int  HLLCH(Real U_l[Emax], Real U_r[Emax], Real AA, Real BB, Real CC, Real H_HLLC[Emax]);
	void GetFlux(Real UI[Emax], Real p, Real u, Real v, Real w, Real AA, Real BB, Real CC, Real FI[Emax]);
	void GetStates(Real UI[Emax], Real &rho, Real &rho1, Real &u, Real &v, Real &w,
				   Real &p, Real &c, Real &e, Real &lambda);

	enum class FluxDirection { X, Y, Z };
	void ReconstructWenoStates(FluxDirection dir, int i, int j, int k,
			   Real UI[Emax][Xmax][Ymax][Zmax], Real U_l[Emax], Real U_r[Emax]) const;
	void SolveHllcFlux(FluxDirection dir, Real U_l[Emax], Real U_r[Emax], Real flux[Emax]);
	void ComputeWenoHllcFlux(FluxDirection dir, int i, int j, int k,
			   Real UI[Emax][Xmax][Ymax][Zmax], Real flux[Emax]);
	void ComputeGudnovFlux(FluxDirection dir, int i, int j, int k,
		   Real UI[Emax][Xmax][Ymax][Zmax], Real flux[Emax]);
	void ComputeReactiveFlux3D(Real UI[Emax][Xmax][Ymax][Zmax], Node *node);


//	void compute_FG( int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax], int direction);
//	void compute_FG_central_rho( int i, int j, int k, Real UI[Emax][Xmax][Ymax][Zmax], int direction);
	void Roe_dFlux_comp(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);
//	void Roe_Flux_comp_primitive(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx,int ny, int nz);// primitive input vector variables
	void Roe_Flux_wc(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);// conservative input vector variables
//	void Roe_Flux_wc_primitive(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx,int ny, int nz);// primitive input vector variables
	// Roe Flux for simulation with passive Scalar
//	void Roe_Flux_wc_PS(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);// conservative input vector variables
//	void Roe_Flux_wc_primitive_PS(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx,int ny, int nz);// primitive input vector variables
//	void Roe_Flux_simple(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);
//	void Roe_Flux_simple_primitive(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);
//	void HLL_Flux(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);// L is pp R is mm
//	void Rusanov_Flux(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);// L is pp R is mm
//	void LaxFriedrichs_Flux(Real UI_L[Emax], Real UI_R[Emax],  Real *Flux, int nx, int ny, int nz);// L is pp R is mm
//	void wave_speeds(Real *UI_L, Real *UI_R, Real &Sl, Real &Sr, int nx, int ny, int nz);



public:

	CPUFluid(Initialization &Ini);				//CPUFluid constructor
	void initial(Node *node, Fluidnode *fnode);	//initialize variables from a fluidnode
	void Step_rk2(Node *node);					//time integral with 2nd Runge-Kutta
	Real U[Emax][Xmax][Ymax][Zmax], rho[Xmax][Ymax][Zmax], p[Xmax][Ymax][Zmax];
	Real u[Xmax][Ymax][Zmax], v[Xmax][Ymax][Zmax], w[Xmax][Ymax][Zmax], c[Xmax][Ymax][Zmax], H[Xmax][Ymax][Zmax];//sound and  speed enthalpy, 
	Real lambda[Xmax][Ymax][Zmax];
};

#endif
