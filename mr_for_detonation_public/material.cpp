//-------------------------------------------------------------------------------------------------
//									Function in class Material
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

using namespace std;

//------------------------------------------------------------------------------------------------
// material
//------------------------------------------------------------------------------------------------
void Material::initialize(Initialization *Ini, int n)
{
	if(n==0){
		strcpy(Fluid_name, name_1);//give a name to the fluid
		//type of material, 0: gamma gas, 1: water, 2: stiff gas
		Mtrl_kind=	material_1_kind;
		//fluid indicator and EOS Parameters
		Rgn_ind	=	material_props_1[0];
		//gamma, A, B, rho0, mu_0, R_0, lambda_0
		gamma	=	material_props_1[1];
		A	=	material_props_1[2];
		B	=	material_props_1[3];
		rho0	=	material_props_1[4];		
		R_0	=	material_props_1[5];
		lambda_0=	material_props_1[6];
		ass2	=	material_props_1[7]*material_props_1[7];
		//for Reactant, the gamma denotes gamma_r
		//for Products, the gammap denotes gamma
		gammap  = material_props_1[8];
		

		mu_0	=	viscousity_1[0];
		mu_1	=	viscousity_1[1];
		Di	=	PS_diffusivity;
		tension	=	surface_tension_coeff;
	}
	if(n==1){
		#if NUM_OF_PHASES==2
		strcpy(Fluid_name, name_2);//give a name to the fluid
		Mtrl_kind = material_2_kind;
		//fluid indicator and EOS Parameters
		Rgn_ind	=	material_props_2[0];
		//gamma, A, B, rho0, mu_0, R_0, lambda_0
		gamma	=	material_props_2[1];
		A	=	material_props_2[2];
		B	=	material_props_2[3];
		rho0	=	material_props_2[4];	
		R_0	=	material_props_2[5];
		lambda_0=	material_props_2[6];
		ass2	=	material_props_2[7]*material_props_2[7];
		//for Reactant, the gamma denotes gamma_r
		//for Products, the gammap denotes gamma
		gammap  = material_props_2[8];

		mu_0	=	viscousity_2[0];
		mu_1	=	viscousity_2[1];
		Di	=	PS_diffusivity;
		tension	=	surface_tension_coeff;
		#endif
	}

	//fluid properties
	if(Mtrl_kind == 0) {
		cout<<"\n\nThere is a gamma gas fluid ----"<<Fluid_name<<"---- .\n";
		cout<<"Gamma = "<<gamma<<" .\n";
	}
	if(Mtrl_kind == 1) {
		cout<<"\n\nThere is a water like fluid ----"<<Fluid_name<<"---- .\n";
		cout<<"Gamma, A, B, rho0 = "<<gamma<<", "<<A<<", "<<B<<", "<<rho0<<".\n";
	}
	if(Mtrl_kind == 2) {
		cout<<"\n\nThere is a stiff gas fluid ----"<<Fluid_name<<"---- .\n";
		cout<<"Gamma, A, B, rho0 = "<<gamma<<", "<<A<<", "<<B<<","<<rho0<<".\n";
	}
	if(Mtrl_kind == 3) {
		cout<<"\n\nThere is a weakly compressible fluid ----"<<Fluid_name<<"---- .\n";
		cout<<"Artificial speed of sound = "<<sqrt(ass2)<<".\n";
	}

	//inner or outside fluid
	if(Rgn_ind < -0.5) cout<<"This fluid is inside the interface. \n";
	if(Rgn_ind > 0.5)  cout<<"This fluid is outside the interface. \n";

	//dimensionless
	//EOS parameters
	B		= Ini->refstate.non_dms_p(B);
	A		= Ini->refstate.non_dms_p(A);
	rho0	= Ini->refstate.non_dms_rho(rho0);
}
