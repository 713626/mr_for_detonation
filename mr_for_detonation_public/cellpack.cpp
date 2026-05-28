//-------------------------------------------------------------------------------------------------
//									Function in class Cellpack
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string.h>
#include <cmath>
#include "glbcls.h"
#include "glbfunc.h"
#include "parallelfunc.h"

using namespace std;
//-------------------------------------------------------------------------------------------------
// set material
//-------------------------------------------------------------------------------------------------
void Cellpack::set_material(Initialization &Ini)
{
	if(type == 1){
		if(Ini.fluid_material[0].Rgn_ind<-0.5)
			material = &(Ini.fluid_material[0]);
		else if(Ini.fluid_material[1].Rgn_ind<-0.5)
			material = &(Ini.fluid_material[1]);
		else{
			cout<<"Rgn_ind error!\n";
			exit(0);
		}
	}
	else	//if(type == 0)
	{
		if(Ini.fluid_material[0].Rgn_ind> 0.5)
			material = &(Ini.fluid_material[0]);
		else if(Ini.fluid_material[1].Rgn_ind> 0.5)
			material = &(Ini.fluid_material[1]);
		else{
			cout<<"Rgn_ind error!\n";
			exit(0);
		}
	}
}
//-------------------------------------------------------------------------------------------------
//	initialize fluid values with initial conditions
//-------------------------------------------------------------------------------------------------
void Cellpack::Cpack_to_INI_FLOW(Initialization &Ini, INI_FLOW &Ini_flow, int level, int iCp, int jCp, int kCp) // current i, j and k at level. i ranges from 0 to
{// iCp: index of Cp (x direction), jCp: index of Cellpack in y direction, kCp: Index of Cellpack in z-direction.

    Real multi = 1.0/powern(2.0, level);
    Real dx = Ini.dx*multi;
    Real dy = Ini.dy*multi;
    Real dz = Ini.dz*multi;
    for(int i=0; i<XsizeCp; i++)
    {
        Real offset_x = iCp*XsizeCp - Bwidth_X+0.5;
        Real x = (i+offset_x)*dx;
        int igrid=0;//=Ini_flow.Ini_GRD->get_index(0,x);
        for(int j=0; j<YsizeCp; j++)
        {
            Real offset_y = jCp*YsizeCp - Bwidth_Y+0.5;
            Real y = (j+offset_y)*dy;
            int jgrid=0; //=Ini_flow.Ini_GRD->get_index(1,y);
            for(int k=0; k<ZsizeCp; k++){
                Real offset_z = kCp*ZsizeCp - Bwidth_Z+0.5;
                Real z = (k+offset_z)*dz;
                int kgrid=0; //=Ini_flow.Ini_GRD->get_index(2,z);
                Ini_flow.ini_rho[igrid][jgrid][kgrid]=cells[i][j][k].rho;
                Ini_flow.ini_p[igrid][jgrid][kgrid]=cells[i][j][k].p;
                Ini_flow.ini_u[igrid][jgrid][kgrid]=cells[i][j][k].u;
                Ini_flow.ini_v[igrid][jgrid][kgrid]=cells[i][j][k].v;
                Ini_flow.ini_w[igrid][jgrid][kgrid]=cells[i][j][k].w;
            }
        }
    }
}

void Cellpack::initialize(Initialization &Ini, int level, int iCp, int jCp, int kCp)
{
	set_material(Ini);

	int Mtrl_kind	= material->Mtrl_kind;
	Real gamma	= material->gamma;
	Real A		= material->A;
	Real B		= material->B;
	Real rho0	= material->rho0;
	Real ass2	= material->ass2;
	Real gammap = material->gammap;

	Real multi = 1.0/powern(2.0, level);
	Real dx = Ini.dx*multi;
	Real dy = Ini.dy*multi;
	Real dz = Ini.dz*multi;

	Real offset_x= DIM_X==1 ? iCp*XsizeCp - Bwidth_X+0.5 : 0.0;
	Real offset_y= DIM_Y==1 ? jCp*YsizeCp - Bwidth_Y+0.5 : 0.0;
	Real offset_z= DIM_Z==1 ? kCp*ZsizeCp - Bwidth_Z+0.5 : 0.0;

	//give initial value for the states
	Real x,y,z;
	Real UI[Emax];
	if (material->Rgn_ind>0.5)
	{
		for(int i=0; i<XsizeCp; i++){
			x = (i+offset_x)*dx;
			for(int j=0; j<YsizeCp; j++){
				y = (j+offset_y)*dy;
				for(int k=0; k<ZsizeCp; k++){
					z = (k+offset_z)*dz;
					Ini.fU_p(UI,x,y,z);

					cells[i][j][k].rho	  = UI[DEN];
					cells[i][j][k].u	  = UI[VX] + U_frame[0];
					cells[i][j][k].v	  = UI[VY] + U_frame[1];
					cells[i][j][k].w	  = UI[VZ] + U_frame[2];
					cells[i][j][k].p	  = UI[PRESSURE];
					cells[i][j][k].lambda = UI[5];
					
				}
			}
		}
	} 
	else
	{
		for(int i=0; i<XsizeCp; i++){
			x = (i+offset_x)*dx;
			for(int j=0; j<YsizeCp; j++){
				y = (j+offset_y)*dy;
				for(int k=0; k<ZsizeCp; k++){
					z = (k+offset_z)*dz;
					Ini.fU_m(UI,x,y,z);

					cells[i][j][k].rho	  = UI[DEN];
					cells[i][j][k].u	  = UI[VX] + U_frame[0];
					cells[i][j][k].v	  = UI[VY] + U_frame[1];
					cells[i][j][k].w	  = UI[VZ] + U_frame[2];
					cells[i][j][k].p	  = UI[PRESSURE];
					cells[i][j][k].lambda = UI[5];
				}
			}
		}
	}

	//initialize conservatives for different fluid types
	for(int i=0; i<XsizeCp; i++)
		for(int j=0; j<YsizeCp; j++)
			for(int k=0; k<ZsizeCp; k++){
				cells[i][j][k].CalculateU(Mtrl_kind, gamma, A, B, rho0, ass2, gammap);
				// cout<<"cell U[0] = "<<cells[i][j][k].U[0]<<endl;
				// cout<<"cell U[1] = "<<cells[i][j][k].U[1]<<endl;
				// cout<<"cell U[2] = "<<cells[i][j][k].U[2]<<endl;
				// cout<<"cell U[3] = "<<cells[i][j][k].U[3]<<endl;
				// cout<<"cell U[4] = "<<cells[i][j][k].U[4]<<endl;
				cells[i][j][k].GetOtherStates(Mtrl_kind, gamma, A, B, rho0, ass2, gammap);
				cells[i][j][k].initialize();
			}
}

//-------------------------------------------------------------------------------------------------
// Update state values
//-------------------------------------------------------------------------------------------------
void Cellpack::update_state()
{
	if(type==0 || type==1)
	{
	    int Mtrl_kind = material->Mtrl_kind;
	    Real gamma	  = material->gamma;
	    Real A	  = material->A;
	    Real B	  = material->B;
	    Real rho0	  = material->rho0;
	    Real ass2	  = material->ass2;
		Real gammap   = material->gammap;

	    for(int i=0; i<XsizeCp; i++)
			for(int j=0; j<YsizeCp; j++)
				for(int k=0; k<ZsizeCp; k++){
					cells[i][j][k].GetStates(Mtrl_kind, gamma, A, B, rho0, ass2, gammap);
		// 			if (cells[i][j][k].p > 1e6 || cells[i][j][k].p < 0) {
        //     cout<<"CORRUPTION IN update_state BEFORE GetStates at ("<<i<<","<<j<<","<<k<<"): p="<<cells[i][j][k].p<<endl;
        //     exit(1);
        //   }
				}
	}
}
