//-------------------------------------------------------------------------------------------------
//									Function in class LScell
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
//-------------------------------------------------------------------------------------------------
// initialize
//-------------------------------------------------------------------------------------------------
LScell::LScell()
{
	//default values
	u = 0.0; v = 0.0; w = 0.0;
	delta = 0.0;
	LU = 0.0;
	tag_unresolved = -1;
	tag_interface = 0;
	tag_interface_old = 0;
	tag_bnd_xt = 0;
	tag_bnd_hlf = 0;
	tag_bnd_reinitial = 0;
	for(int n=0; n<Emax; n++) {
		exchange[n][0] = 0.0;
		exchange[n][1] = 0.0;
		ave_source[n] = 0.0;
		exchange_viscous[n] = 0.0;
	}
}
//-------------------------------------------------------------------------------------------------
// initialize apertures and volume fraction by level set roughly
//-------------------------------------------------------------------------------------------------
void LScell::initialize(Real phii)
{
	phi = phii;
	phi_1 = phii; //intermediate values

	if(phii > 0.0)
	{
		x_swth = 1.0;
		y_swth = 1.0;
		z_swth = 1.0;
		H = 1.0;
		old_H = 1.0;
	}
	else
	{
		x_swth = 0.0;
		y_swth = 0.0;
		z_swth = 0.0;
		H = 0.0;
		old_H = 0.0;
	}
	delta = 0.0;

	resettags();
}
//-------------------------------------------------------------------------------------------------
// reset all tags
//-------------------------------------------------------------------------------------------------
void LScell::resettags()
{
	tag_unresolved = -1;
	tag_interface = 0;
	tag_interface_old = 0;
	tag_bnd_xt = 0;
	tag_bnd_hlf = 0;
	tag_bnd_reinitial = 0;
}
//-------------------------------------------------------------------------------------------------
// reset narrow band tags
//-------------------------------------------------------------------------------------------------
void LScell::resettags1()
{
	tag_interface = 0;
	tag_bnd_xt = 0;
	tag_bnd_hlf = 0;
	tag_bnd_reinitial = 0;
}
//-------------------------------------------------------------------------------------------------
// reset unresolved tags
//-------------------------------------------------------------------------------------------------
void LScell::reset_tags_unresolved()
{
	tag_unresolved = -1;
}
//-------------------------------------------------------------------------------------------------
// cut off level set
//-------------------------------------------------------------------------------------------------
void LScell::cutoff(Real cutoff)
{
	if( Weight != 0)
		phi = sgn(phi_1) * LU ;
	else {
		if(phi - cutoff > 0.0)
		{
			phi = cutoff;
		}
		else if(phi + cutoff < 0.0)
		{
			phi = -cutoff;
		}
		else ;
	}

}
//-------------------------------------------------------------------------------------------------
//	Revamp
// calculate apertures, volume fraction
//-------------------------------------------------------------------------------------------------
void LScell::rvamp(Real var[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z], Real dx, Real dy, Real dz, Real dl)
{
	#if (DIM_Y+DIM_Z+DIM_X==3)
	int marker;
	Real face[3][3];
	//x direction
	for(int r=0; r<3; r++)
		for(int s=0; s<3; s++){
			face[r][s] = var[2][r][s];
		}
	marker =  mark_face(face);
	if(marker == -1){					
		x_swth = get_area(face);
		//x_swth = get_area(face,0,1.0,dx,marker);
	}
	else if(marker == 1){
		x_swth = 1.0;
	}
	else{
		x_swth = 0.0;
	}

	//y direction
	for(int r=0; r<3; r++)
		for(int s=0; s<3; s++){
			face[r][s] = var[r][2][s];
		}
	marker =  mark_face(face);
	if(marker == -1){					
		y_swth = get_area(face);
		//y_swth = get_area(face,0,1.0,dx,marker);
	}
	else if(marker == 1){
		y_swth = 1.0;
	}
	else{
		y_swth = 0.0;
	}

	//z direction
	for(int r=0; r<3; r++)
		for(int s=0; s<3; s++){
			face[r][s] = var[r][s][2];
		}
	marker =  mark_face(face);
	if(marker == -1){					
		z_swth = get_area(face);
		//z_swth = get_area(face,0,1.0,dx,marker);
	}
	else if(marker == 1){
		z_swth = 1.0;
	}
	else{
		z_swth = 0.0;
	}

	//volume fraction
	marker =  mark_volume(var);

	tag_interface = 0;
	if(marker == -1){					
		//record interface node
		tag_interface = 1;		
		H = get_volume(var);
		//H = get_volume(var,0,1.0,dx,marker);
	}
	else if(marker == 1){
		H = 1.0;
	}
	else{
		H = 0.0;
	}

	//delta = get_delta(phi, dl);
	#endif

	#if (DIM_Y+DIM_Z+DIM_X==2)
	int marker;
	Real face[3][3];
	#if(DIM_X==0)
	for(int r=0; r<3; r++){
		for(int s=0; s<3; s++){
			face[r][s] = var[0][r][s];
		}
	}
	int v20 = face[2][0]>0.0 ? 1 : 0;
	int v21 = face[2][1]>0.0 ? 1 : 0;
	int v22 = face[2][2]>0.0 ? 1 : 0;
	//y direction
	y_swth = 0.5*( get_swth(face[2][0], face[2][1], v20, v21)
				+ get_swth(face[2][1], face[2][2], v21, v22) );
	//z direction
	v20 = face[0][2]>0.0 ? 1 : 0;
	v21 = face[1][2]>0.0 ? 1 : 0;
	z_swth = 0.5*( get_swth(face[0][2], face[1][2], v20, v21)
				+ get_swth(face[1][2], face[2][2], v21, v22) );
	#endif

	#if(DIM_Y==0)
	for(int r=0; r<3; r++){
		for(int s=0; s<3; s++){
			face[r][s] =  var[r][0][s];
		}
	}
	int v20 = face[2][0]>0.0 ? 1 : 0;
	int v21 = face[2][1]>0.0 ? 1 : 0;
	int v22 = face[2][2]>0.0 ? 1 : 0;
	//x direction
	x_swth = 0.5*( get_swth(face[2][0], face[2][1], v20, v21)
				+ get_swth(face[2][1], face[2][2], v21, v22) );
	//z direction
	v20 = face[0][2]>0.0 ? 1 : 0;
	v21 = face[1][2]>0.0 ? 1 : 0;
	z_swth = 0.5*( get_swth(face[0][2], face[1][2], v20, v21)
				+ get_swth(face[1][2], face[2][2], v21, v22) );
	#endif

	#if(DIM_Z==0)
	for(int r=0; r<3; r++){
		for(int s=0; s<3; s++){
			face[r][s] = var[r][s][0];
		}
	}
	int v20 = face[2][0]>0.0 ? 1 : 0;
	int v21 = face[2][1]>0.0 ? 1 : 0;
	int v22 = face[2][2]>0.0 ? 1 : 0;
	//x direction
	x_swth = 0.5*( get_swth(face[2][0], face[2][1], v20, v21)
				+ get_swth(face[2][1], face[2][2], v21, v22) );
	//y direction
	v20 = face[0][2]>0.0 ? 1 : 0;
	v21 = face[1][2]>0.0 ? 1 : 0;
	y_swth = 0.5*( get_swth(face[0][2], face[1][2], v20, v21)
				+ get_swth(face[1][2], face[2][2], v21, v22) );
	#endif

	//volume fraction
	marker =  mark_face(face);

	tag_interface = 0;
	if(marker == -1){					
		//record interface node
		tag_interface = 1;		
		H = get_area(face);
		//H = get_area(face,0,1.0,dx,marker);
	}
	else if(marker == 1){
		H = 1.0;
	}
	else{
		H = 0.0;
	}

	//delta = get_delta(phi, dl);
	#endif

	#if (DIM_Y+DIM_Z+DIM_X==1)
	tag_interface = 0;
	#if(DIM_X==1)

	int v20 = var[0][0][0]>0.0 ? 1 : 0;
	int v21 = var[1][0][0]>0.0 ? 1 : 0;
	int v22 = var[2][0][0]>0.0 ? 1 : 0;

	//x direction
	x_swth = v22==1 ? 1.0 : 0.0;

	H = 0.5*( get_swth(var[0][0][0], var[1][0][0], v20, v21)
			+ get_swth(var[1][0][0], var[2][0][0], v21, v22) );

	#endif

	#if(DIM_Y==1)
	int v20 = var[0][0][0]>0.0 ? 1 : 0;
	int v21 = var[0][1][0]>0.0 ? 1 : 0;
	int v22 = var[0][2][0]>0.0 ? 1 : 0;

	//y direction
	y_swth = v22==1 ? 1.0 : 0.0;

	H = 0.5*( get_swth(var[0][0][0], var[0][1][0], v20, v21)
		+ get_swth(var[0][1][0], var[0][2][0], v21, v22) );

	#endif

	#if(DIM_Z==1)
	int v20 = var[0][0][0]>0.0 ? 1 : 0;
	int v21 = var[0][0][1]>0.0 ? 1 : 0;
	int v22 = var[0][0][2]>0.0 ? 1 : 0;

	//z direction
	z_swth = v22==1 ? 1.0 : 0.0;

	H = 0.5*( get_swth(var[0][0][0], var[0][0][1], v20, v21)
		+ get_swth(var[0][0][1], var[0][0][2], v21, v22) );

	#endif

	v22 += v20+v21;
	tag_interface = (v22==3||v22==0)? 0 : 1;

	//delta = get_delta(phi, dl);
#endif
}
//-------------------------------------------------------------------------------------------------
//		Get volume H in a control volume with accurate method
//		pls refer the 25th international symposium on shock waves, India, July 2005
//-------------------------------------------------------------------------------------------------
Real LScell::get_H(double phi, double epsilon, double Nx, double Ny)
{
	double gamma, D, f, Ap;
	double inter1, inter2;

	epsilon = 0.5*epsilon;
	f = fabs(phi);
	inter1 = 1.0/(fabs(Nx) + 1.0e-30);
	inter2 = 1.0/(fabs(Ny) + 1.0e-30);
	D = epsilon*AMIN1(inter1, inter2);
	gamma = sqrt(D*D - epsilon*epsilon);
	inter1 = - gamma + epsilon - f*D/epsilon;
	inter2 = gamma + epsilon - f*D/epsilon;

	Ap = 2.0*epsilon*epsilon - 0.5*epsilon*inter2*inter2/gamma;
	if(inter1 >= 0.0) Ap = 2.0*D*f;
	if(inter2 <= 0.0) Ap = 2.0*epsilon*epsilon;
	
	if(phi >= 0.0) return 0.5 + 0.25*Ap/epsilon/epsilon;
	return 0.5 - 0.25*Ap/epsilon/epsilon;

}

//-------------------------------------------------------------------------------------------------
//	Get fraction of volume H with simple method
//-------------------------------------------------------------------------------------------------
Real LScell::get_H(Real phi, Real epsilon)
{
	if(phi >= epsilon) return 1.0;
	if(phi <= -epsilon) return 0.0;
	return 0.5*(1.0 + phi/epsilon);
}
Real LScell::get_H_simple(Real phi, Real epsilon)
{	
	Real pii = 3.1415926535;
	if(phi >= epsilon) return 1.0;
	if(phi <= -epsilon) return 0.0;
	return 0.5*(1.0 + phi/epsilon + sin(pii * phi / epsilon) / pii);
}
//-------------------------------------------------------------------------------------------------
//	Get apertures from level set on cell corners
//-------------------------------------------------------------------------------------------------
Real LScell::get_swth(Real phi1, Real phi2, int wh_bk1, int wb_bk2)
{
	Real swth;
	swth = ABS(phi1)/(ABS(phi1) + ABS(phi2) + 1.0e-15);
	if(wh_bk1 == wb_bk2) swth = 1.0;
	if(phi1 < 0.0) swth = 1.0 - swth;
	return swth;
}
//-------------------------------------------------------------------------------------------------
//	Get volume fraction of a 2D cell from level set on cell corners
//-------------------------------------------------------------------------------------------------
Real LScell::get_area(Real phii[3][3])
{
	Real piece = 0.25;
	Real area = 0.0;
	for(int i=0; i<2; i++)
		for(int j=0; j<2; j++)
		{
			Real sub_cor[2][2];
				for(int r=0; r<2; r++)
					for(int s=0; s<2; s++)
						sub_cor[r][s] = phii[i+r][j+s];
			area += get_face(0, piece, sub_cor);
		}
	area = AMIN1(area, (Real)1.0);
	return area;
}
//-------------------------------------------------------------------------------------------------
//	Get volume fraction of a 3D cell from level set on cell corners
//-------------------------------------------------------------------------------------------------
Real LScell::get_volume(Real phii[3][3][3])
{
	Real vof = 0.0;
	for(int i=0; i<2; i++)
		for(int j=0; j<2; j++)
			for(int k=0; k<2; k++)
			{
				Real sub_cor[2][2][2];
				for(int r=0; r<2; r++)
					for(int s=0; s<2; s++)
						for(int t=0; t<2; t++)
							sub_cor[r][s][t] = phii[i+r][j+s][k+t];
				vof += get_subvolume(0, 0.125, sub_cor);
			}
	vof = AMIN1(vof, (Real)1.0);
	return vof;
}
//-------------------------------------------------------------------------------------------------
// mark if this is a full face with a 9-point stencil
//-------------------------------------------------------------------------------------------------
int LScell::mark_face(Real cor[3][3])
{
	int flag = 0;
	for(int i=0; i<3; i++)
		for(int j=0; j<3; j++)
		{
			if(cor[i][j] > 0.0)
				flag += 1;
			else if(cor[i][j] < 0.0)
				flag -= 1;
			else;
		}

	if(flag == 9)
		return 1;	//full face
	else if( flag == -9)
		return 0;	//empty face
	else
		return -1;	//cut face
}
//-------------------------------------------------------------------------------------------------
//	mark if this is a full face with a 4-point stencil
//-------------------------------------------------------------------------------------------------
int LScell::check_face(Real cor[2][2])
{
	int flag = 0;
	for(int i=0; i<2; i++)
		for(int j=0; j<2; j++)
		{
			if(cor[i][j] > 0.0)
				flag += 1;
			else if(cor[i][j] < 0.0)
				flag -= 1;
			else;
		}

	if(flag == 4)
		return 1;
	else if( flag == -4)
		return 0;
	else
		return -1;
}
//-------------------------------------------------------------------------------------------------
//	mark if this is a full cell with a 27-point stencil
//-------------------------------------------------------------------------------------------------
int LScell::mark_volume(Real cor[3][3][3])
{
	int flag = 0;
	for(int i=0; i<3; i++)
		for(int j=0; j<3; j++)
			for(int k=0; k<3; k++)
			{
				if(cor[i][j][k] > 0.0)
					flag += 1;
				else if(cor[i][j][k] < 0.0)
					flag -= 1;
				else;
			}

	if(flag == 27)
		return 1;
	else if( flag == -27)
		return 0;
	else
		return -1;
}
//-------------------------------------------------------------------------------------------------
//	mark if this is a full cell with a 8-point stencil
//-------------------------------------------------------------------------------------------------
int LScell::check_volume(Real cor[2][2][2])
{
	int flag = 0;
	for(int i=0; i<2; i++)
		for(int j=0; j<2; j++)
			for(int k=0; k<2; k++)
			{
				if(cor[i][j][k] > 0.0)
					flag += 1;
				else if(cor[i][j][k] < 0.0)
					flag -= 1;
				else;
			}

	if(flag == 8)
		return 1;
	else if( flag == -8)
		return 0;
	else
		return -1;
}
//-------------------------------------------------------------------------------------------------
//	Get area of a sub-face with adaptive refinement
//-------------------------------------------------------------------------------------------------
Real LScell::get_face(int level_phi, Real multi, Real cor[2][2])
{
	int flag = check_face(cor);
	if (flag == 1)
		return multi;
	else if(flag == 0)
		return 0.0;
	else
	{
		Real vof = 0.0;
		if(level_phi<=5)
		{
			multi *=0.25;
			level_phi += 1;
			Real rf_cor[3][3];
			//step1
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					rf_cor[2*i][2*j] = cor[i][j];
			//step2
			for(int i=0; i<3; i=i+2)
				rf_cor[i][1] = 0.5*(rf_cor[i][0] + rf_cor[i][2]);
			//step3
			for(int j=0; j<3; j++)
				rf_cor[1][j] = 0.5*(rf_cor[0][j] + rf_cor[2][j]);

			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
				{
					Real sub_cor[2][2];
					for(int r=0; r<2; r++)
						for(int s=0; s<2; s++)
							sub_cor[r][s] = rf_cor[i+r][j+s];
					vof += get_face(level_phi, multi, sub_cor);
				}
		}
		else
		{
			Real center_value = 0.0;
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					center_value += cor[i][j];

			if(center_value>0.0)
				vof = 0.75*multi;
			else if(center_value==0.0)
				vof = 0.5*multi;
			else
				vof = 0.25*multi;
		}
		return vof;
	}
}
//-------------------------------------------------------------------------------------------------
//	Get volume of a sub-cell with adaptive refinement
//-------------------------------------------------------------------------------------------------
Real LScell::get_subvolume(int level_phi, Real multi, Real cor[2][2][2])
{
	int flag = check_volume(cor);
	if (flag == 1)
		return multi;
	else if(flag == 0)
		return 0.0;
	else
	{
		Real vof = 0.0;
		if(level_phi<=5)
		{
			multi *=0.125;
			level_phi += 1;
			Real rf_cor[3][3][3];
			//step1
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					for(int k=0; k<2; k++)
						rf_cor[2*i][2*j][2*k] = cor[i][j][k];
			//step2
			for(int i=0; i<3; i=i+2)
				for(int j=0; j<3; j=j+2)
					rf_cor[i][j][1] = 0.5*(rf_cor[i][j][0] + rf_cor[i][j][2]);
			//step3
			for(int k=0; k<3; k++)
				for(int i=0; i<3; i=i+2)
					rf_cor[i][1][k] = 0.5*(rf_cor[i][0][k] + rf_cor[i][2][k]);

			//step4
			for(int j=0; j<3; j++)
				for(int k=0; k<3; k++)
					rf_cor[1][j][k] = 0.5*(rf_cor[0][j][k] + rf_cor[2][j][k]);

			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					for(int k=0; k<2; k++)
					{
						Real sub_cor[2][2][2];
						for(int r=0; r<2; r++)
							for(int s=0; s<2; s++)
								for(int t=0; t<2; t++)
									sub_cor[r][s][t] = rf_cor[i+r][j+s][k+t];
						vof += get_subvolume(level_phi, multi, sub_cor);
					}
		}
		else
		{
			Real center_value = 0.0;
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					for(int k=0; k<2; k++)
						center_value += cor[i][j][k];

			if(center_value>0.0)
				vof = 0.75*multi;
			else if(center_value==0.0)
				vof = 0.5*multi;
			else
				vof = 0.25*multi;
		}
		return vof;
	}
}


//-------------------------------------------------------------------------------------------------
//	Get volume fraction of a 2D cell from level set on cell corners
//	@article{Hu2010,
//	author = {Hu, X Y and Adams, N A and Herrmann, M and Iaccarino, G},
//	title = {{Multi-scale modeling of compressible multi-fluid flows with conservative interface method}},
//	year = {2010}
//	}
//-------------------------------------------------------------------------------------------------
Real LScell::get_area(Real phii[3][3], int level_phi, Real multi,Real dx, int flag)
{
	if (flag == 1)
		return multi;
	else if(flag == 0)
		return 0.0;
	else // cut cell
	{
		Real vof = 0.0;

		if(level_phi < 2)
		{// refine cut cell
			Real rf_cor[3][3];
			Real sub_cor[2][2];
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
				{
					for(int r=0; r<2; r++)
						for(int s=0; s<2; s++)
							sub_cor[r][s] = phii[i+r][j+s];

					//step1
					for(int m=0; m<2; m++)
						for(int n=0; n<2;n++)
							rf_cor[2*m][2*n] = sub_cor[m][n];
					//step2
					for(int m=0; m<3; m=m+2)
						rf_cor[m][1] = 0.5*(rf_cor[m][0] + rf_cor[m][2]);
					//step3
					for(int n=0; n<3; n++)
						rf_cor[1][n] = 0.5*(rf_cor[0][n] + rf_cor[2][n]);

					flag = check_face(sub_cor);

					vof += get_area(rf_cor, level_phi+1, multi*0.25, dx*0.5, flag);

				}

		}
		else
		{
			// calculate cut cell volume fraction

			Real n_x2, n_y2, phi_x, phi_y, phi_x2, phi_y2, div;
			//x direction
			phi_x = (phii[2][1]-phii[0][1])/dx;			
			//y direction
			phi_y = (phii[1][2]-phii[1][0])/dx;

			phi_x2 = phi_x*phi_x;
			phi_y2 = phi_y*phi_y;

			div = 1.0/(phi_x2 + phi_y2 + 1.0e-15);

			n_x2 = phi_x2*div;
			n_y2 = phi_y2*div;

			Real Delta = 0.5*dx;

			vof = n_x2*get_H(phii[1][1]/abs(phi_x + 1.0e-15), Delta) + n_y2*get_H(phii[1][1]/abs(phi_y+ 1.0e-15), Delta);
			vof *= multi;
		}

		return vof;
	}

}



//-------------------------------------------------------------------------------------------------
//	Get volume fraction of a 3D cell from level set on cell corners
//	@article{Hu2010,
//	author = {Hu, X Y and Adams, N A and Herrmann, M and Iaccarino, G},
//	title = {{Multi-scale modeling of compressible multi-fluid flows with conservative interface method}},
//	year = {2010}
//	}
//-------------------------------------------------------------------------------------------------

Real LScell::get_volume(Real phii[3][3][3], int level_phi, Real multi,Real dx, int flag)
{
	if (flag == 1)
		return multi;
	else if(flag == 0)
		return 0.0;
	else // cut cell
	{
		Real vof = 0.0;

		if(level_phi < 3)
		{// refine cut cell
			Real rf_cor[3][3][3];
			Real sub_cor[2][2][2];
			for(int i=0; i<2; i++)
				for(int j=0; j<2; j++)
					for(int k=0; k<2; k++)
					{
						for(int r=0; r<2; r++)
							for(int s=0; s<2; s++)
								for(int t=0; t<2; t++)
									sub_cor[r][s][t] = phii[i+r][j+s][k+t];

						//step1
						for(int m=0; m<2; m++)
							for(int n=0; n<2; n++)
								for(int p=0; p<2; p++)
									rf_cor[2*m][2*n][2*p] = sub_cor[m][n][p];
						//step2
						for(int m=0; m<3; m=m+2)
							for(int n=0; n<3; n=n+2)
								rf_cor[m][n][1] = 0.5*(rf_cor[m][n][0] + rf_cor[m][n][2]);
						//step3
						for(int p=0; p<3; p++)
							for(int m=0; m<3; m=m+2)
								rf_cor[m][1][p] = 0.5*(rf_cor[m][0][p] + rf_cor[m][2][p]);

						//step4
						for(int n=0; n<3; n++)
							for(int p=0; p<3; p++)
								rf_cor[1][n][p] = 0.5*(rf_cor[0][n][p] + rf_cor[2][n][p]);

						flag = check_volume(sub_cor);

						vof += get_volume(rf_cor, level_phi+1, multi*0.125, dx*0.5, flag);

					}

		}
		else
		{
			// calculate cut cell volume fraction

			Real n_x2, n_y2, n_z2, phi_x, phi_y, phi_z, phi_x2, phi_y2, phi_z2, div;
			//x direction
			phi_x = (phii[2][1][1]-phii[0][1][1])/dx;			
			//y direction
			phi_y = (phii[1][2][1]-phii[1][0][1])/dx;
			//z direction
			phi_z = (phii[1][1][2]-phii[1][1][0])/dx;

			phi_x2 = phi_x*phi_x;
			phi_y2 = phi_y*phi_y;
			phi_z2 = phi_z*phi_z;

			div = 1.0/(phi_x2 + phi_y2 + phi_z2 + 1.0e-15);

			n_x2 = phi_x2*div;
			n_y2 = phi_y2*div;
			n_z2 = phi_z2*div;
			Real Delta = 0.5*dx;

			vof = n_x2*get_H(phii[1][1][1]/abs(phi_x + 1.0e-15), Delta) + n_y2*get_H(phii[1][1][1]/abs(phi_y+ 1.0e-15), Delta)
				+n_z2*get_H(phii[1][1][1]/abs(phi_z+ 1.0e-15), Delta);
			vof *= multi;
		}

		return vof;
	}

}


//-------------------------------------------------------------------------------------------------
//	Get delta-function from simple method for H
//-------------------------------------------------------------------------------------------------
Real LScell::get_delta(Real phi, Real epsilon)
{
	epsilon = 0.5*epsilon;
	if(fabs(phi) >= epsilon) return 0.0;
	return 0.5/epsilon*(1.0 + cos(Real(Pi*phi/epsilon)));
}
//-------------------------------------------------------------------------------------------------
//  update level set from a specific cell
//-------------------------------------------------------------------------------------------------
void LScell::updateBoundary(p_LScell Ocell)
{
	phi	= Ocell->phi;
}
//-------------------------------------------------------------------------------------------------
//   update level set velocity from a specific cell
//-------------------------------------------------------------------------------------------------
void LScell::updateBoundaryVelocity(p_LScell Ocell)
{
	u	= Ocell->u;
	v	= Ocell->v;
	w	= Ocell->w;
}
//-------------------------------------------------------------------------------------------------
//  update level set velocity from a specific cell with Wall BC
//-------------------------------------------------------------------------------------------------
void LScell::reverseBoundaryVelocity(p_LScell Ocell)
{
	u	= -(Ocell->u);
	v	= -(Ocell->v);
	w	= -(Ocell->w);
}
//-------------------------------------------------------------------------------------------------
//  update level set velocity from a specific cell with Symmetry BC in x direction
//-------------------------------------------------------------------------------------------------
void LScell::updateBoundaryVelocity_X(p_LScell Ocell)
{
	u	= -(Ocell->u);
	v	= Ocell->v;
	w	= Ocell->w;
}
//-------------------------------------------------------------------------------------------------
//  update level set velocity from a specific cell with Symmetry BC in y direction
//-------------------------------------------------------------------------------------------------
void LScell::updateBoundaryVelocity_Y(p_LScell Ocell)
{
	u	= Ocell->u;
	v	= -(Ocell->v);
	w	= Ocell->w;
}
//-------------------------------------------------------------------------------------------------
//  update level set velocity from a specific cell with Symmetry BC in z direction
//-------------------------------------------------------------------------------------------------
void LScell::updateBoundaryVelocity_Z(p_LScell Ocell)
{
	u	= Ocell->u;
	v	= Ocell->v;
	w	= -(Ocell->w);
}