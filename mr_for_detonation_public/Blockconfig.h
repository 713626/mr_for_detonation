#ifndef BLOCKCONFIG_H
#define BLOCKCONFIG_H

#include "cases.h"

//-------------------------------------------------------------------------------------------------
// Block configure||||||||||Dear user - do not touch anything below this line
//-------------------------------------------------------------------------------------------------
//x direction
#if DIM_X==1
#define Xmax	(X_inner + 2 * Bwidth_X)	// maximum number of total cells in x direction
const int X_Cp		= (X_inner/Bwidth_X);	// maximum number of inside packages in x direction
const int XsizeCp	= Bwidth_X;				// the number of cells in a package in x direction
#else
#define Xmax			1
const int X_Cp			= 1;
const int XsizeCp		= 1;	
#endif
//y direction
#if DIM_Y==1
#define Ymax	(Y_inner + 2 * Bwidth_Y)	// maximum number of total cells in y direction
const int Y_Cp		= (Y_inner/Bwidth_Y);	// maximum number of inside packages in y direction
const int YsizeCp	= Bwidth_Y;				// the number of cells in a package in y direction
#else
#define Ymax			1
const int Y_Cp			= 1;
const int YsizeCp		= 1;
#endif
//z direction
#if DIM_Z==1
#define Zmax	(Z_inner + 2 * Bwidth_Z)	// maximum number of total cells in z direction
const int Z_Cp		= (Z_inner/Bwidth_Z);	// maximum number of inside packages in z direction
const int ZsizeCp	= Bwidth_Z;				// the number of cells in a package in z direction
#else
#define Zmax			1
const int Z_Cp			= 1;
const int ZsizeCp		= 1;
#endif

//-------------------------------------------------------------------------------------------------
//Memory allocate for GPUs
//-------------------------------------------------------------------------------------------------
#define Block_Inner_Cell_Size	(X_inner*Y_inner*Z_inner)
#define Block_Inner_Data_Size	(Block_Inner_Cell_Size*Emax)
#define Block_Cell_Size			(Xmax*Ymax*Zmax)
#define Block_Data_Size			(Block_Cell_Size*Emax)
#define Num_of_State_VARs		(Emax+2)
#define Flux_Block_Size			(2*(X_inner*Y_inner*DIM_Z + Y_inner*Z_inner*DIM_X + Z_inner*X_inner*DIM_Y))

#endif