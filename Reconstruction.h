#ifndef RECONSTRUCTION_H
#define RECONSTRUCTION_H
#include "globaldata.h"

Real upwind_P(Real *f, Real delta);
Real upwind_M(Real *f, Real delta);

//---------------------------------------------------------------------------------
//         ENO scheme
//---------------------------------------------------------------------------------
//	function for calculating the numerical flux of scalar equations with 3th ENO
//	reference: Ronald P. Fedkiw et al.,
//	and Chi-Wang Shu et al.,  Efficient Implementation of Essential Non-oscillatory Shock-
//	Capturing Schemes, II, JCP, vol 83, 32-78, 1989.
//	lambda,: the maximum wave speeds
//	delta: space steps such as dx or dy
//	return: the numerical flux at j+1/2
//---------------------------------------------------------------------------------
//this is ENO-LLF which is used for rarefication wave
Real ENO_P(Real *f, Real delta);
Real ENO_M(Real *f, Real delta);

//---------------------------------------------------------------------------------
//         WENO scheme
//---------------------------------------------------------------------------------
//	function for calculating the numerical flux of scalar equations with 3th eno
//	reference: Ronald P. Fedkiw et al.,
//	and Chi-Wang Shu et al.,  Efficient Implementation of Essential Non-osillatory Shock-
//	Capturing Schemes, II, JCP, vol 83, 32-78, 1989.
//	lambda,: the maximum wave speeds
//	delta: space steps such as dx or dy
//	return: the numerical flux at j+1/2
//---------------------------------------------------------------------------------
//this is WENO-LLF which is used for rarefication wave
double WENO3_P(Real *f, Real delta);
double WENO3_M(Real *f, Real delta);
Real WENO5_P(Real *f, Real delta);
Real WENO5_M(Real *f, Real delta);

Real WENO5_P_old(Real *f, Real delta);
Real WENO5_M_old(Real *f, Real delta);

Real WENO5_Z_P(Real *f, Real delta);
Real WENO5_Z_M(Real *f, Real delta);

//-------------------------------------------------------------------------------------------------
//     the WENO-CU6 Scheme
//  reference paper: An adaptive central-upwind weighted essentially non-oscillatory scheme
//  Authors: X.Y. Hu, Q. Wang, N.A. Adams
// JCP vol 229, year: 2010 pages: 8952-8965
//-------------------------------------------------------------------------------------------------
Real WENOCU6_P(Real *f, Real delta);
Real WENOCU6_M(Real *f, Real delta);

Real sweno5_P(Real *f, Real delta);
Real sweno5_M(Real *f, Real delta);

Real weno7_P(Real *f, Real delta);
Real weno7_M(Real *f, Real delta);

Real WENOCU6_M_P(Real *f, Real delta);
Real WENOCU6_M_M(Real *f, Real delta);

//-------------------------------------------------------------------------------------------------
//     the optimized TENO6 Scheme
//-------------------------------------------------------------------------------------------------
Real TENO6_OPT_P(Real *f, Real delta);
Real TENO6_OPT_M(Real *f, Real delta);

#endif // RECONSTRUCTION_H
