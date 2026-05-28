#ifndef GLOBALDATA_H
#define GLOBALDATA_H

#include <math.h>
// // two dim for unstable detonation f = 1.2 p122 6.6.3 case(3)
//const double Q0=50.00;
//const double Eplus=50.0;
//const double aK0=871.4058;
//const double aK0=871.42;
// // two dim for unstable detonation f = 1.2 case 4.2 case B
//const double Q0=50.00;
//const double Eplus=10.0;
//const double aK0=3.124;
// one dim for unstable detonation f = 1.3
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0= 583.71;
// one dim for unstable detonation f = 1.1
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0=1389.58;
// one dim for unstable detonation f = 1
 //const double Q0=50.00;
 //const double Eplus=50.0;
 //const double aK0=2411.351;
// one dim for unstable detonation f = 1.6
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0=230.75;
// one dim for stable detonation f = 1.8
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0=145.68913;
//two dim case A
const double Q0=25.00;
const double Eplus=25.0;
//const double Eplus=15.0;
const double aK0=16418.0;
//two dim case B
// const double Q0=50.00;
// const double Eplus=10.0;
// const double aK0=3.12454306;
// code
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0=871.4058;
//one dim su
// const double Q0=50.00;
// const double Eplus=50.0;
// const double aK0=233.75;

//-------------------------------------------------------------------------------------------------
// Special switches
//-------------------------------------------------------------------------------------------------
#define USING_DOUBLE		1		//(adopt "REAL" type instead of float or double) 0: float, 1: double
//-------------------------------------------------------------------------------------------------
// TIME OUTPUT NAMING FACTOR
//-------------------------------------------------------------------------------------------------
const float TONF = 1e4;
//----------------------------S T O P !-------------------------------//
//--------------------------------------------------------------------//
// Dear user - do not touch anything below this line -----------------//
//--------------------------------------------------------------------//
//-------------------------------------------------------------------------------------------------
// Cell center values
//-------------------------------------------------------------------------------------------------
#define Emax			6		//maximum number of equations: 0 density, 1 x_momentum, 2 y_momentum, 3 z_momentum, 4 energy
#define Cmax 			5
enum VARIABLES_cell_avg {MASS, MX, MY, MZ, ENERGY, LAM};
enum VARIABLES_primary {DEN, VX, VY, VZ, PRESSURE};
//-------------------------------------------------------------------------------------------------
// Enable double-precision floating-point format
//-------------------------------------------------------------------------------------------------
#if USING_DOUBLE
	typedef double Real;
#else
	typedef float Real;
#endif
//-------------------------------------------------------------------------------------------------
//Constant values
//-------------------------------------------------------------------------------------------------
const Real Pi=4*atan((Real)1); //Pi
const Real width_xt	= 4.0L;		//Extending width (cells)
const Real width_hlf	= 2.0L;		//Ghost-fluid update width
const Real mx_vlm	= 0.5L;		//Cells with volume fraction less than this value will be mixed
const Real ext_vlm	= 0.5L;		//For cells with volume fraction less than this value, their states are updated based on mixing
//-------------------------------------------------------------------------------------------------
// narrow band level set
//-------------------------------------------------------------------------------------------------
const Real BandforLevelset	= 6.0L;		//half-width of level set narrow band
//-------------------------------------------------------------------------------------------------
//Function pointer for Interpolation functions such as WENO
//-------------------------------------------------------------------------------------------------
typedef Real (*Interpolation_FP)(Real *f, Real delta);
//-------------------------------------------------------------------------------------------------
//Wavelet analysis
//-------------------------------------------------------------------------------------------------
const Real THRESHOLD	=	0.04;		//threshold on the finest level
const Real THRESHOLD_factor	=	0.8;		//threshold factor for coarsing !!! more like case by case
const int NUM_CHECK_AVG =	2;			//number of check items in the list of cell average values
//const int NUM_CHECK_AVG =	3;			//number of check items in the list of cell average values
//MASS: density, MX: x_momentum, MY: y_momentum, MZ: z_momentum, ENERGY: energy
//const VARIABLES_cell_avg	CHECK_AVG[] = {MASS, ENERGY, LAM};
const VARIABLES_cell_avg	CHECK_AVG[] = {MASS, ENERGY};
//-------------------------------------------------------------------------------------------------
// Case information
//-------------------------------------------------------------------------------------------------
//#define CASE_NUMBER	201103 // 2d double shear layer
//#define CASE_NUMBER     201111 // 2d lid driven cavity
//#define CASE_NUMBER     301102 //3D Taylor-Green vortex
#define PROBLEM_NUMBER	1
//-------------------------------------------------------------------------------------------------
// Switch for different flow types
//------------------------------------------------------------------------------------------------

////-------------------SPATIAL INTEGRATION---------------------
////--- Interpolation Method ----------------------------------
////--- 1:wenoCU6,	2:weno3,	3:wenoZ,	4:houc5_P,	5:weno5u,	6:weno4u,
////--- 7:weno5,	8:weno_cu6_M1,	9:weno_cu6_M2,
////--- 10: WENO5, 11: wenoCU6, 12: weno_CU6M1, 13: weno_CU6M1_nw, 14: weno_CU6M1_compr, 15: weno_CU6M2
//const int INTERPOLATION_METHOD  = 12;
////--- Flux System -------------------------------------------
////--- 1: physical space 2: characteristic projection --------
//#define FLUX_SYSTEM   1
////--- Flux scheme -------------------------------------------
////--- 0: Godunov, 1:local Lax-Friedrichs, 2:global Lax-Friedrichs, 3:Roe, 4: H(arten)L(ax van)L(eer), 5: Rusanov
//const int FLUX_SCHEME   = 3;
////--- scheme specific ---------------------------------------
////--- Roe scheme-> 1:Roe-Pike (compressible) 2: Roe-Pike(weakly compressible) --------------------
////--- HLL and Rusanov -> wave speeds estimes according to: 1: Davis, 2: David Einfeld and Roe, 3: Einfeldt 4: Davis for Rusanov(solver)
//const int FLUX_TYPE     = 2;
////------------------TEMPORAL INTEGRATION---------------------
////--- Time scheme -------------------------------------------
//const int TIME_SCHEME   = 2;
////--- Courant Friedrichs Lewy Number ------------------------
//const Real CFLnumber    = 0.3;

//--- Decide whether full domain setup is necessary -----------------
//#if((CASE_NUMBER>= 201101 && CASE_NUMBER<= 201120) || (CASE_NUMBER>=301101 && CASE_NUMBER<=301200)||CASE_NUMBER==302092)
//#if((CASE_NUMBER>= 201101 && CASE_NUMBER<= 201120) || (CASE_NUMBER>=301101 && CASE_NUMBER<=301200))
//  #define INIFULLDOMAIN 1
//#else
//  #define INIFULLDOMAIN 0
//#endif

#endif
