#include "globaldata.h"
#include<cstdlib>

bool Not_a_number(Real a);

//  _a. the nth power
template<class T> T powern(T a, int n)
{
	T res = 1;
	for (int i=0; i<n; i++)
		res *= a;
	return res;
}
//	a. Get the maximum
template<class T> T AMAX1(T a, T b)
{
	return (a >= b ? a : b);
}
//	b. Get the minimum
template<class T> T AMIN1(T a, T b)
{
	return (a <= b ? a : b);
}
//
Real ABS(Real a);
//
Real SGN(Real a);
//	c. Get the sign of the a Real
Real sgn(Real a);
//	d. Sign of the first value is determined by the secomax_species_number value's sign
Real SIGN(Real a, Real b);
//	e. Get the maximum from four
Real AMAX4(Real a, Real b, Real c, Real d);
//	f. Get the minimum from four
Real AMIN4(Real a, Real b, Real c, Real d);
//	g. minmod function
Real minmod(Real a, Real b);
//	h. minmod function
Real median(Real a, Real b, Real c);
//----------------------------------------------------------------------------------------
//			get the random number with uniform distribution in [0, 1]
//----------------------------------------------------------------------------------------
// Random number generator
double randDouble(double low, double high);
//----------------------------------------------------------------------------------------
//			get the random number with uniform distribution in [0, 1]
//----------------------------------------------------------------------------------------
Real randomfloat();
//---------------------------------------------------------------------------------
//	function for calculate the nth order divided difference
//	reference
//	f: the address of value on the node j
//	n: the order of divided difference
//	delta: space steps such as dx or dy
//	return: the nth order divided difference at j(for even orders), or j+1/2(for odd orders)
//---------------------------------------------------------------------------------
Real div_diff(Real *f, int n, Real delta);
//---------------------------------------------------------------------------------
//	curvature measurement
//---------------------------------------------------------------------------------
Real curv(Real u_p, Real u, Real u_m);
Real M4X(Real a, Real b, Real c, Real d, Real e, Real f);
//-----------------------------------------------------------------------------------------
//		sixth order center scheme for derivative
//-----------------------------------------------------------------------------------------
Real central_d_6(Real *f, Real delta);
//-----------------------------------------------------------------------------------------
//		resolvable index
//-----------------------------------------------------------------------------------------
Real index_r(Real *f, Real delta);
//-----------------------------------------------------------------------------------------
