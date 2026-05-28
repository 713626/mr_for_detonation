#include <cmath>
#include "glbfunc.h"
#include <float.h>

bool Not_a_number(Real a)
{
	#ifdef WIN32
		if (_isnan(a) || !_finite(a))
	#else
		if (isnan(a) || isinf(a))
	#endif
	{
		return true;
	}
	else
		return false;
}

//	c. Get the absolute
Real ABS(Real a){
	if(a > 0.0) return a;
	return -a;
}
//	a. Get the maximum
//	b. Get the minimum
//	c. Get the sign of the a Real
Real SGN(Real a)
{
	if(a > 0.0) return 1.0;
	else if(a < 0.0) return -1.0;
	else return 0.0;
}
Real sgn(Real a)
{
	if(a > 0.0) return 1.0;
	return -1.0;
}
//	d. Sign of the first value is determined by the secomax_species_number value's sign
Real SIGN(Real a, Real b){
	if(b > 0.0) return fabs(a);
	return -fabs(a);
}
// e. Get the maximum from four
Real AMAX4(Real a, Real b, Real c, Real d){
	return AMAX1(AMAX1(a, b), AMAX1(c, d));
}
//	f. Get the minimum from four
Real AMIN4(Real a, Real b, Real c, Real d){
	return AMIN1(AMIN1(a, b), AMIN1(c, d));
}
//	g. minmod function
Real minmod(Real a, Real b){
	return 0.5*(sgn(a) + sgn(b))*AMIN1(fabs(a), fabs(b));
}
//	h. minmod function
Real median(Real a, Real b, Real c){
	return a + minmod(b - a, c - a);
}
// Random number generator
double randDouble(double low, double high)
{
double temp;

/* swap low & high around if the user makes no sense */
if (low > high)
{
temp = low;
low = high;
high = temp;
}

/* calculate the random number & return it */
temp = (rand() / (static_cast<double>(RAND_MAX) + 1.0))
* (high - low) + low;
return temp;
}
// more sophisticated random number generator generating random numbers between 0 and 1
Real randomfloat()
{
  Real scale=RAND_MAX+1.;
  Real base=rand()/scale;
  Real fine=rand()/scale;
  return base+fine/scale;
}
//---------------------------------------------------------------------------------
//	get upstream difference toward larger value direction
//	note the difference from upwind against disturbence propagating direction
//---------------------------------------------------------------------------------
//-------------------------------------------------------------------------------------------------
//	function for calculate the nth order divided difference
//	referrence
//	f: the adress of value on the node j
//	n: the order of divided difference
//	delta: space steps such as dx or dy
//	return: the nth order divided difference at j(for even orders), or j+1/2(for odd oders)
//-------------------------------------------------------------------------------------------------
Real div_diff(Real *f, int n, Real delta)
{
	int r;
	if(n >0){
		r = n % 2; //	get the remainder
		return (div_diff(f+r, n-1, delta) - div_diff(f+r-1, n-1, delta))/(n*delta);
	}
	return *f;
}
//---------------------------------------------------------------------------------
//	curvature measurement
//---------------------------------------------------------------------------------
Real curv(Real u_p, Real u, Real u_m) {

	return u_p - 2.0*u + u_m;
}
Real M4X(Real a, Real b, Real c, Real d, Real e, Real f){
	return 0.5*(sgn(a) + sgn(b))
			*fabs(0.5*(sgn(a) + sgn(c))*0.5*(sgn(a) + sgn(d))*0.5*(sgn(a) + sgn(e))*0.5*(sgn(a) + sgn(f)))
			*AMIN4(AMIN1(fabs(a), fabs(b)), AMIN1(fabs(c), fabs(d)), fabs(e), fabs(f))/6.0;
}

Real upwind_P(Real *f, Real delta)
{
	return *f;
}
Real upwind_M(Real *f, Real delta)
{
	return *(f+1);
}
//-----------------------------------------------------------------------------------------
//		sixth order center different for derivative
//-----------------------------------------------------------------------------------------
Real central_d_6(Real *f, Real delta)
{
	//assign value to v1, v2,...
	Real v1 = *(f + 3);
	Real v2 = *(f + 2);
	Real v3 = *(f + 1);
	Real v4 = *f;
	Real v5 = *(f - 1);
	Real v6 = *(f - 2);

	return (2250.0*(v3 - v4) - 125.0*(v2 - v5) + 9.0*(v1 - v6))/1920.0;
//	return (v3 - v4);
//	return (v1 - 9.0*v2 + 45.0*v3 - 45.0*v4 + 9.0*v5 - v6)/60.0;
//	return (- v2 + 9.0*v3 - 9.0*v4 + v5)/12.0;
}
//-----------------------------------------------------------------------------------------
//		resolvable index
//-----------------------------------------------------------------------------------------
Real index_r(Real *f, Real delta)
{
	//assign value to v1, v2,...
	Real v4 = *(f + 2);
	Real v3 = *(f + 1);
	Real v2 = *f;
	Real v1 = *(f - 1);
	Real epsilon = 1.0e-40;
	Real curv = 0.5*(v3 - 2.0*v2 + v1)*(v3 - 2.0*v2 + v1) + 0.5*(v4 - 2.0*v3 + v2)*(v4 - 2.0*v3 + v2);
	Real slope = (v3 - v2)*(v3 - v2);

	return curv /( slope + curv + epsilon);
}
