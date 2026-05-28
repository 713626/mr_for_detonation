//-------------------------------------------------------------------------------------------------
//							Time solvers for single- and multi-phase flows
//-------------------------------------------------------------------------------------------------
#ifndef TIMESOLVER_H
#define TIMESOLVER_H

#include "glbcls.h"

//-------------------------------------------------------------------------------------------------
//Base solver class
//-------------------------------------------------------------------------------------------------
class BaseSolver{

protected:

	int Ite; //number of iteration
	Real Integeral_time; //current integral time

	Real finest_dt, finest_dx, finest_dy, finest_dz;  //space and time steps on the finest level
	Real run_time;				//current computational time


public:
	BaseSolver(); //constructor

	//type of the solver
	virtual void Time_integral(Initialization &Ini, Tree &tree, Real &Time, Real output_period, tick_count &t0) = 0;
};
//-------------------------------------------------------------------------------------------------
//Single-fluid solver
//-------------------------------------------------------------------------------------------------
class SinglePhaseSolver : public BaseSolver
{
protected:
	//stepwise outputs
	//virtual void Out_GlobalValues(double Time, Initialization &Ini);
public:
	SinglePhaseSolver():BaseSolver(){}; //empty constructor
	//SinglePhaseSolver(Initialization &Ini); //constructor

	virtual void Time_integral(Initialization &Ini, Tree &tree, Real &Time, Real output_period, tick_count &t0); //for fluid-fluid interaction
};

//-------------------------------------------------------------------------------------------------
//Single-fluid solver
//-------------------------------------------------------------------------------------------------
class MultiPhaseSolver : public BaseSolver
{
protected:
	//stepwise outputs
	//virtual void Out_GlobalValues(double Time, Initialization &Ini);
public:
	MultiPhaseSolver():BaseSolver(){}; //empty constructor

	virtual void Time_integral(Initialization &Ini, Tree &tree, Real &Time, Real output_period, tick_count &t0); //for fluid-fluid interaction
};

#endif