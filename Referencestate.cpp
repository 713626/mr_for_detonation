#include "glbcls.h"


Refstate::Refstate()
{
  // Read from Reference_parameter list
  L_ref = Reference_params[0];
  U_ref = Reference_params[1];
  Rho_ref = Reference_params[2];
  Mu_ref = Reference_params[3];
  Lambda_ref = Reference_params[4];
  Di_ref = Reference_params[5];

  Re_1 = Reference_params[6];
  Pe_1 = Reference_params[7];
  Sc_1 = Reference_params[8];
  //Read gravities
  Grvty[0] = Gravity[0];
  Grvty[1] = Gravity[1];
  Grvty[2] = Gravity[2];

  // initialize rest with 0.0
  Surftension_ref = 0.0;
  Fr_1=0.0;
  We_1 = 0.0;// Invesere Reynolds, Froude and Weber number
  Pr_1 = 0.0;//Inverse Peclet, Prandtl, Schmidt number

  // computing reference properties
  // Reynolds number and dynamic viscosity:
  if(Re_1>0)//(Re_1>0 && Mu_ref<=0.0)
  {
      Re_1=1.0/(Re_1);
      Mu_ref=Re_1*Rho_ref*U_ref*L_ref;
  }
  else if(Re_1<=0 && Mu_ref>0.0)
  {
      Re_1=Reynoldsnumber();
  }
  else
  {
      Re_1=0.0;
      Mu_ref=0.0;
  }
  cout<<"---------------------------"<<endl;
  cout<<"Re_1:"<<Re_1<<endl;
  cout<<"---------------------------"<<endl;
  // Peclet number Schmidt number and scalar diffusivity:
  if(Pe_1>0 && Di_ref<=0.0 && Sc_1<=0.0)
  {
      Pe_1=1.0/Pe_1;
      Di_ref=Pe_1*U_ref*L_ref;
      Sc_1=Schmidtnumber();
  }
  else if(Pe_1<=0 && Di_ref>0.0 && Sc_1<=0.0)
  {
      Pe_1=Pecletnumber();
      Sc_1=Schmidtnumber();
  }
  else if(Pe_1<=0 && Di_ref<=0.0 && Sc_1>0.0)
  {
      Di_ref=Mu_ref*Sc_1/Rho_ref;
      Pe_1=Pecletnumber();

  }
  else
  {
      Pe_1=0.0;
      Di_ref=0.0;
      Sc_1=0.0;
  }
  cout<<"---------------------------"<<endl;
  cout<<"Sc_1:"<<Sc_1<<endl;
  cout<<"Pe_1:"<<Pe_1<<endl;
  cout<<"---------------------------"<<endl;
  // other dimensionless groups
  Fr_1=Froudenumber();
  We_1=Webernumber();

  Pr_1=Pe_1;// Just to have something initialized for now
  cout<<"---------------------------"<<endl;
  cout<<"Fr_1:"<<Fr_1<<endl;
  cout<<"We_1:"<<We_1<<endl;
  cout<<"Pr_1:"<<Pr_1<<endl;
  cout<<"---------------------------"<<endl;
}

//-------------------------------------------------------------------------------------------------
//					Non-dimensionalize
//-------------------------------------------------------------------------------------------------
//pressure
Real Refstate::non_dms_p(Real pdim) const
{
    return pdim/U_ref/U_ref/Rho_ref;
}
//density
Real Refstate::non_dms_rho(Real rho) const
{
    return rho/Rho_ref;
}
//time
Real Refstate::non_dms_time(Real time) const
{
    return time*U_ref/L_ref;
}
//length
Real Refstate::non_dms_length(Real length) const
{
    return length/L_ref;
}
//velocity
Real Refstate::non_dms_velocity(Real velocity) const
{
    return velocity/U_ref;
}
//viscosity
Real Refstate::non_dms_Viscosity(Real mu) const
{
    //if(Mu_ref==0.0)
    //    return 0.0;
    //else
        return mu/Mu_ref;
}
//scalar diffusivity
Real Refstate::non_dms_Diffusivity(Real Di) const
{
    if(Di_ref==0.0)
        return 0.0;
    else
        return Di/Di_ref;
}
//Thermal conductivity coefficient
Real Refstate::non_dms_thermcond(Real lambda) const
{
    if(Lambda_ref==0.0)
        return 0.0;
    else
        return lambda/Lambda_ref;

}

//-------------------------------------------------------------------------------------------------
//									Dimensionalize
//-------------------------------------------------------------------------------------------------
//pressure
Real Refstate::dms_p(Real p_non) const
{
    return p_non*U_ref*U_ref*Rho_ref;
}
//density
Real Refstate::dms_rho(Real rho_non) const
{
    return rho_non*Rho_ref;
}
//time
Real Refstate::dms_time(Real time_non) const
{
    return time_non/U_ref*L_ref;
}
//length
Real Refstate::dms_length(Real length_non) const
{
    return length_non*L_ref;
}
//velocity
Real Refstate::dms_velocity(Real velocity_non) const
{
    return velocity_non*U_ref;
}
Real Refstate::dms_Viscosity(Real mu_non) const
{
    return mu_non*Mu_ref;
}
// scalar Diffusivity
Real Refstate::dms_Diffusivity(Real Di_non) const
{
    return Di_non*Di_ref;
}
//Thermal conductivity coefficient
Real Refstate::dms_thermcond(Real lambda_non) const
{
    return lambda_non*Lambda_ref;
}
// Dimensionless groups
// compute the inverse Re, Fr, We, Pe number
Real Refstate::Reynoldsnumber() const
{
    return (Mu_ref/(Rho_ref*U_ref*L_ref));
}
Real Refstate::Froudenumber() const
{
  Real gravity = sqrt(Grvty[0]*Grvty[0] + Grvty[1]*Grvty[1] + Grvty[2]*Grvty[2]);
  if(gravity!=0)
    return (gravity*L_ref/U_ref*U_ref);
  else
    return 0.0;

}
Real Refstate::Webernumber() const
{
    return (Surftension_ref/U_ref*U_ref*L_ref*Rho_ref);
}
Real Refstate::Pecletnumber() const
{
    return (Di_ref/(U_ref*L_ref));
}
Real Refstate::Schmidtnumber() const
{
    return (Di_ref*Rho_ref/Mu_ref);
}
