#include "global_io.h"


void sp_General_setup_output(Initialization &This_Ini)
{
    cout<<setw(5)<<"^_^"<<left<<setw(65)<<" # # # # # # # # #   INITIAL CONTROL STATEMENTS  # # # # # # # # # # "<<"^_^"<<endl;

    cout<< setw(5) <<" ^_^"<<left<<setw(69)<<"The following time integration scheme will be used : "<<"^_^"<<endl;
    if(TIME_SCHEME==2)
//    if(This_Ini.time_int_method==2)
        {
          cout<< setw(5) <<" ^_^"<<setw(69)<<"2 step RK is used"<<"^_^"<<endl;
        }
        else if(TIME_SCHEME==3)
//    else if(This_Ini.time_int_method==3)
        {
          cout<< setw(5) <<" ^_^"<<setw(69)<<"3 step RK is used"<<"^_^"<<endl;
        }
        else // always fall back to the standard two step scheme
        {
         cout<< setw(5) <<" ^_^"<<setw(69)<<"Falling back to standard 2 step RK "<<"^_^"<<endl;
        }
            cout<< setw(5) <<" ^_^"<<left<<setw(69)<<"The fluid is considered as a: "<<"^_^"<<endl;
            switch(This_Ini.fluid_material[0].Mtrl_kind)
        {
          case 0:
          {
            cout<< setw(5) <<" ^_^"<<setw(69)<<"IN-Compressible Single Phase Fluid"<<"^_^"<<endl;
            break;

          }
          case 2:
          {
            cout<< setw(5) <<" ^_^"<<setw(69)<<"Barotropic Single Phase Fluid"<<"^_^"<<endl;
            break;
          }
          default:
          {
            cout<< setw(5) <<" ^_^"<<setw(69)<<"Compressible Single Phase Fluid"<<"^_^"<<endl;
            break;
          }
        }
        cout<<setw(5)<<" ^_^"<<left<<setw(65)<<" # # # # # # # #   INITIAL CONTROL STATEMENTS end  # # # # # # # # # "<<"^_^"<<"\n"<<endl;
}


//void mp_General_setup_output(Initialization &This_Ini, multiphase_Tree &This_tree)
//{
//    cout<<setw(5)<<"^_^"<<left<<setw(65)<<" # # # # # # # # #   INITIAL CONTROL STATEMENTS  # # # # # # # # # # "<<"^_^"<<endl;

//    cout<< setw(5) <<" ^_^"<<left<<setw(69)<<"The following time integration scheme will be used : "<<"^_^"<<endl;

//    if(This_Ini.time_int_method==2)
//        {
//          cout<< setw(5) <<" ^_^"<<setw(69)<<"2 step RK is used"<<"^_^"<<endl;
//        }
//        else if(This_Ini.time_int_method==3)
//        {
//          cout<< setw(5) <<" ^_^"<<setw(69)<<"3 step RK is used"<<"^_^"<<endl;
//        }
//        else // always fall back to the standard two step scheme
//        {
//         cout<< setw(5) <<" ^_^"<<setw(69)<<"Falling back to standard 2 step RK "<<"^_^"<<endl;
//        }
//            cout<< setw(5) <<" ^_^"<<left<<setw(69)<<"The fluid is considered as a: "<<"^_^"<<endl;
//        switch(This_tree.fluid_type)
//        {
//          case 0:
//          {
//            cout<< setw(5) <<" ^_^"<<setw(69)<<"IN-Compressible Single Phase Fluid"<<"^_^"<<endl;
//            break;

//          }
//          case 2:
//          {
//            cout<< setw(5) <<" ^_^"<<setw(69)<<"Barotropic Single Phase Fluid"<<"^_^"<<endl;
//            break;
//          }
//          default:
//          {
//            cout<< setw(5) <<" ^_^"<<setw(69)<<"Compressible Single Phase Fluid"<<"^_^"<<endl;
//            break;
//          }
//        }
//        cout<<setw(5)<<" ^_^"<<left<<setw(65)<<" # # # # # # # #   INITIAL CONTROL STATEMENTS end  # # # # # # # # # "<<"^_^"<<"\n"<<endl;
//};

 void Error_dt(void)
 {
   cout<<setw(4)<<"^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" An error has occured while calculating the Time step size "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" The time step is so small that you would run forever! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" Every man has a scheme that won't work! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<"\n"<<endl;
   exit(1);
 }
 void Error_dt_toolarge(void)
 {
   cout<<setw(4)<<"^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" An error has occured while calculating the Time step size "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" The time step is too big! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" Every man has a scheme that won't work! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<"\n"<<endl;
   exit(1);
 }
 void Error_LU(bool diffusive)
 {

   cout<<setw(4)<<"^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<endl;
   if(diffusive)
     cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" An error has occured while calculating the Flux Vector with Diffusion "<<"^_^"<<endl;
   else
     cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" An error has occured while calculating the Flux Vector "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" The junk you are producing is currently not worth more effort! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" Please call again later! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<"\n"<<endl;
   exit(1);
 }
  void Error_FLUXM(void)
 {
   cout<<setw(4)<<"^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" An error has occured while choosing the intercell numerical flux "<<"^_^"<<endl;
   cout<< setw(4) <<" ^_^"<<left<<setw(65)<<" The chosen flux identifyer does not exist! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" Random picking is not random! "<<"^_^"<<endl;
   cout<<setw(4)<<" ^_^"<<left<<setw(65)<<" # # # # # # # # # # #   W-A-R-N-I-N-G  # # # # # # # # # # # # "<<"^_^"<<"\n"<<endl;
   exit(1);
 }
