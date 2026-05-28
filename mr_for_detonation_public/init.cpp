//-------------------------------------------------------------------------------------------------
//							Function in class Initialization
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string.h>
#include <cmath>
#include "glbcls.h"
#include "glbfunc.h"

using namespace std;

//-------------------------------------------------------------------------------------------------
//Initialize
//-------------------------------------------------------------------------------------------------
Initialization::Initialization():refstate(), probes_enabled_(false), probe_output_dir_("outdata/probes")
{
	read_input();		// read initial configuration
	read_case();
	load_pressure_probes();
	set_dependents();	// set (on input and case) dependent variables
	
	//set output timestamps
	Set_timestamps();

	//display the information of fluid materials
	cout<<"There are "<<num_of_fluids<<" fluids:\n";
	for(int i=0; i<num_of_fluids; i++){
		cout<<"Fluid "<<i+1<<" :";
		fluid_material[i].initialize(this, i);
	}

	//display domain sizes
	cout<<"\n\nDomain sizes are: "<<domain_length<<"*"<<domain_width<<"*"<<domain_height<<"\n";

	//display effective resolution
	int mutil = powern(2, Lmax);
	cout<<"The maximum level, Lmax= "<<Lmax<<" \n";
	cout<<"The finest resolutions are: "<< (DIM_X ? Res_coarsest.i*mutil : 1) <<"*"
		<< (DIM_Y ? Res_coarsest.j*mutil : 1) <<"*"
		<< (DIM_Z ? Res_coarsest.k*mutil : 1) <<"\n";

	//other infos
	cout<<"\nReference length, speed and density are:"
	    <<refstate.L_ref<<", "<<refstate.U_ref<<", "<<refstate.Rho_ref<<"\n";
	cout<<"Frame speed for coordinate transformation is:"<<U_frame[0]<<", "<<U_frame[1]<<", "<<U_frame[2]<<"\n";

	Non_dimensionalize();

}
//-------------------------------------------------------------------------------------------------
//Non-dimensionalize
//-------------------------------------------------------------------------------------------------
void Initialization::Non_dimensionalize()
{
	//Geometry and grid
	dx = refstate.non_dms_length(dx);
	dy = refstate.non_dms_length(dy);
	dz = refstate.non_dms_length(dz);
	dl = refstate.non_dms_length(dl);

	domain_length	= refstate.non_dms_length(domain_length);
	domain_width	= refstate.non_dms_length(domain_width);
	domain_height	= refstate.non_dms_length(domain_height);

	// time
	start_time	= refstate.non_dms_time(start_time);
	end_time	= refstate.non_dms_time(end_time);
	output_period = refstate.non_dms_time(output_period);
	for (int i=0; i<num_of_timestamps; i++)
	{
		Timestamps[i] = refstate.non_dms_time(Timestamps[i]);
	}
	for (auto &spec : probes_)
	{
		spec.position_nd.i = refstate.non_dms_length(spec.position_dim.i);
		spec.position_nd.j = refstate.non_dms_length(spec.position_dim.j);
		spec.position_nd.k = refstate.non_dms_length(spec.position_dim.k);
		spec.sample_period_nd = refstate.non_dms_time(spec.sample_period_dim);
	}
	// material data
	for(int i=0; i<num_of_fluids; i++){
			fluid_material[i].lambda_0 =refstate.non_dms_thermcond(fluid_material[i].lambda_0);
			fluid_material[i].mu_0 =refstate.non_dms_Viscosity(fluid_material[i].mu_0);
			fluid_material[i].mu_1 =refstate.non_dms_Viscosity(fluid_material[i].mu_1);

			fluid_material[i].Di = refstate.non_dms_Diffusivity(fluid_material[i].Di);
	}
}
//-------------------------------------------------------------------------------------------------
//default dimenionless parameter
//-------------------------------------------------------------------------------------------------
void Initialization::read_input()
{
	output_control_type = 1;
    char Key_word[128];
    IterationNumber= 0;
	fstream fin("TimeControl.dat"); //read input file
	fin.seekg(0);
	while(!fin.eof())
	{
		fin>>Key_word;
        if(!strcmp(Key_word, "*restart_file"))
        {
            fin>>restart_file;		
        }
        else if(!strcmp(Key_word, "*start_time"))
        {
            fin>>start_time;
        }
		else if(!strcmp(Key_word, "*end_time"))
		{
			fin>>end_time;
		}
		else if(!strcmp(Key_word, "*control_type"))
		{
			fin>>output_control_type;
		}
		else if(!strcmp(Key_word, "*output_period"))
		{
			fin>>output_period;
		}
		else if(!strcmp(Key_word, "*num_of_timestamps"))
		{
			fin>>num_of_timestamps;
			if (output_control_type==1)
				break;
			else
				num_of_timestamps = num_of_timestamps+1;
		}
		else if(!strcmp(Key_word, "*timestamps"))
		{
			Timestamps = new Real[num_of_timestamps];
			RestartStamps = new DTAG[num_of_timestamps];
			for (int i=1; i<num_of_timestamps; i++)
			{
				fin>>Timestamps[i];
				RestartStamps[i] = 0;
			}	

			break;
		}
	}
	fin.close();

	output_step = 0; //this parameter is set by felix.
}
//-------------------------------------------------------------------------------------------------
//De-constructor
//-------------------------------------------------------------------------------------------------
Initialization::~Initialization()
{
	delete [] Timestamps;
	delete [] RestartStamps;

}
//-------------------------------------------------------------------------------------------------
//Configure output timestamps
//-------------------------------------------------------------------------------------------------
void Initialization::Set_timestamps()
{
	//redefine the starting time if restarting from a restart file
	if(restart_file == 1) {

		ifstream fin("./re_init/time.rst");
		fin.seekg(0);
		char Key_word[128];
		while(!fin.eof()) {
			fin>>Key_word;
			if(Key_word[0]=='*'){
				if(!strcmp(Key_word, "*re_init_time")){
					fin>>start_time;
					break;
				}
				else{
					cout<<"The format of file \"time.rst\" is wrong! \n";
					cout<<"It should begin with the keyword \"*re_init_time\" not \""<<Key_word<<"\"!\n";
					exit(0);
				}
			}
		}
		fin.close();
	}

	if (output_control_type==1)
	{
		num_of_timestamps = int(ceil((end_time - start_time)/output_period)) + 1;
		Timestamps = new Real[num_of_timestamps];
		RestartStamps = new DTAG[num_of_timestamps];
		for (int i=0; i<num_of_timestamps; i++)
		{
			Timestamps[i] = i*output_period + start_time;
			RestartStamps[i] = 0;
		}
	}

	Timestamps[0] = start_time;
	RestartStamps[0] = 0;
	Timestamps[num_of_timestamps-1] = end_time;

}
//-------------------------------------------------------------------------------------------------
//	                           set up case as depending on CASE given in setup.h
//-------------------------------------------------------------------------------------------------
void Initialization::read_case(void)
{
//----------- Domain geometry:
	int Nmax = AMAX1(BLOCK_ratio[0],BLOCK_ratio[1]);
	Nmax = AMAX1(Nmax,BLOCK_ratio[2]);
    //Domain sizes
    domain_length	=	DOMAIN_length*BLOCK_ratio[0]/Nmax;
    domain_width	=	DOMAIN_length*BLOCK_ratio[1]/Nmax;
    domain_height	=	DOMAIN_length*BLOCK_ratio[2]/Nmax;
    //Resolutions at level 0
    // if DIM_X==1 then Res_coarsest.i is: BLOCK_ratio[0] * NUM_BISD * X_inner else 1
	Res_coarsest.i = DIM_X==1 ? BLOCK_ratio[0] * NUM_BISD * X_inner : 1;// case 92: 8*1*8 = 64 case 94: 1*1*8=8
	Res_coarsest.j = DIM_Y==1 ? BLOCK_ratio[1] * NUM_BISD * Y_inner : 1;// case 92 and 94: 1*1*8=8
	Res_coarsest.k = DIM_Z==1 ? BLOCK_ratio[2] * NUM_BISD * Z_inner : 1;// case 92: and 94: 1*1*8=8

    //Grid sizes
    dx = domain_length/Real(Res_coarsest.i);
    dy = domain_width/Real(Res_coarsest.j);
    dz = domain_height/Real(Res_coarsest.k);

    dl = AMAX1(AMAX1(domain_length, domain_width), domain_height);
    if(DIM_X==1) dl = AMIN1(dx, dl);
    if(DIM_Y==1) dl = AMIN1(dy, dl);
    if(DIM_Z==1) dl = AMIN1(dz, dl);

    // Read Outer Domain Boundary Settings:

    //Outer domain boundary conditions
    for (int n=0; n<6; n++){
            BCs[n] = Boundarys[n];
			//cout<<"Boundary condition at side "<<n<<" is "<<BCs[n]<<"\n";
    }
    //Source( Wall or Inflow) velocities:
  #if(CASE_NUMBER==201111)// 2d lid driven cavity
    for(int a=0;a<6;a++)
      for(int b=0;b<3;b++)
        {
          U_source[a][b]=U_wall[a][b];
        }
   #else
    for(int a=0;a<6;a++)
      for(int b=0;b<3;b++)
        {
          U_source[a][b]=0.0;
        }
   #endif

// Multiphase relevant

    num_of_fluids = NUM_OF_PHASES; //single or multi-fluid simulation;
}

void Initialization::load_pressure_probes()
{
#ifdef ENABLE_PRESSURE_PROBES
	probes_enabled_ = (ENABLE_PRESSURE_PROBES != 0);
#else
	probes_enabled_ = false;
#endif

#ifdef PRESSURE_PROBE_OUTPUT_DIR
	probe_output_dir_ = PRESSURE_PROBE_OUTPUT_DIR;
#else
	probe_output_dir_ = "outdata/probes";
#endif

	probes_.clear();
	if(!probes_enabled_)
		return;

#if defined(NUM_PRESSURE_PROBES) && (NUM_PRESSURE_PROBES > 0)
	for(int i=0; i<NUM_PRESSURE_PROBES; ++i)
	{
		PressureProbeSpec spec;
		spec.label = PRESSURE_PROBE_LABELS[i];
		spec.position_dim.i = PRESSURE_PROBE_POSITIONS_CM[i];
		spec.position_dim.j = 0.0;
		spec.position_dim.k = 0.0;
		spec.position_nd = spec.position_dim;
		spec.sample_period_dim = PRESSURE_PROBE_SAMPLE_PERIOD_NS * 1.0e-9;
		spec.sample_period_nd = spec.sample_period_dim;
		probes_.push_back(spec);
	}
#else
	probes_enabled_ = false;
#endif
}
//-------------------------------------------------------------------------------------------------
//	                            set (on input and case) dependent variables
//-------------------------------------------------------------------------------------------------
void Initialization::set_dependents(void)
{
//    if(restart_file!=1)
//        start_time = 0.0;
}
//-------------------------------------------------------------------------------------------------
//Define the initial interface geometry
//Input: cell centered position and radius
//Output: level set value
//-------------------------------------------------------------------------------------------------
Real Initialization::initial_phi(Real x, Real y, Real z)
{
    //position of center
    Real x_0 = cntr_position_x;
    Real y_0 = cntr_position_y;
    Real z_0 = cntr_position_z;

    Real phii0 = sqrt((x-x_0)*(x-x_0) + (y-y_0)*(y-y_0) + (z-z_0)*(z-z_0)) - radius;
   
	//To Felix. Please Don't delete this again!!! 
	//For this case the interface consists of a sphere and a plane.
	#if (CASE_NUMBER==302094)
	{
		//define a sphere
		Real phii1 = phii0;
		//define a plane
		Real phii2 = 1.505 - z;
		phii0   = fabs(phii1)<fabs(phii2) ? phii1 : phii2;
	}
	#endif

	#if (CASE_NUMBER==302002)
		if(x>x_0){
			if(y<=y_0 && z<=z_0){ 
				phii0 = x_0-x;
			}
			else if(y>y_0 && z<=z_0){
				phii0 = -sqrt((x-x_0)*(x-x_0) + (y-y_0)*(y-y_0));
			}
			else if(y<=y_0 && z>z_0){
				phii0 = -sqrt((x-x_0)*(x-x_0) + (z-z_0)*(z-z_0));
			}
			else{
				phii0 = -sqrt((x-x_0)*(x-x_0) + (y-y_0)*(y-y_0) + (z-z_0)*(z-z_0));
			}
		}
		else{
			if(y<=y_0 && z<=z_0){ 
				phii0 = x_0-x;
				Real phii1 = y_0-y;
				Real phii2 = z_0-z;
				phii0   = fabs(phii0)<fabs(phii1) ? phii0 : phii1;
				phii0   = fabs(phii0)<fabs(phii2) ? phii0 : phii2;
			}
			else if(y>y_0 && z<=z_0){
				phii0 = y_0-y;
			}
			else if(y<=y_0 && z>z_0){
				phii0 = z_0-z;
			}
			else{
				phii0 = -sqrt((y-y_0)*(y-y_0) + (z-z_0)*(z-z_0));
			}
		}
		phii0 = -phii0;

	#endif

	return phii0;
}
//-------------------------------------------------------------------------------------------------
//Get start time
//-------------------------------------------------------------------------------------------------
Real Initialization::Get_start_time() const
{
	return start_time;
}
//-------------------------------------------------------------------------------------------------
//Get end time
//-------------------------------------------------------------------------------------------------
Real Initialization::Get_end_time() const
{
	return end_time;
}
//-------------------------------------------------------------------------------------------------
//Get the nth timestamp
//-------------------------------------------------------------------------------------------------
Real Initialization::Get_timestamps(int n) const
{
	return Timestamps[n];
}
//-------------------------------------------------------------------------------------------------
//Get total number of timestamps
//-------------------------------------------------------------------------------------------------
int Initialization::Get_num_of_timestamps() const
{
	return num_of_timestamps;
}
//-------------------------------------------------------------------------------------------------
//Set start time
//-------------------------------------------------------------------------------------------------
void Initialization::Set_start_time(Real Time)
{
  start_time = Time;
}
