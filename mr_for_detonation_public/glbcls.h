#ifndef GLBCLS_H
#define GLBCLS_H

#include "Mypool.h"
// #include "CUDAmanager.h" -- removed for public subset; stubs provided below
#include "globaldata.h"

// ---- Stub constants (originally from cases.h / Blockconfig.h via CUDAmanager.h) ----
#define DIM_X 1
#define DIM_Y 1
#define DIM_Z 1
#define X_inner  16
#define Y_inner  16
#define Z_inner  16
#define Bwidth_X  4
#define Bwidth_Y  4
#define Bwidth_Z  4
#define Xmax  (X_inner + 2 * Bwidth_X)
#define Ymax  (Y_inner + 2 * Bwidth_Y)
#define Zmax  (Z_inner + 2 * Bwidth_Z)
const int X_Cp      = (X_inner / Bwidth_X);
const int Y_Cp      = (Y_inner / Bwidth_Y);
const int Z_Cp      = (Z_inner / Bwidth_Z);
const int XsizeCp   = Bwidth_X;
const int YsizeCp   = Bwidth_Y;
const int ZsizeCp   = Bwidth_Z;
#define MAX_GPU_COUNT   32
#define GPUA            0

enum BConditions {
    Interior_Jump, Interior_No_Jump, Inflow, Outflow,
    Symmetry, Periodic, Wall,
    UDF_Xm, UDF_Xp, UDF_Ym, UDF_Yp, UDF_Zm, UDF_Zp, UDF_inter
};

#include "tbb/tick_count.h"
#include <atomic>

#include <iomanip>
#include <cstdlib>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
#include <string.h>
#include <fstream>
using namespace std;
//-------------------------------------------------------------------------------------------------
//Pre-claimer
//-------------------------------------------------------------------------------------------------
class Material;
class Refstate;
class Meshlevel; class Mesh;
class Gridlevel; class Grids; class Packlevel; class RegionTag;
class Cell; class Cellpack; class Memlevel; class Memfluid;
class LScell; class LScellpack; class MemLSet;

class UDFIniCondition; class Initialization;
class INI_FLOW;

class UDFBdyCondition; class Fluidnode;
class Levelinfo;
class Node;
class Tree;
class Lsetnode;
class CPUFluid; class CPUFluid_ST;
class GPUFluid;

//--------------------------------------------------------------------------------------------------
//self-defined data types
//--------------------------------------------------------------------------------------------------
typedef char DTAG;  //define DTAG as data type to tag cells;
typedef Node* p_Node;
typedef Fluidnode* p_Fluidnode;
typedef Cell* p_Cell;
typedef Cellpack* p_Cellpack;
typedef LScell* p_LScell;
typedef LScellpack* p_LScellpack;

typedef enumerable_thread_specific<CPUFluid>  Fluidsolver;
typedef enumerable_thread_specific<CPUFluid_ST>  FluidSTsolver;
//-------------------------------------------------------------------------------------------------
//value type
//-------------------------------------------------------------------------------------------------
typedef struct{
	int i; 	int j; 	int k;
}my_int3;
typedef struct{
	Real i;	Real j;	Real k;
}my_real3;

struct PressureProbeSpec {
	std::string label;
	my_real3 position_dim;   // dimensional coordinates (input units)
	my_real3 position_nd;    // non-dimensional coordinates used during marching
	Real sample_period_dim;  // dimensional cadence
	Real sample_period_nd;   // non-dimensional cadence
};

typedef struct{
	int num;
	p_Fluidnode pfnode;
}Fluidnode_Sort;
//-------------------------------------------------------------------------------------------------
//Allocate and deallocate 3d array
//-------------------------------------------------------------------------------------------------
template<class T> void allocate_3d_matrix(T*** &matrix, my_int3 res)
{
	matrix = new T**[res.i];
	for(int i=0; i<res.i; i++){
		matrix[i] = new T*[res.j];
		for(int j=0; j<res.j; j++){
			matrix[i][j] = new T[res.k];
		}
	}
}
template<class T> void delete_3d_matrix(T*** matrix, my_int3 res)
{
	for(int i=0; i<res.i; i++){
		for(int j=0; j<res.j; j++){
			delete[] matrix[i][j];
		}
		delete[] matrix[i];
	}
	delete[] matrix;
}
//-------------------------------------------------------------------------------------------------
//							Allocate 2d array
//-------------------------------------------------------------------------------------------------
template<class T> void allocate_2d_matrix(T** &matrix, int rows, int cols)
{
    matrix = new T*[rows];
    for(int i=0; i<rows; i++){
        matrix[i] = new T[cols];
        }
}
template<class T> void delete_2d_matrix(T** matrix, int rows)
{
    for(int i=0; i<rows; i++){
        delete[] matrix[i];
        }
    delete[] matrix;
}
//-------------------------------------------------------------------------------------------------
//Material
//-------------------------------------------------------------------------------------------------
class Refstate{
public:
  // Reference or normalization parameters
  Real U_ref, L_ref, Rho_ref, Mu_ref;
  Real Grvty[3], Surftension_ref;
  Real Lambda_ref ;
  Real Di_ref; //diffusivity
  Real Re_1, Fr_1, We_1;// Invesere Reynolds, Froude and Weber number
  Real Pe_1, Pr_1, Sc_1;//Inverse Peclet, Prandtl, Schmidt number

  Refstate();
  ~Refstate(){};


	  //-------------------------------------------------------------------------------------------------
	  //				Non-dimensionalize
	  //-------------------------------------------------------------------------------------------------
	      // pressure
	      Real non_dms_p(Real pdim) const;
	      // density
	      Real non_dms_rho(Real rho) const;
	      // time
	      Real non_dms_time(Real time) const;
	      // length
	      Real non_dms_length(Real length) const;
	      // velocity
	      Real non_dms_velocity(Real velocity) const;
	      // viscosity
	      Real non_dms_Viscosity(Real mu) const;
	      //scalar diffusivity
	      Real non_dms_Diffusivity(Real Di) const;
	      // thermal conductivity coefficient
	      Real non_dms_thermcond(Real lambda) const;
	  //-------------------------------------------------------------------------------------------------
	  //					Dimensionalize
	  //-------------------------------------------------------------------------------------------------
	      // pressure
	      Real dms_p(Real p_non) const;
	      // density
	      Real dms_rho(Real rho_non) const;
	      // time
	      Real dms_time(Real time_non) const;
	      // length
	      Real dms_length(Real length_non) const;
	      // velocity
	      Real dms_velocity(Real velocity_non) const;
	      // viscosity
	      Real dms_Viscosity(Real mu_non) const;
	      // scalar Diffusivity
	      Real dms_Diffusivity(Real Di_non) const;
	      // thermal conductivity coefficient
	      Real dms_thermcond(Real lambda_non) const;

	      // Dimensionless groups
	      Real Reynoldsnumber() const;
	      Real Froudenumber() const;
	      Real Webernumber() const;
	      Real Pecletnumber() const;
	      Real Schmidtnumber() const;
};
//-------------------------------------------------------------------------------------------------
//Material
//-------------------------------------------------------------------------------------------------
class Material{
	char Fluid_name[128]; 	//name of the fluid

public:
	int Mtrl_kind; 			//material kind; 0: gas, 1: water, 2:stiff gas
	Real Rgn_ind;			//indicator for region: inside interface, -1.0 or outside 1.0
	Real gamma, A, B, rho0;	//Eos Parameters and maxium sound speed; rho0 is used for barotropic fluid
	Real ass2;	// artificial speed of sound, ass^2 and ass = assfactor * u_max,
	Real R_0, lambda_0; //gas constant and heat conductivity
	Real mu_0, mu_1;	//dynamic viscosity
	Real Di;        //scalar diffusivity
	Real tension;			//surface tension coefficient
	Real gammap; //the gamma for Products, while gamma above denotes the gamma for reactant

	Real rho_0, u_0, v_0, w_0, p_0; //initial static states//+++++++++++++++++++++++++++++++++++++++++++++++
	Real rho_s, u_s, v_s, w_s, p_s; //initial states of the driving section//+++++++++++++++++++++++++++++++

	Material(){};
	void initialize(Initialization *Ini, int n);
};
//-------------------------------------------------------------------------------------------------
//user defined Initial Condition
//-------------------------------------------------------------------------------------------------
class UDFIniCondition {
	//for random number generator
	//variables
	long int idum, idum2, iy, ntab, iseed;
	long int *iv;
	//set the random seed
	void Ranils()
	{
		int j, k;

		//for random number generator
		long int in = 2147483563; 
		long int ik = 40014; 
		long int iq = 53668; 
		long int ir = 12211; 

		iseed = rand();

		//	Initial seeds for two random number generators
		idum = iseed + 123456789;
		idum2 = idum;

		//	Load the shuffle table (after 8 warm-ups)
		for( j = ntab+7; j>=0; j--) {
			k = idum/iq;
			idum = ik*(idum - k*iq) - k*ir;
			if(idum < 0) idum = idum + in;
			if(j < ntab) iv[j] = idum;
		}
		iy = iv[0];
		if(iy < 0) {
			cout<<"iy ="<<iy<<"   Wiener: Random number fails \n"; 
			exit(1);
		}
	};
	//get the random number uniform distributed in [0, 1]
	double Ranuls()
	{
		int j, k;

		//parameters
		long int in1 = 2147483563; 
		long int ik1 = 40014;
		long int iq1 = 53668;
		long int ir1 = 12211;
		long int in2 = 2147483399;
		long int ik2 = 40692;
		long int iq2 = 52774;
		long int ir2 = 3791;
		long int inm1 = in1 - 1;
		long int ndiv = 1 + inm1/ntab;
		double an = 1.0/(double)in1;

		//	Linear congruential generactor 1

		k = idum/iq1;
		idum = ik1*(idum - k*iq1) - k*ir1;
		if(idum < 0) idum += in1;

		//	Linear congruential generator 2

		k = idum2/iq2;
		idum2 = ik2*(idum2 - k*iq2) - k*ir2;
		if(idum2 < 0) idum2 += in2;

		//	Shuffling and subtracting

		j = iy/ndiv;
		iy = iv[j] - idum2;
		iv[j] = idum;

		if(iy < 1) iy += inm1;

		return an*iy;
	};
	//get two random numbers y1, y2 with guassian distribution with zero mean and variance one
	//from random numbers uniform distributed in [0, 1]
public:
	UDFIniCondition()
	{
		ntab = 32; 
		iv = new long int[ntab];
		Ranils();
	};

	~UDFIniCondition(){delete [] iv;};

	void fU_p(Real U[Emax], Real x, Real y, Real z);
	void fU_m(Real U[Emax], Real x, Real y, Real z);
	void fphi(Real &phi, Real x, Real y, Real z);

	void Gaussian(Real &y1, Real &y2, Real &y3)
	{
		Real x1, x2, x3, w;

		do {
			x1 = 2.0 * Ranuls() - 1.0;
			x2 = 2.0 * Ranuls() - 1.0;
			x3 = 2.0 * Ranuls() - 1.0;
			w = x1 * x1 + x2 * x2 + x3 * x3;
		} while ( w >= 1.0 || w == 0.0);

		w = sqrt( (-2.0 * log( w ) ) / w );
		y1 = x1 * w;
		y2 = x2 * w;
		y3 = x3 * w;
	};
};
//-------------------------------------------------------------------------------------------------
//Initialization
//-------------------------------------------------------------------------------------------------
class Initialization : public UDFIniCondition{
	//domain Size
	Real domain_length, domain_width, domain_height;
	//the minus region is a circle area with a radius

	//Time control
	Real start_time, end_time;
	Real *Timestamps;		//a list of timestamps at which fluid data will be output
	int num_of_timestamps;	//number of output files (does NOT include initial time)

	void Set_timestamps();	//Configure output timestamps
	void load_pressure_probes();
public:

	Real cntr_position_x, cntr_position_y, cntr_position_z;
	Real radius;		//radius of initial bubble/cylinder
	DTAG *RestartStamps;


	Real dx, dy, dz, dl;	//space steps in all directions
	my_int3 Res_coarsest;	//Resolutions in all directions on level 0
	// Outer domain boundaries
	BConditions  BCs[6];	//boundary condition indicators
	Real U_source[6][3];  //6 sides 3 dimensions. Can be used for Wall movement or inflow.

	Refstate refstate;
	int num_of_fluids;			//how many fluids in the simulation (1 or 2)
	Material fluid_material[2];		//fluid materials

	// Pressure probe control (set via cases.h)
	bool probes_enabled_;
	std::string probe_output_dir_;
	std::vector<PressureProbeSpec> probes_;

	//Matrix for MR
	Real vrbl[Xmax][Ymax][Zmax];	//to store cell-average values from level l
	Real pre_vrbl[Xmax][Ymax][Zmax];//to store obtained cell-average values on level l+1

	INI_FLOW *Ini_flow;

	// Initialization
	Initialization(); //constructor, output the universal parameters to screen too
	~Initialization(); //destructor
	void read_input();  //read *.inp files
	void read_case(void);// read cases.h file
	void set_dependents(void);// set (on input and case) dependent variables
	//Define the initial interface geometry
	Real initial_phi(Real x, Real y, Real z);
	//------------------OUTPUT SETTINGS--------------------------
	//--- Print Information to screen ---------------------------
	int output_step;
	Real output_period;
	
	// Getter methods for domain dimensions (used in corner detonation output)
	Real Get_domain_length() const { return domain_length; }
	Real Get_domain_width() const { return domain_width; }
	Real Get_domain_height() const { return domain_height; }

	//-------------------------------------------------------------------------------------------------
	//Restart File
	//-------------------------------------------------------------------------------------------------
	int IterationNumber;
	int restart_file;		//1: input from data file, 0: not
	int output_control_type;

	// Wall Movement:
	Real U_Wall[6][3];

	//-------------------------------------------------------------------------------------------------
	//Non-dimensionalize
	//-------------------------------------------------------------------------------------------------
	void Non_dimensionalize();

	//get time
	Real Get_start_time() const;
	Real Get_end_time() const;
	Real Get_timestamps(int n) const;
	int Get_num_of_timestamps() const;
	// Set time
	void Set_start_time(Real Time);

	// Pressure probe helpers
	const std::vector<PressureProbeSpec>& GetPressureProbes() const { return probes_; }
	bool PressureProbesEnabled() const { return probes_enabled_ && !probes_.empty(); }
	const std::string& GetProbeOutputDirectory() const { return probe_output_dir_; }
};
//-------------------------------------------------------------------------------------------------
//									Initialization of Fluid field
//-------------------------------------------------------------------------------------------------
class INI_FLOW{
public:
	Real dx,dy,dz;
	my_int3 Resolution;
	//velocity vectors
	Real ***ini_u;
	Real ***ini_v;
	Real ***ini_w;
	Real ***ini_rho;
	Real ***ini_p;
	Real ***ini_LS;

	INI_FLOW(Initialization &Ini);
	~INI_FLOW();
	void do_INI_FLOW_SETUP(Initialization &Ini);
	void spectral_initialization(Initialization &Ini);
	void Non_Dimensionalize(Initialization &Ini);
	void Dimensionalize(Initialization &Ini);

	//  void Copy_to_uv(Node * node);
	void IniRestart(Initialization &Ini);

	void Output(Real Time, int IterationNumber);
	void Create_fluidinp(Refstate &refstate);
};
//-------------------------------------------------------------------------------------------------
//Meshlevel
//-------------------------------------------------------------------------------------------------
class Meshlevel {
	int level;			//levels: be one of the integer values in [0, Lmax].
	void reset_tags();			//reset all tags to zero
public:
	my_int3 sizes;		//cell resolution at this level
	DTAG ***tags;		//Indicate the cell position. See more details in Meshlevel.cpp

	Meshlevel(){};			      //constructor
	void initialize(int l, my_int3 res);  //initialize
	void cleanup();			      //free memory
	void Update_tags(Meshlevel &child_meshlevel);		//Modify tags on parent level according to its child.

	// Update tags of the larger narrow band on child level according to the smaller narrow band on its parent level
	void Update_child_tags(Meshlevel &child_meshlevel);
	void Boundary(BConditions BCs[6]);		//Boundary reconstruction
	void tag_interface_band();	//Set tags of cells in narrow bands based on interface position
	void set_tags_by_level_set(Initialization &Ini);		//Initialize tags according to level set values
};
//-------------------------------------------------------------------------------------------------
//Mesh
//-------------------------------------------------------------------------------------------------
class Mesh {
	BConditions BCs[6];		//boundary conditions
	void initial_tags(Initialization &Ini);
	void Allocate_Mem();						//allocate memory
public:
	Meshlevel *meshlevels;
	my_int3 Resolution;					//Resolutions in all directions on the finest level
	Real dx, dy, dz, dl;				//spatial steps
	Real dtau; 							//artificial time step for extending and reinitialization
	Real response_offset; 				//Stimulus in multi-scale model

	void initialize(Initialization &Ini);			//constructor
	void cleanup();							//release memory
	void Update_tags(int level);// Update the whole tag system according to the 3-layer tag distribution (0,3,6) on the finest level
};
//-------------------------------------------------------------------------------------------------
//RegionTag
//-------------------------------------------------------------------------------------------------
class RegionTag
{
	my_int3 num_Blks;		//number of blocks in each direction
	int num_of_blocks;	//number of total blocks
	int type;			//indicate which phase the current table corresponds to. 0: positive phase, 1: negative phase

public:
	DTAG ***labels;		//block labels on the finest level. 0: pure ghost block, 1: real or mixed block

	RegionTag() {};
	void initialize(int l, my_int3 num_blks);
	void cleanup();
	void update_labels(Gridlevel &gridlevel);		//update labels
};
//-------------------------------------------------------------------------------------------------
//Packlevel
//-------------------------------------------------------------------------------------------------
class Packlevel
{
	int level;			//levels: be one of the integer values in [0, Lmax].
	my_int3 sizes;		//number of packages in each direction
	int num_of_packs;	//number of total packages

	void reset_tags();			// reset tags to zero

public:
	DTAG ***tag_pos;     //how far the package is away from interface. 3: on the interface , 2: next, 1: close, 0: far

	Packlevel() {};
	void initialize(int l, my_int3 res);
	void cleanup();
	void update(Mesh &mesh);	//update all tag_pos according to the tags in meshlevel on the same level
};
//-------------------------------------------------------------------------------------------------
//Gridlevel
//-------------------------------------------------------------------------------------------------
class Gridlevel
{
	int level;			//levels: be one of the integer values in [0, Lmax].
	int num_of_blocks;	//number of total blocks

public:

	my_int3 num_Blks;		//number of blocks in each direction

	DTAG ***fluidtype;	//tag phase type.  0: positive phase, 1: negative phase, 2: multi phase
	DTAG ***near_interface;     //how far the block is away from interface. 0: far, 1: close, 2: next, 3: on the interface
	DTAG ***Exist_by_phi;		//tag if a block should exist according to interface position. 0:no, 1:yes

	Gridlevel() {};
	void initialize(int l, my_int3 res);
	void cleanup();
	void update_near_interface(Mesh &mesh, Packlevel &packlevel);		//update near_interface and fluidtype
	void update_Exist_by_phi(Gridlevel *gridlevels);					//update Exist_by_phi
	void reset_tags();		//reset tags to 0
};
//-------------------------------------------------------------------------------------------------
//Grids
//-------------------------------------------------------------------------------------------------
class Grids
{
	int num_of_fluid;		//the number of fluids

	void rebuild_grids(Initialization &Ini, Mesh &mesh);// rebuild_grids from file

public:

	Gridlevel *gridlevels;		//arrays to store grid information on each level
	RegionTag *regiontags;		//point to different tables on the finest level
	Packlevel *packlevels;		//point to different package level
	DTAG ***overlapregions;		//tag if a block is in overlapping region or not.

	Grids() {};
	void initialize(Initialization &Ini, Mesh &mesh);	//initialize
	void cleanup();
	void Analyse_mesh(Mesh &mesh, int to_level);		// Refresh basic MR structures based on tags in meshlevel
};
//-------------------------------------------------------------------------------------------------
//Cell: a cell contains all fluid information of one point
//-------------------------------------------------------------------------------------------------
class Cell{

public:

	Real U[Emax], U1[Emax], LU[Emax];       //cell average values
	Real rho, p, u, v, w, H, c, entr, lambda, pmax, pmax2;       //states and entropy
	Real Cnsrv_U[Emax], Cnsrv_U1[Emax];		//extra conservatives near interface

	void initialize();	// initialize
	void GetStates(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2, Real gammap);		//Get States
	void GetPrimeStates(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2, Real gammap);	//get rho, u, v, w, P
	void GetOtherStates(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2, Real gammap);	//get H, c, entr
	void GetU(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2, Real gammap);				//fix pressure for water and Get U
	void CalculateU(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2, Real gammap);		//Calculate U
	void updateCnsrvU(Real frac);		//update conservative variables
	void updateExtend();				//update extended variables
	void updateBoundary(p_Cell Ocell);	//update Boundary
	void wallBoundary_x(p_Cell Ocell);	//update slip wall Boundary in x direction
	void wallBoundary_y(p_Cell Ocell);	//update slip wall Boundary in y direction
	void wallBoundary_z(p_Cell Ocell);	//update slip wall Boundary in z direction
	void noslipBoundary(p_Cell Ocell);	//update no_slip Boundary

	void Fix_rho(int Mtrl_kind, Real gamma, Real A, Real B, Real rho0, Real ass2);	//fix rho for water
	void Cavitation_p(Real gamma, Real A, Real B, Real rho0);			// fix p when cavitation occurs
	void Cavitation_c(Real gamma, Real A, Real B, Real rho0);			// fix c when cavitation occurs

	void Extend(p_Cell cellx, p_Cell celly, p_Cell cellz, Real nx, Real ny, Real nz, Real m_x, Real m_y, Real m_z); // average the variables
	void temp_Ret(); // reset variables
};
//-------------------------------------------------------------------------------------------------
//In order to minimize the Memory, cells are packed into class Cellpack
//-------------------------------------------------------------------------------------------------
class Cellpack{

public:
	Cell cells[XsizeCp][YsizeCp][ZsizeCp];	//Matrix for cell addresses
	std::atomic<int> counter;                //record how many blocks share this package at the same time
	Material* material;                        //fluid material pointer
	int type;    //tag which region this package belongs to.  0: positive phase, 1: negative phase, 2: multi phase

	// Default constructor
	Cellpack(){ counter.store(0); };

	// Copy constructor: copy contents and copy counter value (atomic is not copyable)
	Cellpack(const Cellpack &o)
	: material(o.material), type(o.type)
	{
		// copy cell array element-wise
		for(int i=0;i<XsizeCp;i++){
			for(int j=0;j<YsizeCp;j++){
				for(int k=0;k<ZsizeCp;k++){
					cells[i][j][k] = o.cells[i][j][k];
				}
			}
		}
		counter.store(o.counter.load());
	}

	// Copy assignment
	Cellpack& operator=(const Cellpack &o)
	{
		if(this!=&o){
			material = o.material;
			type = o.type;
			for(int i=0;i<XsizeCp;i++){
				for(int j=0;j<YsizeCp;j++){
					for(int k=0;k<ZsizeCp;k++){
						cells[i][j][k] = o.cells[i][j][k];
					}
				}
			}
			counter.store(o.counter.load());
		}
		return *this;
	}

	void set_material(Initialization &Ini);        //set material
	void initialize(Initialization &Ini, int level, int iCp, int jCp, int kCp);    //initialize fluid values with initial conditions

	void Cpack_to_INI_FLOW(Initialization &Ini, INI_FLOW &Ini_flow, int level, int iCp, int jCp, int kCp); // copy data from cell packs to Ini_flow

	void update_state();        // Update state values
};
//--------------------------------------------------------------------------------------------------
//Memlevel: manage memory on every level
//--------------------------------------------------------------------------------------------------
class Memlevel
{
	int level;
	my_int3 NumPackInBlock;		//number of packages in a block in each direction
	int totalnums_Cp;			//total number of the packages at current level

	my_int3 num_inner_blks;			//the max number of block in each direction

public:

	my_int3 Num_Cps;			//the max number of Cellpack in each direction

	p_Cellpack ***Cpaddrs;		//Address of Cell package
	DTAG ***Exist_by_fluid;		//Tag existence of a package based on fluid
	DTAG ***Exist_by_phi;		//Tag existence of a package based on level set
	DTAG ***Exist;				//Tag the real existence of a package

	Memlevel() {};
	void initialize(int l,  my_int3 res);
	void update_Exist(DTAG ***ExistentBlock, DTAG ***ExistentCp);	// Update Tags: if a block exists, all packages it covers also should exist
	void update_Exist(DTAG ***ExistentBlock, DTAG ***ExistentByRegion, DTAG ***ExistentCp);	// Update Tags on the finest level for different tables
	void update_Existbyfluid(int i, int j, int k);		//update Exist_by_fluid according to indices
	void cleanup();
	void reset_tags();		// Set all tags to zero
	void TagExistByFluid();	// Set Exist_by_fluid to 1

	void Copy_to_INI_FLOW(Initialization &Ini, INI_FLOW &Ini_flow); // copy data from cell packs to Ini_flow
	void Init_Cpack(Initialization &Ini);		//Initialize packages

	void Update_Cpack_type(Initialization &Ini, Grids &grid, Mesh &mesh);	// Update package type and material
	void update_state();		// Update state values on non-finest level
};
//--------------------------------------------------------------------------------------------------
//Memfluid: manage memory for all fluid data
//--------------------------------------------------------------------------------------------------
class Memfluid
{
	void Ini_Memfluid(Initialization &Ini, Grids &grid, Mesh &mesh);	//Initialize packages
public:
	int totallevels;		//total levels of the storage pyramid
	Memlevel *memlevel;		//point to every level
	Mypool<Cellpack> fluidpool;	//memory pool for all packages on all levels

	void initialize(Initialization &Ini, Grids &grid, Mesh &mesh);

	void OUT_Memfluid(Initialization &Ini, INI_FLOW &Ini_flow);

	void update(Initialization &Ini, Grids &grid, Mesh &mesh, int to_level);		 //Update pyramid

	void cleanup();
	void initialize_Existbyfluid(Grids &grid);			//initialize tags "Exist_By_Fluid"
	void Adjust_Existbyphi(Grids &grid, int to_level);	//update tags "Exist_By_phi"
	void Allocate_Mem(int to_level);					//allocate memory
	void update_memlevel(int level);					//allocate memory based on MR analysis
	void reset_Cpack_material(Initialization &Ini, Grids &grid, Mesh &mesh, int to_level);	 //Update package material

};
//-------------------------------------------------------------------------------------------------
//LScell
//-------------------------------------------------------------------------------------------------
class LScell{

	int mark_face(Real cor[3][3]);		// mark if this is a full face
	int check_face(Real cor[2][2]);		// mark if this is a full face with a 4-point stencil
	int mark_volume(Real cor[3][3][3]);	// mark if this is a full cell with a 27-point stencil
	int check_volume(Real cor[2][2][2]);// mark if this is a full cell with a 8-point stencil

	Real get_face(int level_phi, Real multi, Real cor[2][2]);			//Get area of a sub-face with adaptive refinement
	Real get_subvolume(int level_phi, Real multi, Real corner[2][2][2]);//Get volume of a sub-cell with adaptive refinement
public:

	Real H, delta, old_H; 	// volume fraction and delta function
	Real u, v, w; 			// interface velocity
	Real n_x, n_y, n_z;		// normal direction
	//switch for numerical flux in x and y direction
	//1.0: full open, 0.0: close, > 0.0 and < 1.0: partial open
	Real x_swth, y_swth, z_swth;

	//tags
	DTAG tag_unresolved;		//if the cell is unresolved
	DTAG tag_interface;			//if the cell is on interface
	DTAG tag_interface_old;		//the state of tag_interface before changing
	DTAG tag_bnd_xt;			//tag bigger narrow band
	DTAG tag_bnd_hlf;			//tag smaller narrow band
	DTAG tag_bnd_reinitial;		//tag for reinitialization
	Real ave_source[Emax];          //mixing terms
	Real exchange[Emax][2];         //interface exchanges  Real exchange[Emax][2]; 
	Real exchange_viscous[Emax];    //interface viscous exchanges

	Real phi, phi_1;	//Level set at cell corners and its intermediate values
	Real LU;			//intermediate increments
	Real phi_p, phi_m;	//intermediate values for multi-scale model
	DTAG Weight;

	LScell();
	void initialize(Real phii); //initialize apertures and volume fraction by level set roughly
	void resettags();			// reset all tags
	void resettags1();			// reset narrow band tags
	void reset_tags_unresolved();// reset unresolved tags
	void cutoff(Real cutoff);// cut off level set

	void rvamp(Real var[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z], Real dx, Real dy, Real dz, Real dl);	//calculate apertures, volume fraction
	Real get_H(Real phi, Real epsilon);									//Get fraction of volume H with simple method
	Real get_H_simple(Real phi, Real epsilon);									//Get fraction of volume H with simple method
	Real get_H(double phi, double epsilon, double Nx, double Ny);
	Real get_swth(Real phi1, Real phi2, int wh_bk1, int wb_bk2);		//Get apertures from level set on cell corners
	Real get_area(Real phii[3][3]);			//Get volume fraction of a 2D cell from level set on cell corners
	Real get_volume(Real phii[3][3][3]);	//Get volume fraction of a 3D cell from level set on cell corners
	Real get_volume(Real phii[3][3][3], int level_phi, Real multi,Real dx, int flag); // Hu. et al. CTR 2010
	Real get_area(Real phii[3][3], int level_phi, Real multi,Real dx, int flag); // Hu. et al. CTR 2010


	Real get_delta(Real phi, Real epsilon);	//Get delta-function from simple method for H

	void updateBoundary(p_LScell Ocell);			//update level set from a specific cell
	void updateBoundaryVelocity(p_LScell Ocell);	//update level set velocity from a specific cell
	void reverseBoundaryVelocity(p_LScell Ocell);	//update level set velocity from a specific cell with Wall BC
	void updateBoundaryVelocity_X(p_LScell Ocell);	//update level set velocity from a specific cell with Symmetry BC in x direction
	void updateBoundaryVelocity_Y(p_LScell Ocell);	//update level set velocity from a specific cell with Symmetry BC in y direction
	void updateBoundaryVelocity_Z(p_LScell Ocell);	//update level set velocity from a specific cell with Symmetry BC in z direction
};
//-------------------------------------------------------------------------------------------------
//LScellpack
//-------------------------------------------------------------------------------------------------
class LScellpack
{
public:
	std::atomic<int> counter;                    //record how many blocks share this package at the same time
	LScell lscells[XsizeCp][YsizeCp][ZsizeCp];    //Matrix for LS cell addresses

	LScellpack() { counter.store(0); };

	// Copy constructor and assignment to allow containers to copy LScellpack
	LScellpack(const LScellpack &o)
	{
		for(int i=0;i<XsizeCp;i++){
			for(int j=0;j<YsizeCp;j++){
				for(int k=0;k<ZsizeCp;k++){
					lscells[i][j][k] = o.lscells[i][j][k];
				}
			}
		}
		counter.store(o.counter.load());
	}
	LScellpack& operator=(const LScellpack &o)
	{
		if(this!=&o){
			for(int i=0;i<XsizeCp;i++){
				for(int j=0;j<YsizeCp;j++){
					for(int k=0;k<ZsizeCp;k++){
						lscells[i][j][k] = o.lscells[i][j][k];
					}
				}
			}
			counter.store(o.counter.load());
		}
		return *this;
	}

	void Reinitialize_update(Real cutoff);        //cut off level set
};
//-------------------------------------------------------------------------------------------------
//MemLSet: manage memory for all Level set block
//-------------------------------------------------------------------------------------------------
class MemLSet
{
	my_int3 NumPackInBlock;	//number of packages in a block in each direction
	int totalnums_Cp;		//total number of LS packages at current level
	my_int3 num_inner_blks;		//the max number of block in each direction

	DTAG ***Exist;			//statues of existence at current time step

	void Adjust_Exist(Grids &grid);		// Update "Exist"
	void initial_phi(Initialization &Ini, Mesh &mesh);	// Initialize level set
	void restart_phi(Initialization &Ini, Mesh &mesh);	// rebuild level set according to restart files
	void Allocate_Mem(Mesh &mesh);		// Allocate memory for new created LS packages and set level set
public:

	my_int3 sizes_Cp;		//the max number of Cellpack in each direction
	Real cutoff;			//threshold to cut off level set
	Real cutoff_1;			//threshold to cut off level set
	p_LScellpack ***Lscpaddrs;	//Address of Level Set Cell package
	DTAG ***Existold;			//statues of existence at last time step

	Mypool<LScellpack> lspool;

	MemLSet() {};
	void initialize(Initialization &Ini, Grids &grid, Mesh &mesh);	//initialize
	void cleanup();
	void update(Grids &grid, Mesh &mesh);		//Update MemlSet
};
//-------------------------------------------------------------------------------------------------
//Fluidnode
//-------------------------------------------------------------------------------------------------
class UDFBdyCondition
{
public:

	int Xstart, Ystart, Zstart, Xend, Yend, Zend;	//fluidnode Bound Size (the non-overlapping bounds)
	Real U_source[6][3];//6 sides 3 dimensions. Can be used for Wall movement or inflow.
	p_Cell cells[Xmax][Ymax][Zmax];	//3d matrix for cell addresses

	Material* material;		//fluid material pointer

	UDFBdyCondition(){};

	//user defined BCs
	void BC_xm(Real ctime, Node *node, int flag);
	void BC_xp(Real ctime, Node *node, int flag);
	void BC_ym(Real ctime, Node *node, int flag);
	void BC_yp(Real ctime, Node *node, int flag);
	void BC_zm(Real ctime, Node *node, int flag);
	void BC_zp(Real ctime, Node *node, int flag);
	void BC_undefined(Real ctime, Node *node, int flag);
};
//-------------------------------------------------------------------------------------------------
//Fluidnode
//-------------------------------------------------------------------------------------------------
class Fluidnode : public UDFBdyCondition
{
	//initialize fluidnode according to initial conditions
	void initialize(Node *currentnode, Initialization &Ini, int xBm_l, int xBp_l, int yBm_l, int yBp_l, int zBm_l, int zBp_l);
public:
	BConditions BCs[6];		//boundary condition indicators
	Real CalculateEkin(Real u, Real v, Real w, int Mtrl_kind);

	//current flux at boundaries
	Real flux_x[2][Emax][Y_inner][Z_inner];
	Real flux_y[2][Emax][X_inner][Z_inner];
	Real flux_z[2][Emax][X_inner][Y_inner];
	//exact flux at boundaries
	Real flux_x_exact[2][Emax][Y_inner][Z_inner];
	Real flux_y_exact[2][Emax][X_inner][Z_inner];
	Real flux_z_exact[2][Emax][X_inner][Y_inner];

	Fluidnode() {};

	void set_material(Initialization &Ini, int fluidtype);		//Set fluid material
	void initialize(Node *currentnode, Initialization &Ini, int fluidtype);		//initialize fluid variables
	void reinitialize(Node *currentnode, Initialization &Ini, int fluidtype);	//initialize fluidnode by interpolating from its parent
	void IniCnsrvU();					//Initialize conservative values
	void setBoundarySize();				//Set Bound Size
	//neighboring relationship
	//////////////////////////////////////////////
	//               zBu
	//           ----------
	//           |   5    |
	//      xBl  |0      1|   xBr
	//           |   4    |
	//           ----------
	//                zBd
	//////////////////////////////////////////////
	//////////////////////////////////////////////
	//               yBb
	//           ----------
	//           |   3    |
	//      xBl  |0      1|   xBr
	//           |   2    |
	//           ----------
	//                yBf
	//////////////////////////////////////////////
	void Boundary(Real ctime, Node *node, int flag);//physical boundary conditions

	void Boundary(Node *node, Real vrbl[Xmax][Ymax][Zmax], Real Pvrbl[Emax][Xmax][Ymax][Zmax]); //Interpolating boundaries from parent node
	void update_state();				// Renew states from cell average variables for single-phase
	void update_state(Lsetnode *lsnode);// Renew states from cell average variables for multi-phase

	//Extending variables
	void Extend(Lsetnode *lsnode, Real dx, Real dy, Real dz);	//get increment
	void updateExtend(Lsetnode *lsnode);					//Update variables
	void ExtendBoundary(Node *node, int flag);					//Update Boundary
	void Renew_U(Lsetnode *lsnode);								//Update U form extended pressure, density and velocity
	Real Get_dt(Node *node);									//Get dt for this block
	void reset_flux();											//reset all flux arrays to zeros
	void reset_LU();											//reset all LU to zeros
	void GetMaxEigen(Node *node, Real eigenvalue[15]);			//Get maximum eigenvalues for global lax-Friedrichs

	// pick out all fluidnode which need to be evolved
	void arrange_fluidnode(	int level, int iter_n, int total_level, int flag,
								int &numoftaskfluid, int num, Fluidnode_Sort *Task_fluid);

	void Time_integral_step2(Node *node, int iter_n, int total_level, int flag);					// the second sub-step of time integral
	void conservative(Node *node);						//calculate the exact flux
	void modify_U(Node *node);							//modify U according to differences between current flux and exact flux
	void Update_LU_Exchage_on_interface(Node *node);	//fix conservative variables with exchanges
};
//-------------------------------------------------------------------------------------------------
//Lsetnode
//-------------------------------------------------------------------------------------------------
class Lsetnode
{
	Real response_offset; 				//Stimulus in multi-scale model
	//exchanges on boundaries
	Real ave_source_xwall[2][Emax][Y_inner][Z_inner];
	Real ave_source_ywall[2][Emax][X_inner][Z_inner];
	Real ave_source_zwall[2][Emax][X_inner][Y_inner];

	Real ttl_exchange[Emax];			//total exchanges

public:
	int Xstart, Ystart, Zstart, Xend, Yend, Zend;	//LS node Bound Size (the non-overlapping bounds)
	BConditions BCs[6];				//boundary condition indicator
	Real dl, dx, dy, dz; 				//space steps
	Real dtau; 							//artificial time step for extending and reinitialization
	p_LScell lscells[Xmax][Ymax][Zmax];	//3d matrix for LS cell addresses

	Lsetnode() {for(int n=0; n<Emax; n++) ttl_exchange[n]=0.0;};
	void set_paras(Mesh &mesh);			//Set general parameters
	void setBoundarySize(DTAG ***Existmultifluid, int i, int j, int k, my_int3 res);//Set Bound Size
	void reset_paras();			//reset all tags
	void reset_paras1();		//reset narrow band tags
	void reset_unresolved();	//reset unresolved tags
	void Tag_unresolved_cell(int step_n);	//tag unresolved cell

	void get_corner(Real phii0[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z], Real corner[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z]);	//calculate corner values
	int mark_volume(Real cor[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z]);	// check region 
	void rvamp(Node *node);		//calculate apertures, volume fraction and normals
	void rvamp_second(Node *node);		//calculate apertures, volume fraction and normals
	void updatetags();	// build two narrow bands near interface
	void updatekeytags(int bnd);	//set tag_bnd_reinitial for reinitialization in multi-scale model

	// Get real Velocity field for computation of viscous stress
	void ViscousExchange_on_interface(Fluidnode *fluid1, Fluidnode *fluid2, Real dx, Real dy, Real dz);
	void reset_velocity();		// reset level set velocity to zero
	// interface interaction to obtain interface pressure and normal velocity and exchange quantities
	void Inter(Node *node,Fluidnode *fluid1, Fluidnode *fluid2, Real dx, Real dy, Real dz);
	//void Riemann_solver(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
	//					Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);		// Riemann_solver
	//void Riemann_solver_limit(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
	//					Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);
	//void Riemann_solver_u_eq(Cell *fluid2, Material *mater2, Real Nx, Real Ny, Real Nz, Real curv, Real &u_eq, Real &p1_eq, Real &p2_eq);
	//void Riemann_solver_limit_sound(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
	//								Real Nx, Real Ny, Real Nz, Real &u_eq, Real &P_1, Real &P_2, Real curv);

	void Riemann_solver_lambda(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real ux, Real uy, Real uz,
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);		// Riemann_solver
	void Riemann_solver(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);		// Riemann_solver
	void Riemann_solver_surface_tension(	Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &P_1, Real &P_2, Real curv); 
	void Riemann_solver_limit_sound(	Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &P_1, Real &P_2, Real curv);
	void Riemann_solver_limit_sound_free_surface(	Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &P_1, Real &P_2, Real curv);

	void Riemann_solver_limit(Cell *fluid1, Cell *fluid2, Material *mater1, Material *mater2, 
		Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);
	void Riemann_solver_u_eq(Cell *fluid2, Material *mater2, Real Nx, Real Ny, Real Nz, Real &u_eq, Real &p_eq);

	//March one sub-time step for level set convection with 2nd order Runge-Kutta method
	void Step_rk2(int flag, Real dt);
	void Eno_LU(Real dx, Real dy, Real dz);	//get increment with WENO schemes
	// Mix small cutting cells with neighbors
	void Mixing_0();													//step 0: reset arrays for storing increment
	void Mixing_1(Initialization &Ini, Fluidnode *fluid, Node *node);	//step 1: Get increment
	void Mixing_2();													//step 2: Get increment from neighboring blocks
	void Mixing_3(Fluidnode *fluid);									//step 3: Update conservative variables
	void Mixing_4(Fluidnode *fluid1, Fluidnode *fluid2);				//step 4: Update cell averages

	void ExchangeCnrsvU(Fluidnode *fluid1, Fluidnode *fluid2);	//Transfer conservative variables into the other phase
	void update_Boundary(Node *node);							//Boundary condition for LS
	void update_Boundary_Velocity(Node *node);					//Boundary condition for LS Velocity

	void Reinitialize_RoD();				// Renew region of dependence
	void Reinitialize_backup();				// backup original level set
	void Reinitialize_reset(int drct);// reset LU
	void Reinitialize_increment(int drct);	// get increment for reinitialization
	void Reinitialize_update();				// set boundaries for the outermost LS block
	void Response_offset(int flag);			// multi-scale model

	void Update_meshtags_at_finest_level(Mesh &mesh, my_int3 res);	// Update meshtags in overlapping region at the finest level by level set

	Real surface_curvature( Node *node, int i, int j, int k); // fourth order to calculate curvature
	void Singular_reconstruct_tag();
	void Singular_reconstruct_tag2();
	void Singular_reconstruct_new();
	int mark_volume(Real cor[1+2*DIM_X][1+2*DIM_Y][1+2*DIM_Z], Real eps);
};
//-------------------------------------------------------------------------------------------------
//Levelinfo
//-------------------------------------------------------------------------------------------------
class Levelinfo{

	int level;	      //at which level
	Real threshold;	      //threshold for MR analysis
	Real dx, dy, dz, dt;  //space and time steps at current level

public:

	my_int3 num_Blks;      //number of blocks in each direction

	//Memory pool pointers
	Mypool<Node> *p_Blockpool;
	Mypool<Fluidnode> *p_Fluidnodepool;
	Mypool<Lsetnode> *p_Lsetnodepool;

	int tot_num_of_blocks;		//total number of blocks at current level
	Real multiple;			//ratio of resolution (current level to the finest level)

	p_Node ***table_of_nodes;	//a table to store addresses of nodes

	int num_of_leaves;		//number of leaves
	p_Node *leaves;			//a list to store all leaves' addresses

	int num_of_nodes;		//number of occupied nodes
	p_Node *existent_nodes;		//a list to store all occupied nodes

	DTAG  ***Existent_by_phi;    //to tag the adapted structure based on level set
	DTAG  ***Existent_by_fluid;  //to tag the adapted structure based on fluid
	DTAG  ***Existent;           //the real adapted structure

	Levelinfo() {};
	void initialize(Tree *tree, Initialization &Ini, Real finest_dt, int ll, my_int3 num_inner_Blks);	// initialize
	void cleanup(MemLSet &memlset, Memfluid &memfluid);	//release memory
	void buildup(Initialization &Ini);					//Allocate memory for occupied node and set general parameters
	void update_relationship(Levelinfo *levelinfos);	//Establish relationship among each level
	void update_tags(Gridlevel &gridlevel);				//Update Existent_by_phi
	void update_Existent();								//Update Existent from L=2 to Lmax according to Level set
	void initial_fluidnode(Initialization &Ini, Grids &grid, Memfluid &memfluid);			//Initialize fluidnode
	void initial_refinefluidnode(Initialization &Ini, Grids &grid, Memfluid &memfluid);		//Initialize refined fluidnode
	void initial_lsetnode(Initialization &Ini, Grids &grid, Mesh &mesh, MemLSet &memlset);	//Allocate and initialize LSnode
	void Projection();						//update cell-averages at level l from level l+1
	void MR_analysis(Levelinfo *levelinfo, Real vrbl[Xmax][Ymax][Zmax], Real pre_vrbl[Xmax][Ymax][Zmax], Real exact[Xmax][Ymax][Zmax]);	//MR analysis
	void Update_Memfluid(Initialization &Ini, Grids &grid, Memfluid &memfluid);	//Update Exist_by_fluid in Memfluid and allocate memory
	void ini_MRA(Initialization &Ini, Levelinfo *levelinfo);	//refine node and set general parameters for child nodes

	void refinefluidnode(Initialization &Ini, Grids &grid, Memfluid &memfluid);	//Initialize fluidnode according to MR and map packages onto new created blocks
	void InirefineCnsrvU();		//Set conservative values of each new created cell

	void Update_levelinfo(Levelinfo parent);				//build up levelinfo[level] from levelinfo[level-1]
	void Update_leaf_node_info();							//Update Info at each level
	void Update_every_level_boundary_info(Grids &grid);		//modify Boundary conditions and find neighbors for each node
	void Update_OverlapBlocks(p_Node *Blockarray, int &nums);//Update the list of OverlapBlocks
	void update_state();									//Update state values at the finest level
	void reset_flux();										//reset the flux arrays to zeros in each fluidnode
	void refine_leaf_by_phi(Initialization &Ini, Mesh &mesh, Grids &grid, Memfluid &memfluid, Levelinfo *levelinfo);//refine a leaf according to level set
	void Update_multifluid_regions(Initialization &Ini, Grids &grid);	//Refresh which region a block is at and give it the corresponding material
	void reinitial_lsetnode(Mesh &mesh, Grids &grid, MemLSet &memlset);	//create level set block for new created or transferred nodes

	//if a node changes from a overlapping node to a single-phase node, delete the corresponding Level set block and ghost fluid block
	void deleteLSnode(Grids &grid, Memfluid &memfluid, MemLSet &memlset);
	void check_undeletable(Real vrbl[Xmax][Ymax][Zmax], Real pre_vrbl[Xmax][Ymax][Zmax], Real exact[Xmax][Ymax][Zmax]);//check if a node is undeletable by MR
	void delete_node(Memfluid &memfluid, MemLSet &memlset);		//delete node
};
//-------------------------------------------------------------------------------------------------
//Node
//-------------------------------------------------------------------------------------------------
class Node
{
	int num_of_fluids;			//number of fluids

public:
    // Data describing the fluid
    Real Re_1, Fr_1, We_1;// Invesere Reynolds, Froude and Weber number
    Real Pe_1, Pr_1, Sc_1;//Inverse Peclet, Prandtl, Schmidt number
    int fluidtype;			//tag which region this node belongs to.  0: positive phase, 1: negative phase, 2: multi phase
	int fluid_existence[2];		//indicate if the coresponding fluid exist. 1:exist; 0: don't exist
    Fluidnode *fluidnode[2];	//pointers to different fluidnodes
    Lsetnode *lsnode;			//point to Level set block
    int needrefine;				//tag if a node needs to be refined
    my_int3 index_min;			//coordinates of a node (the indices of its cell (4,4,4) in a uniform grid)
    int level;					//which level the node is at
    BConditions BCs[6];			//boundary condition indicator
    Real U_source[6][3];//6 sides 3 dimensions. Can be used for Wall movement or inflow.

    int exist_necessary;		//tag if the node still needs to exist
    int undeletable;			//tag if the node can be deleted
    int Need_to_creat_LSnode;	//tag if a Level set block is needed to be created
    int is_leaf;				//tag if this node is a leaf
    Real dx, dy, dz, dt;		//space and time step
    Real threshold;				//threshold for MR
    Real eigen_block[3*Emax];	//local eigenvalues in this node
    int isInVerticalChannel;	//tag if this node is in vertical channel [X_CORNER, domain_length] x [0, Y_CORNER] (1: yes, 0: no)

	Node *child[8];			//point to children
	Node *cousin[6];		//point to neighbors (at the same level)
	Node *parent;			//point to parent
	int face_indicator[6];	//if a corresponding neighbour exists (1) or not (0)

	Node () {fluidnode[0] = 0; fluidnode[1] = 0; lsnode=0; isInVerticalChannel=0;};

	void initializefluid(Levelinfo *levelinfo, int num, DTAG type);	//Allocate fluidnode for different phases and initialize them
	void fluid_indicate(DTAG type);				//Set fluid type and fluid indicators
	void linkfluidpoints(Memfluid &memfluid);	//Map cell address from package to block
	void set_material(Initialization &Ini);		//Set fluid material
	void set_dimlessGRPS(Initialization &Ini);	//Copy dimensionless groups from Initialization - Reference state
	void setfluidnode(Initialization &Ini);		//initialize fluidnode according to initial conditions
	void resetfluidnode(Initialization &Ini, DTAG type);	//initialize fluidnode by interpolating from its parent
	void IniCnsrvU();										//Initialize conservative values
	void initializelsetnode(Mesh &mesh, MemLSet &memlset);	//Map LScell address from package to block
	void updateCnsrvU();									//update conservative values
	void creat_children(Levelinfo *levelinfo);				//Allocate memory for children
	//update cell-averages according to children
	void Projection();
	void Projection(int flag, p_Cell p, p_Cell c0, p_Cell c1, p_Cell c2, p_Cell c3,
					p_Cell c4, p_Cell c5, p_Cell c6, p_Cell c7);
	//Initialize general parameters of children nodes based on their parent
	void ini_MRA(Initialization &Ini, Levelinfo *levelinfo, int ii, int jj, int kk);

	void MR_analysis(Real vrbl[Xmax][Ymax][Zmax], Real pre_vrbl[Xmax][Ymax][Zmax], Real exact[Xmax][Ymax][Zmax]);	//MR analysis
	//predict values of child level by using values from its parent level
	void prediction(int xlocal_min, int xlocal_max, int ylocal_min, int ylocal_max, int zlocal_min, int zlocal_max,
					Real U_child[Xmax][Ymax][Zmax], Real U_parent[Xmax][Ymax][Zmax]);
	int f_threshold(Real UI[Xmax][Ymax][Zmax], Real UI_exact[Xmax][Ymax][Zmax]);		//thresholding

	int f_threshold_coarsening(Real UI[Xmax][Ymax][Zmax], Real UI_exact[Xmax][Ymax][Zmax]);

	void SetBoundary(Initialization &Ini);	//Set boundary conditions for every node
	void update_Boundary(Real run_time);	//Set physical boundary conditions
	void update_Boundary(Real vrbl[Xmax][Ymax][Zmax], Real Pvrbl[Emax][Xmax][Ymax][Zmax]);	//Interpolating boundaries from parent node
	void Update_fluidnode_BS();				//Update fluidnode Bound Size
	void Update_fluidnode_BCs(int m, Grids &grid, int ii, int jj, int kk);				//Update fluidnode BCs
	void Update_levelset_BCs(Grids &grid, int ii, int jj, int kk, my_int3 res);			//Update LS node BCs
	void IsInCornerDetonation(Initialization &Ini);
	void Out_corner_detonation(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output detonation corner variables of the current node into a zone
	void Out_corner_zone1(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output zone 1: horizontal channel [0, X_CORNER] x [0, domain_width]
	void Out_corner_zone2(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output zone 2: vertical channel [X_CORNER, domain_length] x [Y_CORNER, domain_width]
	void Out_inner_wall(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree); //Output 3mm strip along inner L-corner wall (P, rho, lambda)
	void Out_explosive(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output explosive variables of the current node into a zone
	void Out_fluid(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output fluid variables of the current node into a zone
	void Out_fluid1(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);
	void Out_fluid2(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);
	void Nodegetpmax(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree);//Output fluid variables of the current node into a zone
	void Nodegetfrontp(Real Time, Initialization &Ini, Mesh &mesh, Tree *tree, Real fp[2][2], int &itr);

	//Extending values to the ghost cells
	void Extend();			//step 1: get increment
	void updateExtend();			//step 2: Update variables
	void updateExtendBoundary();	//step 3: Update Boundary

	void updateLSBoundary();		//Boundary condition for LS
	void updateBoundaryVelocity();	//Boundary condition for LS Velocity
	void Renew_Extend_U();			//Update U form extended pressure, density and velocity
	void ExchangeCnrsvU();			//Transfer conservative variables into the other phase
	void update_state();			//Renew states from cell average variables

	void ViscousExchange();			//Calculate viscous stress with the real Velocity field
	void Interaction(int step);		//interface interaction
	Real Get_dt_on_leaves();		//Get dt for time integral
	void Set_dt(Real finedt);		//modify dt
	void reset_flux();				//reset the flux arrays to zeros in each fluidnode
	void GetMaxEigen();				//Get maximum eigenvalues for global lax-friedrichs
	void SetMaxEigen(Real eigen_max[15]);	//Copy maximum eigenvalues into each node

	//pick out all fluidnode which need to be evolved and arrange them into a new list (Task_fluid).
	void Fsolver_prepare(int iter_n, int total_level, int flag, int num, Fluidnode_Sort *Task_fluid, int &numoftaskfluid);
	void Fsolver2(int iter_n, int total_level, int flag);					//the second sub-step of time integral for fluid
	void LSsolver1(int flag);			//the first sub-step of time integral for Level set
	void LSsolver2(int flag);			//the second sub-step of time integral for Level set
	void Update_meshtags(Mesh &mesh);	//Update mesh tags in overlapping region at the finest level
	void rvamp(int step);				//calculate apertures, volume fraction and normals
	void rvamp_second(int step);				//calculate apertures, volume fraction and normals

	//Mix small cutting cells with neighbors
	void Mixing_0();								//step 0: reset arrays for storing increment
	void Mixing_1(Initialization &Ini, int type);	//step 1: Get increment
	void Mixing_2();								//step 2: Get increment from neighboring blocks
	void Mixing_3(int type);						//step 3: Update conservative variables
	void Mixing_4(int type);						//step 4: Update cell averages
	void conservative();		//fix flux to keep conservation
	void modify_U();			//modify U according to differences between current flux and exact flux
	void refine_leaf(Initialization &Ini, Mesh &mesh, Grids &grid, Memfluid &memfluid, Levelinfo *levelinfo, int ii, int jj, int kk);//refine a leaf
	void refineSfluidtoTwo(Initialization &Ini, Grids &grid, Memfluid &memfluid, Levelinfo *levelinfo, int ii, int jj, int kk);//change the node from single-phase to multi-phase
	void Reinitialize(Initialization &Ini, DTAG type);			//Renew fluid indicators and materials
	void deleteDfluidtoS(Levelinfo *levelinfo, MemLSet &memlset, Memfluid &memfluid, DTAG Existbyphi, DTAG type);		//change the node from multi-phase to single-phase
	void check_undeletable(Real vrbl[Xmax][Ymax][Zmax], Real pre_vrbl[Xmax][Ymax][Zmax], Real exact[Xmax][Ymax][Zmax]);	//check if a node is undeletable by MR
	void delete_node(Levelinfo *levelinfo, MemLSet &memlset, Memfluid &memfluid);	//delete a node
	void deletechild(Levelinfo *levelinfo, MemLSet &memlset, Memfluid &memfluid);	//delete the 8 children nodes
	void cleanup(Levelinfo *levelinfo, MemLSet &memlset, Memfluid &memfluid);		//release memory
};
//-------------------------------------------------------------------------------------------------
//Tree
//-------------------------------------------------------------------------------------------------
class Tree
{
	Mesh mesh;
	Grids grid;
	Memfluid memfluid;
	MemLSet memlset;

	
	int need_extend;	//tag if it's necessary to perform extending function
	int Ite_output;		//for the name of output files
	int GPU_N;			//number of total GPU devices
	int num_of_level_real;		//real maximum level (for viscous flows, the value may be less than Lmax)

	Real finest_dt, finest_dx, finest_dy, finest_dz;  //space and time steps on the finest level
	
	Real eigen_max[15];			//eigenvalues for Global LF

	Levelinfo *levelinfo;		//Arrays to store information on each level of the dynamic data structure

	int numoftasks;		//number of leaves which need to be updated
	p_Node *Task;		//to store the list of leaves
	int numoftaskfluid;					//number of fluidnodes which need to be evolved
	Fluidnode_Sort *Task_fluid;			//to store the list of fluidnodes which need to be evolved
	int numoftaskSinglefluid;			//number of single-phase fluidnodes which need to be evolved
	Fluidnode_Sort *Task_Singlefluid;	//to store the list of single-phase fluidnodes which need to be evolved

	p_Node *OverlapBlocks;		//to store the list of overlapping nodes
	int NumofOverlapBlocks;		//number of overlapping nodes

	//CUDA version of fluid solvers
	GPUFluid *CUDAfluidsolver[MAX_GPU_COUNT];

	void Allocate_Mem_for_levelinfo(Initialization &Ini, my_int3 num_Blks);  //Allocate memory for levelinfo
	void Update_OverlapBlocks();			//Update the list of OverlapBlocks
	void update_levelinfo(int to_level);	//Update tags on each level from to_level to Lmax
	void Build_pyramid(Initialization &Ini);//build up data structure
	void refinement(Initialization &Ini, int begin_level);	//refine the whole data structure from begin_level to Lmax through MR analysis
	void refine_basic_structure(Initialization &Ini, int begin_level);	// update the basic pyramid structure according to the new interface position

	void refine_every_level(Initialization &Ini, int level);			// refine every level according to MR analysis
	void Boundary_reconstruction(int level);	//Boundary reconstruction
	void Update_states(int begin_level);		//update state values
	void Extend();			// Extend state values to the ghost cells
	void Interaction();						//interface interaction
	void ExchangeConservativeValues();		//transfer Conservative Values between two phases
	void Get_dt();							//Get dt for the domain
	void Set_dt(Real fine_dt);				//Set dt in each node
	void conservation(int to_layer);		//fix flux to keep conservation
	void reset_flux(int iter_n);			//reset flux on block boundaries
	int Get_depth(int iter_step);			//determine which level the second step of RK should be performed from
	void GetMaxEigen(int begin_level);		//Get eigenvalues for global LF
	void Rvamp_and_tag_unresolved_cell(int n, Node **OverlapBlocks, int step); // calculate apertures for all cell walls, volume fraction, normals and tag unresolved cell
	void Update_LS_Boundary(int n, Node **OverlapBlocks);	//update level set on boundaries
	void Reset_LSnodeParas(int n, Node **OverlapBlocks);	//reset tags in level set nodes
	void Reset_UnresolvedTags(int n, Node **OverlapBlocks);	//reset unresolved tags
	void Adjust_narrow_bands(int n, Node **OverlapBlocks);	//adjust narrow bands near interface
	void Mixing(Initialization &Ini, int step);				//Mix small cutting cells with neighbors
	void Update_U(Initialization &Ini);	//calculate cell-average values from conservative values and volume fraction
	void Projection();					//update cell-averages at level l from level l+1
	void Boundary();					//Boundary_reconstruction
#if CORNER_DETONATION_ENABLED
	void Reset_corner_inflow();			//Reset corner excluded region to inflow state (perbc_inter)
#endif
	void Mesh_response();				//multi-scale model
	void Mesh_response_new();				//multi-scale model
	void coarsen(int begin_level);						//coarsen the adaptive structure
	void Reinitialize_LSet(int bnd, int drc);	//Reinitialization

	struct ProbeRuntimeState {
		const PressureProbeSpec *spec = nullptr;
		Real next_sample_time = 0.0;
		bool header_written = false;
		bool location_warning = false;
	};
	std::vector<ProbeRuntimeState> probe_states;
	std::string probe_output_dir;
	bool probes_initialized = false;

	void InitializePressureProbes(const Initialization &Ini);
	bool LocateProbeCell(const PressureProbeSpec &spec, p_Node &owner, int &ii, int &jj, int &kk) const;
	Real SampleProbePressure(p_Node owner, int ii, int jj, int kk) const;
	void WriteProbeSample(const PressureProbeSpec &spec, ProbeRuntimeState &state, Real time_val, Real pressure_val);

	void solve_RK2_FLD(Initialization &Ini, int iter_n, int total_level, int step); //solve fluid by Second order RK
	void solve_RK2_LS(Initialization &Ini, int step); //solve level set by Second order RK
public:
	Real run_time;				//current computational time
	int Ite;			//number of iteration
	Fluidsolver *MyFluidsolver;
	FluidSTsolver *MyFluidSTsolver;

	//Matrix for MR
	Real vrbl[Xmax][Ymax][Zmax];		//to store cell-average values from level l
	Real Pvrbl[Emax][Xmax][Ymax][Zmax];	//to store obtained cell-average values on level l+1

	//Memory pool for node, fluidnode and Lsetnode
	Mypool<Node> Blockpool;
	Mypool<Fluidnode> Fluidnodepool;
	Mypool<Lsetnode> Lsetnodepool;

	tbb::tick_count::interval_t GPUmm;
	tbb::tick_count::interval_t CPUmm;

	Tree () {};
	Tree(Initialization &Ini);			//tree construction

	void Time_advance(Initialization &Ini, Real &Time, Real output_period);	//advance time to next output timestamp
	//void Time_integral_3RK(Initialization &Ini);
	void cleanup(Initialization &Ini);

	void output_corner_detonation(Initialization &Ini);
	void output_corner_vertical_segment(Initialization &Ini); // Output wall-adjacent samples along x=X_CORNER from y=Y_CORNER to y=Y_CORNER-3mm

	void output_inner_wall(Initialization &Ini);    // Output 3mm inner-wall strip (P, rho, lambda)

	void output_explosive(Initialization &Ini);	//output explosive test case

	void output(Initialization &Ini);	//output
	void output1(Initialization &Ini);	//output
	void output2(Initialization &Ini);
	
	void getpmax(Initialization &Ini);	//output
	
	void getfrontp(Initialization &Ini, Real fp[2][2], int &itr_p);	//output
	
	void Copy_to_Ini_flow(INI_FLOW &Ini_flow);
	void outputall(Initialization &Ini, INI_FLOW &Ini_flow, Real Time);	//output

	void output_restartfiles( Initialization &Ini ); //output restart files

	void Renew_state_MP();
	void Renew_state_SP();
	Real Renew_dt(Real limited_time_step);

	void Time_integral_2RK_MP(Initialization &Ini);
	void Time_integral_2RK_SP(Initialization &Ini);
	void SamplePressureProbes(const Initialization &Ini);
};
//-------------------------------------------------------------------------------------------------
//CPUFluid_source_terms 
//-------------------------------------------------------------------------------------------------
class CPUFluid_ST{

	int FLAG;
	//derivative for calculating viscous stress 
	Real ducx[Xmax][Ymax][Zmax], dvcy[Xmax][Ymax][Zmax], dwcz[Xmax][Ymax][Zmax];
	Real ducy[Xmax][Ymax][Zmax], dvcx[Xmax][Ymax][Zmax], dwcx[Xmax][Ymax][Zmax];
	Real ducz[Xmax][Ymax][Zmax], dvcz[Xmax][Ymax][Zmax], dwcy[Xmax][Ymax][Zmax];

	Real dphidx[Xmax][Ymax][Zmax], dphidy[Xmax][Ymax][Zmax], dphidz[Xmax][Ymax][Zmax];

	BConditions BCs[6];		//boundary condition indicators
	Real dx, dy, dz, dl, dt;	//spatial step
	Real g_x, g_y,g_z;		//gravity

	//Cell average variables and states
	Real U[Emax][Xmax][Ymax][Zmax], LU[Emax][Xmax][Ymax][Zmax];
	Real u[Xmax][Ymax][Zmax], v[Xmax][Ymax][Zmax], w[Xmax][Ymax][Zmax];
	Real uu[Xmax][Ymax][Zmax], vv[Xmax][Ymax][Zmax], ww[Xmax][Ymax][Zmax];	//velocity for computing viscosity

	//Real rho[Xmax][Ymax][Zmax], p[Xmax][Ymax][Zmax], c[Xmax][Ymax][Zmax], H[Xmax][Ymax][Zmax];	//sound and  speed enthalpy

	//Fluxes on the cell wall
	Real F_x_wall[Emax][Xmax][Ymax][Zmax], F_y_wall[Emax][Xmax][Ymax][Zmax], F_z_wall[Emax][Xmax][Ymax][Zmax];

	Fluidnode *fluidnode;			//point to fluidnode
	p_Cell (*fcells)[Ymax][Zmax];	//point to Matrix in fluidnode

	Real mu_0, mu_1, R_0, lambda_0;		//dynamic viscosity, gas constant and heat conductivity
	Real Di, tension;				//surface tension coefficient

	void PhysicalDissipation(Node *node);

public:

	CPUFluid_ST(){};				//CPUFluid constructor
	void initial(Node *node, Fluidnode *fnode);	//initialize variables from a fluidnode				
	void Step_rk2_source_terms(Node *node);		//time integral with 2nd Runge-Kutta
};
//-------------------------------------------------------------------------------------------------
// GPUFluid class removed in public subset -- depends on CUDA headers
//-------------------------------------------------------------------------------------------------

#endif

#endif
