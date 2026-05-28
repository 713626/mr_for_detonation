//-------------------------------------------------------------------------------------------------
//								Function in class Memfluid
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string.h>
#include <cmath>
#include <float.h>
#include "glbcls.h"
#include "glbfunc.h"
#include "parallelfunc.h"

using namespace std;
//-------------------------------------------------------------------------------------------------
// Initialize
//-------------------------------------------------------------------------------------------------
void Memfluid::initialize(Initialization &Ini, Grids &grid, Mesh &mesh)
{
	totallevels = Lmax + Ini.num_of_fluids; 
	memlevel = new Memlevel[totallevels];

	my_int3 sizes;
	sizes.i		= Ini.Res_coarsest.i;
	sizes.j		= Ini.Res_coarsest.j;
	sizes.k		= Ini.Res_coarsest.k;

	for(int l=0; l<totallevels; l++){
		memlevel[l].initialize(l, sizes);
		if(l<Lmax){
			sizes.i = DIM_X ? sizes.i*2 : 1;
			sizes.j = DIM_Y ? sizes.j*2 : 1;
			sizes.k = DIM_Z ? sizes.k*2 : 1;
		}
	}

	//update tags
	initialize_Existbyfluid(grid);
	Adjust_Existbyphi(grid, 0);

	//Allocate Memory
	if (Ini.restart_file==1)
	{
		ifstream fin("./re_init/fluidCPexistent.rst");
		fin.seekg(0);
		char Key_word[128];
		while(!fin.eof()) {
			fin>>Key_word;
			if(Key_word[0]=='*'){
				if(!strcmp(Key_word, "*fluidCPexistent")){
					p_Cellpack ***Cpaddrs;
					DTAG ***Exist;
					int flag;
					for(int l=0; l<totallevels; l++)
					{
						Exist	= memlevel[l].Exist;
						Cpaddrs	= memlevel[l].Cpaddrs;
						for( int i=0; i<memlevel[l].Num_Cps.i; ++i){
							for( int j=0; j<memlevel[l].Num_Cps.j; ++j){
								for( int k=0; k<memlevel[l].Num_Cps.k; ++k){
									fin>>flag;
									Exist[i][j][k] = DTAG(flag);
									if(flag == 1){
										Cpaddrs[i][j][k] = fluidpool.malloc();
									}
								}
							}
						}
					}
					break;
				}
				else{
					cout<<"The format of file \"fluidCPexistent.rst\" is wrong! \n";
					cout<<"It should begin with the keyword \"*fluidCPexistent\" not \""<<Key_word<<"\"!\n";
					exit(0);
				}
			}
		}
		fin.close();
	}

	Allocate_Mem(0);
	reset_Cpack_material(Ini, grid, mesh, 0);
	Ini_Memfluid(Ini, grid, mesh);

}	//Initialize packages
//-------------------------------------------------------------------------------------------------
// cleanup
//-------------------------------------------------------------------------------------------------
void Memfluid::cleanup()
{
	for(int l=0; l<totallevels; l++){
		memlevel[l].cleanup();
	}
	delete[] memlevel;
}
//-------------------------------------------------------------------------------------------------
// Initialize tags "Exist_By_Fluid"
//-------------------------------------------------------------------------------------------------
void Memfluid::initialize_Existbyfluid(Grids &grid)
{
	//there are at least 2 levels for MR analysis
	if(Lmax<=1)
	{
		for(int l=Lmax; l<totallevels; l++)
		{
			memlevel[l].update_Exist(grid.regiontags[l-Lmax].labels, memlevel[l].Exist_by_fluid);
		}

		for(int l=0; l<Lmax; l++)
		{
			memlevel[l].TagExistByFluid();
		}
	}
	else
	{
		//bulid up level 0 and level 1;
		for(int l=0; l<=1; l++){
			memlevel[l].TagExistByFluid();
		}
	}
}
//-------------------------------------------------------------------------------------------------
// update tags "Exist_By_phi"
//-------------------------------------------------------------------------------------------------
void Memfluid::Adjust_Existbyphi( Grids &grid, int to_level )
{
	//To felix: it's not necessary to set these tags on level Lmax. See line:180. Tags on Lmax and Lmax+1 will be set there. 
	for(int l=to_level; l<Lmax; l++)
    {
        memlevel[l].update_Exist(grid.gridlevels[l].Exist_by_phi, memlevel[l].Exist_by_phi);
    }

	DTAG ***ExistentBlock = grid.gridlevels[Lmax].Exist_by_phi;
	DTAG ***ExistentbyRegion;
	for(int l=Lmax; l<totallevels; l++)
	{
		ExistentbyRegion = grid.regiontags[l-Lmax].labels;
		memlevel[l].update_Exist(ExistentBlock, ExistentbyRegion, memlevel[l].Exist_by_phi);
	}
}
//-------------------------------------------------------------------------------------------------
// Allocate memory
//-------------------------------------------------------------------------------------------------
void Memfluid::Allocate_Mem(int to_level)
{
	DTAG ***Exist_by_fluid, ***Exist_by_phi, ***Exist;
	for(int l=to_level; l<totallevels; l++)
	{
		Exist_by_fluid	= memlevel[l].Exist_by_fluid;
		Exist_by_phi	= memlevel[l].Exist_by_phi;
		Exist			= memlevel[l].Exist;

		for( int i=0; i<memlevel[l].Num_Cps.i; ++i){
			for( int j=0; j<memlevel[l].Num_Cps.j; ++j){
				for( int k=0; k<memlevel[l].Num_Cps.k; ++k){
					if((Exist_by_fluid[i][j][k]==1 || Exist_by_phi[i][j][k]==1)&& Exist[i][j][k] == 0){
						Exist[i][j][k] = 1;
						memlevel[l].Cpaddrs[i][j][k] = fluidpool.malloc();
					}
				}
			}
		}
	}
}
//-------------------------------------------------------------------------------------------------
// Allocate memory based on MR analysis
//-------------------------------------------------------------------------------------------------
void Memfluid::update_memlevel(int level)
{
	DTAG ***Exist_by_fluid = memlevel[level].Exist_by_fluid;
	DTAG ***Exist = memlevel[level].Exist;

	for( int i=0; i<memlevel[level].Num_Cps.i; ++i){
		for( int j=0; j<memlevel[level].Num_Cps.j; ++j){
			for( int k=0; k<memlevel[level].Num_Cps.k; ++k){
				if(Exist_by_fluid[i][j][k]==1 && Exist[i][j][k]==0){
					Exist[i][j][k] = 1;
					memlevel[level].Cpaddrs[i][j][k] = fluidpool.malloc();
				}
			}
		}
	}
}
//-------------------------------------------------------------------------------------------------
// Initialize packages
//-------------------------------------------------------------------------------------------------
void Memfluid::OUT_Memfluid(Initialization &Ini, INI_FLOW &Ini_flow)
{
	int ll=totallevels-1;

	for(int l=totallevels-1; l>=0; l--)//fex: single fluid:->totallevels:1
	{
		memlevel[ll].Copy_to_INI_FLOW(Ini, Ini_flow);
	}
}

void Memfluid::Ini_Memfluid(Initialization &Ini, Grids &grid, Mesh &mesh)
{
	//input data form a restart file if needed
	if(Ini.restart_file == 1){
		ifstream fin("./re_init/fluidmemory.rst");
		fin.seekg(0);
		char Key_word[128];
		while(!fin.eof()) {
			fin>>Key_word;
			if(Key_word[0]=='*'){
				if(!strcmp(Key_word, "*fluidmemory")){
					Memlevel *c_memlevel;
					p_Cellpack currentCp;
					int level, ii, jj, kk, flag, type;
					p_Cell currentCell;
					Real gamma, A, B, rho0, ass2;
					int Mtrl_kind;
					Material *material;
					while(!fin.eof()){
						fin>>level>>ii>>jj>>kk;
						c_memlevel = &(memlevel[level]);
						if(c_memlevel->Exist[ii][jj][kk]==1){
							currentCp = c_memlevel->Cpaddrs[ii][jj][kk];
							currentCp->set_material(Ini);
							
							material = currentCp->material;
							gamma	= material->gamma;
							A		= material->A;
							B		= material->B;
							rho0		= material->rho0;
							Mtrl_kind	= material->Mtrl_kind;
							ass2	= material->ass2;

							if (level>=Lmax)
							{
								type = currentCp->type;
								Real fraction;
								for(int i=0; i<XsizeCp; i++)
									for(int j=0; j<YsizeCp; j++)
										for(int k=0; k<ZsizeCp; k++){
											currentCell = &(currentCp->cells[i][j][k]);
											fin>>currentCell->U[0];
											fin>>currentCell->U[1];
											fin>>currentCell->U[2];
											fin>>currentCell->U[3];
											fin>>currentCell->U[4];
											//initialize
											currentCell->initialize();

											fin>>flag;
											if (flag==1){
												fraction = type==0 ? 1.0 : 0.0;
												currentCell->updateCnsrvU(fraction);
											} 
											else if(flag==-1){
												fraction = type==1 ? 1.0 : 0.0;
												currentCell->updateCnsrvU(fraction);
											}
											else{
												fin>>currentCell->Cnsrv_U[0];
												fin>>currentCell->Cnsrv_U[1];
												fin>>currentCell->Cnsrv_U[2];
												fin>>currentCell->Cnsrv_U[3];
												fin>>currentCell->Cnsrv_U[4];
											}
										}
							}
							else{
								for(int i=0; i<XsizeCp; i++)
									for(int j=0; j<YsizeCp; j++)
										for(int k=0; k<ZsizeCp; k++){
											currentCell = &(currentCp->cells[i][j][k]);
											fin>>currentCell->U[0];
											fin>>currentCell->U[1];
											fin>>currentCell->U[2];
											fin>>currentCell->U[3];
											fin>>currentCell->U[4];

											//initialize
											currentCell->initialize();
										}
							}
						}
						else
						{
							cout<<"Fluid cell package ("<<ii<<","<<jj<<","<<kk<<") on level "<<level<<" doesn't exist according to reconstructed \"mesh\"!\n";
							cout<<"Please check it!\n";
							exit(0);
						}
					}
					break;
				}
				else{
					cout<<"The format of file \"fluidmemory.rst\" is wrong! \n";
					cout<<"It should begin with the keyword \"*fluidmemory\" not \""<<Key_word<<"\"!\n";
					exit(0);
				}
			}
		}
		fin.close();
	}
	else
	{
		for(int l=totallevels-1; l>=0; l--){
			memlevel[l].Init_Cpack(Ini);
		}
	}
}
//-------------------------------------------------------------------------------------------------
// Update package material
//-------------------------------------------------------------------------------------------------
void Memfluid::reset_Cpack_material(Initialization &Ini, Grids &grid, Mesh &mesh, int to_level)
{
	for(int l=totallevels-1; l>=to_level; l--){
		memlevel[l].Update_Cpack_type(Ini, grid, mesh);
	}
}
//-------------------------------------------------------------------------------------------------
// Update pyramid
//-------------------------------------------------------------------------------------------------
void Memfluid::update(Initialization &Ini, Grids &grid, Mesh &mesh, int to_level)
{
	for(int l=totallevels-1; l>=to_level; l--)
		memlevel[l].reset_tags();

	initialize_Existbyfluid(grid);
	Adjust_Existbyphi(grid, to_level);
	Allocate_Mem(to_level);
	reset_Cpack_material(Ini, grid, mesh, to_level);

	//Initialize the new created packages in the overlapping region
	Memlevel *level1 = &(memlevel[Lmax]);
	//#if(NUM_OF_PHASES>1)
	Memlevel *level2 = &(memlevel[Lmax+1]);
	//#endif

	//static affinity_partitioner ap;
	//parallel_for( blocked_range3d<int>(0, level1->Num_Cps.i, 0, level1->Num_Cps.j, 0, level1->Num_Cps.k),
	//    [&](const blocked_range3d<int>& r){
	//	    for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
	//		    for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
	//			    for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
	//				    if(level1->Exist[i][j][k]==1 && level2->Exist[i][j][k]==1)
	//				    {
	//					    if(level1->Cpaddrs[i][j][k]->counter == 0)
	//						    level1->Cpaddrs[i][j][k]->initialize(Ini, Lmax, i, j, k);
	//					    if(level2->Cpaddrs[i][j][k]->counter == 0)
	//							level2->Cpaddrs[i][j][k]->initialize(Ini, Lmax, i, j, k);
	//				    }
	//			    }
 //   }, ap);

	//Initialize the new created packages in the overlapping region
	#if(NUM_OF_PHASES>1)
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, level1->Num_Cps.i, 0, level1->Num_Cps.j, 0, level1->Num_Cps.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(level1->Exist[i][j][k]==1 && level2->Exist[i][j][k]==1)
						{
							if(level1->Cpaddrs[i][j][k]->counter == 0)
								level1->Cpaddrs[i][j][k]->initialize(Ini, Lmax, i, j, k);
							if(level2->Cpaddrs[i][j][k]->counter == 0)
								level2->Cpaddrs[i][j][k]->initialize(Ini, Lmax, i, j, k);
						}
					}
	}, ap);
	#else
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, level1->Num_Cps.i, 0, level1->Num_Cps.j, 0, level1->Num_Cps.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(level1->Exist[i][j][k]==1)
						{
							if(level1->Cpaddrs[i][j][k]->counter == 0)
								level1->Cpaddrs[i][j][k]->initialize(Ini, Lmax, i, j, k);
						}
					}
	}, ap);
	#endif
}
