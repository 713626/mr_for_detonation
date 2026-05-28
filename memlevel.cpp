//-------------------------------------------------------------------------------------------------
//									Function in class Memlevel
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
// initialize
//-------------------------------------------------------------------------------------------------
void Memlevel::initialize(int l, my_int3 res)
{
	level = l;

	//number of blocks
	num_inner_blks.i = res.i/X_inner;//Number of blocks: i.e. coarses level: res.i=8 X_inner is 8 --> size_b.i=1
	num_inner_blks.j = res.j/Y_inner;// first level of refinement: res.i=16 X_inner=8 -> size_b.i=2
	num_inner_blks.k = res.k/Z_inner;

	//number of packages
	Num_Cps.i = (res.i+2*Bwidth_X)/XsizeCp;// if  (DIM_X==1) then size_Cp.i= (resolution:i.e.8 + 2*4 = i.e. 16)/4=4 else 1
	Num_Cps.j = (res.j+2*Bwidth_Y)/YsizeCp;//with resolution = coarsest*2^level
	Num_Cps.k = (res.k+2*Bwidth_Z)/ZsizeCp;

	//Number of packages in a block (consisting of inner cells as well as boundaries)
	NumPackInBlock.i = Xmax/XsizeCp;// (X_inner=8 + 2 * Bwidth_X=2*4) =16 /4 =4
	NumPackInBlock.j = Ymax/YsizeCp;
	NumPackInBlock.k = Zmax/ZsizeCp;

	//total number of the packages at current level
	totalnums_Cp = Num_Cps.i*Num_Cps.j*Num_Cps.k;

	allocate_3d_matrix(Cpaddrs, Num_Cps);
	allocate_3d_matrix(Exist, Num_Cps);
	allocate_3d_matrix(Exist_by_fluid, Num_Cps);
	allocate_3d_matrix(Exist_by_phi, Num_Cps);

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						Exist[i][j][k] = 0;
						Exist_by_fluid[i][j][k]= 0;
						Exist_by_phi[i][j][k] = 0;
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// cleanup
//-------------------------------------------------------------------------------------------------
void Memlevel::cleanup()
{
	delete_3d_matrix(Cpaddrs, Num_Cps);
	delete_3d_matrix(Exist, Num_Cps);
	delete_3d_matrix(Exist_by_fluid, Num_Cps);
	delete_3d_matrix(Exist_by_phi, Num_Cps);
}
//-------------------------------------------------------------------------------------------------
// Set all tags to zero
//-------------------------------------------------------------------------------------------------
void Memlevel::reset_tags()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						Exist_by_fluid[i][j][k]= 0;
						Exist_by_phi[i][j][k] = 0;
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Set Exist_by_fluid to 1
//-------------------------------------------------------------------------------------------------
void Memlevel::TagExistByFluid()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
	    [&](const blocked_range3d<int>& r){
            for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
					    Exist_by_fluid[i][j][k]= 1;
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Update Tags: if a block exists, all packages it covers also should exist
//-------------------------------------------------------------------------------------------------
void Memlevel::update_Exist(DTAG ***ExistentBlock, DTAG ***ExistentCp)
{
	// TBB -Parallel:
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_inner_blks.i, 0, num_inner_blks.j, 0, num_inner_blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
				for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
					if(ExistentBlock[i][j][k]==1){
						int im = i*X_Cp;
						int jm = j*Y_Cp;
						int km = k*Z_Cp;
						int ip = im + NumPackInBlock.i;
						int jp = jm + NumPackInBlock.j;
						int kp = km + NumPackInBlock.k;
						for( int ii=im; ii<ip; ii++)
						for( int jj=jm; jj<jp; jj++)
							for( int kk=km; kk<kp; kk++)
							ExistentCp[ii][jj][kk] = 1;
					}
	}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Update Tags on the finest level for different tables
//-------------------------------------------------------------------------------------------------
void Memlevel::update_Exist(DTAG ***ExistentBlock, DTAG ***ExistentByRegion, DTAG ***ExistentCp)
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_inner_blks.i, 0, num_inner_blks.j, 0, num_inner_blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(ExistentBlock[i][j][k]==1 && ExistentByRegion[i][j][k]==1)
						{
				            int im = i*X_Cp;
				            int jm = j*Y_Cp;
				            int km = k*Z_Cp;
				            int ip = im + NumPackInBlock.i;
				            int jp = jm + NumPackInBlock.j;
				            int kp = km + NumPackInBlock.k;
				            for( int ii=im; ii<ip; ii++)
								for( int jj=jm; jj<jp; jj++)
					            	for( int kk=km; kk<kp; kk++)
					            		ExistentCp[ii][jj][kk] = 1;
			            }
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// update Exist_by_fluid according to indices
//-------------------------------------------------------------------------------------------------
void Memlevel::update_Existbyfluid(int i, int j, int k)
{
	int im = i*X_Cp;
	int jm = j*Y_Cp;
	int km = k*Z_Cp;
	int ip = im + NumPackInBlock.i;
	int jp = jm + NumPackInBlock.j;
	int kp = km + NumPackInBlock.k;
	for( int ii=im; ii<ip; ii++)
		for( int jj=jm; jj<jp; jj++)
			for( int kk=km; kk<kp; kk++)
				Exist_by_fluid[ii][jj][kk] = 1;
}
//-------------------------------------------------------------------------------------------------
// Initialize packages
//-------------------------------------------------------------------------------------------------
void Memlevel::Copy_to_INI_FLOW(Initialization &Ini, INI_FLOW &Ini_flow)
{
    int ll = AMIN1(level, Lmax);
    // TBB -Parallel:
    static affinity_partitioner ap;
    parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
        [&](const blocked_range3d<int>& r){
            for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
                for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
                    for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
                        if(Exist[i][j][k]==1){
                            Cpaddrs[i][j][k]->Cpack_to_INI_FLOW(Ini, Ini_flow, ll, i, j, k);
                        }
                    }
    }, ap);
}

void Memlevel::Init_Cpack(Initialization &Ini)//Initialize packages
{
	int ll = AMIN1(level, Lmax);
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
			// for (int i = 0; i != Num_Cps.i; i++)
			// 	for (int j = 0; j != Num_Cps.j; j++)
			// 		for (int k = 0; k != Num_Cps.k ; k++){
						if(Exist[i][j][k]==1){
							Cpaddrs[i][j][k]->initialize(Ini, ll, i, j, k);
						}
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Update package type and material
//-------------------------------------------------------------------------------------------------
void Memlevel::Update_Cpack_type(Initialization &Ini, Grids &grid, Mesh &mesh)
{
	static affinity_partitioner ap;
	if(level>=Lmax){
		parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
			[&](const blocked_range3d<int>& r){
				for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							if(Exist[i][j][k]==1){
								Cpaddrs[i][j][k]->type = level-Lmax;
								Cpaddrs[i][j][k]->set_material(Ini);
							}
						}
		}, ap);
	}
	else
	{
		DTAG ***tags = grid.packlevels[level].tag_pos;
		DTAG ***meshtags = mesh.meshlevels[level].tags;

		int offx = XsizeCp/2;
		int offy = YsizeCp/2;
		int offz = ZsizeCp/2;

		parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
			[&](const blocked_range3d<int>& r){
				for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							if(Exist[i][j][k]==1)
							{
								if(tags[i][j][k]>=2)
									Cpaddrs[i][j][k]->type = 2;
								else{
									Cpaddrs[i][j][k]->type = meshtags[i*XsizeCp+offx][j*YsizeCp+offy][k*ZsizeCp+offz] >= 3 ? 0 : 1;
								}

								Cpaddrs[i][j][k]->set_material(Ini);
							}
						}
		}, ap);
	}
}
//-------------------------------------------------------------------------------------------------
// Update state values on non-finest level
//-------------------------------------------------------------------------------------------------
void Memlevel::update_state()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, Num_Cps.i, 0, Num_Cps.j, 0, Num_Cps.k),
	[&](const blocked_range3d<int>& r){
		for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
			for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
				for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
					if(Exist[i][j][k]==1){
						Cpaddrs[i][j][k]->update_state();
                    }
				}
        }, ap);
}
