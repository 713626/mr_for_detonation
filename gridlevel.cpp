//-------------------------------------------------------------------------------------------------
//									Function in class Gridlevel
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
void Gridlevel::initialize( int l, my_int3 res )
{
	level = l;

	int multi = powern(2,level);
	num_Blks.i = DIM_X==1 ? res.i*multi : 1;
	num_Blks.j = DIM_Y==1 ? res.j*multi : 1;
	num_Blks.k = DIM_Z==1 ? res.k*multi : 1;

	num_of_blocks = num_Blks.i*num_Blks.j*num_Blks.k;

	allocate_3d_matrix(fluidtype, num_Blks);
	allocate_3d_matrix(near_interface, num_Blks);
	allocate_3d_matrix(Exist_by_phi, num_Blks);

	reset_tags();
}
//-------------------------------------------------------------------------------------------------
// cleanup
//-------------------------------------------------------------------------------------------------
void Gridlevel::cleanup()
{
	delete_3d_matrix(fluidtype, num_Blks);
	delete_3d_matrix(near_interface, num_Blks);
	delete_3d_matrix(Exist_by_phi, num_Blks);
}
//-------------------------------------------------------------------------------------------------
// update near_interface and fluidtype
//-------------------------------------------------------------------------------------------------
void Gridlevel::update_near_interface(Mesh &mesh, Packlevel &packlevel)
{
	DTAG ***packtags = packlevel.tag_pos;
	DTAG ***meshtags = mesh.meshlevels[level].tags;

	int offx = X_inner/2 + Bwidth_X;
	int offy = Y_inner/2 + Bwidth_Y;
	int offz = Z_inner/2 + Bwidth_Z;

	int Ncpx = DIM_X==1 ? Xmax/XsizeCp : 1;
	int Ncpy = DIM_Y==1 ? Ymax/YsizeCp : 1;
	int Ncpz = DIM_Z==1 ? Zmax/ZsizeCp : 1;

	//for each block
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_Blks.i, 0, num_Blks.j, 0, num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k)
					{
						int im = i*X_Cp;
						int ip = im + Ncpx;
						int jm = j*Y_Cp;
						int jp = jm + Ncpy;
						int km = k*Z_Cp;
						int kp = km + Ncpz;

						DTAG flag = 0;
						for( int ii=im; ii<ip; ii++){
							for( int jj=jm; jj<jp; jj++)
								for( int kk=km; kk<kp; kk++)
									flag = AMAX1(flag, packtags[ii][jj][kk]);
						}
						near_interface[i][j][k] = flag;

						if(flag==1 || flag==2 || flag==3)
							fluidtype[i][j][k] = 2;
						else if (flag==0 )
							fluidtype[i][j][k] = meshtags[i*X_inner+offx][j*Y_inner+offy][k*Z_inner+offz] >= 3 ? 0 : 1;
						else
							cout<<"update_near_interface fails: L="<<level<<", i="<<i<<", j="<<j<<", k="<<k<<", flag="<<flag<<"\n";
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// update Exist_by_phi
//-------------------------------------------------------------------------------------------------
void Gridlevel::update_Exist_by_phi(Gridlevel *gridlevels)
{
//  cout<<"void Gridlevel::update_Exist_by_phi(Gridlevel *gridlevels)"<<endl;
    //if a block is near the interface, it should exist
    static affinity_partitioner ap;
    if(level == 0){
        parallel_for( blocked_range3d<int>(0, num_Blks.i, 0, num_Blks.j, 0, num_Blks.k),
            [&](const blocked_range3d<int>& r){
                for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							Exist_by_phi[i][j][k] = near_interface[i][j][k] >= 1 ? 1 : 0;
						}
            }, ap);
    }

	//if a block is near the interface, all its children should exist, too
	if(level>0){
		Gridlevel *parentgridlevels = &(gridlevels[level-1]);
		DTAG ***Parentfluidtype = parentgridlevels->fluidtype;
		my_int3 parent_num_Blks = parentgridlevels->num_Blks;

		int i_c = DIM_X==1? 2 : 1;
		int j_c = DIM_Y==1? 2 : 1;
		int k_c = DIM_Z==1? 2 : 1;

		parallel_for( blocked_range3d<int>(0, parent_num_Blks.i, 0, parent_num_Blks.j, 0, parent_num_Blks.k),
			[&](const blocked_range3d<int>& r){
				for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							int ii = i*2;
							int jj = j*2;
							int kk = k*2;
							if(Parentfluidtype[i][j][k] == 2){
								for(int t=0; t<i_c; t++){
									for(int s=0; s<j_c; s++){
										for(int m=0; m<k_c; m++){
											Exist_by_phi[ii+t][jj+s][kk+m] = 1;
										}
									}
								}
							}
							else
							{
								for(int t=0; t<i_c; t++){
									for(int s=0; s<j_c; s++){
										for(int m=0; m<k_c; m++){
											Exist_by_phi[ii+t][jj+s][kk+m] = 0;
											if(fluidtype[ii+t][jj+s][kk+m] ==2)
												cout<<"update Exist_by_phi fails: L="<<level<<", i="<<ii+t<<", j="<<jj+s<<", k="<<kk+m<<"\n";
										}
									}
								}
							}
						}
		}, ap);
	}
}
//-------------------------------------------------------------------------------------------------
// reset tags to 0
//-------------------------------------------------------------------------------------------------
void Gridlevel::reset_tags()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_Blks.i, 0, num_Blks.j, 0, num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						fluidtype[i][j][k] = 0;
						near_interface[i][j][k] = 0;
						Exist_by_phi[i][j][k] = 0;
					}
	}, ap);
}
