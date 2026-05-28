//-------------------------------------------------------------------------------------------------
//									Function in class Packlevel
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
void Packlevel::initialize( int l, my_int3 res )
{
	level = l;

	int multi = powern(2,level);
	sizes.i = DIM_X ? (res.i*multi+2*Bwidth_X)/XsizeCp : 1;
	sizes.j = DIM_Y ? (res.j*multi+2*Bwidth_Y)/YsizeCp : 1;
	sizes.k = DIM_Z ? (res.k*multi+2*Bwidth_Z)/ZsizeCp : 1;

	num_of_packs = sizes.i*sizes.j*sizes.k;

	allocate_3d_matrix(tag_pos, sizes);
	reset_tags();
}
//-------------------------------------------------------------------------------------------------
// clean up
//-------------------------------------------------------------------------------------------------
void Packlevel::cleanup()
{
	delete_3d_matrix(tag_pos, sizes);
}
//-------------------------------------------------------------------------------------------------
// reset tags to zero
//-------------------------------------------------------------------------------------------------
void Packlevel::reset_tags()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes.i, 0, sizes.j, 0, sizes.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						tag_pos[i][j][k] = 0;
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
//update all tag_pos according to the tags in meshlevel on the same level
//-------------------------------------------------------------------------------------------------
void Packlevel::update(Mesh &mesh)
{
	DTAG ***meshtags = mesh.meshlevels[level].tags;
	//for each Pack
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes.i, 0, sizes.j, 0, sizes.k),
		      [&](const blocked_range3d<int>& r){
		      for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						int im = i*XsizeCp;
						int ip = im + XsizeCp;
						int jm = j*YsizeCp;
						int jp = jm + YsizeCp;
						int km = k*ZsizeCp;
						int kp = km + ZsizeCp;

						DTAG flag = 0;
						DTAG pos;
						for( int ii=im; ii<ip; ii++){
							for( int jj=jm; jj<jp; jj++){
								for( int kk=km; kk<kp; kk++){
									pos = meshtags[ii][jj][kk];
									if(pos > 3)
										pos = 6-pos;

									flag = AMAX1(flag, pos);
								}
							}
						}
						tag_pos[i][j][k] = flag;
					}
	}, ap);
}
