//-------------------------------------------------------------------------------------------------
//									Function in class RegionTag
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
// initialize and allocate memory
//-------------------------------------------------------------------------------------------------
void RegionTag::initialize(int l, my_int3 num_blks)
{
	type = l;

	num_Blks.i		= num_blks.i;
	num_Blks.j		= num_blks.j;
	num_Blks.k		= num_blks.k;
	num_of_blocks = num_Blks.i*num_Blks.j*num_Blks.k;

	allocate_3d_matrix(labels, num_Blks);

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_Blks.i, 0, num_Blks.j, 0, num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						labels[i][j][k] = 1;
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// release memory
//-------------------------------------------------------------------------------------------------
void RegionTag::cleanup()
{
	delete_3d_matrix(labels, num_Blks);
}
//-------------------------------------------------------------------------------------------------
// update labels
//-------------------------------------------------------------------------------------------------
void RegionTag::update_labels(Gridlevel &gridlevel)
{
	DTAG ***fluidtype = gridlevel.fluidtype;
	DTAG Regiontype = 0;
	switch(type)
	{
	case 0:
		Regiontype = 0;
		break;
	case 1:
		Regiontype = 1;
		break;
	}

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, num_Blks.i, 0, num_Blks.j, 0, num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						labels[i][j][k] = 0;
						if(fluidtype[i][j][k]==2 || fluidtype[i][j][k] == Regiontype)
							labels[i][j][k] = 1;
					}
	}, ap);
}
