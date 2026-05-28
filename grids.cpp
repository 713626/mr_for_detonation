//-------------------------------------------------------------------------------------------------
//									Function in class Grids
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
//Initialize grids
//-------------------------------------------------------------------------------------------------
void Grids::initialize(Initialization &Ini, Mesh &mesh)
{
	//Allocate memory for packlevels
	packlevels = new Packlevel[Lmax+1];

	my_int3 num_Blks;
	num_Blks.i		= Ini.Res_coarsest.i;
	num_Blks.j		= Ini.Res_coarsest.j;
	num_Blks.k		= Ini.Res_coarsest.k;

	for(int l=0; l<=Lmax; l++){
	    packlevels[l].initialize(l, num_Blks);
	}

	//Allocate memory for gridlevels
	gridlevels = new Gridlevel[Lmax+1];
	//block resolution on level 0
	num_Blks.i	= Ini.Res_coarsest.i/X_inner;
	num_Blks.j	= Ini.Res_coarsest.j/Y_inner;
	num_Blks.k	= Ini.Res_coarsest.k/Z_inner;
	for(int l=0; l<=Lmax; l++){
		gridlevels[l].initialize(l, num_Blks);
	}

	//for multi fluid
	num_Blks.i		= gridlevels[Lmax].num_Blks.i;
	num_Blks.j		= gridlevels[Lmax].num_Blks.j;
	num_Blks.k		= gridlevels[Lmax].num_Blks.k;

	num_of_fluid = Ini.num_of_fluids;

	//Allocate memory for regiontags
	regiontags = new RegionTag[num_of_fluid];
	for(int l=0; l<num_of_fluid; l++){
		regiontags[l].initialize(l, num_Blks);
	}

	//Allocate memory for overlapregions
	allocate_3d_matrix(overlapregions, num_Blks);
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, gridlevels[Lmax].num_Blks.i, 0, gridlevels[Lmax].num_Blks.j, 0, gridlevels[Lmax].num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						overlapregions[i][j][k] = 0;
					}
	}, ap);

	// set grids according to Mesh or the input files
	if (Ini.num_of_fluids>1){
		Analyse_mesh(mesh, 0);
	}
}
//-------------------------------------------------------------------------------------------------
//release memory
//-------------------------------------------------------------------------------------------------
void Grids::cleanup()
{
	delete_3d_matrix(overlapregions, gridlevels[Lmax].num_Blks);

	for(int l=Lmax; l>=0; l--)
	{
		packlevels[l].cleanup();
		gridlevels[l].cleanup();
	}
	for(int l=0; l<num_of_fluid; l++)
		regiontags[l].cleanup();

	delete[] packlevels;
	delete[] gridlevels;
	delete[] regiontags;
}
//-------------------------------------------------------------------------------------------------
// Refresh basic MR structures based on tags in meshlevel
//-------------------------------------------------------------------------------------------------
void Grids::Analyse_mesh(Mesh &mesh, int to_level)
{
	if(to_level == 0){
		for(int l=0; l<=Lmax; l++)
			gridlevels[l].reset_tags();
	}

	//update tags in all package levels
	for(int l=Lmax; l>=to_level; l--)
		packlevels[l].update(mesh);

	//update tags in all gridlevels
	for(int l=Lmax; l>=to_level; l--)
		gridlevels[l].update_near_interface(mesh, packlevels[l]);
	for(int l=to_level; l<=Lmax; l++)
		gridlevels[l].update_Exist_by_phi(gridlevels);

	//update tags in regiontags
	for(int l=0; l<num_of_fluid; l++){
		regiontags[l].update_labels(gridlevels[Lmax]);
	}

	DTAG ***fluidtype = gridlevels[Lmax].fluidtype;
	DTAG ***Existbyphi = gridlevels[Lmax].Exist_by_phi;
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, gridlevels[Lmax].num_Blks.i, 0, gridlevels[Lmax].num_Blks.j, 0, gridlevels[Lmax].num_Blks.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						overlapregions[i][j][k] = (fluidtype[i][j][k]==2) ? 1 : 0;
					}
	}, ap);
}
