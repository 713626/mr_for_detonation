//-------------------------------------------------------------------------------------------------
//									Function in class Mesh
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string>
#include <cmath>
#include <float.h>
#include "glbcls.h"
#include "glbfunc.h"
#include "parallelfunc.h"

using namespace std;

//-------------------------------------------------------------------------------------------------
// Initialize
//-------------------------------------------------------------------------------------------------
void Mesh::initialize(Initialization &Ini)
{
	// resolutions on the finest level
	int multi = powern(2, Lmax);
	Resolution.i = DIM_X ? Ini.Res_coarsest.i * multi : 1;
	Resolution.j = DIM_Y ? Ini.Res_coarsest.j * multi : 1;
	Resolution.k = DIM_Z ? Ini.Res_coarsest.k * multi : 1;

	//the sizes of mesh cell
	dx = Ini.dx/multi;
	dy = Ini.dy/multi;
	dz = Ini.dz/multi;
	dl = Ini.dl/multi;

	//get BCs from the class Initiation
	for (int n=0; n<6; n++){
		BCs[n] = Ini.BCs[n];
	}

	//allocate memories
	Allocate_Mem();

	if (Ini.num_of_fluids>1){
		//output on screen
		cout<<"\n\nExtension width is "<<width_xt<<" cells.\n";
		cout<<"\n\nInteraction width is "<<width_hlf<<" cells.\n";
		cout<<"\n\nCell volumes less than "<<mx_vlm<<" need mixing.\n";

		//artificial time step for extending and reinitialization of level set
		dtau	= 0.5*dl;

		//Stimulus in multi-scale model
		response_offset = SHIFT_OFFSET*dl;

		//initialize tags
		initial_tags(Ini);
	}
}
//-------------------------------------------------------------------------------------------------
// Initialize tags according to level set values
//-------------------------------------------------------------------------------------------------
void Mesh::initial_tags(Initialization &Ini)
{
	//input data form a restart file if needed
	if(Ini.restart_file == 1){
		ifstream fin("./re_init/mesh.rst");
		fin.seekg(0);
		char Key_word[128];
		while(!fin.eof()) {
			fin>>Key_word;
			if(Key_word[0]=='*'){
				if(!strcmp(Key_word, "*mesh")){

					Meshlevel *meshlevel;
					int flag;
					for(int ll=Lmax; ll>=0; ll--){
						meshlevel = &(meshlevels[ll]);
						my_int3 sizes = meshlevel->sizes;
						DTAG ***tags = meshlevel->tags;

						for( int i=0; i<sizes.i; ++i)
							for( int j=0; j<sizes.j; ++j)
								for( int k=0; k<sizes.k; ++k){
									fin>>flag;
									tags[i][j][k] = DTAG(flag);
								}		
					}
					break;
				}
				else{
					cout<<"The format of file \"mesh.rst\" is wrong! \n";
					cout<<"It should begin with the keyword \"*mesh\" not \""<<Key_word<<"\"!\n";
					exit(0);
				}
			}
		}
		fin.close();
	}
	else
	{
		for(int ll=Lmax; ll>=0; ll--){
			meshlevels[ll].set_tags_by_level_set(Ini);  //meshlevels[ll].set_tags_by_level_set(Ini, Ini_flow);
		}
	}

	Update_tags(0);
}
//-------------------------------------------------------------------------------------------------
// Update the whole tag system according to the 3-layer tag distribution (0,3,6) on the finest level
//-------------------------------------------------------------------------------------------------
void Mesh::Update_tags(int tolevel)
{
	//make all levels contain the so-called 3-layer tag distribution
	meshlevels[Lmax].Boundary(BCs);
	for(int ll=Lmax-1; ll>=tolevel; ll--){
		meshlevels[ll].Update_tags(meshlevels[ll+1]);
		meshlevels[ll].Boundary(BCs);
	}

	//modify tags in narrow bands
	for(int ll=tolevel; ll<=Lmax; ll++){
		if(ll>0) meshlevels[ll-1].Update_child_tags(meshlevels[ll]);
		meshlevels[ll].tag_interface_band();
		meshlevels[ll].Boundary(BCs);
	}
}
//-------------------------------------------------------------------------------------------------
//Allocate_Memory
//-------------------------------------------------------------------------------------------------
void Mesh::Allocate_Mem()
{
	meshlevels = new Meshlevel[Lmax+1];
	for(int ll=0; ll<=Lmax; ll++){
		meshlevels[ll].initialize(ll, Resolution);
	}
}
//-------------------------------------------------------------------------------------------------
//release memory
//-------------------------------------------------------------------------------------------------
void Mesh::cleanup()
{
	for(int ll=0; ll<=Lmax; ll++){
		meshlevels[ll].cleanup();
	}
	delete[] meshlevels;
}
