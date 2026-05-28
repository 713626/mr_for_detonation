//-------------------------------------------------------------------------------------------------
//									Function in class MemLSet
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
//initialize
//-------------------------------------------------------------------------------------------------
void MemLSet::initialize(Initialization &Ini, Grids &grid, Mesh &mesh)
{
	cutoff = BandforLevelset*mesh.dl;
	cutoff_1 = BandforLevelset*mesh.dl + mesh.dl;

	NumPackInBlock.i = Xmax/XsizeCp;
	NumPackInBlock.j = Ymax/YsizeCp;
	NumPackInBlock.k = Zmax/ZsizeCp;

	// block
	num_inner_blks.i = mesh.Resolution.i/X_inner;
	num_inner_blks.j = mesh.Resolution.j/Y_inner;
	num_inner_blks.k = mesh.Resolution.k/Z_inner;

	// Level Set Cell package
	sizes_Cp.i = (mesh.Resolution.i+2*Bwidth_X)/XsizeCp;
	sizes_Cp.j = (mesh.Resolution.j+2*Bwidth_Y)/YsizeCp;
	sizes_Cp.k = (mesh.Resolution.k+2*Bwidth_Z)/ZsizeCp;

	totalnums_Cp = sizes_Cp.i*sizes_Cp.j*sizes_Cp.k;

	allocate_3d_matrix(Lscpaddrs, sizes_Cp);
	allocate_3d_matrix(Existold, sizes_Cp);
	allocate_3d_matrix(Exist, sizes_Cp);

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes_Cp.i, 0, sizes_Cp.j, 0, sizes_Cp.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						Exist[i][j][k] = 0;
						Existold[i][j][k] = 0;
					}
	}, ap);

	//Update tags
	Adjust_Exist(grid);

	//input data form a restart file if needed
	if(Ini.restart_file == 1){
		restart_phi(Ini, mesh);
	}

	initial_phi(Ini, mesh);
}
//-------------------------------------------------------------------------------------------------
// cleanup
//-------------------------------------------------------------------------------------------------
void MemLSet::cleanup()
{
	delete_3d_matrix(Lscpaddrs, sizes_Cp);
	delete_3d_matrix(Exist, sizes_Cp);
	delete_3d_matrix(Existold, sizes_Cp);
}
//-------------------------------------------------------------------------------------------------
// Update "Exist"
//-------------------------------------------------------------------------------------------------
void MemLSet::Adjust_Exist( Grids &grid )
{
	DTAG ***overlap = grid.overlapregions;

	//#pragma omp parallel for
	for( int i=0; i<num_inner_blks.i; i++)
		for( int j=0; j<num_inner_blks.j; j++)
			for( int k=0; k<num_inner_blks.k; k++){
				if(overlap[i][j][k]==1){
					int im = i*X_Cp;
					int jm = j*Y_Cp;
					int km = k*Z_Cp;
					int ip = im + NumPackInBlock.i;
					int jp = jm + NumPackInBlock.j;
					int kp = km + NumPackInBlock.k;
					for( int ii=im; ii<ip; ii++)
						for( int jj=jm; jj<jp; jj++)
							for( int kk=km; kk<kp; kk++)
								Exist[ii][jj][kk] = 1;
				}
			}
}
//-------------------------------------------------------------------------------------------------
// Initialize level set
//-------------------------------------------------------------------------------------------------
void MemLSet::initial_phi(Initialization &Ini, Mesh &mesh)
{
	for( int i=0; i<sizes_Cp.i; i++)
		for( int j=0; j<sizes_Cp.j; j++)
			for( int k=0; k<sizes_Cp.k; k++){
				if(Exist[i][j][k]==1 && Existold[i][j][k]==0){
					Lscpaddrs[i][j][k] = lspool.malloc();
				}
			}

	Real dx = mesh.dx;
	Real dy = mesh.dy;
	Real dz = mesh.dz;
	Real offset_x = DIM_X==1 ? Bwidth_X-0.5 : 0.0;
	Real offset_y = DIM_Y==1 ? Bwidth_Y-0.5	: 0.0;
	Real offset_z = DIM_Z==1 ? Bwidth_Z-0.5 : 0.0;

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes_Cp.i, 0, sizes_Cp.j, 0, sizes_Cp.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(Exist[i][j][k]==1 && Existold[i][j][k]==0){
							Existold[i][j][k] = 1;
							//new Lscpaddrs[i][j][k]
							//initialization
							p_LScellpack currentpack = Lscpaddrs[i][j][k];
							Real offx = i*XsizeCp - offset_x;
							Real offy = j*YsizeCp - offset_y;
							Real offz = k*ZsizeCp - offset_z;

							for(int ii=0; ii<XsizeCp; ii++)
								for(int jj=0; jj<YsizeCp; jj++)
									for(int kk=0; kk<ZsizeCp; kk++)
									{
										Real x = (ii + offx)*dx;
										Real y = (jj + offy)*dy;
										Real z = (kk + offz)*dz;
										Real phii;
										Ini.fphi(phii, x, y, z);
										if(phii>cutoff) phii = cutoff;
										if(phii< -cutoff) phii = -cutoff;
										currentpack->lscells[ii][jj][kk].initialize(phii);
									}
						}
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// rebuild level set
//-------------------------------------------------------------------------------------------------
void MemLSet::restart_phi(Initialization &Ini, Mesh &mesh)
{
	//input data form a restart file if needed
	ifstream fin("./re_init/LSmemory.rst");
	fin.seekg(0);
	char Key_word[128];
	while(!fin.eof()){
		fin>>Key_word;
		if(Key_word[0]=='*'){
			if(!strcmp(Key_word, "*LSmemory")){
				p_LScellpack currentpack;
				int ii, jj, kk;
				Real phii;
				while(!fin.eof()){
					fin>>ii>>jj>>kk;
					Existold[ii][jj][kk] = 1;
					currentpack = lspool.malloc();
					Lscpaddrs[ii][jj][kk] = currentpack;

					for(int i=0; i<XsizeCp; i++)
						for(int j=0; j<YsizeCp; j++)
							for(int k=0; k<ZsizeCp; k++){
								fin>>phii;
								currentpack->lscells[i][j][k].initialize(phii);
							}
				}
				break;
			}
			else{
				cout<<"The format of file \"LSmemory.rst\" is wrong! \n";
				cout<<"It should begin with the keyword \"*LSmemory\" not \""<<Key_word<<"\"!\n";
				exit(0);
			}
		}
	}
	fin.close();
}
//-------------------------------------------------------------------------------------------------
// Allocate memory for new created LS packages and set level set
//-------------------------------------------------------------------------------------------------
void MemLSet::Allocate_Mem(Mesh &mesh)
{
	for( int i=0; i<sizes_Cp.i; i++)
		for( int j=0; j<sizes_Cp.j; j++)
			for( int k=0; k<sizes_Cp.k; k++){
				if(Exist[i][j][k]==1 && Existold[i][j][k]==0){
					Lscpaddrs[i][j][k] = lspool.malloc();
				}
			}

	DTAG ***meshtags = mesh.meshlevels[Lmax].tags;

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes_Cp.i, 0, sizes_Cp.j, 0, sizes_Cp.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(Exist[i][j][k]==1 && Existold[i][j][k]==0){
							Existold[i][j][k] = 1;
							//new Lscpaddrs[i][j][k];
							//initialization
							p_LScellpack currentpack = Lscpaddrs[i][j][k];
							int offx = i*XsizeCp;
							int offy = j*YsizeCp;
							int offz = k*ZsizeCp;

							for(int ii=0; ii<XsizeCp; ii++)
								for(int jj=0; jj<YsizeCp; jj++)
									for(int kk=0; kk<ZsizeCp; kk++)
									{
										DTAG flag = meshtags[ii+offx][jj+offy][kk+offz];
										Real phii;
										if(flag>3)
											phii = cutoff;
										else if(flag<3)
											phii = -cutoff;
										else
											cout<<"MemLSet::Allocate_Mem error!\n";

										currentpack->lscells[ii][jj][kk].initialize(phii);
									}
						}
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Update MemlSet
//-------------------------------------------------------------------------------------------------
void MemLSet::update(Grids &grid, Mesh &mesh)
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes_Cp.i, 0, sizes_Cp.j, 0, sizes_Cp.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						Exist[i][j][k] = 0;
					}
	}, ap);

	Adjust_Exist(grid);
	Allocate_Mem(mesh);
}
