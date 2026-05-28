//-------------------------------------------------------------------------------------------------
//									Function in class Meshlevel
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
//*************************************************************************************************
//* Description of Tags in this class meshlevel.
//*
//*                  phase1(phi<0)       Interface             phase2(phi>0)
//*        ----------------------------------|------------------------------------
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        |          0        |   1   |  2  3  4  |   5   |        6            |
//*        --------------------|-------|-----|-----|-------|----------------------
//* 0: the cell is in phase1 and far away from interface. (dis> 5 cells)
//* 1: the cell is in phase1 and close to interface. (2 cells <dis< 5 cells)
//* 2: the cell is in phase1 and next to interface.  (dis< 2 cells)
//* 3: the cell is on the interface.
//* 4: the cell is in phase2 and next to interface.  (dis< 2 cells)
//* 5: the cell is in phase2 and close to interface. (2 cells <dis< 5 cells)
//* 6: the cell is in phase2 and far away from interface. (dis> 5 cells)
//*************************************************************************************************
//-------------------------------------------------------------------------------------------------
// initialize
//-------------------------------------------------------------------------------------------------
void Meshlevel::initialize(int l, my_int3 res)
{
	level = l;

	int multi = powern(2,Lmax-level);
	sizes.i = DIM_X ? res.i/multi + 2*Bwidth_X : 1;
	sizes.j = DIM_Y ? res.j/multi + 2*Bwidth_Y : 1;
	sizes.k = DIM_Z ? res.k/multi + 2*Bwidth_Z : 1;

	allocate_3d_matrix(tags, sizes);
	reset_tags();
}
//-------------------------------------------------------------------------------------------------
// deallocate memory
//-------------------------------------------------------------------------------------------------
void Meshlevel::cleanup()
{
	delete_3d_matrix(tags, sizes);
}
//-------------------------------------------------------------------------------------------------
//	Boundary reconstruction
//  Add your own Boundary Condition with a special label
//-------------------------------------------------------------------------------------------------
void Meshlevel::Boundary(BConditions BCs[6])
{
	static affinity_partitioner ap;
	//x-
	#if (DIM_X==1)
	switch(BCs[0])
	{
		case Symmetry:		//the rigid wall conditions
		case Wall:	//the no-slip conditions
			{
				int offset = 2*Bwidth_X-1;
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=0; i<Bwidth_X; i++){
								tags[i][j][k] = tags[offset-i][j][k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int offset = sizes.i-2*Bwidth_X;
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=0; i<Bwidth_X; i++){
								tags[i][j][k] = tags[i+offset][j][k];
						}
					}
				}, ap);
			}
			break;
		case Inflow:    //the inflow conditions
			break;
		case Outflow:   //the outflow conditions
			{
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=0; i<Bwidth_X; i++){
								tags[i][j][k] = tags[Bwidth_X][j][k];
						}
					}
				}, ap);
			}
			break;
		default:
			break;
	}
	//x+
	switch(BCs[1])
	{
		case Wall:  //the rigid wall conditions
		case Symmetry:		//the no-slip conditions
			{
				int i_begin = sizes.i-Bwidth_X;
				int i_end = sizes.i;
				int offset = 2*sizes.i-1-2*Bwidth_X;
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=i_begin; i<i_end; i++){
								tags[i][j][k] = tags[offset-i][j][k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int i_begin = sizes.i-Bwidth_X;
				int i_end = sizes.i;
				int offset = sizes.i-2*Bwidth_X;
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=i_begin; i<i_end; i++){
								tags[i][j][k] = tags[i-offset][j][k];
							}
						}
				}, ap);
			}
			break;
		case Inflow:		//the inflow conditions
			break;
		case Outflow:		//the outflow conditions
			{
				int i_begin = sizes.i-Bwidth_X;
				int i_end = sizes.i;
				int offset = sizes.i-Bwidth_X-1;
				parallel_for( blocked_range2d<int>(0, sizes.j, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int i=i_begin; i<i_end; i++){
								tags[i][j][k] = tags[offset][j][k];
							}
						}
				}, ap);
			}
			break;
		default:
			break;
	}
	#endif

	//y-
	#if (DIM_Y==1)
	switch(BCs[2])
	{
		case Wall:  //the rigid wall conditions
		case Symmetry:		//the no-slip conditions
			{
				int offset = 2*Bwidth_Y-1;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=0; j<Bwidth_Y; j++){
								tags[i][j][k] = tags[i][offset-j][k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int offset = sizes.j-2*Bwidth_Y;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=0; j<Bwidth_Y; j++){
								tags[i][j][k] = tags[i][j+offset][k];
						}
					}
				}, ap);
			}
			break;
		case Inflow:	 //the inflow conditions
			break;
		case Outflow:    //the outflow conditions
			{
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=0; j<Bwidth_Y; j++){
								tags[i][j][k] = tags[i][Bwidth_Y][k];
						}
					}
				}, ap);
			}
			break;
	}
	//y+
	switch(BCs[3])
	{
		case Wall:  //the rigid wall conditions
		case Symmetry:		//the no-slip conditions
			{
				int j_begin = sizes.j-Bwidth_Y;
				int j_end = sizes.j;
				int offset = 2*sizes.j-1-2*Bwidth_Y;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=j_begin; j<j_end; j++){
								tags[i][j][k] = tags[i][offset-j][k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int j_begin = sizes.j-Bwidth_Y;
				int j_end = sizes.j;
				int offset = sizes.j-2*Bwidth_Y;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=j_begin; j<j_end; j++){
								tags[i][j][k] = tags[i][j-offset][k];
							}
						}
				}, ap);
			}
			break;
		case Inflow:    //the inflow conditions
			break;
		case Outflow:    //the outflow conditions
			{
				int j_begin = sizes.j-Bwidth_Y;
				int j_end = sizes.j;
				int offset = sizes.j-Bwidth_Y-1;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.k), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
							for(int j=j_begin; j<j_end; j++){
								tags[i][j][k] = tags[i][offset][k];
							}
						}
				}, ap);
			}
			break;
	}
	#endif

	//z-
	#if (DIM_Z==1)
	switch(BCs[4])
	{
		case Wall:  //the rigid wall conditions
		case Symmetry:		//the no-slip conditions
			{
				int offset = 2*Bwidth_Z-1;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=0; k<Bwidth_Z; k++){
								tags[i][j][k] = tags[i][j][offset-k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int offset = sizes.k-2*Bwidth_Z;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=0; k<Bwidth_Z; k++){
								tags[i][j][k] = tags[i][j][k+offset];
						}
					}
				}, ap);
			}
			break;
		case Inflow:     //the inflow conditions
			break;
		case Outflow:    //the outflow conditions
			{
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=0; k<Bwidth_Z; k++){
								tags[i][j][k] = tags[i][j][Bwidth_Z];
						}
					}
				}, ap);
			}
			break;
	}
	//z+
	switch(BCs[5])
	{
		case Wall:  //the rigid wall conditions
		case Symmetry:	//the no-slip conditions
			{
				int k_begin = sizes.k-Bwidth_Z;
				int k_end = sizes.k;
				int offset = 2*sizes.k-1-2*Bwidth_Z;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=k_begin; k<k_end; k++){
								tags[i][j][k] = tags[i][j][offset-k];
							}
						}
				}, ap);
			}
			break;
		case Periodic:    //the periodic conditions
			{
				int k_begin = sizes.k-Bwidth_Z;
				int k_end = sizes.k;
				int offset = sizes.k-2*Bwidth_Z;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=k_begin; k<k_end; k++){
								tags[i][j][k] = tags[i][j][k-offset];
							}
						}
				}, ap);
			}
			break;
		case Inflow:     //the inflow conditions
			break;
		case Outflow:    //the outflow conditions
			{
				int k_begin = sizes.k-Bwidth_Z;
				int k_end = sizes.k;
				int offset = sizes.k-Bwidth_Z-1;
				parallel_for( blocked_range2d<int>(0, sizes.i, 0, sizes.j), [&](const blocked_range2d<int>& r){
					for( int i=r.rows().begin(); i!=r.rows().end(); ++i)
						for( int j=r.cols().begin(); j!=r.cols().end(); ++j){
							for(int k=k_begin; k<k_end; k++){
								tags[i][j][k] = tags[i][j][offset];
							}
						}
				}, ap);
			}
			break;
	}
	#endif
}
//-------------------------------------------------------------------------------------------------
//Set tags of cells in narrow band based on interface position
//-------------------------------------------------------------------------------------------------
void Meshlevel::tag_interface_band()
{
	int i_l, i_r, j_d, j_u, k_f, k_b;
	if(level == 0)
	{
		int width_interface = 5;		//half of the larger narrow band
		for( int i=0; i<sizes.i; i++)
			for( int j=0; j<sizes.j; j++)
				for( int k=0; k<sizes.k; k++){
					if(tags[i][j][k]==3)
					{
						i_l = AMAX1(i - width_interface, 0);
						i_r = AMIN1(i + width_interface, sizes.i-1);
						j_d = AMAX1(j - width_interface, 0);
						j_u = AMIN1(j + width_interface, sizes.j-1);
						k_b = AMAX1(k - width_interface, 0);
						k_f = AMIN1(k + width_interface, sizes.k-1);

						for(int i_tag = i_l; i_tag <= i_r; i_tag ++){
							for(int j_tag = j_d; j_tag <= j_u; j_tag ++){
								for(int k_tag = k_b; k_tag <= k_f; k_tag ++){
									if (tags[i_tag][j_tag][k_tag]>3)
										tags[i_tag][j_tag][k_tag] = 5;
									if (tags[i_tag][j_tag][k_tag]<3)
										tags[i_tag][j_tag][k_tag] = 1;
								}
							}
						}
					}
				}
	}

	int width_interface = 2;		//half of the smaller narrow band
	for( int i=0; i<sizes.i; i++)
		for( int j=0; j<sizes.j; j++)
			for( int k=0; k<sizes.k; k++){
				if(tags[i][j][k]==3)
				{
					i_l = AMAX1(i - width_interface, 0);
					i_r = AMIN1(i + width_interface, sizes.i-1);
					j_d = AMAX1(j - width_interface, 0);
					j_u = AMIN1(j + width_interface, sizes.j-1);
					k_b = AMAX1(k - width_interface, 0);
					k_f = AMIN1(k + width_interface, sizes.k-1);

					for(int i_tag = i_l; i_tag <= i_r; i_tag ++){
						for(int j_tag = j_d; j_tag <= j_u; j_tag ++){
							for(int k_tag = k_b; k_tag <= k_f; k_tag ++){
								if (tags[i_tag][j_tag][k_tag]>3)
									tags[i_tag][j_tag][k_tag] = 4;
								if (tags[i_tag][j_tag][k_tag]<3)
									tags[i_tag][j_tag][k_tag] = 2;
							}
						}
					}
				}
		}
}
//-------------------------------------------------------------------------------------------------
//Reset all tags to 6
//-------------------------------------------------------------------------------------------------
void Meshlevel::reset_tags()
{
	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(0, sizes.i, 0, sizes.j, 0, sizes.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k)
						tags[i][j][k] = 6;
	}, ap);
}
//-------------------------------------------------------------------------------------------------
//	Modify tags on parent level according to its child.
//	If all its child cells have the same values, the tag of the current cell should be equal to this value (6 or 0)
//  else it should be 3.
//-------------------------------------------------------------------------------------------------
void Meshlevel::Update_tags(Meshlevel &child_meshlevel)
{
	int i_c = DIM_X==1? 2 : 1;
	int j_c = DIM_Y==1? 2 : 1;
	int k_c = DIM_Z==1? 2 : 1;

	DTAG ***Child_tags = child_meshlevel.tags;

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(Bwidth_X, sizes.i-Bwidth_X, Bwidth_Y, sizes.j-Bwidth_Y, Bwidth_Z, sizes.k-Bwidth_Z),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						int ii=2*i-Bwidth_X;
						int jj=2*j-Bwidth_Y;
						int kk=2*k-Bwidth_Z;
						bool flag_p = true;
						bool flag_m = true;
						for(int t=0; t<i_c; t++){
							for(int s=0; s<j_c; s++){
								for(int m=0; m<k_c; m++){
									flag_p = flag_p && (Child_tags[ii+t][jj+s][kk+m]==6);
									flag_m = flag_m && (Child_tags[ii+t][jj+s][kk+m]==0);
								}
							}
						}
						if(flag_p)
							tags[i][j][k] = 6;
						else if(flag_m)
							tags[i][j][k] = 0;
						else
							tags[i][j][k] = 3;

					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Update tags of the larger narrow band on child level according to the smaller narrow band on its parent level
//-------------------------------------------------------------------------------------------------
void Meshlevel::Update_child_tags(Meshlevel &child_meshlevel)
{
	int i_c = DIM_X==1? 2 : 1;
	int j_c = DIM_Y==1? 2 : 1;
	int k_c = DIM_Z==1? 2 : 1;

	DTAG ***Child_tags = child_meshlevel.tags;

	static affinity_partitioner ap;
	parallel_for( blocked_range3d<int>(Bwidth_X/2, sizes.i-Bwidth_X/2, Bwidth_Y/2, sizes.j-Bwidth_Y/2, Bwidth_Z/2, sizes.k-Bwidth_Z/2),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k){
						if(tags[i][j][k]==2){
							int ii=2*i-Bwidth_X;
							int jj=2*j-Bwidth_Y;
							int kk=2*k-Bwidth_Z;
							for(int t=ii; t<ii+i_c; t++){
								for(int s=jj; s<jj+j_c; s++){
									for(int m=kk; m<kk+k_c; m++){
										Child_tags[t][s][m] = 1;
									}
								}
							}
						}

						if(tags[i][j][k]==4){
							int ii=2*i-Bwidth_X;
							int jj=2*j-Bwidth_Y;
							int kk=2*k-Bwidth_Z;
							for(int t=ii; t<ii+i_c; t++){
								for(int s=jj; s<jj+j_c; s++){
									for(int m=kk; m<kk+k_c; m++){
										Child_tags[t][s][m] = 5;
									}
								}
							}
						}

						if(tags[i][j][k]==3){
							int ii=2*i-Bwidth_X;
							int jj=2*j-Bwidth_Y;
							int kk=2*k-Bwidth_Z;
							for(int t=ii; t<ii+i_c; t++){
								for(int s=jj; s<jj+j_c; s++){
									for(int m=kk; m<kk+k_c; m++){
										if(Child_tags[t][s][m]>3)
											Child_tags[t][s][m] = 5;
										if(Child_tags[t][s][m]<3)
											Child_tags[t][s][m] = 1;
									}
								}
							}
						}
					}
	}, ap);
}
//-------------------------------------------------------------------------------------------------
// Initialize tags according to level set values
// build up a 3-layer tag distribution (only include tags 0, 3 and 6)
//-------------------------------------------------------------------------------------------------
void Meshlevel::set_tags_by_level_set(Initialization &Ini)
{
	Real offset_x = DIM_X ? Bwidth_X-0.5 : 0.0;
	Real offset_y = DIM_Y ? Bwidth_Y-0.5 : 0.0;
	Real offset_z = DIM_Z ? Bwidth_Z-0.5 : 0.0;

	Real multi = 1.0/powern(2.0, level);
	Real current_dx = Ini.dx * multi;
	Real current_dy = Ini.dy * multi;
	Real current_dz = Ini.dz * multi;

	static affinity_partitioner ap;
	//tag positive fluid to 6, negative fluid to 0
	parallel_for( blocked_range3d<int>(0, sizes.i, 0, sizes.j, 0, sizes.k),
		[&](const blocked_range3d<int>& r){
			for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
				for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
					for( int k=r.cols().begin(); k!=r.cols().end(); ++k)
					{
						//level set initialization
						Real x = (i-offset_x)*current_dx;
						Real y = (j-offset_y)*current_dy;
						Real z = (k-offset_z)*current_dz;
						
						Real phii;
						Ini.fphi(phii, x, y, z);

						tags[i][j][k] = phii>=0.0 ? 6 : 0;
					}
	}, ap);

	//tags interface cells on the finest level to 3
	if (level == Lmax)
	{
		Real delta = 2.0 * Ini.dl * multi;

		parallel_for( blocked_range3d<int>(0, sizes.i, 0, sizes.j, 0, sizes.k),
			[&](const blocked_range3d<int>& r){
				for( int i=r.pages().begin(); i!=r.pages().end(); ++i)
					for( int j=r.rows().begin(); j!=r.rows().end(); ++j)
						for( int k=r.cols().begin(); k!=r.cols().end(); ++k)
						{
							//level set initialization
							Real x = (i-offset_x)*current_dx;
							Real y = (j-offset_y)*current_dy;
							Real z = (k-offset_z)*current_dz;

							Real phii;
							Ini.fphi(phii, x, y, z);

							if( fabs(phii)<delta)
							{
								tags[i][j][k] = 3;
							}
						}
		}, ap);
	}
}
