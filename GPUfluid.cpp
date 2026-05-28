//-----------------------------------------------------------------------------------------------
//								Function in class GPUFluid
//-------------------------------------------------------------------------------------------------
#include <cstdio>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <string.h>
#include <cmath>
#include "glbcls.h"
#include "glbfunc.h"
#include "parallelfunc.h"

using namespace std;

#if GPUA==1
//-------------------------------------------------------------------------------------------------
// GPUFluid constructor
//-------------------------------------------------------------------------------------------------
GPUFluid::GPUFluid(Initialization &Ini, int i, int numTask)
{
	checkCudaErrors(cudaSetDevice(i));
	for(int n=0; n<2; n++){
		checkCudaErrors(cudaStreamCreate(&stream[n]));
	}

	cellN_total = MAX_BLOCKS_FOR_GPU * Block_Cell_Size;
	dataN_total = MAX_BLOCKS_FOR_GPU * Block_Data_Size;
	dataN_inner	= MAX_BLOCKS_FOR_GPU * Block_Inner_Data_Size;

	//Allocate host memory
	checkCudaErrors(cudaMallocHost((void **)&h_UI, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMallocHost((void **)&h_Phase_ind, MAX_BLOCKS_FOR_GPU * sizeof(int)));

	checkCudaErrors(cudaMallocHost((void **)&h_Op_pos, MAX_BLOCKS_FOR_GPU * sizeof(int)));
	checkCudaErrors(cudaMallocHost((void **)&h_Op_flag, cellN_total * sizeof(int)));

	int Aperture_block_size = (X_inner+1) * (Y_inner+1) * (Z_inner+1);
	int Aperture_total = 3 * Aperture_block_size * MAX_BLOCKS_FOR_GPU;
	checkCudaErrors(cudaMallocHost((void **)&h_Apertures, Aperture_total * sizeof(Real)));

	checkCudaErrors(cudaMallocHost((void **)&h_LU, dataN_inner * sizeof(Real)));
	checkCudaErrors(cudaMallocHost((void **)&h_flux_wall, Emax * Flux_Block_Size * MAX_BLOCKS_FOR_GPU * sizeof(Real)));

	//Device buffers
	checkCudaErrors(cudaMalloc((void **)&d_UI, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_LU, dataN_inner * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fx, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fy, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fz, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_F_x_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_F_y_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_F_z_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fd_x_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fd_y_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_Fd_z_wall, dataN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_State, Num_of_State_VARs * cellN_total * sizeof(Real)));
	checkCudaErrors(cudaMalloc((void **)&d_flux_wall, Emax * Flux_Block_Size * MAX_BLOCKS_FOR_GPU * sizeof(Real)));

	checkCudaErrors(cudaMalloc((void **)&d_Phase_ind, MAX_BLOCKS_FOR_GPU * sizeof(int)));
	checkCudaErrors(cudaMalloc((void **)&d_Op_flag, cellN_total * sizeof(int)));
	checkCudaErrors(cudaMalloc((void **)&d_Op_pos, MAX_BLOCKS_FOR_GPU * sizeof(int)));
	checkCudaErrors(cudaMalloc((void **)&d_Apertures, Aperture_total * sizeof(Real)));

	SetCUDAConstVars();
	SetCUDARefstate(Ini.refstate.Re_1);

	pos = new int[numTask];
	counter = new char[numTask];
}
//-------------------------------------------------------------------------------------------------
// release memory
//-------------------------------------------------------------------------------------------------
void  GPUFluid::cleanup()
{
	//Shut down this GPU
	checkCudaErrors(cudaFreeHost(h_UI));
	checkCudaErrors(cudaFreeHost(h_Phase_ind));
	checkCudaErrors(cudaFreeHost(h_Op_pos));
	checkCudaErrors(cudaFreeHost(h_Op_flag));
	checkCudaErrors(cudaFreeHost(h_Apertures));
	checkCudaErrors(cudaFreeHost(h_LU));
	checkCudaErrors(cudaFreeHost(h_flux_wall));

	checkCudaErrors(cudaFree(d_UI));
	checkCudaErrors(cudaFree(d_LU));
	checkCudaErrors(cudaFree(d_Fx));
	checkCudaErrors(cudaFree(d_Fy));
	checkCudaErrors(cudaFree(d_Fz));
	checkCudaErrors(cudaFree(d_F_x_wall));
	checkCudaErrors(cudaFree(d_F_y_wall));
	checkCudaErrors(cudaFree(d_F_z_wall));
	checkCudaErrors(cudaFree(d_Fd_x_wall));
	checkCudaErrors(cudaFree(d_Fd_y_wall));
	checkCudaErrors(cudaFree(d_Fd_z_wall));
	checkCudaErrors(cudaFree(d_State));
	checkCudaErrors(cudaFree(d_flux_wall));

	checkCudaErrors(cudaFree(d_Phase_ind));
	checkCudaErrors(cudaFree(d_Op_flag));
	checkCudaErrors(cudaFree(d_Op_pos));
	checkCudaErrors(cudaFree(d_Apertures));

	for(int n=0; n<2; n++){
		checkCudaErrors(cudaStreamDestroy(stream[n]));
	}

	delete [] pos;
	delete [] counter;
}
//-------------------------------------------------------------------------------------------------
// prepare data for Single-phase blocks
//-------------------------------------------------------------------------------------------------
void GPUFluid::prepare_data_for_Single_block(Fluidnode_Sort *Singlefluid, int numtasks, int offset)
{
	int DataN = Block_Data_Size;
	int Data = Block_Cell_Size;
	int Slice = Ymax*Zmax;
	int Line = Zmax;

	p_Fluidnode currentfluidnode;
	p_Cell (*cells)[Ymax][Zmax];
	for (int num=0; num<numtasks; num++)
	{
		currentfluidnode = Singlefluid[num+offset].pfnode;
		cells = currentfluidnode->cells;

		*(h_Phase_ind + num) = currentfluidnode->material->Rgn_ind > 0.5 ? 0 : 1;

		//transfer primary variables to GPU
		for(int i=0; i<Xmax; i++)
			for(int j=0; j<Ymax; j++)
				for(int k=0; k<Zmax; k++){
					int index_offset = num*DataN + i*Slice+ j*Line + k;
					*(h_UI + index_offset)		= cells[i][j][k]->rho;
					*(h_UI + index_offset +   Data) = cells[i][j][k]->u;
					*(h_UI + index_offset + 2*Data) = cells[i][j][k]->v;
					*(h_UI + index_offset + 3*Data) = cells[i][j][k]->w;
					*(h_UI + index_offset + 4*Data) = cells[i][j][k]->p;
				}
	}
}
//-------------------------------------------------------------------------------------------------
// prepare data for multi-phase blocks
//-------------------------------------------------------------------------------------------------
void GPUFluid::prepare_data_for_Multi_block(Fluidnode_Sort *Multifluid, int numtasks, p_Node *Task, int numofTask, int offset, int &numofLSblock)
{
	for (int n=0; n<numofTask; n++)
	{
		counter[n] = 0;
		pos[n] = 0;
	}

	int DataN = Block_Data_Size;
	int Data = Block_Cell_Size;
	int Slice = Ymax*Zmax;
	int Line = Zmax;

	int Aperture_Data = (X_inner+1) * (Y_inner+1) * (Z_inner+1);
	int Aperture_DataN = 3 * Aperture_Data;
	int Aperture_Slice = (Y_inner+1) * (Z_inner+1);
	int Aperture_Line = (Z_inner+1);

	int position;
	p_Fluidnode currentfluidnode;
	Lsetnode *lsnode;
	p_Cell (*cells)[Ymax][Zmax];
	p_LScell (*lscells)[Ymax][Zmax];
	p_LScell lscell;

	Real phi0;
	int tag;
	for (int num=0; num<numtasks; num++)
	{
		position = Multifluid[num+offset].num;
		currentfluidnode = Multifluid[num+offset].pfnode;
		cells = currentfluidnode->cells;

		*(h_Phase_ind + num) = currentfluidnode->material->Rgn_ind > 0.5 ? 0 : 1;

		//transfer primary variables to GPU
		for(int i=0; i<Xmax; i++)
			for(int j=0; j<Ymax; j++)
				for(int k=0; k<Zmax; k++){
					int index_offset = num*DataN + i*Slice+ j*Line + k;
					*(h_UI + index_offset)			= cells[i][j][k]->rho;
					*(h_UI + index_offset +   Data) = cells[i][j][k]->u;
					*(h_UI + index_offset + 2*Data) = cells[i][j][k]->v;
					*(h_UI + index_offset + 3*Data) = cells[i][j][k]->w;
					*(h_UI + index_offset + 4*Data) = cells[i][j][k]->p;
				}

		counter[position] += 1;
		if (counter[position]==1)
		{
			lsnode = Task[position]->lsnode;
			lscells = lsnode->lscells;
			for(int i=0; i<Xmax; i++)
				for(int j=0; j<Ymax; j++)
					for(int k=0; k<Zmax; k++)
					{
						lscell = lscells[i][j][k];
						phi0 = lscell->phi;
						if(lscell->tag_bnd_xt == 1)
						{
							tag = phi0 > 0.0 ? 1 : -1;
						}
						else
						{
							tag = phi0 > 0.0 ? 2 : -2;
						}

						if (lscell->tag_bnd_hlf == 1)
						{
							tag = 0;
						}

						*(h_Op_flag + numofLSblock*Data + i*Slice+ j*Line + k) = tag;
					}

			for(int i=0; i<X_inner+1; i++)
				for(int j=0; j<Y_inner+1; j++)
					for(int k=0; k<Z_inner+1; k++)
					{
						lscell = lscells[i+Bwidth_X-1][j+Bwidth_Y-1][k+Bwidth_Z-1];
						tag = numofLSblock*Aperture_DataN + i*Aperture_Slice+ j*Aperture_Line + k;

						*(h_Apertures + tag) = lscell->x_swth;
						*(h_Apertures + tag + Aperture_Data) = lscell->y_swth;
						*(h_Apertures + tag + 2*Aperture_Data) = lscell->z_swth;
					}

			pos[position] = numofLSblock++;
		}

		*(h_Op_pos + num) = pos[position];
	}
}
//-------------------------------------------------------------------------------------------------
// transfer common data to GPU
//-------------------------------------------------------------------------------------------------
void GPUFluid::copy_common_data_to_GPU(int i, Real dtddx, Real dtddy, Real dtddz, Real dx, Real dy, Real dz, Real eigen_max[3*Emax])
{
	SetCUDAVarsForEachStep(eigen_max, dtddx, dtddy, dtddz, dx, dy, dz);
}
//-------------------------------------------------------------------------------------------------
// copy single-phase data to GPU
//-------------------------------------------------------------------------------------------------
void GPUFluid::copy_single_phase_data_to_GPU(int i, int numtasks)
{
	checkCudaErrors(cudaMemcpyAsync(d_UI, h_UI, numtasks * Block_Data_Size * sizeof(Real), cudaMemcpyHostToDevice, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(d_Phase_ind, h_Phase_ind, numtasks * sizeof(int), cudaMemcpyHostToDevice, stream[0]));
}
//-------------------------------------------------------------------------------------------------
// copy multi-phase data to GPU
//-------------------------------------------------------------------------------------------------
void GPUFluid::copy_multi_phase_data_to_GPU(int i, int numtasks, int numofLSblock)
{
	int Aperture_DataN = 3 * (X_inner+1) * (Y_inner+1) * (Z_inner+1);

	checkCudaErrors(cudaMemcpyAsync(d_UI, h_UI, numtasks * Block_Data_Size * sizeof(Real), cudaMemcpyHostToDevice, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(d_Phase_ind, h_Phase_ind, numtasks * sizeof(int), cudaMemcpyHostToDevice, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(d_Op_flag, h_Op_flag, numofLSblock * Block_Cell_Size * sizeof(int), cudaMemcpyHostToDevice, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(d_Apertures, h_Apertures, numofLSblock * Aperture_DataN * sizeof(Real), cudaMemcpyHostToDevice, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(d_Op_pos, h_Op_pos, numtasks * sizeof(int), cudaMemcpyHostToDevice, stream[0]));
}
//-------------------------------------------------------------------------------------------------
// Step_rk2 for single phase
//-------------------------------------------------------------------------------------------------
void GPUFluid::Step_rk2_single(int i, int numtasks, int offset)
{
	Get_state_S(stream[0], d_Fx, d_Fy, d_Fz, d_State, d_UI, d_Phase_ind, numtasks, offset);

	Renew_Fluxes_x_S(stream[0], d_F_x_wall, d_flux_wall, d_UI, d_Fx, d_Phase_ind, d_State, numtasks, offset);
	Renew_Fluxes_y_S(stream[0], d_F_y_wall, d_flux_wall, d_UI, d_Fy, d_Phase_ind, d_State, numtasks, offset);
	Renew_Fluxes_z_S(stream[0], d_F_z_wall, d_flux_wall, d_UI, d_Fz, d_Phase_ind, d_State, numtasks, offset);
	#if(VISCOUS==1)
	  VSCS_FLXS_x_S(stream[0], d_Fd_x_wall, d_flux_wall, d_UI, d_Phase_ind, d_State, numtasks, offset);
	  VSCS_FLXS_y_S(stream[0], d_Fd_y_wall, d_flux_wall, d_UI, d_Phase_ind, d_State, numtasks, offset);
	  VSCS_FLXS_z_S(stream[0], d_Fd_z_wall, d_flux_wall, d_UI, d_Phase_ind, d_State, numtasks, offset);
	  Calculate_LU_S(stream[0], d_LU, d_UI, d_F_x_wall, d_F_y_wall, d_F_z_wall, d_Fd_x_wall, d_Fd_y_wall, d_Fd_z_wall, numtasks, offset);
	#else
	Calculate_LU_S(stream[0], d_LU, d_UI, d_F_x_wall, d_F_y_wall, d_F_z_wall, numtasks, offset);
	#endif


}
//-------------------------------------------------------------------------------------------------
// Step_rk2 for multi phase
//-------------------------------------------------------------------------------------------------
void GPUFluid::Step_rk2_multi(int i, int numtasks, int offset)
{
	Get_state_M(stream[0], d_Fx, d_Fy, d_Fz, d_F_x_wall, d_F_y_wall, d_F_z_wall, d_State,
				d_UI, d_Phase_ind, d_Op_flag, d_Op_pos, numtasks, offset);

	Renew_Fluxes_x_M(stream[0], d_F_x_wall, d_flux_wall, d_UI, d_Fx,
					d_Phase_ind, d_Op_flag, d_Op_pos, d_State, numtasks, offset);

	Renew_Fluxes_y_M(stream[0], d_F_y_wall, d_flux_wall, d_UI, d_Fy,
					d_Phase_ind, d_Op_flag, d_Op_pos, d_State, numtasks, offset);

	Renew_Fluxes_z_M(stream[0], d_F_z_wall, d_flux_wall, d_UI, d_Fz,
					d_Phase_ind, d_Op_flag, d_Op_pos, d_State, numtasks, offset);

	Calculate_LU_M(stream[0], d_LU, d_UI, d_F_x_wall, d_F_y_wall, d_F_z_wall,
					d_Apertures, d_Phase_ind, d_Op_flag, d_Op_pos, numtasks, offset);
}
//-------------------------------------------------------------------------------------------------
// copy results from GPU (LU)
//-------------------------------------------------------------------------------------------------
void GPUFluid::copy_data_from_GPU(int i, int numtasks, int offset)
{
	checkCudaErrors(cudaMemcpyAsync(h_LU, d_LU, Block_Inner_Data_Size * numtasks * sizeof(Real), cudaMemcpyDeviceToHost, stream[0]));
	checkCudaErrors(cudaMemcpyAsync(h_flux_wall, d_flux_wall, Emax * Flux_Block_Size * numtasks * sizeof(Real), cudaMemcpyDeviceToHost, stream[0]));
}
//-------------------------------------------------------------------------------------------------
// update variables on CPU
//-------------------------------------------------------------------------------------------------
void GPUFluid::update_data_on_CPU (Fluidnode_Sort *Fluidblocks, int numtasks, int offset)
{
	int DataN = Block_Inner_Data_Size;
	int Data = Block_Inner_Cell_Size;
	int Slice = Y_inner*Z_inner;
	int Line = Z_inner;

	p_Fluidnode currentfluidnode;
	p_Cell (*cells)[Ymax][Zmax];
	for (int num=0; num<numtasks; num++)
	{
		currentfluidnode = Fluidblocks[num+offset].pfnode;
		cells = currentfluidnode->cells;

		int LU_offset = num*DataN;
		for (int n=0; n<Emax ; n++){
			for(int i=0; i<X_inner; i++){
				for(int j=0; j<Y_inner; j++){
					for(int k=0; k<Z_inner; k++){
						Real value = *(h_LU + LU_offset + n*Data + i*Slice+ j*Line + k);
						cells[i + Bwidth_X][j + Bwidth_Y][k + Bwidth_Z]->LU[n] = value;
					}
				}
			}
		}

		int flux_offset =  num * Emax * Flux_Block_Size;
		for(int n=0; n<Emax; n++)
		{
			int outer_offset = n*Flux_Block_Size + flux_offset;
			int pos_offset = Y_inner * Z_inner;
			for(int j=0; j<Y_inner; j++)
				for(int k=0; k<Z_inner; k++)
				{
					int inner_offset = outer_offset + j*Z_inner + k;
					currentfluidnode->flux_x[0][n][j][k] +=  0.5*(*(h_flux_wall + inner_offset));
					currentfluidnode->flux_x[1][n][j][k] += -0.5*(*(h_flux_wall + pos_offset + inner_offset));
				}

			outer_offset = n*Flux_Block_Size + flux_offset + 2*Y_inner*Z_inner;
			pos_offset = X_inner * Z_inner;
			for(int k=0; k<Z_inner; k++)
				for(int i=0; i<X_inner; i++)
				{
					int inner_offset = outer_offset + k*X_inner + i;
					currentfluidnode->flux_y[0][n][i][k] +=  0.5*(*(h_flux_wall + inner_offset));
					currentfluidnode->flux_y[1][n][i][k] += -0.5*(*(h_flux_wall + pos_offset + inner_offset));
				}

			outer_offset = n*Flux_Block_Size + flux_offset + 2*Y_inner*Z_inner + 2*X_inner*Z_inner;
			pos_offset = X_inner * Y_inner;
			for(int i=0; i<X_inner; i++)
				for(int j=0; j<Y_inner; j++)
				{
					int inner_offset = outer_offset + i*Y_inner + j;
					currentfluidnode->flux_z[0][n][i][j] +=  0.5*(*(h_flux_wall + inner_offset));
					currentfluidnode->flux_z[1][n][i][j] += -0.5*(*(h_flux_wall + pos_offset + inner_offset));
				}
		}
	}
}
#endif
