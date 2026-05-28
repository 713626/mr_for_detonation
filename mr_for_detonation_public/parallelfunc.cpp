#include "parallelfunc.h"
#include "glbfunc.h"


//------------------------------------------------------------------------------------------
// void Tree::Get_dt()
//------------------------------------------------------------------------------------------
class ApplyGetdt{
	Node **my_leaves;
public:
	Real dt_min;
    void operator()( const blocked_range<int>& r ) {
        Node **leaves = my_leaves;

        for( int num=r.begin(); num!=r.end(); ++num) 
		{
			Real value = leaves[num]->Get_dt_on_leaves();
			if (value<dt_min)
				dt_min = value;
		}
	}

	ApplyGetdt(ApplyGetdt &x, split):
		my_leaves(x.my_leaves),
		dt_min(FLT_MAX)
	{}

	void join( const ApplyGetdt& y)
	{
		if(y.dt_min<dt_min)
			dt_min = y.dt_min;
	}

	ApplyGetdt( Node **leaves):
		my_leaves(leaves),
		dt_min(FLT_MAX)
	{}
};

Real ParallelGetdt(Node **leaves, int n)
{
	ApplyGetdt Getdtonleaves(leaves);
	static affinity_partitioner ap;
	//parallel_reduce( blocked_range<int>(0, n), Getdtonleaves, auto_partitioner());
	parallel_reduce( blocked_range<int>(0, n), Getdtonleaves, ap);
	return Getdtonleaves.dt_min;
}
//------------------------------------------------------------------------------------------
// Tree::GetMaxEigen()
//------------------------------------------------------------------------------------------

class ApplyGetMaxEigen{
	Node **my_leaves;
public:
	Real eigen_max[15];
    void operator()( const blocked_range<int>& r ) {
        Node **leaves = my_leaves;

        for( int num=r.begin(); num!=r.end(); ++num) 
		{
			leaves[num]->GetMaxEigen();
			for(int i=0; i<15; i++){
				eigen_max[i] = AMAX1(eigen_max[i], leaves[num]->eigen_block[i]);
			}
		}
	}

	ApplyGetMaxEigen(ApplyGetMaxEigen &x, split)
	{
		my_leaves = x.my_leaves;
		for(int i=0; i<15; i++)
			eigen_max[i] = 0.0;
	}

	void join( const ApplyGetMaxEigen& y)
	{
		for(int i=0; i<15; i++){
			eigen_max[i] = AMAX1(eigen_max[i], y.eigen_max[i]);
		}
	}

	ApplyGetMaxEigen( Node **leaves)
	{
		my_leaves = leaves;
		for(int i=0; i<15; i++)
			eigen_max[i] = 0.0;	
	}
};

void ParallelGetMaxEigen(int n, Node **leaves, Real global_eigen[15])
{
	ApplyGetMaxEigen GetMaxEigenonleaves(leaves);
	static affinity_partitioner ap;
	//parallel_reduce( blocked_range<int>(0, n), GetMaxEigenonleaves, auto_partitioner());
	parallel_reduce( blocked_range<int>(0, n), GetMaxEigenonleaves, ap);
	for(int i=0; i<15; i++)
		global_eigen[i] = AMAX1(global_eigen[i], GetMaxEigenonleaves.eigen_max[i]);
}

//------------------------------------------------------------------------------------------
// void Tree::output(Initialization &Ini, Memfluid &memfluid, Grids &grid, Mesh &mesh)
//------------------------------------------------------------------------------------------

class ApplyGetRegion{
	Node **my_OverlapBlocks;
public:
	my_int3 pmin;
	my_int3 pmax;
    void operator()( const blocked_range<int>& r ) {
        Node **OverlapBlocks = my_OverlapBlocks;

        for( int num=r.begin(); num!=r.end(); ++num) 
		{
			int imin = OverlapBlocks[num]->index_min.i;
			int jmin = OverlapBlocks[num]->index_min.j;
			int kmin = OverlapBlocks[num]->index_min.k;
			pmin.i = AMIN1(pmin.i, imin);
			pmin.j = AMIN1(pmin.j, jmin);
			pmin.k = AMIN1(pmin.k, kmin);
			pmax.i = AMAX1(pmax.i, imin);
			pmax.j = AMAX1(pmax.j, jmin);
			pmax.k = AMAX1(pmax.k, kmin);
		}
	}

	ApplyGetRegion(ApplyGetRegion &x, split)
	{
		my_OverlapBlocks = x.my_OverlapBlocks;
		pmin.i = INT_MAX;
		pmin.j = INT_MAX;
		pmin.k = INT_MAX;
		pmax.i = 0;
		pmax.j = 0;
		pmax.k = 0;
	}

	void join( const ApplyGetRegion& y)
	{
		pmin.i = AMIN1(pmin.i, y.pmin.i);
		pmin.j = AMIN1(pmin.j, y.pmin.j);
		pmin.k = AMIN1(pmin.k, y.pmin.k);
		pmax.i = AMAX1(pmax.i, y.pmax.i);
		pmax.j = AMAX1(pmax.j, y.pmax.j);
		pmax.k = AMAX1(pmax.k, y.pmax.k);
	}

	ApplyGetRegion(Node **OverlapBlocks)
	{
		my_OverlapBlocks = OverlapBlocks;
		pmin.i = INT_MAX;
		pmin.j = INT_MAX;
		pmin.k = INT_MAX;
		pmax.i = 0;
		pmax.j = 0;
		pmax.k = 0;
	}
};

void ParallelGetRegion(int n, Node **OverlapBlocks, my_int3 &pos_min, my_int3 &pos_max)
{
	ApplyGetRegion GetRegion(OverlapBlocks);
	static affinity_partitioner ap;
	parallel_reduce( blocked_range<int>(0, n), GetRegion, ap);
	pos_min.i = GetRegion.pmin.i;
	pos_min.j = GetRegion.pmin.j;
	pos_min.k = GetRegion.pmin.k;
	pos_max.i = GetRegion.pmax.i;
	pos_max.j = GetRegion.pmax.j;
	pos_max.k = GetRegion.pmax.k;
}