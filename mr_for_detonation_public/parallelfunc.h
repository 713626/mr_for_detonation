#ifndef PARALLELFUNC_H
#define PARALLELFUNC_H

#include "glbcls.h"
#include "float.h"
#include "CPUfluid.h"
#include "Timesolver.h"

//#include "tbb/task_scheduler_init.h"
#include "tbb/blocked_range.h"
#include "tbb/blocked_range2d.h"
#include "tbb/blocked_range3d.h"
#include "tbb/parallel_for.h"
#include "tbb/parallel_reduce.h"
#include "tbb/tick_count.h"
#include "tbb/scalable_allocator.h"



/* #include "task_scheduler_init.h" */
/* #include "blocked_range.h" */
/* #include "blocked_range2d.h" */
/* #include "blocked_range3d.h" */
/* #include "parallel_for.h" */
/* #include "parallel_reduce.h" */
/* #include "tick_count.h" */
/* #include "scalable_allocator.h" */


using namespace std;
using namespace tbb;


Real ParallelGetdt(Node **leaves, int n);
void ParallelGetMaxEigen(int n, Node **leaves, Real global_eigen[15]);
void ParallelGetRegion(int n, Node **OverlapBlocks, my_int3 &pos_min, my_int3 &pos_max);

#endif

