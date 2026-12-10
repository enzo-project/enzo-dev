
#ifdef USE_MPI
#include "mpi.h"
#endif
#include <stdlib.h>
#include <stdio.h>

void Reduce_Times(double time, double *time_array){
#ifdef USE_MPI
  int nprocs, my_rank;
  MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
  MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);

  MPI_Gather(&time, 1, MPI_DOUBLE, 
	     time_array, 1, MPI_DOUBLE, 
	     0, MPI_COMM_WORLD);
#else
  time_array[0] = time;
#endif

  return;
}
