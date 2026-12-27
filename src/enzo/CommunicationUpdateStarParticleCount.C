/***********************************************************************
/
/  COMMUNICATION ROUTINE: UPDATE STAR PARTICLE COUNT
/
/  written by: Greg Bryan
/  date:       June, 1999
/  modified1:  Robert Harkness
/  date:       March, 2005
/
/  modified2:  Ji-hoon Kim
/  date:       November, 2009
/
/              Now this new routines can correctly assigns indices to new 
/              particles (whether they are star or DM) and keep track 
/              of NumberOfStarParticles and NumberOfOtherParticles.
/              This function has to have the arguments 
/              Total(Star)ParticleCountPrevious, which can be achieved
/              by RecordTotalParticleCount. (check StarParticleInitialize)
/
/  PURPOSE:
/    This routines keeps track of the number of new star particles.
/
************************************************************************/
 
#ifdef USE_MPI
#include "mpi.h"
#endif /* USE_MPI */
 
#include <stdio.h>
#include <string.h>
#include "performance.h"
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "TopGridData.h"
#include "Hierarchy.h"
#include "LevelHierarchy.h"
#include "StarParticleData.h"

int CommunicationUpdateStarParticleCount(HierarchyEntry *Grids[],
					 TopGridData *MetaData,
					 int NumberOfGrids, 
					 int TotalStarParticleCountPrevious[])
{

  LCAPERF_START("UpdateStarParticleCount");

  /* Initialize/floor the monotonic particle ID counter so deletions or
     star-to-DM demotions never cause ID reuse, and legacy restarts without
     NextParticleID stay collision-free across all MPI ranks. */

  const PINT live_floor =
      max(PINT(NumberOfStarParticles) + NumberOfOtherParticles,
          max(PINT(MetaData->NumberOfParticles),
              (NextActiveParticleID != INT_UNDEFINED) ? NextActiveParticleID : PINT(0)));
  if (NextParticleID == INT_UNDEFINED || NextParticleID < live_floor) {
    PINT local_max_id = -1;
    for (int g = 0; g < NumberOfGrids; g++) {
      if (Grids[g]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
        const PINT gmax = Grids[g]->GridData->ReturnMaxParticleNumber();
        if (gmax > local_max_id) local_max_id = gmax;
      }
    }
    PINT global_max_id = local_max_id;
#ifdef USE_MPI
    MPI_Datatype DataTypePInt = (sizeof(PINT) == 4) ? MPI_INT : MPI_LONG_LONG_INT;
    MPI_Allreduce(&local_max_id, &global_max_id, 1, DataTypePInt, MPI_MAX, MPI_COMM_WORLD);
#endif
    PINT next_floor = max(live_floor, global_max_id + 1);
    if (NextParticleID == INT_UNDEFINED || NextParticleID < next_floor) {
      NextParticleID = next_floor;
    }
  }

  int grid;
  int *buffer = new int[3*NumberOfGrids];
  int *rbuffer = new int[3*NumberOfGrids];

  /* Count total particles and newly created unindexed particles directly on
     each owning rank so mid-step deletions/demotions never diverge ranks. */

  for (grid = 0; grid < NumberOfGrids; grid++) {
    const int base = 3 * grid;
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      int new_stars = 0, new_other = 0;
      Grids[grid]->GridData->CountUnindexedParticles(new_stars, new_other);
      buffer[base]     = Grids[grid]->GridData->ReturnNumberOfParticles();
      buffer[base + 1] = new_stars;
      buffer[base + 2] = new_other;
    } else {
      buffer[base]     = 0;
      buffer[base + 1] = 0;
      buffer[base + 2] = 0;
    }
  }

#ifdef USE_MPI

#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  MPI_Datatype DataTypeInt = (sizeof(int) == 4) ? MPI_INT : MPI_LONG_LONG_INT;
  MPI_Arg GridCount = 3 * NumberOfGrids;
  MPI_Allreduce(buffer, rbuffer, GridCount, DataTypeInt, MPI_SUM, MPI_COMM_WORLD);

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[11] += endtime-starttime;
  counter[11] ++;
  GlobalCommunication += endtime-starttime;
  CommunicationTime += endtime-starttime;
#endif /* MPI_INSTRUMENTATION */

#else
  memcpy(rbuffer, buffer, sizeof(int) * 3 * NumberOfGrids);
#endif /* USE_MPI */

  /* Assign monotonic IDs on owning ranks and advance counters identically
     on non-owning ranks. */

  for (grid = 0; grid < NumberOfGrids; grid++) {
    const int base = 3 * grid;
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      Grids[grid]->GridData->SetNewParticleIndex(NumberOfStarParticles,
                                                 NumberOfOtherParticles);
    } else {
      const int new_stars = rbuffer[base + 1];
      const int new_other = rbuffer[base + 2];
      NumberOfStarParticles += new_stars;
      NumberOfOtherParticles += new_other;
      NextParticleID += PINT(new_stars) + PINT(new_other);
      Grids[grid]->GridData->SetNumberOfParticles(rbuffer[base]);
    }
  }

  /* Clean up. */

  delete [] buffer;
  delete [] rbuffer;

  LCAPERF_STOP("UpdateStarParticleCount");

  return SUCCESS;
}










/* Old version: not only it doesn't work when the new particles are not stars, 
   but it has assigned indices incorrectly */

#ifdef UNUSED
int CommunicationUpdateStarParticleCountOld(HierarchyEntry *Grids[],
					    TopGridData *MetaData,
					    int NumberOfGrids)
{
 
  int grid, *TotalParticleCount = new int[NumberOfGrids],
          *PartialParticleCount = new int[NumberOfGrids],
        *TotalStarParticleCount = new int[NumberOfGrids],
      *PartialStarParticleCount = new int[NumberOfGrids];
 
  /* Set ParticleCount to zero and record number of particles for grids
     on this processor. */
 
  for (grid = 0; grid < NumberOfGrids; grid++) {
    TotalParticleCount[grid] = 0;
    TotalStarParticleCount[grid] = 0;
    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) {
      PartialParticleCount[grid] =
	Grids[grid]->GridData->ReturnNumberOfParticles();
      PartialStarParticleCount[grid] =
	Grids[grid]->GridData->ReturnNumberOfStarParticles();
    }
    else {
      PartialParticleCount[grid] = 0;
      PartialStarParticleCount[grid] = 0;
    }
}
 
#ifdef USE_MPI
 
  /* Get counts from each processor to get total list of new particles. */
 
#ifdef MPI_INSTRUMENTATION
  starttime = MPI_Wtime();
#endif

  MPI_Datatype DataTypeInt = (sizeof(int) == 4) ? MPI_INT : MPI_LONG_LONG_INT;

  MPI_Arg GridCount = NumberOfGrids;
   
  MPI_Allreduce(PartialParticleCount, TotalParticleCount, GridCount,
		DataTypeInt, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(PartialStarParticleCount, TotalStarParticleCount, GridCount,
		DataTypeInt, MPI_SUM, MPI_COMM_WORLD);

#ifdef MPI_INSTRUMENTATION
  endtime = MPI_Wtime();
  timer[11] += endtime-starttime;
  counter[11] ++;
  GlobalCommunication += endtime-starttime;
  CommunicationTime += endtime-starttime;
#endif /* MPI_INSTRUMENTATION */
 
#endif /* USE_MPI */
 
  /* Set new particle count for each grid. */
 
  for (grid = 0; grid < NumberOfGrids; grid++) {

    if (Grids[grid]->GridData->ReturnProcessorNumber() == MyProcessorNumber) 

      /* If this grid is on this processor, then call routine to set the
	 particle index numbers.  This also updates NumberOfStarParticles. */

      Grids[grid]->GridData->SetNewParticleIndexOld(NumberOfStarParticles,
						    MetaData->NumberOfParticles);

    else {
 
      /* If not on this processor, then keep track of the number of new
	 star particles (which is the difference between the number 
	 got from the communication and what is currently stored).
	 Finally, correct the number of particles in our record. */

      NumberOfStarParticles += TotalParticleCount[grid] -
                       Grids[grid]->GridData->ReturnNumberOfParticles();
      Grids[grid]->GridData->SetNumberOfParticles(TotalParticleCount[grid]);

    }

    //  printf("NumberOfStarParticles = %"ISYM"\n", NumberOfStarParticles); 

  }

  /* Clean up. */
 
  delete [] TotalParticleCount;
  delete [] PartialParticleCount;
  delete [] TotalStarParticleCount;
  delete [] PartialStarParticleCount;

  return SUCCESS;
}
#endif //UNUSED
