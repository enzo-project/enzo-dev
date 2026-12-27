/***********************************************************************
/
/  GRID CLASS (FIND AND FLAG PARTICLES AS MUST REFINE FROM LIST OF PARTICLE IDS)
/
/  written by: Christine Simpson & Greg Bryan
/  date:       December 2009
/  modified1:
/
/  PURPOSE:Find Particles which match the provided list of particle id 
/  numbers and flag them as must refine particles.  The particle list must 
/  be called MustRefineParticlesFlaggingList.in.
/
/  RETURNS: FAIL or SUCCESS
/
************************************************************************/

#include <algorithm>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"


int grid::MustRefineParticlesFlagFromList()
{
  
  int i, ParticlesFound, ParticlesFlagged;
  PINT *ParticleNumberList = NULL;
  FILE *fptr;

  if (MyProcessorNumber != ProcessorNumber)
    return SUCCESS;

  /*Read in particle indicies*/

  fptr=fopen("MustRefineParticlesFlaggingList.in","r");
  if (fptr == NULL) {
    ENZO_FAIL("Error opening MustRefineParticlesFlaggingList.in\n");
  }
 
  char line[MAX_LINE_LENGTH];
  ParticlesFound = 0;
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL)
    if (line[0] != '#') ParticlesFound++;
   
  if (debug) printf("P(%" ISYM "): ParticlesFound = %" ISYM "\n",MyProcessorNumber,ParticlesFound);
  
  if (ParticlesFound > 0)
    ParticleNumberList = new PINT[ParticlesFound]; //to allocate array space

  rewind(fptr);
  int n_read = 0;
  while (fgets(line, MAX_LINE_LENGTH, fptr) != NULL)
    if (line[0] != '#' && n_read < ParticlesFound)
      if (sscanf(line, "%" PISYM, &ParticleNumberList[n_read]) == 1)
        n_read++;

  fclose(fptr);

  /* Loop over particles. A binary search is employed to speed things up.
     For this to work, the ParticleNumberList must be sorted before it is 
     read in. */
  ParticlesFlagged = 0;
  if (n_read > 0) {
    for (i = 0; i < NumberOfParticles; i++) {
      if (std::binary_search(ParticleNumberList, ParticleNumberList + n_read,
                             ParticleNumber[i])) {
        ParticleType[i] = PARTICLE_TYPE_MUST_REFINE;
        ParticlesFlagged++;
      }
    } // end: loop over particles
  }
  if (ParticlesFlagged > 0)
    printf("P(%" ISYM "): MustRefineParticlesFlagFromList:ParticlesFlagged=%" ISYM "\n",MyProcessorNumber,ParticlesFlagged);
  delete [] ParticleNumberList;
  return SUCCESS;
}
