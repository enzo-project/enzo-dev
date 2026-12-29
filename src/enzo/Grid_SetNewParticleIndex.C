/***********************************************************************
/
/  GRID CLASS (SEARCH FOR ALL STAR PARTICLES AND RETURN HOW MANY)
/
/  written by: Greg Bryan
/  date:       September, 2000
/  modified1:  JHK & JHW (2009)
/
/  PURPOSE:
/
/  NOTE:
/
************************************************************************/

#include <stdlib.h> 
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "typedefs.h"
#include "global_data.h"
#include "Fluxes.h"
#include "GridList.h"
#include "ExternalBoundary.h"
#include "Grid.h"
#include "ActiveParticle.h"
#include "StarParticleData.h"

static bool IsStarCountedParticleType(int type) {
  const int abstype = ABS(type);
  return (abstype == PARTICLE_TYPE_STAR ||
          (abstype >= PARTICLE_TYPE_MUST_REFINE &&
           abstype != PARTICLE_TYPE_MBH));
}

void grid::CountUnindexedParticles(int &NewStarCount, int &NewOtherCount)
{
  NewStarCount = 0;
  NewOtherCount = 0;
  for (int n = 0; n < NumberOfParticles; n++) {
    if (ParticleNumber[n] == INT_UNDEFINED) {
      if (IsStarCountedParticleType(ParticleType[n])) {
        NewStarCount++;
      } else {
        NewOtherCount++;
      }
    }
  }
}

PINT grid::ReturnMaxParticleNumber()
{
  PINT max_id = -1;
  for (int n = 0; n < NumberOfParticles; n++) {
    if (ParticleNumber[n] != INT_UNDEFINED && ParticleNumber[n] > max_id) {
      max_id = ParticleNumber[n];
    }
  }
  return max_id;
}

void grid::SetNewParticleIndex(int &NumberCount1, PINT &NumberCount2)
{
  int n;
  for (n = 0; n < NumberOfParticles; n++)
    if (ParticleNumber[n] == INT_UNDEFINED) {
      if (IsStarCountedParticleType(ParticleType[n])) {
        NumberCount1++;
      } else {
        NumberCount2++;
      }
      if (NextParticleID != INT_UNDEFINED) {
        ParticleNumber[n] = NextParticleID++;
      } else {
        ParticleNumber[n] = PINT(NumberCount1) + NumberCount2 - 1;
      }
    }
  return;
}

#define NO_DEBUG

void grid::SetNewActiveParticleIndex(PINT &next_id)
{

  int n, abstype;
  int ori_count = next_id;

  for (n = 0; n < NumberOfActiveParticles; n++)
    if (ActiveParticles[n]->Identifier == INT_UNDEFINED) {
      ActiveParticles[n]->Identifier = next_id++;
#ifdef DEBUG
      std::cout << "SNPI[" << MyProcessorNumber << "] " << "GridID: "
        << this->ID << " APID: " << ActiveParticles[n]->Identifier
        << std::endl;
#endif
    }

  return;
}
