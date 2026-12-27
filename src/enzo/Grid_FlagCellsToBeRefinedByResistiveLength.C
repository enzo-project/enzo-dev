/***********************************************************************
/
/  GRID CLASS (FLAG CELLS TO BE REFINED BY SLOPE)
/
/  written by: Tom Abel & Fen Zhao
/  date:       July, 2008
/  PURPOSE:
/
/  RETURNS:
/    number of flagged cells, or -1 on failure
/
************************************************************************/
 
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
 
int grid::FlagCellsToBeRefinedByResistiveLength()
{
   if (FlaggingField == NULL) {
    fprintf(stderr, "Flagging Field is undefined.\n");
    return -1;
  }

  int size = 1;
  for (int dim = 0; dim < GridRank; dim++) {
    size *= GridDimension[dim];
  }

  int DensNum = 0, GENum = 0, TENum = 0, Vel1Num = 0, Vel2Num = 0, Vel3Num = 0,
    B1Num = 0, B2Num = 0, B3Num = 0;
  if (this->IdentifyPhysicalQuantities(DensNum, GENum, Vel1Num, Vel2Num,
				       Vel3Num, TENum, B1Num, B2Num, B3Num) == FAIL) {
    fprintf(stderr, "Error in IdentifyPhysicalQuantities.\n");
    return FAIL;
  }

  if (!UseMHD)
    return 0;
    
  int igrid;
  
  float l_res, curlBx, curlBy, curlBz, absB2, curlB2;
  int xmo, xpo, ymo, ypo, zmo, zpo;

  int iBx = FindField(Bfield1, FieldType, NumberOfBaryonFields);
  int iBy = FindField(Bfield2, FieldType, NumberOfBaryonFields);
  int iBz = FindField(Bfield3, FieldType, NumberOfBaryonFields);
  float *Bx = BaryonField[iBx];
  float *By = BaryonField[iBy];
  float *Bz = BaryonField[iBz];

      
  for (int k = GridStartIndex[2]; k < GridEndIndex[2]; k++) {
    for (int j = GridStartIndex[1]; j < GridEndIndex[1]; j++) {
      for (int i = GridStartIndex[0]; i < GridEndIndex[0]; i++) {	
	igrid = (j + k*GridDimension[1])*GridDimension[0]+i;
	xpo = (j + k*GridDimension[1])*GridDimension[0]+(i+1);
	xmo = (j + k*GridDimension[1])*GridDimension[0]+(i-1);
	ypo = (j+1 + k*GridDimension[1])*GridDimension[0]+i;
	ymo = (j-1 + k*GridDimension[1])*GridDimension[0]+i;
	zpo = (j + (k+1)*GridDimension[1])*GridDimension[0]+i;
	zmo = (j + (k-1)*GridDimension[1])*GridDimension[0]+i;

	curlBx   = ((Bz[ypo] - Bz[ymo]) -
		    (By[zpo] - By[zmo]))/2.;	
	curlBy   =  ((Bx[zpo] - Bx[zmo]) -
		     (Bz[xpo] - Bz[xmo]))/2. ;
	curlBz   = ((By[xpo] - By[xmo]) -
		    (Bx[ypo] - Bx[ymo]))/2.  ;

	absB2 = Bx[igrid]*Bx[igrid] + 
	  By[igrid]*By[igrid] + 
	  Bz[igrid]*Bz[igrid]  ;
	curlB2 = curlBx*curlBx + curlBy*curlBy + curlBz*curlBz;

	l_res = sqrt(absB2)/max(sqrt(curlB2),tiny_number);

	if (RefineByResistiveLengthSafetyFactor > l_res) {	  
	  FlaggingField[igrid]++;
	}

      }
    }
  }

  /* Count number of flagged Cells. */

  int NumberOfFlaggedCells = 0;
  for (int i = 0; i < size; i++) {
    FlaggingField[i] = (FlaggingField[i] >= 1)? 1 : 0;
    NumberOfFlaggedCells += FlaggingField[i];
  }

  return NumberOfFlaggedCells;
 
}
