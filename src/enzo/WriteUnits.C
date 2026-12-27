/***********************************************************************
/
/  WRITES UNITS TO AN OUTPUT FILE
/
/  written by: Elizabeth Tasker
/  date:       May, 2005
/  modified1:
/
/  PURPOSE:
/
/  NOTE: 
/
************************************************************************/

#include <string.h>
#include <stdio.h>
#include "ErrorExceptions.h"
#include "macros_and_parameters.h"
#include "units.h"

int WriteUnits(FILE *fptr)
{

  /* write output to file */

  fprintf(fptr, "MassUnits = %.17g\n", GlobalMassUnits);
  fprintf(fptr, "DensityUnits    = %" BGOUTSYM "\n", GlobalDensityUnits);
  fprintf(fptr, "TimeUnits    = %" BGOUTSYM "\n", GlobalTimeUnits);
  fprintf(fptr, "LengthUnits  = %" BGOUTSYM "\n", GlobalLengthUnits);
     
  return SUCCESS;
}
