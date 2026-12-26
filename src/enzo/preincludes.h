/****************************************************************************
 *                                                                          *
 * Copyright 2009 Laboratory for Computational Astrophysics                 *
 * Copyright 2009 Regents of the University of California                   *
 *                                                                          *
 * This software is released under the terms of the "Enzo Public License"   *
 * in the accompanying LICENSE file.                                        *
 *                                                                          *
 ****************************************************************************/
/***********************************************************************
/  Contains headers that must be included *prior* to inclusion
/  of macros_and_parameters.h, since that so beautifully re-defines 
/  'float', messing up any external library that actually uses 'float' 
/  in its header files.  
/
/  written by: Daniel R. Reynolds
/  date:       June, 2009
/  modified1:  
/
************************************************************************/

#ifndef IMPLICIT_PROBLEM_PREINCLUDES_DEFINED__
#define IMPLICIT_PROBLEM_PREINCLUDES_DEFINED__

#ifdef USE_MPI
#include "mpi.h"
#endif
#ifdef USE_GRACKLE
#include <cstddef>
extern "C" {
#include <grackle.h>
}

struct GrackleFieldBuffer {
    gr_float *ptr;
    void *orig_ptr;
    int size;
    bool allocated;
    void (*copy_back_fn)(void *dest, const gr_float *src, int n);

    GrackleFieldBuffer() : ptr(NULL), orig_ptr(NULL), size(0), allocated(false), copy_back_fn(NULL) {}

    template <typename T>
    gr_float* prepare(T *src, int n, bool copy_in = true) {
        orig_ptr = (void*) src;
        size = n;
        if (src == NULL) {
            ptr = NULL;
            return NULL;
        }
        if (sizeof(gr_float) == sizeof(T)) {
            ptr = (gr_float*) src;
            allocated = false;
        } else {
            ptr = new gr_float[n];
            allocated = true;
            if (copy_in) {
                for (int i = 0; i < n; i++) ptr[i] = (gr_float) src[i];
            }
            copy_back_fn = [](void *dest, const gr_float *src_buf, int count) {
                T *d = (T*) dest;
                for (int i = 0; i < count; i++) d[i] = (T) src_buf[i];
            };
        }
        return ptr;
    }

    void copy_back() {
        if (allocated && ptr && orig_ptr && copy_back_fn) {
            copy_back_fn(orig_ptr, ptr, size);
        }
    }

    ~GrackleFieldBuffer() {
        if (allocated && ptr) {
            delete [] ptr;
        }
    }
};
#endif
/* #include <stdlib.h> */
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifdef USE_HYPRE
#include "HYPRE_sstruct_ls.h"
#endif
#include "performance.h"
#include "ErrorExceptions.h"

#ifdef USE_GRACKLE
#include <cstdint>

inline std::size_t DetectGrackleProbeWriteBytes(const unsigned char (&probe_a5)[16],
                                                const unsigned char (&probe_5a)[16]) {
  for (std::size_t b = 4; b < 8; ++b) {
    if (probe_a5[b] != 0xA5u || probe_5a[b] != 0x5Au) {
      return 8;
    }
  }
  for (std::size_t b = 0; b < 4; ++b) {
    if (probe_a5[b] != 0xA5u || probe_5a[b] != 0x5Au) {
      return 4;
    }
  }
  return 0;
}

inline void VerifyGracklePrecisionConsistency(code_units *grackle_units,
                                              std::size_t enzo_baryon_bytes,
                                              bool is_root_proc) {
#ifdef ENZO_HAVE_GR_CHECK_CONSISTENCY
  if (gr_check_consistency() == 0) {
    snprintf(current_error, sizeof(current_error),
             "Grackle header/library precision ABI mismatch detected by gr_check_consistency() "
             "(header sizeof(gr_float) = %d bytes). Ensure <grackle.h> and libgrackle come from "
             "the same build.\n",
             (int)sizeof(gr_float));
    throw(EnzoFatalException(current_error, __FILE__, __LINE__));
  }
#endif

  if (grackle_data != NULL && grackle_units != NULL) {
    int dims[3] = {1, 1, 1};
    int start[3] = {0, 0, 0};
    int end[3] = {0, 0, 0};
    const std::uint64_t kPositiveFloatAndDouble = 0x400000003F800000ULL;
    alignas(double) unsigned char dens_buf[16] = {};
    alignas(double) unsigned char eint_buf[16] = {};
    memcpy(dens_buf, &kPositiveFloatAndDouble, sizeof(kPositiveFloatAndDouble));
    memcpy(eint_buf, &kPositiveFloatAndDouble, sizeof(kPositiveFloatAndDouble));

    grackle_field_data probe_fields;
    memset(&probe_fields, 0, sizeof(probe_fields));
    probe_fields.grid_rank = 3;
    probe_fields.grid_dimension = dims;
    probe_fields.grid_start = start;
    probe_fields.grid_end = end;
    probe_fields.grid_dx = (gr_float)1.0;
    probe_fields.density = reinterpret_cast<gr_float *>(dens_buf);
    probe_fields.internal_energy = reinterpret_cast<gr_float *>(eint_buf);

    alignas(double) unsigned char probe_a5[16];
    alignas(double) unsigned char probe_5a[16];
    memset(probe_a5, 0xA5, sizeof(probe_a5));
    memset(probe_5a, 0x5A, sizeof(probe_5a));

    const int saved_prim = grackle_data->primordial_chemistry;
    grackle_data->primordial_chemistry = 0;
    const int rc1 =
        calculate_pressure(grackle_units, &probe_fields, reinterpret_cast<gr_float *>(probe_a5));
    const int rc2 =
        calculate_pressure(grackle_units, &probe_fields, reinterpret_cast<gr_float *>(probe_5a));
    grackle_data->primordial_chemistry = saved_prim;

    if (rc1 != 0 && rc2 != 0) {
      const std::size_t lib_bytes = DetectGrackleProbeWriteBytes(probe_a5, probe_5a);
      if (lib_bytes != 0 && lib_bytes != sizeof(gr_float)) {
        snprintf(current_error, sizeof(current_error),
                 "Grackle header/library precision ABI mismatch: <grackle.h> defines %d-bit "
                 "gr_float, but linked libgrackle was compiled with %d-bit gr_float.\n",
                 (int)(sizeof(gr_float) * 8), (int)(lib_bytes * 8));
        throw(EnzoFatalException(current_error, __FILE__, __LINE__));
      }
    }
  }

  if (sizeof(gr_float) != enzo_baryon_bytes) {
    if (is_root_proc) {
      fprintf(stderr,
              "WARNING: Enzo baryon precision (%d-bit) does not match Grackle precision "
              "(%d-bit gr_float). Converting field buffers dynamically via GrackleFieldBuffer.\n",
              (int)(enzo_baryon_bytes * 8), (int)(sizeof(gr_float) * 8));
    }
  }
}
#endif // USE_GRACKLE

#endif
