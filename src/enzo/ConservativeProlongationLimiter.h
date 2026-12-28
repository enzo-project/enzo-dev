/***********************************************************************
/
/  BOUND-PRESERVING CONSERVATIVE AMR PROLONGATION HELPERS
/
/  PURPOSE:
/    Enforces the discrete maximum principle on specific (per-unit-mass)
/    hydrodynamic fields q = Q / rho during ConservativeInterpolation
/    prolongation while preserving exact parent conservation:
/      sum_{c in P} rho_c * q_c = N_c * rho_bar * q_bar
/    Also enforces positive inferred specific internal energy across
/    each coarse cell's child block when DualEnergyFormalism == 0.
/
************************************************************************/

#ifndef ENZO_CONSERVATIVE_PROLONGATION_LIMITER_H_
#define ENZO_CONSERVATIVE_PROLONGATION_LIMITER_H_

namespace enzo_prolong {

inline float cpl_min(float a, float b) { return (a < b) ? a : b; }
inline float cpl_max(float a, float b) { return (a > b) ? a : b; }
inline float cpl_abs(float a) { return (a >= float(0.0)) ? a : -a; }
inline int cpl_imin(int a, int b) { return (a < b) ? a : b; }
inline int cpl_imax(int a, int b) { return (a > b) ? a : b; }

inline float cpl_eps_tol(float scale) {
#ifdef CONFIG_BFLOAT_4
  return float(16.0f * FLT_EPSILON) * scale;
#else
  return float(16.0 * DBL_EPSILON) * scale;
#endif
}

// Zhang-Shu bound-preserving coarse-block limiter applied right after `div3d`
// converts a conservatively prolonged child buffer `child_q` (dimensions
// `temp_dim`) back to specific values. Preserves exact parent conservation
// sum_{c in P} rho_c * q_c = N_c * rho_bar * q_bar while bounding q_c within
// the 3^rank parent stencil range [q_min, q_max].
inline void LimitConservativeProlongedSpecificGrid(
    int rank, const float *parent_conserved, const float *parent_density,
    const int parent_dim[], const int parent_temp_start_index[],
    const int refinement[], float *child_q, const int temp_dim[]) {
  if (rank < 1 || rank > 3 || parent_conserved == NULL ||
      parent_density == NULL || child_q == NULL) {
    return;
  }

  const int r0 = (rank >= 1 && refinement[0] > 0) ? refinement[0] : 1;
  const int r1 = (rank >= 2 && refinement[1] > 0) ? refinement[1] : 1;
  const int r2 = (rank >= 3 && refinement[2] > 0) ? refinement[2] : 1;
  const int pad0 = (rank >= 1) ? (parent_temp_start_index[0] / r0) : 0;
  const int pad1 = (rank >= 2) ? (parent_temp_start_index[1] / r1) : 0;
  const int pad2 = (rank >= 3) ? (parent_temp_start_index[2] / r2) : 0;
  const int cdim0 = (rank >= 1) ? (temp_dim[0] / r0) : 1;
  const int cdim1 = (rank >= 2) ? (temp_dim[1] / r1) : 1;
  const int cdim2 = (rank >= 3) ? (temp_dim[2] / r2) : 1;

  const int pd0 = parent_dim[0];
  const int pplane = pd0 * ((rank >= 2) ? parent_dim[1] : 1);
  const int td0 = temp_dim[0];
  const int tplane = td0 * ((rank >= 2) ? temp_dim[1] : 1);

  const int pmax0 = parent_dim[0] - 1;
  const int pmax1 = ((rank >= 2) ? parent_dim[1] : 1) - 1;
  const int pmax2 = ((rank >= 3) ? parent_dim[2] : 1) - 1;
  const int dj_max = (rank >= 2) ? 1 : 0;
  const int dk_max = (rank >= 3) ? 1 : 0;

  for (int k = 0; k < cdim2; ++k) {
    const int pk = pad2 + k;
    for (int j = 0; j < cdim1; ++j) {
      const int pj = pad1 + j;
      for (int i = 0; i < cdim0; ++i) {
        const int pi = pad0 + i;
        const int p_center = pk * pplane + pj * pd0 + pi;
        const float rho_center = parent_density[p_center];
        if (!(rho_center > float(0.0))) {
          continue;
        }

        const float q_bar = parent_conserved[p_center] / rho_center;
        float q_min = q_bar;
        float q_max = q_bar;
        for (int dk = -dk_max; dk <= dk_max; ++dk) {
          const int cz = cpl_imin(cpl_imax(pk + dk, 0), pmax2);
          for (int dj = -dj_max; dj <= dj_max; ++dj) {
            const int cy = cpl_imin(cpl_imax(pj + dj, 0), pmax1);
            for (int di = -1; di <= 1; ++di) {
              const int cx = cpl_imin(cpl_imax(pi + di, 0), pmax0);
              const int idx = cz * pplane + cy * pd0 + cx;
              const float r = parent_density[idx];
              if (r > float(0.0)) {
                const float q = parent_conserved[idx] / r;
                if (q < q_min) q_min = q;
                if (q > q_max) q_max = q;
              }
            }
          }
        }

        const float scale =
            cpl_max(cpl_max(cpl_abs(q_bar), float(1.0)),
                    cpl_max(cpl_abs(q_min), cpl_abs(q_max)));
        const float tol = cpl_eps_tol(scale);
        const float hi_allow = cpl_max(float(0.0), q_max - q_bar);
        const float lo_allow = cpl_min(float(0.0), q_min - q_bar);

        float theta = float(1.0);
        const int ck0 = k * r2;
        const int cj0 = j * r1;
        const int ci0 = i * r0;
        for (int k1 = 0; k1 < r2; ++k1) {
          const int k_off = (ck0 + k1) * tplane;
          for (int j1 = 0; j1 < r1; ++j1) {
            const int row = k_off + (cj0 + j1) * td0;
            for (int i1 = 0; i1 < r0; ++i1) {
              const float dq = child_q[row + ci0 + i1] - q_bar;
              if (dq > hi_allow + tol) {
                theta = cpl_min(theta, hi_allow / dq);
              } else if (dq < lo_allow - tol) {
                theta = cpl_min(theta, lo_allow / dq);
              }
            }
          }
        }

        if (theta < float(1.0)) {
          theta = cpl_max(float(0.0), theta);
          for (int k1 = 0; k1 < r2; ++k1) {
            const int k_off = (ck0 + k1) * tplane;
            for (int j1 = 0; j1 < r1; ++j1) {
              const int row = k_off + (cj0 + j1) * td0;
              for (int i1 = 0; i1 < r0; ++i1) {
                float &qc = child_q[row + ci0 + i1];
                qc = q_bar + theta * (qc - q_bar);
              }
            }
          }
        }
      }
    }
  }
}

// Quadratic scaling factor gamma in [0, 1] ensuring positive inferred child
// specific internal energy when DualEnergyFormalism == 0 while conserving
// exact parent mass, vector momentum, and total energy.
inline float NonDefChildEnergyPositivityGamma(float E_bar, float vx_bar,
                                              float vy_bar, float vz_bar,
                                              float E_c, float vx_c,
                                              float vy_c, float vz_c,
                                              float e_mag_c, float e_floor) {
  const float ke_c = float(0.5) * (vx_c * vx_c + vy_c * vy_c + vz_c * vz_c);
  if (E_c - ke_c - e_mag_c >= e_floor) {
    return float(1.0);
  }
  const float ke_bar =
      float(0.5) * (vx_bar * vx_bar + vy_bar * vy_bar + vz_bar * vz_bar);
  const float c0 = E_bar - ke_bar - e_mag_c;
  if (!(c0 > e_floor)) {
    return float(0.0);
  }
  const float dE = E_c - E_bar;
  const float dvx = vx_c - vx_bar;
  const float dvy = vy_c - vy_bar;
  const float dvz = vz_c - vz_bar;
  const float A = float(0.5) * (dvx * dvx + dvy * dvy + dvz * dvz);
  const float B = dE - (vx_bar * dvx + vy_bar * dvy + vz_bar * dvz);
  const float C = c0 - e_floor;
  const float disc = cpl_max(float(0.0), B * B + float(4.0) * A * C);
  const float denom = static_cast<float>(sqrt(static_cast<double>(disc))) - B;
  if (!(denom > float(0.0))) {
    return float(0.0);
  }
  return cpl_min(float(1.0), cpl_max(float(0.0), (float(2.0) * C) / denom));
}

}  // namespace enzo_prolong

#endif  // ENZO_CONSERVATIVE_PROLONGATION_LIMITER_H_
