/***********************************************************************
/
/  SHARED HELPERS FOR HII AND TAU RADIATIVE TRANSFER TIMESTEPS
/
************************************************************************/

#ifndef ENZO_PHOTON_TIMESTEP_HELPERS_H_
#define ENZO_PHOTON_TIMESTEP_HELPERS_H_

template <typename TableT>
inline float InterpolateLogRateTable(const TableT *table, float log_temp,
                                     float logtem0, float logtem9,
                                     float dlogtem, int nbins) {
  if (nbins < 2 || !(dlogtem > 0.0)) {
    return float(table[0]);
  }
  const float clamped = min(max(log_temp, logtem0), logtem9);
  int tidx = min(nbins - 1, max(1, int((clamped - logtem0) / dlogtem) + 1));
  const float t1 = logtem0 + float(tidx - 1) * dlogtem;
  const int safe_idx = (tidx < nbins - 1) ? tidx : (nbins - 2);
  const float v0 = float(table[safe_idx]);
  const float v1 = float(table[safe_idx + 1]);
  return v0 + (clamped - t1) * (v1 - v0) / dlogtem;
}

// Computes comoving d(n_HII_tilde)/dt_code given comoving species densities
// (hi, hii, de), rate coefficients (kr1, kr2) normalized at InitTime (a = 1),
// proper code inverse-time photoionization rate kph_hi (TimeUnits^-1), and
// a3inv = a^-3.
inline float ComputeComovingHIIdot(float a3inv, float kr1, float kr2,
                                   float hi, float hii, float de,
                                   float kph_hi) {
  return a3inv * (kr1 * hi * de - kr2 * hii * de) + hi * kph_hi;
}

#endif  // ENZO_PHOTON_TIMESTEP_HELPERS_H_
