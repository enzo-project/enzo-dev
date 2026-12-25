/***********************************************************************
/
/  PERIODIC PARTICLE COORDINATE WRAPPING HELPERS
/
************************************************************************/

#ifndef ENZO_PERIODIC_PARTICLE_WRAP_H_
#define ENZO_PERIODIC_PARTICLE_WRAP_H_

// Wraps a single particle coordinate `pos` into [left, right) in full FLOAT
// precision, clamping upper floating-point boundary round-off strictly < right.
inline FLOAT WrapPeriodicParticleCoord(FLOAT pos, FLOAT left, FLOAT right) {
  const FLOAT width = right - left;
  if (!(width > FLOAT(0))) {
    return pos;
  }
  if (pos >= left && pos < right) {
    return pos;
  }
  FLOAT wrapped = pos;
  if (wrapped >= right) {
    wrapped -= width;
  } else if (wrapped < left) {
    wrapped += width;
  }
  if (wrapped < left || wrapped >= right) {
    Eint64 periods = static_cast<Eint64>((pos - left) / width);
    if (pos < left && (left + FLOAT(periods) * width) > pos) {
      --periods;
    }
    wrapped = pos - FLOAT(periods) * width;
    while (wrapped >= right) {
      wrapped -= width;
    }
    while (wrapped < left) {
      wrapped += width;
    }
  }
  if (wrapped < left) {
    wrapped = left;
  } else if (wrapped >= right) {
    FLOAT eps = FLOAT(1.19209290e-7);
    if (sizeof(FLOAT) == 8) {
      eps = FLOAT(2.2204460492503131e-16);
    } else if (sizeof(FLOAT) > 8) {
      eps = FLOAT(1.0842021724855044e-19L);
    }
    const FLOAT abs_right = (right >= FLOAT(0)) ? right : -right;
    const FLOAT abs_left = (left >= FLOAT(0)) ? left : -left;
    const FLOAT max_edge = (abs_right > abs_left) ? abs_right : abs_left;
    const FLOAT scale = (max_edge > width) ? max_edge : width;
    const FLOAT step = scale * eps;
    wrapped = right - step;
    if (wrapped >= right) {
      wrapped = right - step * FLOAT(2);
    }
    if (wrapped < left) {
      wrapped = left;
    }
  }
  return wrapped;
}

// RAII scratch buffer that prepares periodic-wrapped output particle coordinates
// without mutating live in-memory ParticlePosition[dim] arrays.
struct ScopedPeriodicCoordBuffer {
  FLOAT *buf;
  ScopedPeriodicCoordBuffer() : buf(NULL) {}
  ~ScopedPeriodicCoordBuffer() { delete [] buf; }

  const FLOAT *Prepare(const FLOAT *src, int n, bool wrap_periodic,
                       FLOAT left, FLOAT right) {
    if (src == NULL || n <= 0 || !wrap_periodic || !(right > left)) {
      return src;
    }
    bool needs_wrap = false;
    for (int i = 0; i < n; i++) {
      if (src[i] < left || src[i] >= right) {
        needs_wrap = true;
        break;
      }
    }
    if (!needs_wrap) {
      return src;
    }
    if (buf == NULL) {
      buf = new FLOAT[n];
    }
    for (int i = 0; i < n; i++) {
      buf[i] = WrapPeriodicParticleCoord(src[i], left, right);
    }
    return buf;
  }
};

#endif  // ENZO_PERIODIC_PARTICLE_WRAP_H_
