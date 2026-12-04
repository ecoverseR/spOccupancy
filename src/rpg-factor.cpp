#define R_NO_REMAP
#include <R.h>
#include <Rmath.h>
#include <BayesLogit.h>
#include "rpg.h"

// Factor samplers own R's RNG state and call this outside OpenMP regions.
// Their PG shapes are integers; Devroye's sampler avoids approximations for
// large shapes. Keep the existing generator for other model families.
double rpgFactor(int n, double z){
  if (n < 0 || !R_FINITE(z)) {
    Rf_error("invalid Polya-Gamma shape or tilt");
  }
  if (n == 0) return 0.0;
  static BayesLogit_rpg_devroye_t draw = BayesLogit_rpg_devroye();
  double value = draw(n, z);
  if (!R_FINITE(value) || value <= 0.0) {
    Rf_error("BayesLogit returned an invalid Polya-Gamma draw");
  }
  return value;
}
