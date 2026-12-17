/*******************************************************************************
 * This file is part of SWIFT.
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as published
 * by the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
 ******************************************************************************/

/* Config parameters. */
#include <config.h>

/* System includes. */
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "exp.h"
#include "log.h"
#include "random.h"
#include "riemann/riemann_hllc.h"
#include "sign.h"
#include "units.h"
/* clang-format on */

/* 1. Verify optimized_expf handles underflow and overflow cleanly. */
static void test_optimized_expf_bounds(void) {
  if (optimized_expf(-200.0f) != 0.0f)
    error("optimized_expf(-200) expected 0.0f, got %g",
          optimized_expf(-200.0f));
  if (optimized_expf(-100.0f) != 0.0f)
    error("optimized_expf(-100) expected 0.0f, got %g",
          optimized_expf(-100.0f));
  if (!isinf(optimized_expf(200.0f)) || optimized_expf(200.0f) < 0.0f)
    error("optimized_expf(200) expected +INFINITY, got %g",
          optimized_expf(200.0f));
  const float e1 = optimized_expf(1.0f);
  if (fabsf(e1 - expf(1.0f)) > 1e-4f)
    error("optimized_expf(1.0) inaccurate: %g vs %g", e1, expf(1.0f));
}

/* 2. Verify optimized_logf handles 0 and negative inputs cleanly. */
static void test_optimized_logf_bounds(void) {
  const float l0 = optimized_logf(0.0f);
  if (!isinf(l0) || l0 > 0.0f)
    error("optimized_logf(0) expected -INFINITY, got %g", l0);
  if (!isnan(optimized_logf(-1.0f)))
    error("optimized_logf(-1) expected NAN, got %g", optimized_logf(-1.0f));
  const float l2 = optimized_logf(2.0f);
  if (fabsf(l2 - logf(2.0f)) > 2e-2f)
    error("optimized_logf(2.0) inaccurate: %g vs %g", l2, logf(2.0f));
}

/* 3. Verify signf returns 1 for >= 0 and 0 for < 0. */
static void test_signf(void) {
  if (signf(3.0f) != 1 || signf(0.0f) != 1 || signf(-3.0f) != 0)
    error("signf returned unexpected values");
}

/* 4. Verify random_number_stellar_winds does not collide and large IDs work. */
static void test_random_fixes(void) {
  if ((long long)random_number_stellar_winds ==
      (long long)random_number_BH_swallow)
    error("random_number_stellar_winds collides with random_number_BH_swallow");
  const double r = random_unit_interval_two_IDs(
      INT64_MAX - 17LL, INT64_MAX - 31LL, (integertime_t)123456789LL,
      random_number_stellar_winds);
  if (!isfinite(r) || r < 0.0 || r >= 1.0)
    error("random_unit_interval_two_IDs out of [0, 1): %g", r);
}

/* 5. Verify UNIT_CONV_MAGNETIC_CROSS_HELICITY dimensions: M^1 L^1 T^-3 I^-1. */
static void test_cross_helicity_units(void) {
  float exp_arr[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
  units_get_base_unit_exponents_array(exp_arr,
                                      UNIT_CONV_MAGNETIC_CROSS_HELICITY);
  if (exp_arr[UNIT_MASS] != 1.f || exp_arr[UNIT_LENGTH] != 1.f ||
      exp_arr[UNIT_TIME] != -3.f || exp_arr[UNIT_CURRENT] != -1.f ||
      exp_arr[UNIT_TEMPERATURE] != 0.f)
    error("UNIT_CONV_MAGNETIC_CROSS_HELICITY exponents wrong: [%g,%g,%g,%g,%g]",
          exp_arr[0], exp_arr[1], exp_arr[2], exp_arr[3], exp_arr[4]);
}

/* 6. Verify HLLC Riemann solver handles zero-pressure cold gas without NaN. */
static void test_riemann_hllc_zero_pressure(void) {
  const float WL[5] = {1.0f, 0.5f, 0.0f, 0.0f, 0.0f};
  const float WR[5] = {1.0f, 0.5f, 0.0f, 0.0f, 0.0f};
  const float n[3] = {1.0f, 0.0f, 0.0f};
  const float vij[3] = {0.0f, 0.0f, 0.0f};
  float flux[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
  riemann_solve_for_flux(WL, WR, n, vij, flux);
  for (int i = 0; i < 5; i++) {
    if (!isfinite(flux[i]))
      error("HLLC Riemann solver produced non-finite flux[%d]=%g for P=0", i,
            flux[i]);
  }
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_optimized_expf_bounds();
  test_optimized_logf_bounds();
  test_signf();
  test_random_fixes();
  test_cross_helicity_units();
  test_riemann_hllc_zero_pressure();

  message("All math, units, and Riemann regression checks passed.");
  return 0;
}
