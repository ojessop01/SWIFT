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
#include <math.h>
#include <stdint.h>
#include <string.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "cosmology.h"
#include "neutrino/Default/fermi_dirac.h"
/* clang-format on */

/* 1. Verify neutrino_seed_to_direction produces unit-norm isotropic vectors
 * (<n_x^2> ~ <n_y^2> ~ <n_z^2> ~ 1/3). Before the fix, reusing sqrt(-2 log u0)
 * for n_z broke isotropy. */
static void test_neutrino_direction_isotropy(void) {
  const int nsamples = 100000;
  double sum_sq[3] = {0.0, 0.0, 0.0};

  for (int i = 0; i < nsamples; i++) {
    double n[3];
    neutrino_seed_to_direction((uint64_t)i + 1ULL, n);
    const double norm2 = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
    if (!isfinite(norm2) || fabs(norm2 - 1.0) > 1e-12)
      error("neutrino_seed_to_direction(%d) not unit norm: norm2=%.15g", i,
            norm2);
    sum_sq[0] += n[0] * n[0];
    sum_sq[1] += n[1] * n[1];
    sum_sq[2] += n[2] * n[2];
  }

  for (int d = 0; d < 3; d++) {
    const double mean_sq = sum_sq[d] / (double)nsamples;
    if (fabs(mean_sq - (1.0 / 3.0)) > 0.01)
      error("neutrino_seed_to_direction anisotropic along axis %d: <n^2>=%.6f",
            d, mean_sq);
  }
}

/* 2. Verify neutrino_seed_to_fermi_dirac never reads out of bounds on extreme
 * seeds and returns finite non-negative momenta. */
static void test_fermi_dirac_bounds(void) {
  const uint64_t edge_seeds[] = {0ULL, 1ULL, 2ULL, UINT64_MAX - 1ULL,
                                 UINT64_MAX};
  for (size_t i = 0; i < sizeof(edge_seeds) / sizeof(edge_seeds[0]); i++) {
    const double y = neutrino_seed_to_fermi_dirac(edge_seeds[i]);
    if (!isfinite(y) || y < 0.0)
      error("neutrino_seed_to_fermi_dirac(%llu) returned invalid %g",
            (unsigned long long)edge_seeds[i], y);
  }
  for (uint64_t s = 0; s < 10000; s++) {
    const double y = neutrino_seed_to_fermi_dirac(s * 2654435761ULL);
    if (!isfinite(y) || y < 0.0)
      error("neutrino_seed_to_fermi_dirac failed on sample %llu: %g",
            (unsigned long long)s, y);
  }
}

#ifdef HAVE_LIBGSL
/* 3. Verify massive-neutrino density table interpolation is continuous across
 * log_a_long_mid (no 1-bin endpoint offset) and cosmology_init completes
 * cleanly with GSL integration. */
static void test_neutrino_table_continuity(void) {
  struct unit_system us;
  units_init_cgs(&us);
  struct phys_const pc;
  phys_const_init(&us, NULL, &pc);

  struct swift_params params;
  parser_init("", &params);
  parser_set_param(&params, "Cosmology:Omega_cdm:0.2589");
  parser_set_param(&params, "Cosmology:Omega_lambda:0.6911");
  parser_set_param(&params, "Cosmology:Omega_b:0.0486");
  parser_set_param(&params, "Cosmology:h:0.6774");
  parser_set_param(&params, "Cosmology:a_begin:0.01");
  parser_set_param(&params, "Cosmology:a_end:1.0");
  parser_set_param(&params, "Cosmology:N_nu:1");
  parser_set_param(&params, "Cosmology:M_nu_eV:0.15");

  struct cosmology c;
  cosmology_init(&params, &us, &pc, &c);

  const double a_mid = exp(c.log_a_long_mid);
  const double left = cosmology_get_neutrino_density(&c, a_mid * (1.0 - 1e-8));
  const double at_mid = cosmology_get_neutrino_density(&c, a_mid);
  const double right = cosmology_get_neutrino_density(&c, a_mid * (1.0 + 1e-8));
  const double rel_jump = fabs(right - left) / fabs(at_mid);
  if (!isfinite(rel_jump) || rel_jump > 1e-5)
    error("Discontinuity at log_a_long_mid: left=%.10g mid=%.10g right=%.10g",
          left, at_mid, right);

  const double at_begin =
      cosmology_get_neutrino_density(&c, exp(c.log_a_long_begin));
  if (fabs(at_begin - c.neutrino_density_early_table[0]) > 1e-12)
    error("Early table start endpoint mismatch: %.12g vs %.12g", at_begin,
          c.neutrino_density_early_table[0]);

  if (!isfinite(c.universe_age_at_present_day) ||
      c.universe_age_at_present_day <= 0.0)
    error("Invalid universe age: %g", c.universe_age_at_present_day);

  cosmology_clean(&c);
}
#endif

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_neutrino_direction_isotropy();
  test_fermi_dirac_bounds();
#ifdef HAVE_LIBGSL
  test_neutrino_table_continuity();
#endif

  message("All cosmology and neutrino regression checks passed.");
  return 0;
}
