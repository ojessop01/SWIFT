/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (C) 2026 Owen Jessop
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

/**
 * @file testSinkAngularMomentum.c
 *
 * @brief Checks that the angular momentum criterion of the GEAR sinks does not
 * depend on the scale-factor for a given physical configuration.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#if defined(SINK_GEAR)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct gravity_props grav_props;
  bzero(&grav_props, sizeof(struct gravity_props));
  grav_props.G_Newton = 1.f;

  /* Everything in physical coordinates */
  const float r = 0.5f, r_cut = 1.f, mass = 1.f, v = 0.1f;

  int failed = 0;
  for (int i = 1; i <= 100; i *= 10) {

    struct cosmology cosmo;
    cosmology_init_no_cosmo(&cosmo);
    cosmo.a = 1. / i;
    cosmo.a_inv = i;

    const float dx[3] = {r / (float)cosmo.a, 0.f, 0.f};
    const float dv[3] = {0.f, v * (float)cosmo.a, 0.f};
    float L2_kepler = 0.f, L2 = 0.f;
    sink_compute_angular_momenta_criterion(dx, dv, r / cosmo.a, r_cut / cosmo.a,
                                           mass, &cosmo, &grav_props,
                                           &L2_kepler, &L2);

    const float expected = r_cut * r_cut * r_cut * r_cut * mass / (r * r * r);
    message("a=%f: L2_kepler=%f expected=%f L2=%f expected=%f", cosmo.a,
            L2_kepler, expected, L2, r * r * v * v);
    if (fabsf(L2_kepler - expected) > 1e-4f * expected) failed = 1;
    if (fabsf(L2 - r * r * v * v) > 1e-4f * r * r * v * v) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the GEAR sinks, nothing to test.\n");
  return 77;
}

#endif
