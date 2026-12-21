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
 * @file testExternalTimestep.c
 *
 * @brief Checks the time-step criterion |a| / |da/dt| used by some of the
 * external potentials against a numerical derivative of the acceleration.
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

#if defined(EXTERNAL_POTENTIAL_POINTMASS) ||      \
    defined(EXTERNAL_POTENTIAL_POINTMASS_SOFT) || \
    defined(EXTERNAL_POTENTIAL_ISOTHERMAL)

/* Number of positions and velocities tested */
#define N_TESTS 1000

/* Time used to compute the derivative */
#define DELTA_T 1e-4

/* Relative tolerance on the time-step */
#define TOLERANCE 0.02

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Units of 10^10 Msun, kpc and km/s */
  struct unit_system us;
  units_init(&us, 1.98841e43, 3.08567758e21, 3.08567758e16, 1., 1.);

  struct swift_params *params = malloc(sizeof(struct swift_params));
  if (params == NULL) error("Couldn't allocate the parameters");
  parser_init("", params);
  parser_set_param(params, "PointMassPotential:position:0,0,0");
  parser_set_param(params, "PointMassPotential:useabspos:1");
  parser_set_param(params, "PointMassPotential:mass:1.");
  parser_set_param(params, "PointMassPotential:timestep_mult:1.");
  parser_set_param(params, "PointMassPotential:softening:2.");
  parser_set_param(params, "IsothermalPotential:position:0,0,0");
  parser_set_param(params, "IsothermalPotential:useabspos:1");
  parser_set_param(params, "IsothermalPotential:vrot:200.");
  parser_set_param(params, "IsothermalPotential:timestep_mult:1.");
  parser_set_param(params, "IsothermalPotential:epsilon:1.");

  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);

  struct space s;
  bzero(&s, sizeof(struct space));

  struct external_potential pot;
  bzero(&pot, sizeof(struct external_potential));
  potential_init(params, &phys_const, &us, &s, &pot);
  potential_print(&pot);

  srand(1234);

  int count = 0;
  double max_error = 0.;
  for (int n = 0; n < N_TESTS; n++) {

    struct gpart gp;
    bzero(&gp, sizeof(struct gpart));
    gp.mass = 1.f;
    for (int k = 0; k < 3; k++) {
      gp.x[k] = random_uniform(1., 10.);
      gp.v_full[k] = random_uniform(-200., 200.);
    }

    /* Accelerations at the current position and just before and after */
    struct gpart gp_m = gp, gp_p = gp;
    for (int k = 0; k < 3; k++) {
      gp_m.x[k] -= gp.v_full[k] * DELTA_T;
      gp_p.x[k] += gp.v_full[k] * DELTA_T;
    }
    external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp);
    external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp_m);
    external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp_p);

    double a2 = 0., dota2 = 0.;
    for (int k = 0; k < 3; k++) {
      const double dota =
          ((double)gp_p.a_grav[k] - (double)gp_m.a_grav[k]) / (2. * DELTA_T);
      a2 += (double)gp.a_grav[k] * (double)gp.a_grav[k];
      dota2 += dota * dota;
    }
    const double dt_expected = sqrt(a2 / dota2);

    /* The factor G is added to the accelerations at the end of the step */
    for (int k = 0; k < 3; k++) gp.a_grav[k] *= phys_const.const_newton_G;
    const double dt =
        external_gravity_timestep(/*time=*/0., &pot, &phys_const, &gp);

    const double error = fabs(dt - dt_expected) / dt_expected;
    if (error > TOLERANCE) count++;
    max_error = max(max_error, error);
  }

  message("%d of %d time-steps are wrong (max. rel. error: %e)", count, N_TESTS,
          max_error);

  free(params);

  return count > 0;
}

#else

int main(int argc, char *argv[]) {
  printf("No external potential with this time-step criterion to test.\n");
  return 77;
}

#endif
