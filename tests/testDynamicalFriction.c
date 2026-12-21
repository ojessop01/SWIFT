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
 * @file testDynamicalFriction.c
 *
 * @brief Checks that the dynamical friction of the MWPotential2014 model does
 * not depend on the internal system of units.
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

#if defined(EXTERNAL_POTENTIAL_MWPotential2014) && defined(HAVE_LIBGSL)

/**
 * @brief Compute the dynamical friction in cgs units.
 *
 * @param unit_velocity The internal unit of velocity in km/s.
 *
 * @return The deceleration of a particle at 50 kpc moving at 200 km/s.
 */
static double get_friction(const double unit_velocity) {

  /* Units of 10^10 Msun and kpc */
  const double kpc = 3.08567758e21, km = 1e5;
  struct unit_system us;
  units_init(&us, 1.98841e43, kpc, kpc / (unit_velocity * km), 1., 1.);

  struct swift_params *params = malloc(sizeof(struct swift_params));
  if (params == NULL) error("Couldn't allocate the parameters");
  parser_init("", params);
  parser_set_param(params, "MWPotential2014Potential:position:0,0,0");
  parser_set_param(params, "MWPotential2014Potential:useabspos:1");
  parser_set_param(params, "MWPotential2014Potential:timestep_mult:0.01");
  parser_set_param(params, "MWPotential2014Potential:epsilon:0.01");
  parser_set_param(params,
                   "MWPotential2014Potential:potential_factors:0.4367,1.,0.5");
  parser_set_param(params,
                   "MWPotential2014Potential:with_dynamical_friction:1");

  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);

  struct space s;
  bzero(&s, sizeof(struct space));

  struct external_potential pot;
  bzero(&pot, sizeof(struct external_potential));
  potential_init(params, &phys_const, &us, &s, &pot);
  free(params);

  /* On the x-axis and moving along y, the only force along y is the friction */
  struct gpart gp;
  bzero(&gp, sizeof(struct gpart));
  gp.x[0] = 50.;
  gp.v_full[1] = 200. / unit_velocity;
  external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp);

  return gp.a_grav[1] * phys_const.const_newton_G *
         units_cgs_conversion_factor(&us, UNIT_CONV_ACCELERATION);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  const double a_ref = get_friction(1.);
  const double units[3] = {0.1, 2., 10.};
  for (int i = 0; i < 3; i++) {
    const double a = get_friction(units[i]);
    message("Unit of velocity: %4.1f km/s, a=%e cm/s^2 expected=%e cm/s^2",
            units[i], a, a_ref);
    if (fabs(a - a_ref) > 1e-3 * fabs(a_ref)) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the MWPotential2014 model, nothing to test.\n");
  return 77;
}

#endif
