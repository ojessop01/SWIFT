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
 * @file testDynamicalFrictionRest.c
 *
 * @brief Checks the dynamical friction of the MWPotential2014 model for a
 * particle at rest.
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

#if defined(EXTERNAL_POTENTIAL_MWPotential2014)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Units of 10^10 Msun, kpc and km/s */
  const double kpc = 3.08567758e21;
  struct unit_system us;
  units_init(&us, 1.98841e43, kpc, kpc / 1e5, 1., 1.);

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

  /* A particle at rest and a very slow one */
  float a[2], dt[2];
  for (int i = 0; i < 2; ++i) {
    struct gpart gp;
    bzero(&gp, sizeof(struct gpart));
    gp.x[0] = 50.;
    gp.v_full[1] = i * 1e-3f;
    dt[i] = external_gravity_timestep(/*time=*/0., &pot, &phys_const, &gp);
    external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp);
    a[i] = gp.a_grav[0];
    message("v=%f: a=[%e %e %e] dt=%e", gp.v_full[1], gp.a_grav[0],
            gp.a_grav[1], gp.a_grav[2], dt[i]);
  }

  return !isfinite(a[0]) || fabsf(a[0] - a[1]) > 1e-5f * fabsf(a[1]) ||
         !isfinite(dt[0]);
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the MWPotential2014 model, nothing to test.\n");
  return 77;
}

#endif
