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
 * @file testSineWavePotential.c
 *
 * @brief Checks that the sine wave potential is added to the acceleration of
 * the particles and does not overwrite the other contributions.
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

#ifdef EXTERNAL_POTENTIAL_SINE_WAVE

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_newton_G = 1.;

  struct external_potential pot;
  bzero(&pot, sizeof(struct external_potential));
  pot.amplitude = 10.;

  /* One particle without any acceleration and one that already has received
   * the contribution of the self-gravity */
  const float a_self = 3.f;
  struct gpart gp1, gp2;
  bzero(&gp1, sizeof(struct gpart));
  bzero(&gp2, sizeof(struct gpart));
  gp1.x[0] = 0.2;
  gp2.x[0] = 0.2;
  gp2.a_grav[0] = a_self;

  external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp1);
  external_gravity_acceleration(/*time=*/0., &pot, &phys_const, &gp2);

  message("a_x=%f, with self-gravity: %f expected: %f", gp1.a_grav[0],
          gp2.a_grav[0], gp1.a_grav[0] + a_self);

  return fabsf(gp2.a_grav[0] - gp1.a_grav[0] - a_self) > 1e-5f;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the sine wave potential, nothing to test.\n");
  return 77;
}

#endif /* EXTERNAL_POTENTIAL_SINE_WAVE */
