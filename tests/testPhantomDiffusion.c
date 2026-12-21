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
 * @file testPhantomDiffusion.c
 *
 * @brief Checks that the thermal diffusion of the Phantom scheme transports
 * energy from the hot to the cold particles.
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

#if defined(PHANTOM_SPH)

/**
 * @brief Compute the change of energy of the hot particle in a pair.
 *
 * @param v The velocity of the hot particle towards the cold one.
 * @param alpha The diffusion coefficient.
 * @param symmetric Use the symmetric version of the interaction?
 */
static float get_u_dt(const float v, const float alpha, const int symmetric) {

  struct part pi, pj;
  bzero(&pi, sizeof(struct part));
  pi.h = 1.f;
  pi.mass = 1.f;
  pi.rho = 1.f;
  pi.u = 1.f;
  pi.force.pressure = 1.f;
  pi.force.soundspeed = 1.f;
  pi.diffusion.alpha = alpha;
  pj = pi;

  /* Same pressure but different energies */
  pi.u = 2.f;
  pi.rho = 0.5f;
  pj.x[0] = 1.;
  pi.v[0] = v;

  const float dx[3] = {-1.f, 0.f, 0.f};
  if (symmetric)
    runner_iact_force(1.f, dx, pi.h, pj.h, &pi, &pj, /*a=*/1.f, /*H=*/0.f);
  else
    runner_iact_nonsym_force(1.f, dx, pi.h, pj.h, &pi, &pj, 1.f, 0.f);

  return pi.u_dt;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* The hot particle has to lose energy whether the particles are moving
   * towards each other or not. */
  int failed = 0;
  for (int symmetric = 0; symmetric < 2; ++symmetric) {
    for (int v = -1; v <= 1; v += 2) {
      const float u_dt =
          get_u_dt(v, 1.f, symmetric) - get_u_dt(v, 0.f, symmetric);
      message("%s particles: du/dt of the hot particle by diffusion=%f",
              v > 0 ? "approaching" : "receding", u_dt);
      if (u_dt >= 0.f) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Phantom scheme, nothing to test.\n");
  return 77;
}

#endif
