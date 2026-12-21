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
 * @file testGasolineDiffusion.c
 *
 * @brief Checks the thermal diffusion of the Gasoline scheme against the
 * solution for a quadratic internal energy profile.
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

#if defined(GASOLINE_SPH) && defined(HYDRO_DIMENSION_3D)

/* Number of particles on each side of the central one */
#define N 4

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  const float rate = 0.5f;
  int failed = 0;

  /* Use two different resolutions, the answer does not depend on it */
  for (int n = 0; n < 2; ++n) {

    const float delta = n == 0 ? 1.f : 0.1f;

    struct part pi;
    bzero(&pi, sizeof(struct part));
    pi.h = 1.2348f * delta;
    pi.mass = delta * delta * delta;
    pi.rho = 1.f;
    pi.force.f = 1.f;
    pi.force.soundspeed = 1.f;
    pi.diffusion.rate = rate;

    for (int i = -N; i <= N; ++i) {
      for (int j = -N; j <= N; ++j) {
        for (int k = -N; k <= N; ++k) {

          if (i == 0 && j == 0 && k == 0) continue;

          /* u = x^2, i.e. laplacian(u) = 2 */
          struct part pj = pi;
          pj.x[0] = i * delta;
          pj.x[1] = j * delta;
          pj.x[2] = k * delta;
          pj.u = pj.x[0] * pj.x[0];

          const float dx[3] = {(float)-pj.x[0], (float)-pj.x[1],
                               (float)-pj.x[2]};
          const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

          if (r2 < pi.h * pi.h * kernel_gamma2)
            runner_iact_nonsym_force(r2, dx, pi.h, pj.h, &pi, &pj, /*a=*/1.f,
                                     /*H=*/0.f);
        }
      }
    }

    const float expected = 2.f * rate;
    message("inter-particle separation=%f: du/dt=%f expected=%f", delta,
            pi.u_dt, expected);
    if (fabsf(pi.u_dt - expected) > 0.05f * expected) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gasoline scheme, nothing to test.\n");
  return 77;
}

#endif
