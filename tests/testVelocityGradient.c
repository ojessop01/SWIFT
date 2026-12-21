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
 * @file testVelocityGradient.c
 *
 * @brief Checks that the velocity gradients of the Gasoline scheme are the same
 * for particles interacting across the edge of a periodic box.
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

#if defined(GASOLINE_SPH)

/**
 * @brief Compute the velocity gradients of a pair of particles.
 *
 * @param x_i Position of the first particle along the x axis.
 * @param x_j Position of the second particle along the x axis.
 * @param symmetric Use the symmetric version of the interaction?
 * @param grad (return) dv_x/dx of both particles before normalisation.
 */
static void get_gradient(const double x_i, const double x_j,
                         const int symmetric, float grad[2]) {

  struct part pi, pj;
  bzero(&pi, sizeof(struct part));
  bzero(&pj, sizeof(struct part));
  pi.x[0] = x_i;
  pj.x[0] = x_j;
  pi.v[0] = 1.f;
  pi.h = pj.h = 0.1f;
  pi.mass = pj.mass = 1.f;
  pi.u = pj.u = 1.f;

  /* Separation in a periodic box of size 1 */
  const float dx[3] = {(float)nearest(x_i - x_j, 1.), 0.f, 0.f};
  const float mdx[3] = {-dx[0], 0.f, 0.f};
  const float r2 = dx[0] * dx[0];

  if (symmetric) {
    runner_iact_density(r2, dx, pi.h, pj.h, &pi, &pj, /*a=*/1.f, /*H=*/0.f);
  } else {
    runner_iact_nonsym_density(r2, dx, pi.h, pj.h, &pi, &pj, 1.f, 0.f);
    runner_iact_nonsym_density(r2, mdx, pj.h, pi.h, &pj, &pi, 1.f, 0.f);
  }

  grad[0] = pi.viscosity.velocity_gradient[0][0];
  grad[1] = pj.viscosity.velocity_gradient[0][0];
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  for (int symmetric = 0; symmetric < 2; ++symmetric) {

    /* Same separation inside the box and across its edge */
    float inside[2], across[2];
    get_gradient(0.55, 0.45, symmetric, inside);
    get_gradient(0.05, 0.95, symmetric, across);

    message("%s: inside=[%e %e] across the edge=[%e %e]",
            symmetric ? "symmetric" : "non-symmetric", inside[0], inside[1],
            across[0], across[1]);

    for (int i = 0; i < 2; ++i)
      if (fabsf(inside[i] - across[i]) > 1e-4f * fabsf(inside[i])) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gasoline scheme, nothing to test.\n");
  return 77;
}

#endif
