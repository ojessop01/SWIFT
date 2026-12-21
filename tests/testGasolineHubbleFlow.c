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
 * @file testGasolineHubbleFlow.c
 *
 * @brief Checks the velocity gradients of the Gasoline scheme for particles
 * following the Hubble flow.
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

/**
 * @brief Compute the velocity gradients of a particle in a uniform lattice.
 *
 * @param p (return) The particle.
 * @param v The velocities are v[i] * x[i].
 * @param cosmo The cosmological model.
 */
static void run_density(struct part *p, const float v[3],
                        const struct cosmology *cosmo) {

  bzero(p, sizeof(struct part));
  p->h = 1.2348f;
  p->mass = 1.f;
  p->u = 1.f;
  hydro_init_part(p, NULL);

  for (int i = -N; i <= N; ++i) {
    for (int j = -N; j <= N; ++j) {
      for (int k = -N; k <= N; ++k) {

        if (i == 0 && j == 0 && k == 0) continue;

        struct part pj;
        bzero(&pj, sizeof(struct part));
        pj.h = p->h;
        pj.mass = 1.f;
        pj.u = 1.f;
        pj.x[0] = i;
        pj.x[1] = j;
        pj.x[2] = k;
        pj.v[0] = v[0] * i;
        pj.v[1] = v[1] * j;
        pj.v[2] = v[2] * k;

        const float dx[3] = {(float)-i, (float)-j, (float)-k};
        const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

        if (r2 < p->h * p->h * kernel_gamma2)
          runner_iact_nonsym_density(r2, dx, p->h, pj.h, p, &pj, cosmo->a,
                                     cosmo->H);
      }
    }
  }

  hydro_end_density(p, cosmo);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.H = 2.;

  /* No peculiar velocities: the physical gradient is H on the diagonal */
  const float v[3] = {0.f, 0.f, 0.f};
  struct part p;
  run_density(&p, v, &cosmo);

  int failed = 0;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      const float expected = i == j ? cosmo.H : 0.f;
      const float grad = p.viscosity.velocity_gradient[i][j];
      message("dv_%d/dx_%d=%f expected=%f", i, j, grad, expected);
      if (fabsf(grad - expected) > 1e-4f) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gasoline scheme, nothing to test.\n");
  return 77;
}

#endif
