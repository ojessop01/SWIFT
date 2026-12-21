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
 * @file testRobertsFlow.c
 *
 * @brief Checks that the Roberts flows used to accelerate the gas are
 * incompressible.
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

#if defined(FORCING_ROBERTS_FLOW_ACCELERATION)

/**
 * @brief Compute the acceleration of a particle.
 *
 * @param x The position of the particle.
 * @param terms The properties of the forcing.
 * @param s The #space.
 * @param a (return) The acceleration.
 */
static void get_acceleration(const double x[3],
                             const struct forcing_terms *terms,
                             const struct space *s, double a[3]) {

  struct part p;
  bzero(&p, sizeof(struct part));
  p.x[0] = x[0];
  p.x[1] = x[1];
  p.x[2] = x[2];
  p.h = 1.f;
  p.rho = 1.f;
  p.u = 1.f;
  p.viscosity.alpha = 1.f;
  p.force.pressure = 1.f;
  p.force.soundspeed = 1.f;

  forcing_hydro_terms_apply(0., terms, s, NULL, &p, NULL);

  for (int i = 0; i < 3; ++i) a[i] = p.a_hydro[i];
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct space s;
  bzero(&s, sizeof(struct space));
  s.dim[0] = s.dim[1] = s.dim[2] = 2. * M_PI;

  struct forcing_terms terms;
  bzero(&terms, sizeof(struct forcing_terms));
  terms.u0 = 1.f;
  terms.nu = 1.f;
  terms.Vz_factor = 1.f;
  terms.kv = 1.;

  int failed = 0;
  for (int flow = 0; flow <= 4; ++flow) {

    terms.Flow_kind = (enum flow)flow;

    /* Compute the divergence using finite differences. */
    const double x[3] = {0.3, 0.8, 0.5};
    const double eps = 0.01;
    double div = 0., norm = 0.;
    for (int i = 0; i < 3; ++i) {
      double x_m[3] = {x[0], x[1], x[2]}, x_p[3] = {x[0], x[1], x[2]};
      double a_m[3], a_p[3];
      x_m[i] -= eps;
      x_p[i] += eps;
      get_acceleration(x_m, &terms, &s, a_m);
      get_acceleration(x_p, &terms, &s, a_p);
      div += (a_p[i] - a_m[i]) / (2. * eps);
      norm = max(norm, fabs(a_p[i]));
    }

    message("Flow %d: divergence=%f, max acceleration=%f", flow, div, norm);
    if (norm == 0. || fabs(div) > 1e-3 * norm) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Roberts flow acceleration, nothing to test.\n");
  return 77;
}

#endif
