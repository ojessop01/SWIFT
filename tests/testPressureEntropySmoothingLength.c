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
 * @file testPressureEntropySmoothingLength.c
 *
 * @brief Checks that the comoving smoothing lengths of the pressure-entropy
 * scheme do not change for particles following the Hubble flow.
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

#if defined(HOPKINS_PE_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct part pi, pj;
  bzero(&pi, sizeof(struct part));
  pi.h = 1.f;
  pi.mass = 1.f;
  pi.rho = 1.f;
  pi.rho_bar = 1.f;
  pi.entropy = 1.f;
  pi.entropy_one_over_gamma = 1.f;
  pi.force.P_over_rho2 = 1.f;
  pi.force.soundspeed = 1.f;
  pj = pi;
  pj.x[0] = 1.;

  /* No peculiar velocities */
  const float dx[3] = {-1.f, 0.f, 0.f};
  const float mdx[3] = {1.f, 0.f, 0.f};
  runner_iact_force(1.f, dx, pi.h, pj.h, &pi, &pj, /*a=*/1.f, /*H=*/1.f);
  message("symmetric: dh/dt=[%f %f]", pi.force.h_dt, pj.force.h_dt);
  int failed = pi.force.h_dt != 0.f || pj.force.h_dt != 0.f;

  pi.force.h_dt = 0.f;
  pj.force.h_dt = 0.f;
  runner_iact_nonsym_force(1.f, dx, pi.h, pj.h, &pi, &pj, 1.f, 1.f);
  runner_iact_nonsym_force(1.f, mdx, pj.h, pi.h, &pj, &pi, 1.f, 1.f);
  message("non-symmetric: dh/dt=[%f %f]", pi.force.h_dt, pj.force.h_dt);
  failed |= pi.force.h_dt != 0.f || pj.force.h_dt != 0.f;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the pressure-entropy scheme, nothing to test.\n");
  return 77;
}

#endif
