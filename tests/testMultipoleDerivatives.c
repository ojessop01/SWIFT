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
 * @file testMultipoleDerivatives.c
 *
 * @brief Checks the derivatives of the potential needed by the lowest order
 * multipole-to-local kernels.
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

/* Not included by swift.h */
#include "gravity_derivatives.h"

#if SELF_GRAVITY_MULTIPOLE_ORDER > 0

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  const float r[3] = {1.f, 2.f, 3.f};
  const float r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
  const float r_inv = 1.f / sqrtf(r2);

  /* Newtonian potential, the memory is not initialised by the callers */
  struct potential_derivatives_M2L pot;
  memset(&pot, 0x55, sizeof(struct potential_derivatives_M2L));
  potential_derivatives_compute_M2L(r[0], r[1], r[2], r2, r_inv, /*eps=*/0.f,
                                    /*periodic=*/0, /*r_s_inv=*/0.f, &pot);

  const float r_inv3 = r_inv * r_inv * r_inv;
  const float values[4] = {pot.D_000, pot.D_100, pot.D_010, pot.D_001};
  const float expected[4] = {r_inv, -r[0] * r_inv3, -r[1] * r_inv3,
                             -r[2] * r_inv3};
  int failed = 0;
  for (int i = 0; i < 4; ++i) {
    message("Order %d, term %d: %e expected=%e", SELF_GRAVITY_MULTIPOLE_ORDER,
            i, values[i], expected[i]);
    if (!(fabsf(values[i] - expected[i]) < 1e-5f * fabsf(expected[i])))
      failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("No derivatives needed, nothing to test.\n");
  return 77;
}

#endif
