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
 * @file testStellarInterpolation.c
 *
 * @brief Checks the 2D interpolation of the GEAR stellar evolution tables close
 * to their boundaries.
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
#include "feedback/GEAR/interpolation.h"

#if defined(FEEDBACK_GEAR) || defined(FEEDBACK_GEAR_MECHANICAL)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* A table with f(x, y) = 1 + x + 10 * y for x and y in [0, 3] */
  const int N = 4;
  double data[16];
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j) data[i * N + j] = 1. + i + 10. * j;

  const enum interpolate_boundary_condition conditions[2] = {
      boundary_condition_zero, boundary_condition_const};
  int failed = 0;

  for (int k = 0; k < 2; ++k) {

    struct interpolation_2d interp;
    interpolate_2d_init(&interp, 0.f, 3.f, N, 0.f, 3.f, N, 0.f, 0.f, 1.f, 1.f,
                        N, N, data, boundary_condition_const);
    interp.boundary_condition = conditions[k];

    /* Inside of the table, and just outside of its lower edges */
    const float x[4][2] = {
        {0.5f, 0.5f}, {-0.5f, 0.f}, {0.f, -0.5f}, {-2.f, 0.f}};
    const float inside[4] = {6.5f, 0.f, 0.f, 0.f};
    for (int i = 0; i < 4; ++i) {
      const float expected =
          i == 0 ? inside[0]
                 : (conditions[k] == boundary_condition_zero ? 0.f : 1.f);
      const float value = interpolate_2d(&interp, x[i][0], x[i][1]);
      message("%s boundaries: f(%f, %f)=%f expected=%f",
              conditions[k] == boundary_condition_zero ? "zero" : "constant",
              x[i][0], x[i][1], value, expected);
      if (fabsf(value - expected) > 1e-4f) failed = 1;
    }

    interpolate_2d_free(&interp);
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the GEAR feedback, nothing to test.\n");
  return 77;
}

#endif
