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
 * @file testTillotsonColdCurve.c
 *
 * @brief Checks the tabulated cold curve of the custom Tillotson materials.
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

#if defined(EOS_PLANETARY)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Basalt, but with a different range of densities for the table */
  const enum eos_planetary_material_id mat_id = eos_planetary_id_Til_basalt;
  struct Til_params mat;
  bzero(&mat, sizeof(struct Til_params));
  set_Til_basalt(&mat, mat_id);
  mat.rho_cold_min = 1000.f;
  mat.rho_cold_max = 10000.f;
  set_Til_u_cold(&mat, mat_id);

  int failed = 0;
  for (float rho = 2000.f; rho < 9000.f; rho += 1000.f) {
    const float table = compute_fast_u_cold(rho, &mat);
    const float expected = compute_u_cold(rho, &mat, mat_id);
    message("rho=%f: u_cold=%e expected=%e", rho, table, expected);
    if (fabsf(table - expected) > 0.01f * fabsf(expected) + 100.f) failed = 1;
  }

  free(mat.A1_u_cold);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the planetary equations of state, nothing to test.\n");
  return 77;
}

#endif
