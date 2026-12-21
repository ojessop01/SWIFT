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
 * @file testForcingRestart.c
 *
 * @brief Checks that the supernovae of the Balsara-Kim forcing are recovered
 * from a restart file.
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

#if defined(FORCING_BALSARAKIM)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  double times[3] = {1., 2., 3.};
  double x_SN[3] = {0.1, 0.2, 0.3};
  double y_SN[3] = {0.4, 0.5, 0.6};
  double z_SN[3] = {0.7, 0.8, 0.9};

  struct forcing_terms terms;
  bzero(&terms, sizeof(struct forcing_terms));
  terms.num_supernovae = 3;
  terms.times = times;
  terms.x_SN = x_SN;
  terms.y_SN = y_SN;
  terms.z_SN = z_SN;

  FILE *file = tmpfile();
  if (file == NULL) error("Failed to create a temporary file.");
  forcing_terms_struct_dump(&terms, file);
  rewind(file);

  /* The memory of the original run is not available after a restart */
  for (int i = 0; i < 3; ++i) times[i] = x_SN[i] = y_SN[i] = z_SN[i] = -1.;

  struct forcing_terms restored;
  forcing_terms_struct_restore(&restored, file);
  fclose(file);

  int failed = 0;
  for (int i = 0; i < 3; ++i) {
    message("SN %d: t=%f x=[%f %f %f]", i, restored.times[i], restored.x_SN[i],
            restored.y_SN[i], restored.z_SN[i]);
    if (restored.times[i] != 1. + i) failed = 1;
    if (fabs(restored.x_SN[i] - 0.1 * (i + 1)) > 1e-10) failed = 1;
    if (fabs(restored.y_SN[i] - 0.1 * (i + 4)) > 1e-10) failed = 1;
    if (fabs(restored.z_SN[i] - 0.1 * (i + 7)) > 1e-10) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Balsara-Kim forcing, nothing to test.\n");
  return 77;
}

#endif
