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
 * @file testHydroOutput.c
 *
 * @brief Checks the list of fields written to the snapshots by the hydro
 * scheme.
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
#include "hydro_io.h"

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct part *parts = (struct part *)calloc(1, sizeof(struct part));
  struct xpart *xparts = (struct xpart *)calloc(1, sizeof(struct xpart));
  struct io_props list[100];
  bzero(list, 100 * sizeof(struct io_props));
  if (parts == NULL || xparts == NULL) error("Failed to allocate memory.");

  int num_fields = 0;
  hydro_write_particles(parts, xparts, list, &num_fields);

  /* The fields computed on the fly need a function to do so. */
  int failed = 0;
  for (int i = 0; i < num_fields; ++i) {
    if (list[i].conversion && list[i].ptr_func == NULL) {
      message("No conversion function for the field '%s'", list[i].name);
      failed = 1;
    }
    if (list[i].is_convertible_to_comoving != 0 &&
        list[i].is_convertible_to_comoving != 1) {
      message("Invalid 'convertible' flag for the field '%s'", list[i].name);
      failed = 1;
    }
  }

  message("Checked %d fields of the '%s' scheme", num_fields,
          SPH_IMPLEMENTATION);

  free(xparts);
  free(parts);
  return failed;
}
