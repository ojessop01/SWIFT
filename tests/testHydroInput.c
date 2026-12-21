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
 * @file testHydroInput.c
 *
 * @brief Checks the units of the fields read from the initial conditions by the
 * hydro scheme.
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
  struct io_props list[100];
  bzero(list, 100 * sizeof(struct io_props));
  if (parts == NULL) error("Failed to allocate memory.");

  int num_fields = 0;
  hydro_read_particles(parts, list, &num_fields);

  /* All the schemes read the internal energy */
  int found = 0, failed = 0;
  for (int i = 0; i < num_fields; ++i) {
    if (strcmp(list[i].name, "InternalEnergy") != 0) continue;
    found = 1;

    char units[FIELD_BUFFER_SIZE] = {0};
    units_cgs_conversion_string(
        units, &(const struct unit_system){1, 1, 1, 1, 1}, list[i].units, 0.f);
    message("Units of the internal energy: %s", units);
    if (list[i].units != UNIT_CONV_ENERGY_PER_UNIT_MASS) failed = 1;
  }

  free(parts);
  return failed || !found;
}
