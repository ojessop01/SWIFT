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
 * @file testPlanetaryEntropyUnits.c
 *
 * @brief Checks that the entropies are written with the same units as they are
 * read for the planetary schemes.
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

#if defined(PLANETARY_SPH) || defined(REMIX_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct part p;
  struct xpart xp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  struct io_props list_in[100], list_out[100];
  bzero(list_in, 100 * sizeof(struct io_props));
  bzero(list_out, 100 * sizeof(struct io_props));

  int num_in = 0, num_out = 0;
  hydro_read_particles(&p, list_in, &num_in);
  hydro_write_particles(&p, &xp, list_out, &num_out);

  /* Not all the versions of the schemes read the entropies */
  const enum unit_conversion_factor expected =
      UNIT_CONV_PHYSICAL_ENTROPY_PER_UNIT_MASS;
  int found = 0, failed = 0;
  for (int i = 0; i < num_in; ++i)
    if (strcmp(list_in[i].name, "Entropies") == 0 &&
        list_in[i].units != expected)
      failed = 1;
  for (int i = 0; i < num_out; ++i) {
    if (strcmp(list_out[i].name, "Entropies") == 0) {
      found = 1;
      char units[FIELD_BUFFER_SIZE] = {0};
      struct unit_system us;
      units_init_cgs(&us);
      units_cgs_conversion_string(units, &us, list_out[i].units, 0.f);
      message("Units of the entropies in the snapshots: %s", units);
      if (list_out[i].units != expected) failed = 1;
    }
  }

  return failed || !found;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the planetary schemes, nothing to test.\n");
  return 77;
}

#endif
