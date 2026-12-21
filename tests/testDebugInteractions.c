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
 * @file testDebugInteractions.c
 *
 * @brief Checks that the lists of neighbours are written to the snapshots when
 * debugging the interactions.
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

#if defined(DEBUG_INTERACTIONS_SPH) && defined(GADGET2_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct part p;
  struct xpart xp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  struct io_props list[100];
  bzero(list, 100 * sizeof(struct io_props));

  int num_fields = 0;
  hydro_write_particles(&p, &xp, list, &num_fields);

  const char *names[4] = {"Num_ngb_density", "Num_ngb_force", "Ids_ngb_density",
                          "Ids_ngb_force"};
  int num_found = 0;
  for (int i = 0; i < num_fields; ++i)
    for (int j = 0; j < 4; ++j)
      if (strcmp(list[i].name, names[j]) == 0) ++num_found;

  message("Found %d fields, expected 4", num_found);
  return num_found != 4;
}

#else

int main(int argc, char *argv[]) {
  printf("Not debugging the interactions, nothing to test.\n");
  return 77;
}

#endif
