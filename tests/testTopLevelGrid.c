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
 * @file testTopLevelGrid.c
 *
 * @brief Checks that all the positions in the box are in one of the top-level
 * cells of the grid constructed by space_regrid().
 *
 * The largest position is the last double below the box size. Its product with
 * the inverse cell width must not be rounded up to the number of cells.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Largest number of top-level cells along the x-axis tested */
#define MAX_CDIM 128

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  const double box_sizes[4] = {1., 25., 142.24751067, 1000.};

  int failed = 0;
  for (int n = 0; n < 4; n++) {
    for (int cdim = 3; cdim <= MAX_CDIM; cdim++) {

      /* An elongated box with cdim x 3 x 3 top-level cells */
      struct space s;
      bzero(&s, sizeof(struct space));
      s.periodic = 1;
      s.dim[0] = box_sizes[n];
      s.dim[1] = 3. * box_sizes[n] / cdim;
      s.dim[2] = 3. * box_sizes[n] / cdim;
      s.cell_min = 0.999 * box_sizes[n] / cdim;

      space_regrid(&s, /*verbose=*/0);
      if (s.cdim[0] != cdim)
        error("Unexpected number of cells: %d instead of %d", s.cdim[0], cdim);

      /* Get the index of the last cell along each axis */
      for (int k = 0; k < 3; k++) {
        const double x = nextafter(s.dim[k], 0.);
        const int index = x * s.iwidth[k];
        if (index != s.cdim[k] - 1) {
          message("dim=%e cdim=%d: x=%.17e is in cell %d", s.dim[k], s.cdim[k],
                  x, index);
          failed++;
        }
      }

      swift_free("cells_top", s.cells_top);
      swift_free("cells_top_updated", s.cells_top_updated);
      swift_free("local_cells_top", s.local_cells_top);
      swift_free("local_cells_with_tasks_top", s.local_cells_with_tasks_top);
      swift_free("cells_with_particles_top", s.cells_with_particles_top);
      swift_free("local_cells_with_particles_top",
                 s.local_cells_with_particles_top);
    }
  }

  message("%d positions outside of the top-level grid", failed);

  return failed > 0;
}
