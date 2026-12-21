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
 * @file testLineOfSight.c
 *
 * @brief Checks which cells are intersected by a line of sight.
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

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Line of sight along z, not periodic */
  struct line_of_sight los;
  bzero(&los, sizeof(struct line_of_sight));
  los.zaxis = simulation_z_axis;
  los.xaxis = simulation_x_axis;
  los.yaxis = simulation_y_axis;
  los.dim[0] = los.dim[1] = los.dim[2] = 10.;

  /* A cell with small smoothing lengths */
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  c->loc[0] = c->loc[1] = c->loc[2] = 5.;
  c->width[0] = c->width[1] = c->width[2] = 1.;
  c->hydro.count = 1;
  c->hydro.h_max = 0.01f;

  /* All the lines crossing the cell intersect it, in both cases */
  int failed = 0;
  for (int periodic = 0; periodic < 2; ++periodic) {
    los.periodic = periodic;
    int num_missed = 0, num_tot = 0;
    for (double x = 5.05; x < 6.; x += 0.1) {
      for (double y = 5.05; y < 6.; y += 0.1) {
        los.Xpos = x;
        los.Ypos = y;
        ++num_tot;
        if (!does_los_intersect(c, &los)) ++num_missed;
      }
    }

    /* And one far away does not */
    los.Xpos = 8.;
    los.Ypos = 8.;
    const int far = does_los_intersect(c, &los);

    message("periodic=%d: missed %d / %d lines, far away=%d", periodic,
            num_missed, num_tot, far);
    if (num_missed != 0 || far) failed = 1;
  }

  free(c);
  return failed;
}
