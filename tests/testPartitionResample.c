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
 * @file testPartitionResample.c
 *
 * @brief Checks that partition_space_to_space() assigns the new top-level cells
 * to the rank owning the old cell at the same position, both when the grid is
 * refined and when it is coarsened.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#ifdef WITH_MPI

/* Number of regions the box is split into along the x-axis */
#define NR_REGIONS 2

/**
 * @brief Resample a partition made of slabs along the x-axis.
 *
 * @param old_cdim The number of cells per dimension of the old grid.
 * @param new_cdim The number of cells per dimension of the new grid.
 *
 * @return The number of cells assigned to the wrong region.
 */
static int test_resample(const int old_cdim, const int new_cdim) {

  /* The old grid */
  double oldh[3], oldcdim[3];
  for (int k = 0; k < 3; k++) {
    oldh[k] = 1. / old_cdim;
    oldcdim[k] = old_cdim;
  }
  const int nr_old = old_cdim * old_cdim * old_cdim;
  int *oldnodeIDs = (int *)malloc(nr_old * sizeof(int));
  if (oldnodeIDs == NULL) error("Couldn't allocate the old node IDs");
  for (int i = 0; i < nr_old; i++)
    oldnodeIDs[i] = (i / (old_cdim * old_cdim)) * NR_REGIONS / old_cdim;

  /* The new grid */
  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.nr_nodes = NR_REGIONS;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  s.nr_cells = new_cdim * new_cdim * new_cdim;
  for (int k = 0; k < 3; k++) {
    s.dim[k] = 1.;
    s.cdim[k] = new_cdim;
    s.width[k] = 1. / new_cdim;
    s.iwidth[k] = new_cdim;
  }
  if (posix_memalign((void **)&s.cells_top, cell_align,
                     s.nr_cells * sizeof(struct cell)) != 0)
    error("Couldn't allocate the cells");
  bzero(s.cells_top, s.nr_cells * sizeof(struct cell));

  const int complete = partition_space_to_space(oldh, oldcdim, oldnodeIDs, &s);

  /* The boundary between the regions is on a cell edge of both grids, so there
   * is no ambiguity in the expected regions */
  int count_wrong = 0;
  for (int i = 0; i < s.nr_cells; i++) {
    const int expected = (i / (new_cdim * new_cdim)) * NR_REGIONS / new_cdim;
    if (s.cells_top[i].nodeID != expected) count_wrong++;
  }
  message(
      "%2d^3 -> %2d^3 cells: %d of %d cells in the wrong region, complete=%d",
      old_cdim, new_cdim, count_wrong, s.nr_cells, complete);

  free(oldnodeIDs);
  free(s.cells_top);

  return count_wrong + !complete;
}

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  if (test_resample(8, 8)) failed = 1;
  if (test_resample(16, 8)) failed = 1;
  if (test_resample(12, 8)) failed = 1;
  if (test_resample(8, 12)) failed = 1;
  if (test_resample(8, 16)) failed = 1;

  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with MPI support, nothing to test.\n");
  return 0;
}

#endif /* WITH_MPI */
