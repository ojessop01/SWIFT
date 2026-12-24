/*******************************************************************************
 * This file is part of SWIFT.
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

/* Config parameters. */
#include <config.h>

/* System includes. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "partition.h"
#include "swift.h"

#ifndef WITH_MPI
int partition_space_to_space(double *oldh, double *oldcdim, int *oldnodeIDs,
                             struct space *s);
#endif

static void check_space_to_space_case(const double box[3], const int old_n[3],
                                      const int new_n[3], const int nr_nodes) {
  double oldcdim[3] = {(double)old_n[0], (double)old_n[1], (double)old_n[2]};
  double oldh[3] = {box[0] / oldcdim[0], box[1] / oldcdim[1],
                    box[2] / oldcdim[2]};
  const int old_total = old_n[0] * old_n[1] * old_n[2];
  int *oldnodeIDs = (int *)malloc(sizeof(int) * (size_t)old_total);
  if (oldnodeIDs == NULL) error("Failed to allocate oldnodeIDs");

  /* Assign deterministic nodeIDs by octant so every rank is present. */
  for (int i = 0; i < old_n[0]; i++) {
    for (int j = 0; j < old_n[1]; j++) {
      for (int k = 0; k < old_n[2]; k++) {
        const int cid = cell_getid(oldcdim, i, j, k);
        const int oct = ((i * 2 / old_n[0]) << 2) | ((j * 2 / old_n[1]) << 1) |
                        (k * 2 / old_n[2]);
        oldnodeIDs[cid] = oct % nr_nodes;
      }
    }
  }

  struct engine e;
  memset(&e, 0, sizeof(e));
  e.nr_nodes = nr_nodes;

  struct space s;
  memset(&s, 0, sizeof(s));
  s.e = &e;
  for (int d = 0; d < 3; d++) {
    s.dim[d] = box[d];
    s.cdim[d] = new_n[d];
    s.width[d] = box[d] / (double)new_n[d];
    s.iwidth[d] = 1.0 / s.width[d];
  }
  s.nr_cells = new_n[0] * new_n[1] * new_n[2];
  s.cells_top = (struct cell *)calloc((size_t)s.nr_cells, sizeof(struct cell));
  if (s.cells_top == NULL) error("Failed to allocate cells_top");

  const int ok = partition_space_to_space(oldh, oldcdim, oldnodeIDs, &s);
  if (!ok)
    error(
        "partition_space_to_space lost at least one rank (%dx%dx%d -> "
        "%dx%dx%d)",
        old_n[0], old_n[1], old_n[2], new_n[0], new_n[1], new_n[2]);

  for (int i = 0; i < new_n[0]; i++) {
    for (int j = 0; j < new_n[1]; j++) {
      for (int k = 0; k < new_n[2]; k++) {
        const double cx = (i + 0.5) * s.width[0];
        const double cy = (j + 0.5) * s.width[1];
        const double cz = (k + 0.5) * s.width[2];
        int ii = (int)(cx / oldh[0]);
        int jj = (int)(cy / oldh[1]);
        int kk = (int)(cz / oldh[2]);
        if (ii >= old_n[0]) ii = old_n[0] - 1;
        if (jj >= old_n[1]) jj = old_n[1] - 1;
        if (kk >= old_n[2]) kk = old_n[2] - 1;
        const int oldcid = cell_getid(oldcdim, ii, jj, kk);
        const int expected = oldnodeIDs[oldcid];
        const int cid = cell_getid(s.cdim, i, j, k);
        const int got = s.cells_top[cid].nodeID;
        if (got != expected)
          error(
              "partition_space_to_space mismatch at (%d,%d,%d): got %d, "
              "expected %d",
              i, j, k, got, expected);
      }
    }
  }

  free(s.cells_top);
  free(oldnodeIDs);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Refinement: coarse 4^3 -> fine 8^3 (would invert scale and OOB before fix).
   */
  const double box1[3] = {10.0, 10.0, 10.0};
  const int c4[3] = {4, 4, 4};
  const int c8[3] = {8, 8, 8};
  const int c2[3] = {2, 2, 2};
  check_space_to_space_case(box1, c4, c8, 8);

  /* Coarsening: fine 8^3 -> coarse 2^3. */
  check_space_to_space_case(box1, c8, c2, 8);

  /* Non-cubic box and non-divisor grid ratios: 3x5x7 -> 6x4x5. */
  const double box2[3] = {12.0, 20.0, 35.0};
  const int nc_old[3] = {3, 5, 7};
  const int nc_new[3] = {6, 4, 5};
  check_space_to_space_case(box2, nc_old, nc_new, 4);

  message("All partition mapping regression checks passed.");
  return 0;
}
