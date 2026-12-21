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
 * @file testMeshPatch.c
 *
 * @brief Checks that the inhibited particles do not contribute to the mass
 * assigned to the patch of the gravity mesh covering a cell.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "mesh_gravity_mpi.h"
#include "mesh_gravity_patch.h"
#include "swift.h"

/* Number of particles in the cell and size of the mesh */
#define N_PARTS 4
#define N_MESH 32

/**
 * @brief Assign the content of a cell to a mesh patch.
 *
 * @param c The #cell.
 * @param expected The expected mass.
 *
 * @return 1 if the mass in the patch is the expected one, 0 otherwise.
 */
static int test_mass(const struct cell *c, const double expected) {

  const double dim[3] = {1., 1., 1.};
  struct pm_mesh_patch patch;
  accumulate_cell_to_local_patch(N_MESH, N_MESH / dim[0], dim, c, &patch,
                                 /*nu_model=*/NULL);

  double mass = 0.;
  const int size = patch.mesh_size[0] * patch.mesh_size[1] * patch.mesh_size[2];
  for (int i = 0; i < size; i++) mass += patch.mesh[i];
  pm_mesh_patch_clean(&patch);

  message("Mass in the patch: %f expected: %f", mass, expected);
  return fabs(mass - expected) < 1e-10;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* A cell with particles of unit mass on its diagonal */
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  for (int k = 0; k < 3; k++) c->width[k] = 0.25;
  c->grav.count = N_PARTS;
  if (posix_memalign((void **)&c->grav.parts, gpart_align,
                     N_PARTS * sizeof(struct gpart)) != 0)
    error("Couldn't allocate the gparts");
  bzero(c->grav.parts, N_PARTS * sizeof(struct gpart));
  for (int i = 0; i < N_PARTS; i++) {
    for (int k = 0; k < 3; k++)
      c->grav.parts[i].x[k] = (i + 0.5) * c->width[k] / N_PARTS;
    c->grav.parts[i].mass = 1.f;
    c->grav.parts[i].type = swift_type_dark_matter;
    c->grav.parts[i].time_bin = 1;
  }

  /* Remove the particles one by one. Start with one in the middle, such that it
   * is within the patch defined by the other ones. */
  const int order[N_PARTS] = {1, 2, 0, 3};
  int failed = 0;
  if (!test_mass(c, N_PARTS)) failed = 1;
  for (int i = 0; i < N_PARTS; i++) {
    c->grav.parts[order[i]].time_bin = time_bin_inhibited;
    if (!test_mass(c, N_PARTS - i - 1)) failed = 1;
  }

  free(c->grav.parts);
  free(c);

  return failed;
}
