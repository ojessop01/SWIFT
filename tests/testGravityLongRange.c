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
 * @file testGravityLongRange.c
 *
 * @brief Checks that the periodic long-range gravity task interacts with each
 * top-level cell once.
 *
 * With an even number of top-level cells, the cell on the opposite side of the
 * box is at the same distance in both directions and must not be used twice.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "runner_doiact_grav.h"
#include "swift.h"

/**
 * @brief Compare the field received by the first cell from a second one to the
 * one from a single M2L interaction.
 *
 * @param cdim The number of top-level cells per dimension.
 * @param offset The distance between the cells along the x-axis (in cells).
 *
 * @return 1 if the cells interacted once, 0 otherwise.
 */
static int test_pair(const int cdim, const int offset) {

  const double width = 1. / cdim;

  struct gravity_props props;
  bzero(&props, sizeof(struct gravity_props));
  props.theta_crit = 0.7f;
  props.r_s_inv = 1.f;

  /* The cut-off is at most half of the box. Use a value slightly below this to
   * have interactions with all the cells. */
  struct pm_mesh mesh;
  bzero(&mesh, sizeof(struct pm_mesh));
  mesh.periodic = 1;
  mesh.r_cut_max = 0.49;
  mesh.r_s_inv = props.r_s_inv;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.periodic = 1;
  s.nr_cells = cdim * cdim * cdim;
  for (int k = 0; k < 3; k++) {
    s.dim[k] = 1.;
    mesh.dim[k] = 1.;
    s.cdim[k] = cdim;
    s.width[k] = width;
    s.iwidth[k] = cdim;
  }

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.s = &s;
  e.mesh = &mesh;
  e.gravity_properties = &props;
  e.ti_current = 8;

  struct runner r;
  bzero(&r, sizeof(struct runner));
  r.e = &e;

  /* Allocate the grid of cells */
  if (posix_memalign((void **)&s.cells_top, cell_align,
                     s.nr_cells * sizeof(struct cell)) != 0 ||
      posix_memalign((void **)&s.multipoles_top, multipole_align,
                     s.nr_cells * sizeof(struct gravity_tensors)) != 0)
    error("Couldn't allocate the cells");
  bzero(s.cells_top, s.nr_cells * sizeof(struct cell));
  bzero(s.multipoles_top, s.nr_cells * sizeof(struct gravity_tensors));
  for (int i = 0; i < s.nr_cells; i++) {
    struct cell *c = &s.cells_top[i];
    c->loc[0] = (i / (cdim * cdim)) * width;
    c->loc[1] = ((i / cdim) % cdim) * width;
    c->loc[2] = (i % cdim) * width;
    c->grav.multipole = &s.multipoles_top[i];
    c->grav.ti_old_multipole = e.ti_current;
    c->grav.ti_end_min = e.ti_current;
    for (int k = 0; k < 3; k++) {
      c->width[k] = width;
      c->grav.multipole->CoM[k] = c->loc[k] + 0.5 * width;
      c->grav.multipole->CoM_rebuild[k] = c->loc[k] + 0.5 * width;
    }
#ifdef SWIFT_DEBUG_CHECKS
    c->grav.multipole->pot.ti_init = e.ti_current;
#endif
  }

  /* All the mass is in one cell */
  struct cell *ci = &s.cells_top[0];
  struct cell *cj = &s.cells_top[offset * cdim * cdim];
  cj->grav.count = 1;
  cj->grav.multipole->m_pole.M_000 = 1.f;
#ifdef SWIFT_DEBUG_CHECKS
  cj->grav.multipole->m_pole.num_gpart = 1;
#endif

  /* Interaction with the second cell only */
  struct grav_tensor pot;
  bzero(&pot, sizeof(struct grav_tensor));
#ifdef SWIFT_DEBUG_CHECKS
  pot.ti_init = e.ti_current;
#endif
  gravity_M2L_nonsym(&pot, &cj->grav.multipole->m_pole, ci->grav.multipole->CoM,
                     cj->grav.multipole->CoM, &props, /*periodic=*/1, mesh.dim,
                     mesh.r_s_inv);

  runner_do_grav_long_range(&r, ci, /*timer=*/0);

  const float ratio = ci->grav.multipole->pot.F_000 / pot.F_000;
  message("%d^3 cells, distance of %d cells: %.2f interactions", cdim, offset,
          ratio);

  free(s.cells_top);
  free(s.multipoles_top);

  return fabsf(ratio - 1.f) < 1e-4f;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  for (int cdim = 5; cdim <= 8; cdim++)
    for (int offset = 3; offset <= cdim / 2; offset++)
      if (!test_pair(cdim, offset)) failed = 1;

  return failed;
}
