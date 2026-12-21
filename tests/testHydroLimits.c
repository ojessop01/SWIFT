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
 * @file testHydroLimits.c
 *
 * @brief Checks that the density loop only updates the particles with a
 * smoothing length in the range requested.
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

/* The functions to test */
void runner_doself1_branch_density(struct runner *r, const struct cell *c,
                                   const int limit_min_h,
                                   const int limit_max_h);
void runner_dopair1_branch_density(struct runner *r, struct cell *ci,
                                   struct cell *cj, const int limit_min_h,
                                   const int limit_max_h);

/* Number of particles along each axis of the cells */
#define N 6

/**
 * @brief Construct a cell containing a lattice of particles.
 *
 * Every other particle has a smoothing length matching the size of the cell.
 *
 * @param offset The position of the cell along the x axis.
 */
static struct cell *make_cell(const double offset) {

  const int count = N * N * N;
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  if (posix_memalign((void **)&c->hydro.parts, part_align,
                     count * sizeof(struct part)) != 0)
    error("Couldn't allocate the particles");
  bzero(c->hydro.parts, count * sizeof(struct part));

  c->depth = 1;
  c->width[0] = c->width[1] = c->width[2] = 1.;
  c->dmin = 1.;
  c->loc[0] = offset;
  c->h_min_allowed = c->dmin * 0.5 * (1. / kernel_gamma);
  c->h_max_allowed = c->dmin * (1. / kernel_gamma);
  c->hydro.count = count;
  c->hydro.super = c;
  c->hydro.ti_old_part = 8;
  c->hydro.ti_end_min = 8;
  c->nodeID = engine_rank;

  for (int i = 0; i < count; ++i) {
    struct part *p = &c->hydro.parts[i];
    p->id = i;
    p->x[0] = offset + (i / (N * N) + 0.5) / N;
    p->x[1] = ((i / N) % N + 0.5) / N;
    p->x[2] = (i % N + 0.5) / N;
    p->depth_h = i % 2 ? 1 : 2;
    p->h = i % 2 ? 1.1f * c->h_min_allowed : 0.9f * c->h_min_allowed;
    hydro_set_mass(p, 1.f);
    p->time_bin = 1;
#ifdef SWIFT_DEBUG_CHECKS
    p->ti_drift = 8;
    p->ti_kick = 8;
#endif
  }
  c->hydro.h_max = 1.1f * c->h_min_allowed;
  c->hydro.h_max_active = c->hydro.h_max;

  return c;
}

/**
 * @brief Count the particles updated by the density loop and reset them.
 *
 * @param c The #cell.
 * @param num_updated (return) Number of particles updated which are in the
 * range of smoothing lengths (0) or outside of it (1).
 */
static void count_updates(struct cell *c, int num_updated[2]) {

  for (int i = 0; i < c->hydro.count; ++i) {
    struct part *p = &c->hydro.parts[i];
    if (p->density.wcount > 0.f) ++num_updated[p->depth_h == c->depth ? 0 : 1];
    hydro_init_part(p, NULL);
  }
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  hydro_props_init_no_hydro(&hydro_props);
  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct sink_props sink_props;
  bzero(&sink_props, sizeof(struct sink_props));

  struct space s;
  bzero(&s, sizeof(struct space));
  s.dim[0] = s.dim[1] = s.dim[2] = 10.;

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.s = &s;
  e.ti_current = 8;
  e.max_active_bin = num_time_bins;
  e.nodeID = engine_rank;
  e.cosmology = &cosmo;
  e.hydro_properties = &hydro_props;
  e.physical_constants = &phys_const;
  e.pressure_floor_props = &pressure_floor;
  e.sink_properties = &sink_props;

  struct runner r;
  bzero(&r, sizeof(struct runner));
  r.e = &e;
#ifdef WITH_VECTORIZATION
  cache_init(&r.ci_cache, 512);
  cache_init(&r.cj_cache, 512);
#endif

  struct cell *ci = make_cell(0.);
  struct cell *cj = make_cell(1.);
  runner_do_hydro_sort(&r, ci, 0x1FFF, 0, 0, 0, 0);
  runner_do_hydro_sort(&r, cj, 0x1FFF, 0, 0, 0, 0);

  int self[2] = {0, 0}, pair[2] = {0, 0}, dummy[2] = {0, 0};
  count_updates(ci, dummy);
  count_updates(cj, dummy);

  /* Only update the particles with depth_h == 1 */
  runner_doself1_branch_density(&r, ci, /*limit_h_min=*/1, /*limit_h_max=*/1);
  count_updates(ci, self);
  runner_dopair1_branch_density(&r, ci, cj, 1, 1);
  count_updates(ci, pair);
  count_updates(cj, pair);

  message("self: updated=%d, outside of the range=%d", self[0], self[1]);
  message("pair: updated=%d, outside of the range=%d", pair[0], pair[1]);

  return self[0] == 0 || pair[0] == 0 || self[1] != 0 || pair[1] != 0;
}
