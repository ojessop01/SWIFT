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
 * @file testHydroTimeBins.c
 *
 * @brief Checks that the force loop records the shortest time-step of the
 * neighbours for the time-step limiter.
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
#include "timestep_limiter.h"

#if defined(GADGET2_SPH)

/* The functions to test */
void runner_doself2_branch_force(struct runner *r, const struct cell *c,
                                 const int limit_min_h, const int limit_max_h);
void runner_dopair2_branch_force(struct runner *r, struct cell *ci,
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
 * @brief Prepare the particles for the force loop.
 *
 * @param c The #cell.
 */
static void prepare_force(struct cell *c) {

  for (int i = 0; i < c->hydro.count; ++i) {
    struct part *p = &c->hydro.parts[i];
    p->rho = 1.f;
    p->force.f = 1.f;
    p->force.P_over_rho2 = 1.f;
    p->force.soundspeed = 1.f;
    p->time_bin = 5 + p->id % 7;
    hydro_reset_acceleration(p);
    timestep_limiter_prepare_force(p, NULL);
  }
}

/**
 * @brief Count the particles with a wrong minimal time-bin.
 *
 * @param ci The #cell to check.
 * @param cj The #cell containing the neighbours.
 */
static int count_wrong(const struct cell *ci, const struct cell *cj) {

  int num_wrong = 0;
  for (int i = 0; i < ci->hydro.count; ++i) {
    const struct part *pi = &ci->hydro.parts[i];

    timebin_t min_bin = num_time_bins + 1;
    for (int j = 0; j < cj->hydro.count; ++j) {
      const struct part *pj = &cj->hydro.parts[j];
      if (pi == pj) continue;
      double r2 = 0.;
      for (int k = 0; k < 3; ++k)
        r2 += (pi->x[k] - pj->x[k]) * (pi->x[k] - pj->x[k]);
      const float h = max(pi->h, pj->h);
      if (r2 < h * h * kernel_gamma2) min_bin = min(min_bin, pj->time_bin);
    }

    if (pi->limiter_data.min_ngb_time_bin != min_bin) ++num_wrong;
  }
  return num_wrong;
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

  prepare_force(ci);
  runner_doself2_branch_force(&r, ci, /*limit_h_min=*/0, /*limit_h_max=*/0);
  const int self = count_wrong(ci, ci);

  prepare_force(ci);
  prepare_force(cj);
  runner_dopair2_branch_force(&r, ci, cj, 0, 0);
  const int pair = count_wrong(ci, cj) + count_wrong(cj, ci);

  message("Particles with a wrong minimal time-bin: self=%d / %d pair=%d / %d",
          self, ci->hydro.count, pair, 2 * ci->hydro.count);

  return self != 0 || pair != 0;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gadget-2 scheme, nothing to test.\n");
  return 77;
}

#endif
