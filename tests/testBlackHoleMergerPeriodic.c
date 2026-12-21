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
 * @file testBlackHoleMergerPeriodic.c
 *
 * @brief Checks the spin of the remnant of a black hole merger across the edges
 * of a periodic box.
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

#if defined(BLACK_HOLES_SPIN_JET)

/* The function to test */
void runner_do_bh_swallow(struct runner *r, struct cell *c, int timer);

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_newton_G = 1.;
  phys_const.const_speed_light_c = 1000.;
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct space s;
  bzero(&s, sizeof(struct space));
  s.periodic = 1;
  s.dim[0] = s.dim[1] = s.dim[2] = 1.;
  if (lock_init(&s.lock) != 0) error("Failed to initialise the lock");
  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.s = &s;
  e.cosmology = &cosmo;
  e.physical_constants = &phys_const;
  e.max_active_bin = num_time_bins;
  e.nodeID = engine_rank;
  struct runner r;
  bzero(&r, sizeof(struct runner));
  r.e = &e;

  struct black_holes_props black_holes_props;
  bzero(&black_holes_props, sizeof(struct black_holes_props));
  e.black_holes_properties = &black_holes_props;

  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");

  /* Same configuration in the middle of the box and across its edge */
  const double x[2] = {0.5, 0.95};
  float spin[2], direction[2];
  for (int i = 0; i < 2; ++i) {

    struct gpart gparts[2];
    bzero(gparts, 2 * sizeof(struct gpart));
    struct bpart bparts[2];
    bzero(bparts, 2 * sizeof(struct bpart));
    for (int j = 0; j < 2; ++j) {
      bparts[j].id = j;
      bparts[j].mass = 1.f;
      bparts[j].subgrid_mass = 1.f;
      bparts[j].spin = 0.5f;
      bparts[j].angular_momentum_direction[2] = 1.f;
      bparts[j].time_bin = 1;
      bparts[j].gpart = &gparts[j];
      bparts[j].merger_data.swallow_id = -1;
    }

    /* The second black hole is swallowed by the first one */
    bparts[0].x[0] = x[i];
    bparts[1].x[0] = box_wrap(x[i] + 0.1, 0., s.dim[0]);
    bparts[1].v[1] = 1.f;
    bparts[1].merger_data.swallow_id = 0;
    s.bparts = bparts;
    s.nr_bparts = 2;

    bzero(c, sizeof(struct cell));
    c->nodeID = engine_rank;
    c->black_holes.count = 2;
    c->black_holes.parts = bparts;

    runner_do_bh_swallow(&r, c, /*timer=*/0);

    spin[i] = fabsf(bparts[0].spin);
    direction[i] = bparts[0].angular_momentum_direction[2];
    message("x=%f: spin=%f direction=%f", x[i], spin[i], direction[i]);
  }

  free(c);
  return !(fabsf(spin[0] - spin[1]) < 1e-4f) ||
         !(fabsf(direction[0] - direction[1]) < 1e-4f);
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the spin and jet model, nothing to test.\n");
  return 77;
}

#endif
