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
 * @file testBlackHoleSwallowPeriodic.c
 *
 * @brief Checks the angular momentum of the gas swallowed by a black hole
 * across the edges of a periodic box.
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

#if defined(BLACK_HOLES_EAGLE) || defined(BLACK_HOLES_SPIN_JET) || \
    defined(BLACK_HOLES_GEAR)

/* The function to test */
void runner_do_gas_swallow(struct runner *r, struct cell *c, int timer);

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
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
  float L[2];
  for (int i = 0; i < 2; ++i) {

    struct gpart gparts[2];
    bzero(gparts, 2 * sizeof(struct gpart));

    struct xpart xp;
    bzero(&xp, sizeof(struct xpart));
    struct part p;
    bzero(&p, sizeof(struct part));
    hydro_set_mass(&p, 1.f);
    p.x[0] = box_wrap(x[i] + 0.1, 0., s.dim[0]);
    p.v[1] = 1.f;
    p.time_bin = 1;
    p.gpart = &gparts[0];
    p.black_holes_data.swallow_id = 1;

    bzero(c, sizeof(struct cell));
    c->nodeID = engine_rank;
    c->hydro.count = 1;
    c->hydro.parts = &p;
    c->hydro.xparts = &xp;
    c->hydro.super = c;

    struct bpart bp;
    bzero(&bp, sizeof(struct bpart));
    bp.id = 1;
    bp.mass = 1.f;
    bp.x[0] = x[i];
    bp.gpart = &gparts[1];
    s.bparts = &bp;
    s.nr_bparts = 1;

    runner_do_gas_swallow(&r, c, /*timer=*/0);

    message("x=%f: angular momentum=[%f %f %f]", x[i],
            bp.swallowed_angular_momentum[0], bp.swallowed_angular_momentum[1],
            bp.swallowed_angular_momentum[2]);
    L[i] = bp.swallowed_angular_momentum[2];
  }

  free(c);
  return L[0] == 0.f || fabsf(L[1] - L[0]) > 1e-4f * fabsf(L[0]);
}

#else

int main(int argc, char *argv[]) {
  printf("Not using any black holes, nothing to test.\n");
  return 77;
}

#endif
