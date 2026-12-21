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
 * @file testGravityCache.c
 *
 * @brief Checks that the gravity cache is large enough for the particles of a
 * foreign cell, whatever its initial size.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Needs the definition of the cells above */
#include "gravity_cache.h"

/* Initial size of the cache and number of particles in the cell */
#define CACHE_SIZE 64
#define N_PARTS 1000

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct gravity_props props;
  bzero(&props, sizeof(struct gravity_props));

  /* A cell from another rank containing more particles than the cache */
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  c->nodeID = engine_rank + 1;
  for (int k = 0; k < 3; k++) c->width[k] = 1.;

  struct gpart_foreign *gparts = NULL;
  if (posix_memalign((void **)&gparts, gpart_align,
                     N_PARTS * sizeof(struct gpart_foreign)) != 0)
    error("Couldn't allocate the gparts");
  bzero(gparts, N_PARTS * sizeof(struct gpart_foreign));
  for (int i = 0; i < N_PARTS; i++) {
    for (int k = 0; k < 3; k++) gparts[i].x[k] = (i + 0.5) / N_PARTS;
    gparts[i].mass = i + 1.f;
    gparts[i].time_bin = 1;
  }

  struct gravity_cache cache;
  bzero(&cache, sizeof(struct gravity_cache));
  gravity_cache_init(&cache, CACHE_SIZE);

  /* Same padding as in the pair interactions */
  const int count_padded = N_PARTS - (N_PARTS % VEC_SIZE) + VEC_SIZE;
  const float dim[3] = {4.f, 4.f, 4.f};
  const double shift[3] = {0., 0., 0.};
  gravity_cache_populate_foreign(/*periodic=*/0, dim, &cache, gparts, N_PARTS,
                                 count_padded, shift, c, &props);

  message("Size of the cache: %d for %d particles", cache.count, count_padded);
  if (cache.count < count_padded)
    error("The particles were written beyond the end of the cache");

  for (int i = 0; i < N_PARTS; i++)
    if (cache.m[i] != gparts[i].mass) error("Wrong mass for particle %d", i);

  gravity_cache_clean(&cache);
  free(gparts);
  free(c);

  return 0;
}
