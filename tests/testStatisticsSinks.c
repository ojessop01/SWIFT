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
 * @file testStatisticsSinks.c
 *
 * @brief Checks that the masses of the stars and sinks are separate in the
 * global statistics.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "statistics.h"
#include "swift.h"

/* Masses of the particles */
#define MASS_STAR 1.f
#define MASS_SINK 2.f

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build the infrastructure */
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);

  struct engine e;
  bzero(&e, sizeof(struct engine));
  threadpool_init(&e.threadpool, /*num_threads=*/1);
  e.cosmology = &cosmo;
  e.ti_current = 8;
  e.time_base = 1e-3;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  e.s = &s;
  for (int k = 0; k < 3; k++) s.dim[k] = 1.;

  /* One star and one sink. They need a gpart to get their velocity. */
  struct gpart *gp = NULL;
  if (posix_memalign((void **)&gp, gpart_align, sizeof(struct gpart)) != 0 ||
      posix_memalign((void **)&s.sparts, spart_align, sizeof(struct spart)) !=
          0 ||
      posix_memalign((void **)&s.sinks, sink_align, sizeof(struct sink)) != 0)
    error("Couldn't allocate the particles");
  bzero(gp, sizeof(struct gpart));
  bzero(s.sparts, sizeof(struct spart));
  bzero(s.sinks, sizeof(struct sink));
  s.sparts->gpart = gp;
  s.sparts->mass = MASS_STAR;
  s.sparts->time_bin = 1;
  s.sinks->gpart = gp;
  s.sinks->mass = MASS_SINK;
  s.sinks->time_bin = 1;
  s.nr_sparts = 1;
  s.nr_sinks = 1;

  struct statistics stats;
  stats_init(&stats);
  stats_collect(&s, &stats);

  message("Stars: %f expected: %f", stats.star_mass, MASS_STAR);
  message("Sinks: %f expected: %f", stats.sink_mass, MASS_SINK);

  free(gp);
  free(s.sparts);
  free(s.sinks);
  threadpool_clean(&e.threadpool);

  return stats.star_mass != MASS_STAR || stats.sink_mass != MASS_SINK;
}
