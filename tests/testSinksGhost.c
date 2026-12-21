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
 * @file testSinksGhost.c
 *
 * @brief Checks that the density ghost of the sinks does not leak memory when a
 * fixed cut-off radius is used.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/resource.h>

/* Local headers. */
#include "swift.h"

/* Number of sinks in the cell and number of calls to the ghost */
#define N_SINKS 10000
#define N_CALLS 2000

/* Maximal increase of the memory in MB. The arrays allocated in the ghost would
 * add up to 305 MB if they were not freed. */
#define MAX_INCREASE 50.

/**
 * @brief Maximal memory used so far in MB.
 */
static double get_max_memory(void) {
  struct rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
  return usage.ru_maxrss / (1024. * 1024.);
#else
  return usage.ru_maxrss / 1024.;
#endif
}

#ifndef SINK_NONE

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build the infrastructure */
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);

  struct hydro_props hydro_props;
  hydro_props_init_no_hydro(&hydro_props);

  struct sink_props sink_props;
  bzero(&sink_props, sizeof(struct sink_props));
  sink_props.eta_neighbours = 1.2348f;
  sink_props.h_tolerance = 1e-4f;
  sink_props.use_fixed_r_cut = 1;

  struct phys_const prog_const;
  bzero(&prog_const, sizeof(struct phys_const));

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.cosmology = &cosmo;
  e.hydro_properties = &hydro_props;
  e.sink_properties = &sink_props;
  e.physical_constants = &prog_const;
  e.ti_current = 8;
  e.time_base = 1e-3;
  e.max_active_bin = num_time_bins;

  struct runner r;
  bzero(&r, sizeof(struct runner));
  r.e = &e;

  /* A leaf cell full of active sinks */
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  c->sinks.count = N_SINKS;
  c->sinks.ti_end_min = e.ti_current;
  if (posix_memalign((void **)&c->sinks.parts, sink_align,
                     N_SINKS * sizeof(struct sink)) != 0)
    error("Couldn't allocate the sinks");
  bzero(c->sinks.parts, N_SINKS * sizeof(struct sink));
  for (int i = 0; i < N_SINKS; i++) {
    c->sinks.parts[i].h = 1.f;
    c->sinks.parts[i].time_bin = 1;
  }

  runner_do_sinks_density_ghost(&r, c, /*timer=*/0);
  const double memory_start = get_max_memory();
  for (int i = 1; i < N_CALLS; i++)
    runner_do_sinks_density_ghost(&r, c, /*timer=*/0);
  const double increase = get_max_memory() - memory_start;

  message("Memory increase after %d calls: %.1f MB", N_CALLS, increase);

  free(c->sinks.parts);
  free(c);

  return increase > MAX_INCREASE;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with sink particles, nothing to test.\n");
  return 77;
}

#endif /* SINK_NONE */
