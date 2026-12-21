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
 * @file testAddSink.c
 *
 * @brief Checks that running out of free sink particles triggers a rebuild,
 * where more of them are allocated, and does not stop the run.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Just a forward declaration... */
struct sink *cell_add_sink(struct engine *e, struct cell *const c);

#ifndef SINK_NONE

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct engine e;
  bzero(&e, sizeof(struct engine));

  /* A top-level cell without any space left */
  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  c->top = c;
  c->sinks.count = 1;
  c->sinks.count_total = 1;
  if (lock_init(&c->sinks.sink_formation_lock) != 0)
    error("Couldn't initialise the lock");
  if (posix_memalign((void **)&c->sinks.parts, sink_align,
                     sizeof(struct sink)) != 0)
    error("Couldn't allocate the sink");
  bzero(c->sinks.parts, sizeof(struct sink));

  const struct sink *sink = cell_add_sink(&e, c);

  if (sink != NULL) error("Got a sink from a full cell");
  if (c->sinks.count != 1) error("The number of sinks has changed");
  if (e.forcerebuild != 1) error("No rebuild was requested");
  if (lock_trylock(&c->sinks.sink_formation_lock) != 0)
    error("The cell is still locked");

  free(c->sinks.parts);
  free(c);

  return 0;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with sink particles, nothing to test.\n");
  return 77;
}

#endif /* SINK_NONE */
