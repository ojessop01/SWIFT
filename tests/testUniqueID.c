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
 * @file testUniqueID.c
 *
 * @brief Checks that the IDs handed out to new particles do not collide with
 * the IDs of the particles already present, whatever their type.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* ID of the particle present in the space */
#define MAX_ID 1000

/**
 * @brief Compare the next available ID to the largest one in use.
 *
 * @return 1 if the new ID is not in use, 0 otherwise.
 */
static int check_next_id(struct space *s, const char *type) {

  space_init_unique_id(s, /*nr_nodes=*/1);
  const long long id = s->unique_id.current_batch.current;
  message("Largest ID (%s): %d, first new ID: %lld", type, MAX_ID, id);
  return id > MAX_ID;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct space s;
  bzero(&s, sizeof(struct space));
  s.nr_cells = 27;
  s.splitting_need_unique_id = 1;

  /* One particle of each type */
  struct part *p = NULL;
  struct gpart *gp = NULL;
  struct spart *sp = NULL;
  struct bpart *bp = NULL;
  struct sink *sink = NULL;
  if (posix_memalign((void **)&p, part_align, sizeof(struct part)) != 0 ||
      posix_memalign((void **)&gp, gpart_align, sizeof(struct gpart)) != 0 ||
      posix_memalign((void **)&sp, spart_align, sizeof(struct spart)) != 0 ||
      posix_memalign((void **)&bp, bpart_align, sizeof(struct bpart)) != 0 ||
      posix_memalign((void **)&sink, sink_align, sizeof(struct sink)) != 0)
    error("Couldn't allocate the particles");
  p->id = MAX_ID;
  gp->id_or_neg_offset = MAX_ID;
  sp->id = MAX_ID;
  bp->id = MAX_ID;
  sink->id = MAX_ID;

  s.parts = p;
  s.gparts = gp;
  s.sparts = sp;
  s.bparts = bp;
  s.sinks = sink;

  /* Present the types one at a time */
  int failed = 0;
  s.nr_parts = 1;
  if (!check_next_id(&s, "gas")) failed = 1;
  s.nr_parts = 0;
  s.nr_gparts = 1;
  if (!check_next_id(&s, "dark matter")) failed = 1;
  s.nr_gparts = 0;
  s.nr_sparts = 1;
  if (!check_next_id(&s, "stars")) failed = 1;
  s.nr_sparts = 0;
  s.nr_bparts = 1;
  if (!check_next_id(&s, "black holes")) failed = 1;
  s.nr_bparts = 0;
  s.nr_sinks = 1;
  if (!check_next_id(&s, "sinks")) failed = 1;

  free(p);
  free(gp);
  free(sp);
  free(bp);
  free(sink);

  return failed;
}
