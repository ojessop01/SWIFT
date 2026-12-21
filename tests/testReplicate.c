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
 * @file testReplicate.c
 *
 * @brief Checks the links between the particles and their #gpart after a call
 * to space_replicate() with all the particle types present.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Number of particles of each type */
#define N_DM 5
#define N_GAS 4
#define N_SINKS 3
#define N_STARS 2
#define N_BHS 1

/* Number of replications along each axis */
#define REPLICATE 2

/**
 * @brief Allocate and zero an array of particles in a #space.
 */
#define ALLOC_PARTICLES(s, field, align, count)             \
  ({                                                        \
    if (swift_memalign(#field, (void **)&(s)->field, align, \
                       (count) * sizeof(*(s)->field)) != 0) \
      error("Couldn't allocate the " #field);               \
    bzero((s)->field, (count) * sizeof(*(s)->field));       \
    (s)->nr_##field = (count);                              \
    (s)->size_##field = (count);                            \
  })

/**
 * @brief Link all the particles of a given type to a range of #gpart.
 */
#define LINK_PARTICLES(s, field, offset, part_type)  \
  ({                                                 \
    for (size_t i = 0; i < (s)->nr_##field; i++) {   \
      struct gpart *gp = &(s)->gparts[(offset) + i]; \
      gp->type = (part_type);                        \
      gp->id_or_neg_offset = -(long long)i;          \
      (s)->field[i].gpart = gp;                      \
    }                                                \
  })

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct space s;
  bzero(&s, sizeof(struct space));
  for (int k = 0; k < 3; k++) s.dim[k] = 1.;

  /* The gparts are sorted by type at start-up: DM, gas, sinks, stars, BHs */
  ALLOC_PARTICLES(&s, parts, part_align, N_GAS);
  ALLOC_PARTICLES(&s, sinks, sink_align, N_SINKS);
  ALLOC_PARTICLES(&s, sparts, spart_align, N_STARS);
  ALLOC_PARTICLES(&s, bparts, bpart_align, N_BHS);
  ALLOC_PARTICLES(&s, gparts, gpart_align,
                  N_DM + N_GAS + N_SINKS + N_STARS + N_BHS);

  for (int i = 0; i < N_DM; i++) {
    s.gparts[i].type = swift_type_dark_matter;
    s.gparts[i].id_or_neg_offset = i + 1;
  }
  LINK_PARTICLES(&s, parts, N_DM, swift_type_gas);
  LINK_PARTICLES(&s, sinks, N_DM + N_GAS, swift_type_sink);
  LINK_PARTICLES(&s, sparts, N_DM + N_GAS + N_SINKS, swift_type_stars);
  LINK_PARTICLES(&s, bparts, N_DM + N_GAS + N_SINKS + N_STARS,
                 swift_type_black_hole);

  space_replicate(&s, REPLICATE, /*verbose=*/1);

  /* Check the replicated links. This aborts on failure. */
  part_verify_links(s.parts, s.gparts, s.sinks, s.sparts, s.bparts, s.nr_parts,
                    s.nr_gparts, s.nr_sinks, s.nr_sparts, s.nr_bparts,
                    /*verbose=*/1);

  swift_free("parts", s.parts);
  swift_free("sinks", s.sinks);
  swift_free("sparts", s.sparts);
  swift_free("bparts", s.bparts);
  swift_free("gparts", s.gparts);

  return 0;
}
