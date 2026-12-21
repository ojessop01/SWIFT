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
 * @file testCellSplit.c
 *
 * @brief Checks that cell_split() sends every particle to the same progeny as
 * its #gpart, including particles lying exactly on the mid-planes of the cell.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Number of particles of each type per dimension. The spacing is a quarter of
 * the cell such that some of the particles are on the mid-planes. */
#define N_SIDE 4
#define N_PARTS (N_SIDE * N_SIDE * N_SIDE)

/**
 * @brief Allocate an array of zeroed structures.
 */
static void *make_array(const size_t align, const size_t size) {
  void *array = NULL;
  if (posix_memalign(&array, align, size) != 0)
    error("Couldn't allocate the array");
  bzero(array, size);
  return array;
}

/**
 * @brief Set the position of a particle, of its #gpart and of their sorting
 * buffers, and link the two particles.
 */
#define INIT_PARTICLE(p, buff, gp, gbuff, offset, part_type) \
  ({                                                         \
    for (int d = 0; d < 3; d++) {                            \
      (p)->x[d] = x[d];                                      \
      (buff)->x[d] = x[d];                                   \
      (gp)->x[d] = x[d];                                     \
      (gbuff)->x[d] = x[d];                                  \
    }                                                        \
    (p)->gpart = (gp);                                       \
    (gp)->id_or_neg_offset = -(offset);                      \
    (gp)->type = (part_type);                                \
  })

/**
 * @brief Count the particles that are not in the same progeny as their #gpart.
 */
#define COUNT_SPLIT_PAIRS(cp, field)                                          \
  ({                                                                          \
    int count = 0;                                                            \
    for (int i = 0; i < (cp)->field.count; i++) {                             \
      const struct gpart *gp = (cp)->field.parts[i].gpart;                    \
      if (gp < (cp)->grav.parts || gp >= (cp)->grav.parts + (cp)->grav.count) \
        count++;                                                              \
    }                                                                         \
    count;                                                                    \
  })

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build a cell of unit size and its progeny */
  struct cell *c = make_array(cell_align, sizeof(struct cell));
  for (int k = 0; k < 3; k++) c->width[k] = 1.;
  for (int k = 0; k < 8; k++)
    c->progeny[k] = make_array(cell_align, sizeof(struct cell));

  /* Allocate the particles */
  c->hydro.count = N_PARTS;
  c->stars.count = N_PARTS;
  c->black_holes.count = N_PARTS;
  c->sinks.count = N_PARTS;
  c->grav.count = 4 * N_PARTS;
  c->hydro.parts = make_array(part_align, N_PARTS * sizeof(struct part));
  c->hydro.xparts = make_array(xpart_align, N_PARTS * sizeof(struct xpart));
  c->stars.parts = make_array(spart_align, N_PARTS * sizeof(struct spart));
  c->black_holes.parts =
      make_array(bpart_align, N_PARTS * sizeof(struct bpart));
  c->sinks.parts = make_array(sink_align, N_PARTS * sizeof(struct sink));
  c->grav.parts = make_array(gpart_align, 4 * N_PARTS * sizeof(struct gpart));

  /* Allocate the sorting buffers */
  const size_t buff_size = N_PARTS * sizeof(struct cell_buff);
  struct cell_buff *buff = make_array(SWIFT_STRUCT_ALIGNMENT, buff_size);
  struct cell_buff *sbuff = make_array(SWIFT_STRUCT_ALIGNMENT, buff_size);
  struct cell_buff *bbuff = make_array(SWIFT_STRUCT_ALIGNMENT, buff_size);
  struct cell_buff *sinkbuff = make_array(SWIFT_STRUCT_ALIGNMENT, buff_size);
  struct cell_buff *gbuff = make_array(SWIFT_STRUCT_ALIGNMENT, 4 * buff_size);

  /* Place one particle of each type on every point of a lattice */
  for (int i = 0; i < N_PARTS; i++) {
    const double x[3] = {(double)(i / (N_SIDE * N_SIDE)) / N_SIDE,
                         (double)((i / N_SIDE) % N_SIDE) / N_SIDE,
                         (double)(i % N_SIDE) / N_SIDE};

    struct gpart *gp = &c->grav.parts[4 * i];
    struct cell_buff *gb = &gbuff[4 * i];
    INIT_PARTICLE(&c->hydro.parts[i], &buff[i], &gp[0], &gb[0], i,
                  swift_type_gas);
    INIT_PARTICLE(&c->stars.parts[i], &sbuff[i], &gp[1], &gb[1], i,
                  swift_type_stars);
    INIT_PARTICLE(&c->black_holes.parts[i], &bbuff[i], &gp[2], &gb[2], i,
                  swift_type_black_hole);
    INIT_PARTICLE(&c->sinks.parts[i], &sinkbuff[i], &gp[3], &gb[3], i,
                  swift_type_sink);
  }

  cell_split(c, /*parts_offset=*/0, /*sparts_offset=*/0, /*bparts_offset=*/0,
             /*sinks_offset=*/0, buff, sbuff, bbuff, gbuff, sinkbuff);

  /* Every particle must be in the same progeny as its gpart */
  int failed = 0;
  for (int k = 0; k < 8; k++) {
    const struct cell *cp = c->progeny[k];
    const int count_gas = COUNT_SPLIT_PAIRS(cp, hydro);
    const int count_stars = COUNT_SPLIT_PAIRS(cp, stars);
    const int count_bh = COUNT_SPLIT_PAIRS(cp, black_holes);
    const int count_sinks = COUNT_SPLIT_PAIRS(cp, sinks);

    if (count_gas || count_stars || count_bh || count_sinks) {
      message(
          "Progeny %d: gpart in another progeny for %d gas, %d star, %d black "
          "hole and %d sink particles",
          k, count_gas, count_stars, count_bh, count_sinks);
      failed = 1;
    }

    /* The lattice has the same number of points in every progeny */
    if (cp->hydro.count != N_PARTS / 8 || cp->stars.count != N_PARTS / 8 ||
        cp->black_holes.count != N_PARTS / 8 ||
        cp->sinks.count != N_PARTS / 8 || cp->grav.count != 4 * N_PARTS / 8) {
      message(
          "Progeny %d: wrong counts gas=%d stars=%d black holes=%d sinks=%d "
          "gparts=%d",
          k, cp->hydro.count, cp->stars.count, cp->black_holes.count,
          cp->sinks.count, cp->grav.count);
      failed = 1;
    }
  }

  /* Be clean */
  free(buff);
  free(sbuff);
  free(bbuff);
  free(sinkbuff);
  free(gbuff);
  free(c->hydro.parts);
  free(c->hydro.xparts);
  free(c->stars.parts);
  free(c->black_holes.parts);
  free(c->sinks.parts);
  free(c->grav.parts);
  for (int k = 0; k < 8; k++) free(c->progeny[k]);
  free(c);

  return failed;
}
