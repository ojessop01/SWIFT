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
 * @file testRepartitionMemory.c
 *
 * @brief Checks that repartitioning using the memory use does not leak any
 * memory.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif

/* Local headers. */
#include "swift.h"

#if defined(WITH_MPI) && (defined(HAVE_PARMETIS) || defined(HAVE_METIS))

/* Number of top-level cells per dimension */
#define CDIM 16

/**
 * @brief Return the memory allocated with malloc() in bytes, 0 if unknown.
 */
static size_t get_memory_in_use(void) {
#if defined(__GLIBC__) && __GLIBC_PREREQ(2, 33)
  const struct mallinfo2 info = mallinfo2();
  return info.uordblks + info.hblkhd;
#else
  return 0;
#endif
}

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.nodeID = engine_rank;
  e.nr_nodes = nr_nodes;
  threadpool_init(&e.threadpool, /*num_threads=*/1);

  /* A grid of top-level cells split in slabs between the ranks */
  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  s.periodic = 1;
  s.nr_cells = CDIM * CDIM * CDIM;
  for (int k = 0; k < 3; k++) {
    s.cdim[k] = CDIM;
    s.dim[k] = 1.;
    s.width[k] = 1. / CDIM;
    s.iwidth[k] = CDIM;
  }
  if (posix_memalign((void **)&s.cells_top, cell_align,
                     s.nr_cells * sizeof(struct cell)) != 0)
    error("Couldn't allocate the cells");
  bzero(s.cells_top, s.nr_cells * sizeof(struct cell));

  /* One particle per cell */
  if (posix_memalign((void **)&s.parts, part_align,
                     s.nr_cells * sizeof(struct part)) != 0)
    error("Couldn't allocate the particles");
  bzero(s.parts, s.nr_cells * sizeof(struct part));
  for (int i = 0; i < s.nr_cells; i++) {
    const int nodeID = (i * nr_nodes) / s.nr_cells;
    s.cells_top[i].nodeID = nodeID;
    if (nodeID != engine_rank) continue;
    struct part *p = &s.parts[s.nr_parts++];
    p->x[0] = (i / (CDIM * CDIM) + 0.5) * s.width[0];
    p->x[1] = ((i / CDIM) % CDIM + 0.5) * s.width[1];
    p->x[2] = (i % CDIM + 0.5) * s.width[2];
  }

  struct repartition reparttype;
  bzero(&reparttype, sizeof(struct repartition));
  reparttype.type = REPART_METIS_VERTEX_COUNTS;

  /* Measure the memory in use after the buffers have been allocated */
  const int num_calls = 100;
  size_t used[2] = {0, 0};
  for (int i = 0; i <= num_calls; i++) {
    partition_repartition(&reparttype, engine_rank, nr_nodes, &s,
                          /*tasks=*/NULL, /*nr_tasks=*/0);
    if (i == 0) used[0] = get_memory_in_use();
  }
  used[1] = get_memory_in_use();

  /* Less than one weight per cell and per call */
  const long long leaked = (long long)used[1] - (long long)used[0];
  message("Memory increase after %d calls: %lld bytes", num_calls, leaked);
  const int failed =
      leaked >= num_calls * s.nr_cells * (long long)sizeof(double) / 2;

  free(reparttype.celllist);
  free(s.parts);
  free(s.cells_top);
  threadpool_clean(&e.threadpool);

  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with METIS support, nothing to test.\n");
  return 77;
}

#endif /* WITH_MPI && (HAVE_PARMETIS || HAVE_METIS) */
