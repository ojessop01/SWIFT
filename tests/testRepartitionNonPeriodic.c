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
 * @file testRepartitionNonPeriodic.c
 *
 * @brief Checks the repartition of a non-periodic space using the costs of the
 * tasks.
 *
 * The cells on the edge of the box have fewer neighbours than in a periodic
 * box. If the graph is allocated for a periodic box, some of its edges are
 * never set. The allocated memory is filled with invalid values to make sure
 * this leads to a failure.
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
#define CDIM 6

int main(int argc, char *argv[]) {

#ifdef __GLIBC__
  /* Fill the memory returned by malloc() */
  mallopt(M_PERTURB, 0x55);
#endif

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

  int failed = 0;
  for (int periodic = 0; periodic < 2; periodic++) {

    /* A grid of top-level cells split in slabs between the ranks */
    struct space s;
    bzero(&s, sizeof(struct space));
    s.e = &e;
    s.periodic = periodic;
    s.nr_cells = CDIM * CDIM * CDIM;
    for (int k = 0; k < 3; k++) s.cdim[k] = CDIM;
    if (posix_memalign((void **)&s.cells_top, cell_align,
                       s.nr_cells * sizeof(struct cell)) != 0)
      error("Couldn't allocate the cells");
    bzero(s.cells_top, s.nr_cells * sizeof(struct cell));
    for (int i = 0; i < s.nr_cells; i++)
      s.cells_top[i].nodeID = (i * nr_nodes) / s.nr_cells;

    /* Repartition without any task, i.e. all the edges are the same */
    struct repartition reparttype;
    bzero(&reparttype, sizeof(struct repartition));
    reparttype.type = REPART_METIS_EDGE_COSTS;
    partition_repartition(&reparttype, engine_rank, nr_nodes, &s,
                          /*tasks=*/NULL, /*nr_tasks=*/0);

    /* All the ranks should have received a similar number of cells */
    int count = 0;
    for (int i = 0; i < s.nr_cells; i++)
      if (s.cells_top[i].nodeID == engine_rank) count++;
    message("periodic=%d: %d of %d cells", periodic, count, s.nr_cells);
    if (abs(count - s.nr_cells / nr_nodes) > s.nr_cells / (4 * nr_nodes))
      failed = 1;

    free(reparttype.celllist);
    free(s.cells_top);
  }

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
