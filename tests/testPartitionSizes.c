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
 * @file testPartitionSizes.c
 *
 * @brief Checks partition_accumulate_sizes() when some of the ranks do not have
 * any particle of a given type.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Local headers. */
#include "swift.h"

#if defined(WITH_MPI) && (defined(HAVE_PARMETIS) || defined(HAVE_METIS))

/* Number of top-level cells per dimension */
#define CDIM 4

/* Time after which we consider that the ranks are waiting for each other */
#define TIME_LIMIT 30

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Stop the test in case of a deadlock */
  alarm(TIME_LIMIT);

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.nodeID = engine_rank;
  e.nr_nodes = nr_nodes;
  threadpool_init(&e.threadpool, /*num_threads=*/1);

  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  s.nr_cells = CDIM * CDIM * CDIM;
  for (int k = 0; k < 3; k++) {
    s.dim[k] = 1.;
    s.cdim[k] = CDIM;
    s.width[k] = 1. / CDIM;
    s.iwidth[k] = CDIM;
  }

  /* One particle of each type in the first cell */
  struct part *p = NULL;
  struct gpart *gp = NULL;
  if (posix_memalign((void **)&p, part_align, sizeof(struct part)) != 0 ||
      posix_memalign((void **)&gp, gpart_align, sizeof(struct gpart)) != 0)
    error("Couldn't allocate the particles");
  bzero(p, sizeof(struct part));
  bzero(gp, sizeof(struct gpart));
  s.parts = p;
  s.gparts = gp;

  double *counts = (double *)malloc(s.nr_cells * sizeof(double));
  if (counts == NULL) error("Couldn't allocate the counts");

  /* Only the first rank has gas and only the last one has gparts */
  int failed = 0;
  for (int i = 0; i < 3; i++) {
    const int with_gas = i != 1, with_gparts = i != 0;
    s.nr_parts = with_gas && engine_rank == 0;
    s.nr_gparts = with_gparts && engine_rank == nr_nodes - 1;

    partition_accumulate_sizes(&s, /*verbose=*/0, counts);

    const double expected =
        with_gas * sizeof(struct part) + with_gparts * sizeof(struct gpart);
    message("gas=%d gparts=%d: size=%.0f expected=%.0f", with_gas, with_gparts,
            counts[0], expected);
    if (counts[0] != expected) failed = 1;

    /* Make sure no rank is left behind in a reduction */
    MPI_Barrier(MPI_COMM_WORLD);
  }

  free(counts);
  free(p);
  free(gp);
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
