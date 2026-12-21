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
 * @file testPartitionSizesStars.c
 *
 * @brief Checks that partition_accumulate_sizes() includes the stars of the
 * ranks that do not have any gas.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#if defined(WITH_MPI) && (defined(HAVE_PARMETIS) || defined(HAVE_METIS))

/* Number of top-level cells per dimension */
#define CDIM 4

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
  struct spart *sp = NULL;
  if (posix_memalign((void **)&p, part_align, sizeof(struct part)) != 0 ||
      posix_memalign((void **)&gp, gpart_align, sizeof(struct gpart)) != 0 ||
      posix_memalign((void **)&sp, spart_align, sizeof(struct spart)) != 0)
    error("Couldn't allocate the particles");
  bzero(p, sizeof(struct part));
  bzero(gp, sizeof(struct gpart));
  bzero(sp, sizeof(struct spart));
  s.parts = p;
  s.gparts = gp;
  s.sparts = sp;

  double *counts = (double *)malloc(s.nr_cells * sizeof(double));
  if (counts == NULL) error("Couldn't allocate the counts");

  /* All the ranks have a gpart and a star but only the first one has gas */
  s.nr_parts = engine_rank == 0;
  s.nr_gparts = 1;
  s.nr_sparts = 1;
  partition_accumulate_sizes(&s, /*verbose=*/0, counts);

  const double expected =
      sizeof(struct part) +
      nr_nodes * (sizeof(struct gpart) + sizeof(struct spart));
  message("size=%.0f expected=%.0f", counts[0], expected);
  const int failed = counts[0] != expected;

  free(counts);
  free(p);
  free(gp);
  free(sp);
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
