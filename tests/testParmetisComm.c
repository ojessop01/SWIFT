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
 * @file testParmetisComm.c
 *
 * @brief Checks that partition_pick_parmetis() frees the communicator it
 * creates. The number of communicators is limited, so leaking one at every
 * repartition eventually stops a run.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#if defined(WITH_MPI) && defined(HAVE_PARMETIS)

/* Number of top-level cells per dimension */
#define CDIM 6

/* Number of duplicates of MPI_COMM_WORLD currently in existence */
static int nr_comms = 0;

/**
 * @brief Called by MPI when a communicator is duplicated.
 */
static int count_dup(MPI_Comm comm, int keyval, void *extra, void *attr_in,
                     void *attr_out, int *flag) {
  nr_comms++;
  *(void **)attr_out = attr_in;
  *flag = 1;
  return MPI_SUCCESS;
}

/**
 * @brief Called by MPI when a communicator is freed.
 */
static int count_free(MPI_Comm comm, int keyval, void *attr, void *extra) {
  nr_comms--;
  return MPI_SUCCESS;
}

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Get notified when MPI_COMM_WORLD is duplicated */
  int keyval;
  MPI_Comm_create_keyval(count_dup, count_free, &keyval, NULL);
  MPI_Comm_set_attr(MPI_COMM_WORLD, keyval, NULL);

  /* A periodic grid of top-level cells */
  struct space s;
  bzero(&s, sizeof(struct space));
  s.periodic = 1;
  s.nr_cells = CDIM * CDIM * CDIM;
  for (int k = 0; k < 3; k++) s.cdim[k] = CDIM;

  if (posix_memalign((void **)&s.cells_top, cell_align,
                     s.nr_cells * sizeof(struct cell)) != 0)
    error("Couldn't allocate the cells");
  bzero(s.cells_top, s.nr_cells * sizeof(struct cell));

  int *offsets = (int *)malloc((s.nr_cells + 1) * sizeof(int));
  int *celllist = (int *)malloc(s.nr_cells * sizeof(int));
  if (offsets == NULL || celllist == NULL)
    error("Couldn't allocate the cell arrays");
  const int nedges =
      partition_count_edges(&s, s.periodic, /*verbose=*/0, offsets);

  for (int i = 0; i < 3; i++)
    partition_pick_parmetis(engine_rank, &s, nr_nodes, /*vertexw=*/NULL,
                            /*ncon_in=*/1, /*volume_imbalance=*/1.05f,
                            /*edgew=*/NULL, /*refine=*/0, /*adaptive=*/0,
                            /*itr=*/100.f, /*metis_seed=*/0, /*verbose=*/0,
                            celllist, offsets, nedges);

  message("%d communicators left after 3 partitions", nr_comms);
  const int failed = nr_comms != 0;

  free(s.cells_top);
  free(offsets);
  free(celllist);

  MPI_Comm_delete_attr(MPI_COMM_WORLD, keyval);
  MPI_Comm_free_keyval(&keyval);
  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with ParMETIS support, nothing to test.\n");
  return 77;
}

#endif /* WITH_MPI && HAVE_PARMETIS */
