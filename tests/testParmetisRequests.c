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
 * @file testParmetisRequests.c
 *
 * @brief Checks that partition_pick_parmetis() waits for all the receives it
 * posts, for all the combinations of optional graph data.
 *
 * The MPI functions used for the exchange of the graph are replaced by wrappers
 * that keep track of the requests.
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

/* Receives posted since the last call to MPI_Waitall() */
#define MAX_RECVS 128
static MPI_Request *posted[MAX_RECVS];
static int nr_posted = 0;

/* Number of receives that were not waited for */
static int nr_missed = 0;

/* Are we recording the calls? */
static int recording = 0;

/**
 * @brief Record the address of the request of all the receives.
 */
int MPI_Irecv(void *buf, int count, MPI_Datatype datatype, int source, int tag,
              MPI_Comm comm, MPI_Request *request) {
  if (recording && nr_posted < MAX_RECVS) posted[nr_posted++] = request;
  return PMPI_Irecv(buf, count, datatype, source, tag, comm, request);
}

/**
 * @brief Check that all the receives posted are part of the requests we wait
 * for.
 */
int MPI_Waitall(int count, MPI_Request *requests, MPI_Status *statuses) {
  if (recording) {
    for (int i = 0; i < nr_posted; i++)
      if (posted[i] < requests || posted[i] >= requests + count) nr_missed++;
    nr_posted = 0;

    /* Only the exchange of the graph is of interest, not what ParMETIS does */
    recording = 0;
  }
  return PMPI_Waitall(count, requests, statuses);
}

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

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
  double *vertexw = (double *)malloc(s.nr_cells * sizeof(double));
  if (offsets == NULL || celllist == NULL || vertexw == NULL)
    error("Couldn't allocate the cell arrays");
  const int nedges =
      partition_count_edges(&s, s.periodic, /*verbose=*/0, offsets);
  double *edgew = (double *)malloc(nedges * sizeof(double));
  if (edgew == NULL) error("Couldn't allocate the edge weights");

  for (int i = 0; i < s.nr_cells; i++) vertexw[i] = 10.;
  for (int i = 0; i < nedges; i++) edgew[i] = 10.;

  int failed = 0;
  for (int i = 0; i < 8; i++) {
    const int with_vertexw = i & 1;
    const int with_edgew = i & 2;
    const int refine = (i & 4) >> 2;

    for (int k = 0; k < s.nr_cells; k++)
      celllist[k] = (k * nr_nodes) / s.nr_cells;

    nr_posted = 0;
    nr_missed = 0;
    recording = 1;
    partition_pick_parmetis(engine_rank, &s, nr_nodes,
                            with_vertexw ? vertexw : NULL, /*ncon_in=*/1,
                            /*volume_imbalance=*/1.05f,
                            with_edgew ? edgew : NULL, refine, /*adaptive=*/0,
                            /*itr=*/100.f, /*metis_seed=*/0, /*verbose=*/0,
                            celllist, offsets, nedges);
    recording = 0;

    MPI_Allreduce(MPI_IN_PLACE, &nr_missed, 1, MPI_INT, MPI_SUM,
                  MPI_COMM_WORLD);
    if (engine_rank == 0)
      message(
          "vertex weights: %d edge weights: %d refine: %d -> %d receives "
          "not waited for",
          with_vertexw != 0, with_edgew != 0, refine, nr_missed);
    if (nr_missed > 0) failed = 1;
  }

  free(s.cells_top);
  free(offsets);
  free(celllist);
  free(vertexw);
  free(edgew);

  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with ParMETIS support, nothing to test.\n");
  return 77;
}

#endif /* WITH_MPI && HAVE_PARMETIS */
