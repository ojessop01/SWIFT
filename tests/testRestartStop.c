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
 * @file testRestartStop.c
 *
 * @brief Checks that all the ranks take the same decision to stop the run, even
 * if the stop file is not visible from all of them.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <float.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

/* Local headers. */
#include "swift.h"

#ifdef WITH_MPI

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Give a different directory to each rank to mimic a file system where the
   * creation of the file is not seen by all the ranks at the same time */
  char dir[64], filename[128];
  sprintf(dir, "testRestartStop_%04d", engine_rank);
  sprintf(filename, "%s/stop", dir);
  unlink(filename);
  mkdir(dir, 0777);

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.nodeID = engine_rank;
  e.nr_nodes = nr_nodes;
  e.restart_dir = dir;
  e.restart_stop_steps = 1;
  e.restart_max_hours_runtime = FLT_MAX;
  e.restart_dump = 0;

  /* Create the file on one of the ranks at a time */
  int failed = 0;
  for (int rank = 0; rank < nr_nodes; rank++) {

    if (engine_rank == rank) {
      FILE *file = fopen(filename, "w");
      if (file == NULL) error("Couldn't create the file '%s'", filename);
      fclose(file);
    }

    const int stop = engine_dump_restarts(&e, /*drifted_all=*/0, /*force=*/0);

    int nr_stops = 0;
    MPI_Allreduce(&stop, &nr_stops, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (engine_rank == 0)
      message("Stop file seen by rank %d: %d of %d ranks stop", rank, nr_stops,
              nr_nodes);
    if (nr_stops != 0 && nr_stops != nr_nodes) failed = 1;

    /* The run must at least stop when rank 0 sees the file */
    if (rank == 0 && nr_stops != nr_nodes) failed = 1;

    if (engine_rank == rank) unlink(filename);
  }

  rmdir(dir);

  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with MPI support, nothing to test.\n");
  return 0;
}

#endif /* WITH_MPI */
