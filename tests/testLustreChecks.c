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
 * @file testLustreChecks.c
 *
 * @brief Checks that all the ranks agree on the use of the Lustre OSTs after
 * writing a distributed snapshot.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Local headers. */
#include "swift.h"

/* Not included by swift.h */
#include "distributed_io.h"

#if defined(WITH_MPI) && defined(HAVE_HDF5) && defined(COOLING_NONE) && \
    defined(CHEMISTRY_NONE) && defined(RT_NONE)

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* An empty box is enough here */
  struct space *s = (struct space *)calloc(1, sizeof(struct space));
  struct engine *e = (struct engine *)calloc(1, sizeof(struct engine));
  struct swift_params *params =
      (struct swift_params *)calloc(1, sizeof(struct swift_params));
  if (s == NULL || e == NULL || params == NULL)
    error("Failed to allocate the engine");
  s->dim[0] = s->dim[1] = s->dim[2] = 1.;

  struct unit_system us;
  units_init_cgs(&us);
  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct output_options output_options;
  output_options_init(params, engine_rank, &output_options);
  io_prepare_output_fields(&output_options, /*with_cosmology=*/0,
                           /*with_fof=*/0, /*with_stf=*/0, /*verbose=*/0);
  struct ic_info ics_metadata;
  bzero(&ics_metadata, sizeof(struct ic_info));
  strcpy(ics_metadata.group_name, "NoSUCH");
  e->s = s;
  s->e = e;
  e->nodeID = engine_rank;
  e->nr_nodes = nr_nodes;
  e->parameter_file = params;
  e->output_options = &output_options;
  e->internal_units = e->snapshot_units = &us;
  e->physical_constants = &phys_const;
  e->cosmology = &cosmo;
  e->ics_metadata = &ics_metadata;
  sprintf(e->run_name, "testLustreChecks");
  sprintf(e->snapshot_base_name, "testLustreChecks");
  sprintf(e->snapshot_subdir, "%s", engine_default_snapshot_subdir);
  threadpool_init(&e->threadpool, 1);

  /* Try to find the OSTs. This switches the checks off if there are none. */
  e->snapshot_lustre_OST_checks = 1;
  write_output_distributed(e, &us, &us, /*fof=*/0, engine_rank, nr_nodes,
                           MPI_COMM_WORLD, MPI_INFO_NULL);

  /* The next snapshot only works if all the ranks do the same, as the list of
   * OSTs is sent to all of them. */
  const int checks = e->snapshot_lustre_OST_checks;
  int min_checks, max_checks;
  MPI_Allreduce(&checks, &min_checks, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce(&checks, &max_checks, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  message("Lustre checks for the next snapshot: %s", checks ? "on" : "off");
  const int failed = min_checks != max_checks;

  /* Remove the files */
  char file[2 * PARSER_MAX_LINE_SIZE + 64];
  sprintf(file, "%s_0000/%s_0000.%d.hdf5", e->snapshot_base_name,
          e->snapshot_base_name, engine_rank);
  remove(file);
  MPI_Barrier(MPI_COMM_WORLD);
  if (engine_rank == 0) {
    sprintf(file, "%s_0000/%s_0000.hdf5", e->snapshot_base_name,
            e->snapshot_base_name);
    remove(file);
    sprintf(file, "%s_0000", e->snapshot_base_name);
    rmdir(file);
    remove("testLustreChecks.xmf");
  }

  threadpool_clean(&e->threadpool);
  free(params);
  free(e);
  free(s);
  MPI_Finalize();
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf(
      "Needs MPI, HDF5 and a run without subgrid models, nothing to test.\n");
  return 77;
}

#endif
