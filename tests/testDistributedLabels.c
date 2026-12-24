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
 * @file testDistributedLabels.c
 *
 * @brief Checks that the distributed snapshots use the labels given in the
 * output list.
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
  sprintf(e->run_name, "testDistributedLabels");
  sprintf(e->snapshot_base_name, "testDistributedLabels");
  sprintf(e->snapshot_subdir, "%s", engine_default_snapshot_subdir);
  threadpool_init(&e->threadpool, 1);

  /* The first output of the list was skipped, e.g. because it is before the
   * start of the run. The entry before the first label is not part of the list
   * and should never be used. */
  double times[3] = {0., 1., 2.};
  int labels[4] = {7, 100, 200, 300};
  struct output_list list;
  bzero(&list, sizeof(struct output_list));
  list.times = times;
  list.snapshot_labels = &labels[1];
  list.size = 3;
  list.alternative_labels_on = 1;
  int selection[3] = {0, 0, 0};
  list.select_output_indices = selection;
  strcpy(list.select_output_names[0], select_output_header_default_name);
  e->output_list_snapshots = &list;

  int failed = 0;
  for (int i = 0; i < 2; ++i) {
    list.cur_ind = i + 1;
    write_output_distributed(e, &us, &us, /*fof=*/0, engine_rank, nr_nodes,
                             MPI_COMM_WORLD, MPI_INFO_NULL);
    e->snapshot_output_count++;
    MPI_Barrier(MPI_COMM_WORLD);

    char file[2 * PARSER_MAX_LINE_SIZE + 64];
    const int label = list.snapshot_labels[list.cur_ind];
    sprintf(file, "%s_%d/%s_%d.%d.hdf5", e->snapshot_base_name, label,
            e->snapshot_base_name, label, engine_rank);
    const int exists = access(file, F_OK) == 0;
    message("Snapshot %d: '%s' %s", i, file, exists ? "found" : "is missing");
    if (!exists) failed = 1;
  }
  MPI_Barrier(MPI_COMM_WORLD);

  /* Remove the files (including the ones with a wrong name) */
  for (int i = 0; i < 4; ++i) {
    char file[2 * PARSER_MAX_LINE_SIZE + 64];
    sprintf(file, "%s_%d/%s_%d.%d.hdf5", e->snapshot_base_name, labels[i],
            e->snapshot_base_name, labels[i], engine_rank);
    remove(file);
    MPI_Barrier(MPI_COMM_WORLD);
    if (engine_rank == 0) {
      sprintf(file, "%s_%d/%s_%d.hdf5", e->snapshot_base_name, labels[i],
              e->snapshot_base_name, labels[i]);
      remove(file);
      sprintf(file, "%s_%d", e->snapshot_base_name, labels[i]);
      rmdir(file);
    }
  }
  if (engine_rank == 0) remove("testDistributedLabels.xmf");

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
