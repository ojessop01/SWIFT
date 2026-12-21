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
 * @file testSnapshotLabels.c
 *
 * @brief Checks that the snapshots use the labels given in the output list.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Not included by swift.h */
#include "output_list.h"

#if defined(HAVE_HDF5)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* A list where the first output was skipped, e.g. because it is before the
   * start of the run */
  double times[3] = {0., 1., 2.};
  int labels[3] = {100, 200, 300};
  struct output_list list;
  bzero(&list, sizeof(struct output_list));
  list.times = times;
  list.snapshot_labels = labels;
  list.size = 3;
  list.alternative_labels_on = 1;

  int failed = 0;
  for (int i = 0; i < 2; ++i) {

    /* This is the i-th snapshot, but we are at the position i + 1 */
    list.cur_ind = i + 1;
    char file[FILENAME_BUFFER_SIZE], xmf[FILENAME_BUFFER_SIZE], expected[32];
    io_get_snapshot_filename(file, xmf, &list, /*snapshots_invoke_stf=*/0,
                             /*stf_count=*/0, /*snap_count=*/i, "", "", "snap",
                             "snap");
    sprintf(expected, "snap_%d.hdf5", labels[i + 1]);

    message("time=%f: %s expected=%s", times[list.cur_ind], file, expected);
    if (strcmp(file, expected) != 0) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using HDF5, nothing to test.\n");
  return 77;
}

#endif
