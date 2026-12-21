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
 * @file testSnapshotName.c
 *
 * @brief Checks the names of the snapshots and of their XMF description.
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

#if defined(HAVE_HDF5)

/**
 * @brief Check the names for a given choice of directories.
 *
 * @param default_subdir Directory given in the Snapshots section.
 * @param subdir Directory used by the output selection.
 * @param expected_file Expected name of the snapshot.
 * @param expected_xmf Expected name of the XMF file.
 *
 * @return 1 if the names are different, 0 otherwise.
 */
static int check_names(const char *default_subdir, const char *subdir,
                       const char *expected_file, const char *expected_xmf) {

  char file[FILENAME_BUFFER_SIZE], xmf[FILENAME_BUFFER_SIZE];
  io_get_snapshot_filename(file, xmf, /*output_list=*/NULL,
                           /*snapshots_invoke_stf=*/0, /*stf_count=*/0,
                           /*snap_count=*/1, default_subdir, subdir, "snap",
                           "snap");

  message("default='%s' subdir='%s': file='%s' xmf='%s' expected xmf='%s'",
          default_subdir, subdir, file, xmf, expected_xmf);
  return strcmp(file, expected_file) != 0 || strcmp(xmf, expected_xmf) != 0;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  failed |= check_names("", "", "snap_0001.hdf5", "snap.xmf");
  failed |= check_names("a", "a", "a/snap_0001.hdf5", "a/snap.xmf");
  failed |= check_names("a", "b", "b/snap_0001.hdf5", "a/snap.xmf");
  failed |= check_names("", "b", "b/snap_0001.hdf5", "snap.xmf");
  failed |= check_names("a", "", "snap_0001.hdf5", "a/snap.xmf");

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using HDF5, nothing to test.\n");
  return 77;
}

#endif
