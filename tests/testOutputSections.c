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
 * @file testOutputSections.c
 *
 * @brief Checks that the parameters of an output selection are not used by
 * another one with a similar name.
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
#include "output_options.h"

#if defined(HAVE_HDF5)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Two output selections, only the second one has a name for its files */
  struct swift_params *params =
      (struct swift_params *)malloc(sizeof(struct swift_params));
  if (params == NULL) error("Failed to allocate the parameters.");
  parser_init("testOutputSections", params);
  parser_set_param(params, "Snap:Masses_DM:on");
  parser_set_param(params, "SnapLowCadence:Masses_DM:on");
  parser_set_param(params, "SnapLowCadence:basename:low");
  parser_set_param(params, "SnapLowCadence:subdir:low_dir");

  struct output_options *options =
      (struct output_options *)calloc(1, sizeof(struct output_options));
  if (options == NULL) error("Failed to allocate the output options.");
  options->select_output = params;
  io_prepare_output_fields(options, /*with_cosmology=*/0, /*with_fof=*/0,
                           /*with_stf=*/0, /*verbose=*/0);

  const char *names[2] = {"Snap", "SnapLowCadence"};
  const char *expected[2] = {"default", "low"};
  const char *expected_dir[2] = {"default_dir", "low_dir"};
  int failed = 0;
  for (int i = 0; i < 2; ++i) {
    char basename[FILENAME_BUFFER_SIZE], subdir[FILENAME_BUFFER_SIZE];
    output_options_get_basename(options, names[i], "default_dir", "default",
                                subdir, basename);
    message("%s: subdir=%s basename=%s expected=[%s %s]", names[i], subdir,
            basename, expected_dir[i], expected[i]);
    if (strcmp(basename, expected[i]) != 0 ||
        strcmp(subdir, expected_dir[i]) != 0)
      failed = 1;
  }

  free(options);
  free(params);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using HDF5, nothing to test.\n");
  return 77;
}

#endif
