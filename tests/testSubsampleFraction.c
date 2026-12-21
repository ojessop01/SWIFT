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
 * @file testSubsampleFraction.c
 *
 * @brief Checks that the options used to sub-sample the snapshots are read from
 * the output selection file.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "common_io.h"
#include "output_options.h"
#include "swift.h"

/* Name of the file written by the test */
#define FILE_NAME "testSubsampleFraction.yml"

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  FILE *file = fopen(FILE_NAME, "w");
  if (file == NULL) error("Couldn't create the file '%s'", FILE_NAME);
  fprintf(file, "Default:\n");
  fprintf(file, "  subsample: [0, 1, 0, 0, 0, 0, 1]\n");
  fprintf(file, "  subsample_fraction: [0, 0.01, 0, 0, 0, 0, 0.1]\n");
  fclose(file);

  struct swift_params *params = malloc(sizeof(struct swift_params));
  struct output_options *options = malloc(sizeof(struct output_options));
  if (params == NULL || options == NULL) error("Couldn't allocate the options");
  parser_init("", params);
  parser_set_param(params, "Snapshots:select_output_on:1");
  parser_set_param(params, "Snapshots:select_output:" FILE_NAME);
  output_options_init(params, /*mpi_rank=*/0, options);
  io_prepare_output_fields(options, /*with_cosmology=*/0, /*with_fof=*/0,
                           /*with_structure_finding=*/0, /*verbose=*/0);

  const int expected_sample[swift_type_count] = {0, 1, 0, 0, 0, 0, 1};
  const float expected_fraction[swift_type_count] = {0.f, 0.01f, 0.f, 0.f,
                                                     0.f, 0.f,   0.1f};
  int failed = 0;
  for (int i = 0; i < swift_type_count; i++) {
    message("Type %d: subsample=%d expected=%d fraction=%f expected=%f", i,
            options->subsample[0][i], expected_sample[i],
            options->subsample_fractions[0][i], expected_fraction[i]);
    if (options->subsample[0][i] != expected_sample[i] ||
        options->subsample_fractions[0][i] != expected_fraction[i])
      failed = 1;
  }

  output_options_clean(options);
  free(options);
  free(params);
  remove(FILE_NAME);

  return failed;
}
