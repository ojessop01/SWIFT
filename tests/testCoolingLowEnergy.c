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
 * @file testCoolingLowEnergy.c
 *
 * @brief Checks the temperature of the gas with an internal energy below the
 * range of the EAGLE cooling tables.
 *
 * The tables are replaced by a simple relation, T = 10^LOG_RATIO * u. This
 * relation should also be used below the start of the table.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "cooling.h"
#include "swift.h"

#ifdef COOLING_EAGLE

/* Some model-specific headers */
#include "cooling/EAGLE/cooling_rates.h"
#include "cooling/EAGLE/cooling_tables.h"

/* log_10(T / u) in cgs units, close to the one of neutral gas */
#define LOG_RATIO -8.

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cooling_function_data cooling;
  bzero(&cooling, sizeof(struct cooling_function_data));

  /* Construct the axes of the tables */
  const int N_T = eagle_cooling_N_temperature;
  if (posix_memalign((void **)&cooling.Temp, SWIFT_STRUCT_ALIGNMENT,
                     N_T * sizeof(float)) != 0 ||
      posix_memalign((void **)&cooling.Therm, SWIFT_STRUCT_ALIGNMENT,
                     N_T * sizeof(float)) != 0 ||
      posix_memalign((void **)&cooling.Redshifts, SWIFT_STRUCT_ALIGNMENT,
                     eagle_cooling_N_redshifts * sizeof(float)) != 0)
    error("Couldn't allocate the axes of the tables");
  for (int i = 0; i < N_T; i++) {
    cooling.Temp[i] = 2.f + 0.04f * i;
    cooling.Therm[i] = cooling.Temp[i] - LOG_RATIO;
  }
  for (int i = 0; i < eagle_cooling_N_redshifts; i++) cooling.Redshifts[i] = i;

  /* And the table itself */
  const int size = eagle_cooling_N_loaded_redshifts * eagle_cooling_N_density *
                   eagle_cooling_N_He_frac * N_T;
  if (posix_memalign((void **)&cooling.table.temperature,
                     SWIFT_STRUCT_ALIGNMENT, size * sizeof(float)) != 0)
    error("Couldn't allocate the table");
  for (int i = 0; i < size; i++)
    cooling.table.temperature[i] = cooling.Temp[i % N_T];

  int failed = 0;
  for (double log_T = 0.5; log_T < 4.; log_T += 0.5) {
    const double log_u = log_T - LOG_RATIO;
    const double result = eagle_convert_u_to_temp(
        log_u, /*redshift=*/0.f, /*n_H_index=*/0, /*He_index=*/0, /*d_n_H=*/0.f,
        /*d_He=*/0.f, &cooling);
    message("log_10(u)=%f log_10(T)=%f expected=%f", log_u, result, log_T);
    if (fabs(result - log_T) > 1e-3) failed = 1;
  }

  free(cooling.Temp);
  free(cooling.Therm);
  free(cooling.Redshifts);
  free(cooling.table.temperature);

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the EAGLE cooling, nothing to test.\n");
  return 77;
}

#endif /* COOLING_EAGLE */
