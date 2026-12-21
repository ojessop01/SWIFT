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
 * @file testLightconeArray.c
 *
 * @brief Checks that all the enabled lightcones are found in the parameter
 * file, also when some of the other ones are disabled.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "lightcone/lightcone_array.h"
#include "swift.h"

#ifdef WITH_LIGHTCONE

/* Number of lightcones in the parameter file */
#define N_LIGHTCONES 4

/* Files read by the lightcone code */
#define RADIUS_FILE "testLightconeArray_radii.txt"
#define MAPS_FILE "testLightconeArray_maps.txt"

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* No healpix maps, only a particle output */
  FILE *file = fopen(RADIUS_FILE, "w");
  if (file == NULL) error("Couldn't create the file '%s'", RADIUS_FILE);
  fprintf(file, "# Minimum comoving distance, Maximum comoving distance\n");
  fprintf(file, "0.0, 10.0\n");
  fclose(file);
  file = fopen(MAPS_FILE, "w");
  if (file == NULL) error("Couldn't create the file '%s'", MAPS_FILE);
  fclose(file);

  struct swift_params *params = malloc(sizeof(struct swift_params));
  if (params == NULL) error("Couldn't allocate the parameters");

  /* Units of 10^10 Msun, Mpc and km/s */
  struct unit_system us;
  units_init(&us, 1.98841e43, 3.08567758e24, 3.08567758e19, 1., 1.);

  /* The radii of the shells are converted to redshifts */
  parser_init("", params);
  parser_set_param(params, "Cosmology:Omega_cdm:0.25");
  parser_set_param(params, "Cosmology:Omega_lambda:0.7");
  parser_set_param(params, "Cosmology:Omega_b:0.05");
  parser_set_param(params, "Cosmology:h:0.7");
  parser_set_param(params, "Cosmology:a_begin:0.1");
  parser_set_param(params, "Cosmology:a_end:1.0");
  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);
  struct cosmology cosmo;
  cosmology_init(params, &us, &phys_const, &cosmo);

  struct space s;
  bzero(&s, sizeof(struct space));
  for (int k = 0; k < 3; k++) s.dim[k] = 100.;

  /* Try all the combinations of enabled lightcones */
  int failed = 0;
  for (int mask = 1; mask < (1 << N_LIGHTCONES); mask++) {

    parser_init("", params);
    parser_set_param(params, "LightconeCommon:nside:16");
    parser_set_param(params, "LightconeCommon:radius_file:" RADIUS_FILE);
    parser_set_param(params, "LightconeCommon:map_names_file:" MAPS_FILE);
    parser_set_param(params, "LightconeCommon:observer_position:1.,1.,1.");
    parser_set_param(params, "LightconeCommon:z_range_for_DM:0.,0.001");
    int count = 0;
    for (int i = 0; i < N_LIGHTCONES; i++) {
      const int enabled = (mask >> i) & 1;
      char buffer[128];
      sprintf(buffer, "Lightcone%d:enabled:%d", i, enabled);
      parser_set_param(params, buffer);
      sprintf(buffer, "Lightcone%d:basename:lightcone%d", i, i);
      parser_set_param(params, buffer);
      count += enabled;
    }

    struct lightcone_array_props props;
    bzero(&props, sizeof(struct lightcone_array_props));
    lightcone_array_init(&props, &s, &cosmo, params, &us, &phys_const,
                         /*verbose=*/0);

    /* Check that we have the correct ones, in the correct order */
    int match = props.nr_lightcones == count;
    for (int i = 0, k = 0; match && i < N_LIGHTCONES; i++) {
      if (!((mask >> i) & 1)) continue;
      char name[32];
      sprintf(name, "lightcone%d", i);
      if (strcmp(props.lightcone[k++].basename, name) != 0) match = 0;
    }

    if (!match) {
      message("Lightcones enabled: %d %d %d %d, found %d instead of %d",
              mask & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1,
              props.nr_lightcones, count);
      failed = 1;
    }

    lightcone_array_clean(&props);
  }

  cosmology_clean(&cosmo);
  free(params);
  remove(RADIUS_FILE);
  remove(MAPS_FILE);

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with lightcones, nothing to test.\n");
  return 77;
}

#endif /* WITH_LIGHTCONE */
