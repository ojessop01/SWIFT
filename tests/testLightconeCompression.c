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
 * @file testLightconeCompression.c
 *
 * @brief Checks that the compression of the lightcone maps given by the user is
 * the one used.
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
#include "lightcone/lightcone.h"
#include "lightcone/lightcone_particle_io.h"

#if defined(WITH_LIGHTCONE)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* One map with a compression filter and one without */
  const char *map_file = "testLightconeCompression_maps.txt";
  const char *radius_file = "testLightconeCompression_shells.txt";
  FILE *file = fopen(map_file, "w");
  if (file == NULL) error("Failed to create the file %s", map_file);
  fprintf(file, "TotalMass DMantissa9\nSmoothedGasMass on\n");
  fclose(file);
  file = fopen(radius_file, "w");
  if (file == NULL) error("Failed to create the file %s", radius_file);
  fprintf(file, "# Minimum comoving distance, Maximum comoving distance\n");
  fprintf(file, "1.0, 2.0\n");
  fclose(file);

  struct swift_params *params =
      (struct swift_params *)malloc(sizeof(struct swift_params));
  if (params == NULL) error("Failed to allocate the parameters.");
  parser_init("", params);
  parser_set_param(params, "Cosmology:Omega_cdm:0.25");
  parser_set_param(params, "Cosmology:Omega_lambda:0.7");
  parser_set_param(params, "Cosmology:Omega_b:0.05");
  parser_set_param(params, "Cosmology:h:0.7");
  parser_set_param(params, "Cosmology:a_begin:0.1");
  parser_set_param(params, "Cosmology:a_end:1.0");
  parser_set_param(params, "InternalUnitSystem:UnitMass_in_cgs:1.98848e43");
  parser_set_param(params, "InternalUnitSystem:UnitLength_in_cgs:3.08567e24");
  parser_set_param(params, "InternalUnitSystem:UnitVelocity_in_cgs:1e5");
  parser_set_param(params, "InternalUnitSystem:UnitCurrent_in_cgs:1");
  parser_set_param(params, "InternalUnitSystem:UnitTemp_in_cgs:1");
  parser_set_param(params, "Lightcone0:basename:test");
  parser_set_param(params, "Lightcone0:observer_position:[0,0,0]");
  parser_set_param(params, "Lightcone0:nside:1");
  parser_set_param(
      params, "Lightcone0:map_names_file:testLightconeCompression_maps.txt");
  parser_set_param(
      params, "Lightcone0:radius_file:testLightconeCompression_shells.txt");

  struct unit_system us;
  struct phys_const phys_const;
  struct cosmology cosmo;
  units_init_from_params(&us, params, "InternalUnitSystem");
  phys_const_init(&us, params, &phys_const);
  cosmology_init(params, &us, &phys_const, &cosmo);

  struct space s;
  bzero(&s, sizeof(struct space));
  s.dim[0] = s.dim[1] = s.dim[2] = 1.;
  s.width[0] = s.width[1] = s.width[2] = 1.;

  struct lightcone_props *props =
      (struct lightcone_props *)calloc(1, sizeof(struct lightcone_props));
  if (props == NULL) error("Failed to allocate the lightcone.");
  lightcone_init(props, /*index=*/0, &s, &cosmo, params, &us, &phys_const,
                 /*verbose=*/0);

  const enum lossy_compression_schemes expected[2] = {
      compression_scheme_from_name("DMantissa9"),
      compression_scheme_from_name("on")};
  int failed = props->nr_maps != 2;
  for (int i = 0; i < props->nr_maps && i < 2; ++i) {
    message("%s: compression=%s expected=%s", props->map_type[i].name,
            lossy_compression_schemes_names[props->map_type[i].compression],
            lossy_compression_schemes_names[expected[i]]);
    if (props->map_type[i].compression != expected[i]) failed = 1;
  }

  cosmology_clean(&cosmo);
  free(props);
  free(params);
  remove(map_file);
  remove(radius_file);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the lightcones, nothing to test.\n");
  return 77;
}

#endif
