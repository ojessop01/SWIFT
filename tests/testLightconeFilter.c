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
 * @file testLightconeFilter.c
 *
 * @brief Checks the density threshold used to select the gas written by the
 * lightcones.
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

#if defined(WITH_LIGHTCONE) && defined(CHEMISTRY_EAGLE) && defined(COOLING_NONE)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_proton_mass = 1.;
  phys_const.const_boltzmann_k = 1.;
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.mu_neutral = 1.f;
  hydro_props.mu_ionised = 1.f;
  struct cooling_function_data cooling;
  bzero(&cooling, sizeof(struct cooling_function_data));
  struct unit_system us;
  units_init_cgs(&us);
  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.physical_constants = &phys_const;
  e.cosmology = &cosmo;
  e.hydro_properties = &hydro_props;
  e.cooling_func = &cooling;
  e.internal_units = &us;

  struct lightcone_props *props =
      (struct lightcone_props *)calloc(1, sizeof(struct lightcone_props));
  if (props == NULL) error("Failed to allocate the lightcone.");
  props->gas_filtering_enabled = 1;
  props->max_a_for_gas_filtering = 2.;
  props->min_nh_for_filtered_gas = 1.;

  struct gpart gp;
  bzero(&gp, sizeof(struct gpart));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));
  struct part p;
  bzero(&p, sizeof(struct part));
  p.u = 1.f;
  p.h = 1.f;
  hydro_set_mass(&p, 1.f);
  p.chemistry_data.metal_mass_fraction[chemistry_element_H] = 1.f;

  /* Physical densities 10% above and below the threshold of (1 + z)^4 */
  const double x[3] = {0., 0., 0.};
  int failed = 0;
  for (int z = 0; z <= 3; ++z) {
    const double a = 1. / (1. + z);
    for (int i = 0; i < 2; ++i) {
      const double nH = (i == 0 ? 0.9 : 1.1) * pow(1. + z, 4.);
      p.rho = nH * a * a * a;
      struct lightcone_gas_data data;
      const int stored =
          lightcone_store_gas(&e, props, &gp, &p, &xp, a, x, &data);
      message("z=%d nH/(1+z)^4=%f: stored=%d expected=%d", z,
              nH * a * a * a * a, stored, i);
      if (stored != i) failed = 1;
    }
  }

  free(props);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf(
      "Not using the lightcones with the EAGLE chemistry and no cooling, "
      "nothing to "
      "test.\n");
  return 77;
}

#endif
