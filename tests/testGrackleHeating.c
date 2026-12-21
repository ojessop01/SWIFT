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
 * @file testGrackleHeating.c
 *
 * @brief Checks that the heating rates given by the user are passed to Grackle.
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

#if defined(COOLING_GRACKLE)

#include <grackle.h>

/* The function to test */
void cooling_copy_to_grackle(grackle_field_data *data, const struct part *p,
                             struct xpart *xp, gr_float rho,
                             gr_float species_densities[12],
                             const struct cooling_function_data *cooling,
                             const struct phys_const *phys_const);

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  struct cooling_function_data cooling;
  bzero(&cooling, sizeof(struct cooling_function_data));
  cooling.chemistry_data.use_volumetric_heating_rate = 1;
  cooling.chemistry_data.use_specific_heating_rate = 1;
  cooling.volumetric_heating_rates = 2.f;
  cooling.specific_heating_rates = 3.f;
  cooling.units.time_units = 1.;

  struct part p;
  bzero(&p, sizeof(struct part));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));

  int failed = 0;
  for (int with_rt = 0; with_rt < 2; ++with_rt) {

    cooling.chemistry_data.use_radiative_transfer = with_rt;
    gr_float species[12] = {0.};
    grackle_field_data data;
    bzero(&data, sizeof(grackle_field_data));
    cooling_copy_to_grackle(&data, &p, &xp, 1., species, &cooling, &phys_const);

    const double vol = data.volumetric_heating_rate == NULL
                           ? 0.
                           : *data.volumetric_heating_rate;
    const double spec =
        data.specific_heating_rate == NULL ? 0. : *data.specific_heating_rate;
    message("RT=%d: volumetric=%f expected=%f, specific=%f expected=%f",
            with_rt, vol, 2., spec, 3.);
    if (vol != 2. || spec != 3.) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using Grackle, nothing to test.\n");
  return 77;
}

#endif
