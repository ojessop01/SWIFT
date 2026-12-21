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
 * @file testNeutrinoSoftening.c
 *
 * @brief Checks the softening length of the neutrinos in runs without
 * cosmology.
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

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct swift_params *params =
      (struct swift_params *)malloc(sizeof(struct swift_params));
  if (params == NULL) error("Failed to allocate the parameters.");
  parser_init("", params);
  parser_set_param(params, "Gravity:eta:0.025");
  parser_set_param(params, "Gravity:MAC:geometric");
  parser_set_param(params, "Gravity:theta_cr:0.5");
  parser_set_param(params, "Gravity:use_tree_below_softening:0");
  parser_set_param(params, "Gravity:max_physical_DM_softening:0.1");
  parser_set_param(params, "Gravity:max_physical_baryon_softening:0.2");
  parser_set_param(params, "Gravity:max_physical_nu_softening:0.3");

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_newton_G = 1.;
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  const double dim[3] = {1., 1., 1.};
  const int cdim[3] = {3, 3, 3};

  struct gravity_props props;
  bzero(&props, sizeof(struct gravity_props));
  gravity_props_init(&props, params, &phys_const, &cosmo, /*with_cosmology=*/0,
                     /*with_external_potential=*/0, /*has_baryons=*/1,
                     /*has_DM=*/1, /*has_neutrinos=*/1,
                     /*is_zoom_simulation=*/0, /*periodic=*/0, dim, cdim);
  gravity_props_update(&props, &cosmo);

  const float fac = kernel_gravity_softening_plummer_equivalent;
  const float eps[3] = {props.epsilon_DM_cur / fac,
                        props.epsilon_baryon_cur / fac,
                        props.epsilon_nu_cur / fac};
  message("DM: %f expected=%f", eps[0], 0.1f);
  message("Baryons: %f expected=%f", eps[1], 0.2f);
  message("Neutrinos: %f expected=%f", eps[2], 0.3f);

  free(params);
  return fabsf(eps[0] - 0.1f) > 1e-5f || fabsf(eps[1] - 0.2f) > 1e-5f ||
         fabsf(eps[2] - 0.3f) > 1e-5f;
}
