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
 * @file testPressureEntropyReset.c
 *
 * @brief Checks that the thermodynamic quantities of the pressure-entropy
 * scheme are the same after the drift and after resetting the predicted values.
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

#if defined(HOPKINS_PE_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  struct entropy_floor_properties entropy_floor;
  bzero(&entropy_floor, sizeof(struct entropy_floor_properties));
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));
  xp.entropy_full = 1.f;

  /* Typical of a contact discontinuity */
  struct part p;
  bzero(&p, sizeof(struct part));
  p.h = 1.f;
  p.rho = 4.f;
  p.rho_bar = 2.f;
  p.entropy = xp.entropy_full;

  /* Drift by 0 */
  hydro_predict_extra(&p, &xp, 0.f, 0.f, 0.f, &cosmo, &hydro_props,
                      &entropy_floor, &pressure_floor);
  const float soundspeed = p.force.soundspeed;
  const float P_over_rho2 = p.force.P_over_rho2;

  hydro_reset_predicted_values(&p, &xp, &cosmo, &pressure_floor);

  message("sound speed: drift=%f reset=%f", soundspeed, p.force.soundspeed);
  message("P / rho^2: drift=%f reset=%f", P_over_rho2, p.force.P_over_rho2);

  return fabsf(p.force.soundspeed - soundspeed) > 1e-5f * soundspeed ||
         fabsf(p.force.P_over_rho2 - P_over_rho2) > 1e-5f * P_over_rho2;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the pressure-entropy scheme, nothing to test.\n");
  return 77;
}

#endif
