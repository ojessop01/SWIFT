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
 * @file testCoolingConstLambda.c
 *
 * @brief Checks that the cooling time-step of the constant Lambda model only
 * depends on the physical properties of the gas.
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

#ifdef COOLING_CONST_LAMBDA

/* Physical density and internal energy of the gas */
#define RHO 2.f
#define U 3.f

/**
 * @brief Compute the cooling time-step at a given scale-factor.
 */
static float compute_timestep(const double a) {

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = a;
  cosmo.a_inv = 1. / a;
  cosmo.a3_inv = 1. / (a * a * a);
  cosmo.a_factor_internal_energy = pow(a, -3. * hydro_gamma_minus_one);

  struct hydro_props hydro_props;
  hydro_props_init_no_hydro(&hydro_props);
  hydro_props.hydrogen_mass_fraction = 1.f;
  hydro_props.minimal_internal_energy = 0.f;

  struct cooling_function_data cooling;
  bzero(&cooling, sizeof(struct cooling_function_data));
  cooling.lambda_nH2_cgs = 1.;
  cooling.conv_factor_density_to_cgs = 1.;
  cooling.conv_factor_energy_rate_from_cgs = 1.;
  cooling.proton_mass_cgs_inv = 1.;
  cooling.cooling_tstep_mult = 1.f;

  struct part p;
  struct xpart xp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  hydro_set_mass(&p, 1.f);
  p.rho = RHO * a * a * a;
  hydro_set_physical_internal_energy(&p, &xp, &cosmo, U);

  return cooling_timestep(&cooling, /*phys_const=*/NULL, &cosmo, /*us=*/NULL,
                          &hydro_props, &p, &xp);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* The time-step is u / |du/dt| with du/dt = -Lambda * n_H^2 / rho */
  const float expected = U / RHO;

  int failed = 0;
  for (double a = 1.; a > 0.05; a *= 0.5) {
    const float dt = compute_timestep(a);
    message("a=%f dt=%e expected=%e", a, dt, expected);
    if (fabsf(dt - expected) > 1e-4f * expected) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the constant Lambda cooling, nothing to test.\n");
  return 77;
}

#endif /* COOLING_CONST_LAMBDA */
