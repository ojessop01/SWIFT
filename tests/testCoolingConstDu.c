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
 * @file testCoolingConstDu.c
 *
 * @brief Checks that the constant cooling rate brings the particles to the
 * internal energy floor and not away from it.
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

#ifdef COOLING_CONST_DU

/* Energy floor, cooling rate and time-step */
#define U_FLOOR 1.f
#define COOLING_RATE 10.f
#define DT 0.5f

/**
 * @brief Cool a particle during one time-step.
 *
 * @param u_old The initial internal energy.
 *
 * @return 1 if the final internal energy is the expected one, 0 otherwise.
 */
static int test_cooling(const float u_old) {

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);

  struct cooling_function_data cooling;
  bzero(&cooling, sizeof(struct cooling_function_data));
  cooling.cooling_rate = COOLING_RATE;
  cooling.min_energy = U_FLOOR;

  struct part p;
  struct xpart xp;
  bzero(&p, sizeof(struct part));
  bzero(&xp, sizeof(struct xpart));
  hydro_set_mass(&p, 1.f);
  p.rho = 1.f;
  hydro_set_physical_internal_energy(&p, &xp, &cosmo, u_old);
  hydro_set_physical_internal_energy_dt(&p, &cosmo, 0.f);

  cooling_cool_part(/*phys_const=*/NULL, /*us=*/NULL, &cosmo,
                    /*hydro_props=*/NULL, /*floor_props=*/NULL,
                    /*pressure_floor=*/NULL, &cooling, &p, &xp, DT, DT,
                    /*time=*/0.);

  const float u_new =
      u_old + hydro_get_physical_internal_energy_dt(&p, &cosmo) * DT;
  const float expected = max(u_old - COOLING_RATE * DT, U_FLOOR);
  const float radiated = xp.cooling_data.radiated_energy;

  message("u_old=%f u_new=%f expected=%f radiated=%f expected=%f", u_old, u_new,
          expected, radiated, u_old - expected);

  return fabsf(u_new - expected) < 1e-4f &&
         fabsf(radiated - (u_old - expected)) < 1e-4f;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Far from the floor, close to it and on it */
  int failed = 0;
  if (!test_cooling(20.f)) failed = 1;
  if (!test_cooling(3.f)) failed = 1;
  if (!test_cooling(U_FLOOR)) failed = 1;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the constant du/dt cooling, nothing to test.\n");
  return 77;
}

#endif /* COOLING_CONST_DU */
