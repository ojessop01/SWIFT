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
 * @file testGasolinePressureGradient.c
 *
 * @brief Checks the shock indicator of the Gasoline scheme for a particle
 * without any pressure gradient.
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

#if defined(GASOLINE_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));

  struct part p;
  bzero(&p, sizeof(struct part));
  p.h = 1.f;
  p.rho = 1.f;
  p.u = 1.f;
  p.viscosity.velocity_gradient[0][1] = 1.f;

  hydro_prepare_gradient(&p, &xp, &cosmo, &hydro_props, &pressure_floor);
  message("shock indicator=%f", p.viscosity.shock_indicator);

  return !isfinite(p.viscosity.shock_indicator);
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gasoline scheme, nothing to test.\n");
  return 77;
}

#endif
