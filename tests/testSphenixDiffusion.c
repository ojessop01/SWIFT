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
 * @file testSphenixDiffusion.c
 *
 * @brief Checks that the diffusion coefficient of the SPHENIX scheme is never
 * negative.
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

#if defined(SPHENIX_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.h_max = FLT_MAX;
  hydro_props.diffusion.alpha_max = 1.f;

  int failed = 0;
  for (int i = 1; i <= 4; ++i) {

    hydro_props.viscosity.alpha_max = 0.5f * i;

    struct xpart xp;
    bzero(&xp, sizeof(struct xpart));
    struct part p;
    bzero(&p, sizeof(struct part));
    p.h = 1.f;
    p.rho = 1.f;
    p.u = 1.f;
    p.mass = 1.f;
    p.force.pressure = 1.f;
    p.force.soundspeed = 1.f;
    p.viscosity.v_sig = 1.f;
    p.viscosity.alpha = hydro_props.viscosity.alpha_max;
    p.diffusion.alpha = 0.5f;

    /* One of the neighbours was just heated by the feedback */
    struct part pj = p;
    hydro_diffusive_feedback_reset(&pj);
    p.force.alpha_visc_max_ngb = pj.viscosity.alpha;

    hydro_prepare_force(&p, &xp, &cosmo, &hydro_props, &pressure_floor, 0.01f,
                        0.01f);

    message("maximal viscosity=%f: alpha_diff=%f",
            hydro_props.viscosity.alpha_max, p.diffusion.alpha);
    if (p.diffusion.alpha < 0.f) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the SPHENIX scheme, nothing to test.\n");
  return 77;
}

#endif
