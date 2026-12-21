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
 * @file testGasolineShear.c
 *
 * @brief Checks that the diffusion rate of the Gasoline scheme does not depend
 * on the orientation of the flow.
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

#if defined(GASOLINE_SPH) && defined(HYDRO_DIMENSION_3D)

/**
 * @brief Compute the diffusion rate of a particle.
 *
 * @param grad The velocity gradient tensor.
 */
static float get_rate(const float grad[3][3]) {

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.diffusion.coefficient = 1.f;
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));

  struct part p;
  bzero(&p, sizeof(struct part));
  p.h = 1.f;
  p.rho = 1.f;
  p.u = 1.f;
  p.smooth_pressure_gradient[0] = 1.f;
  memcpy(p.viscosity.velocity_gradient, grad, 9 * sizeof(float));

  hydro_prepare_gradient(&p, &xp, &cosmo, &hydro_props, &pressure_floor);
  return p.diffusion.rate;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* The same shear flow in two frames rotated by 45 degrees */
  const float shear[3][3] = {{0.f, 1.f, 0.f}, {1.f, 0.f, 0.f}, {0.f, 0.f, 0.f}};
  const float rotated[3][3] = {
      {1.f, 0.f, 0.f}, {0.f, -1.f, 0.f}, {0.f, 0.f, 0.f}};
  /* There is no shear in an homogeneous expansion */
  const float expansion[3][3] = {
      {1.f, 0.f, 0.f}, {0.f, 1.f, 0.f}, {0.f, 0.f, 1.f}};

  const float rate_shear = get_rate(shear);
  const float rate_rotated = get_rate(rotated);
  const float rate_expansion = get_rate(expansion);
  message("Diffusion rate: shear=%f rotated shear=%f expansion=%f", rate_shear,
          rate_rotated, rate_expansion);

  return fabsf(rate_shear - rate_rotated) > 1e-5f ||
         fabsf(rate_expansion) > 1e-5f;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gasoline scheme, nothing to test.\n");
  return 77;
}

#endif
