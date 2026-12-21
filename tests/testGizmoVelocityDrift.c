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
 * @file testGizmoVelocityDrift.c
 *
 * @brief Checks the drift of the fluid velocity of the Gizmo schemes for a
 * fluid moving with respect to the particle.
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

#if defined(GIZMO_MFV_SPH) || defined(GIZMO_MFM_SPH)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.h_max = FLT_MAX;
  struct entropy_floor_properties entropy_floor;
  bzero(&entropy_floor, sizeof(struct entropy_floor_properties));
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));
  struct part p;
  bzero(&p, sizeof(struct part));
  p.h = 1.f;
  p.geometry.volume = 1.f;

  float W[5] = {1.f, 1.f, 0.f, 0.f, 1.f};
  hydro_part_set_primitive_variables(&p, W);

  /* v_y = x, advected along x: dv_y/dt = -v_x dv_y/dx, dv_x/dt = 0 */
  const float grad_zero[3] = {0.f, 0.f, 0.f};
  const float grad_vy[3] = {1.f, 0.f, 0.f};
  hydro_part_set_gradients(&p, grad_zero, grad_zero, grad_vy, grad_zero,
                           grad_zero);

  const float dt = 0.1f;
  hydro_predict_extra(&p, &xp, 0.f, dt, 0.f, &cosmo, &hydro_props,
                      &entropy_floor, &pressure_floor);

  message("Shear: v=[%f %f %f] expected=[%f %f %f]", p.fluid_v[0], p.fluid_v[1],
          p.fluid_v[2], 1.f, -dt, 0.f);
  int failed = fabsf(p.fluid_v[0] - 1.f) > 1e-5f ||
               fabsf(p.fluid_v[1] + dt) > 1e-5f || p.fluid_v[2] != 0.f;

  /* v_y = y: there is no transport along y */
  const float grad_vy2[3] = {0.f, 1.f, 0.f};
  hydro_part_set_primitive_variables(&p, W);
  hydro_part_set_gradients(&p, grad_zero, grad_zero, grad_vy2, grad_zero,
                           grad_zero);
  hydro_predict_extra(&p, &xp, 0.f, dt, 0.f, &cosmo, &hydro_props,
                      &entropy_floor, &pressure_floor);

  message("Divergent flow: v=[%f %f %f] expected=[%f %f %f]", p.fluid_v[0],
          p.fluid_v[1], p.fluid_v[2], 1.f, 0.f, 0.f);
  failed |= fabsf(p.fluid_v[0] - 1.f) > 1e-5f || p.fluid_v[1] != 0.f ||
            p.fluid_v[2] != 0.f;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Gizmo schemes, nothing to test.\n");
  return 77;
}

#endif
