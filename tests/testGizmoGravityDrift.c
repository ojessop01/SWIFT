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
 * @file testGizmoGravityDrift.c
 *
 * @brief Checks that the fluid velocities of the MFV scheme are drifted using
 * the gravitational accelerations.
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

#if defined(GIZMO_MFV_SPH)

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

  xp.a_grav[0] = 1.f;
  xp.a_grav[1] = 2.f;
  xp.a_grav[2] = 3.f;
  const float dt = 0.1f;
  hydro_predict_extra(&p, &xp, 0.f, 0.f, dt, &cosmo, &hydro_props,
                      &entropy_floor, &pressure_floor);

  int failed = 0;
  for (int i = 0; i < 3; ++i) {
    const float expected = W[i + 1] + xp.a_grav[i] * dt;
    message("v_%d=%f expected=%f", i, p.fluid_v[i], expected);
    if (fabsf(p.fluid_v[i] - expected) > 1e-5f) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the MFV scheme, nothing to test.\n");
  return 77;
}

#endif
