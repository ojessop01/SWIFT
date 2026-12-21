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
 * @file testBlackHoleRepositioning.c
 *
 * @brief Checks the speed of the repositioning of the black holes in
 * cosmological runs.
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

#if defined(BLACK_HOLES_EAGLE) || defined(BLACK_HOLES_SPIN_JET) || \
    defined(BLACK_HOLES_GEAR)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  struct black_holes_props props;
  bzero(&props, sizeof(struct black_holes_props));
  props.max_reposition_mass = FLT_MAX;
  props.set_reposition_speed = 1;
  props.reposition_coefficient_upsilon = 1.f;
#ifdef BLACK_HOLES_SPIN_JET
  phys_const.const_solar_mass = 1.;
#else
  props.reposition_reference_mass = 1.f;
  props.reposition_reference_n_H = 1.f;
  props.rho_to_n_cgs = 1.f;
#endif

  /* A repositioning speed of 1 during a time 0.1 */
  const double dt = 0.1;
  int failed = 0;
  for (int i = 1; i <= 100; i *= 10) {

    struct cosmology cosmo;
    cosmology_init_no_cosmo(&cosmo);
    cosmo.a = 1. / i;
    cosmo.a_inv = i;

    struct gpart gp;
    bzero(&gp, sizeof(struct gpart));
    struct bpart bp;
    bzero(&bp, sizeof(struct bpart));
    bp.gpart = &gp;
    bp.subgrid_mass = 1.f;
    bp.rho_gas = 1.f;
    bp.reposition.min_potential = -1.f;
    bp.reposition.delta_x[0] = 100.;

    black_holes_end_reposition(&bp, &props, &phys_const, &cosmo, dt, 0);

    const double distance = bp.reposition.delta_x[0] * cosmo.a;
    message("a=%f: physical distance=%f expected=%f", cosmo.a, distance, dt);
    if (fabs(distance - dt) > 1e-5 * dt) failed = 1;
  }

  /* Target closer than what can be reached in one step */
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = 0.5;
  cosmo.a_inv = 2.;
  struct gpart gp;
  bzero(&gp, sizeof(struct gpart));
  struct bpart bp;
  bzero(&bp, sizeof(struct bpart));
  bp.gpart = &gp;
  bp.subgrid_mass = 1.f;
  bp.rho_gas = 1.f;
  bp.reposition.min_potential = -1.f;
  bp.reposition.delta_x[0] = 0.02;
  black_holes_end_reposition(&bp, &props, &phys_const, &cosmo, dt, 0);

  message("Close target: comoving distance=%f speed=%f expected=[%f %f]",
          bp.reposition.delta_x[0], bp.last_repos_vel, 0.02, 0.1);
  if (fabs(bp.reposition.delta_x[0] - 0.02) > 1e-6) failed = 1;
#ifndef BLACK_HOLES_SPIN_JET /* Always records the target speed */
  if (fabsf(bp.last_repos_vel - 0.1f) > 1e-5f) failed = 1;
#endif

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using any black holes, nothing to test.\n");
  return 77;
}

#endif
