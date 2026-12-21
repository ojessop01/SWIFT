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
 * @file testBlackHoleAngularMomentum.c
 *
 * @brief Checks that the angular momentum accreted by a black hole is the
 * specific angular momentum of the gas times the accreted mass.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "black_holes.h"
#include "swift.h"

#ifdef BLACK_HOLES_EAGLE

/* Specific angular momentum of the gas around the black hole */
#define SPEC_ANG_MOM 2.f

/* Time-step */
#define DT 0.01

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);

  struct phys_const prog_const;
  bzero(&prog_const, sizeof(struct phys_const));
  prog_const.const_newton_G = 1.;
  prog_const.const_speed_light_c = 10.;
  prog_const.const_proton_mass = 1.;
  prog_const.const_thomson_cross_section = 1.;

  struct black_holes_props props;
  bzero(&props, sizeof(struct black_holes_props));
  props.epsilon_r = 0.1f;
  props.epsilon_f = 0.1f;
  props.f_Edd = 1.f;
  props.num_ngbs_to_heat = 1.f;
  props.AGN_delta_T_desired = 1e10f;
  props.temp_to_u_factor = 1.f;

  /* The result should not depend on the smoothing length */
  int failed = 0;
  for (float h = 0.1f; h < 20.f; h *= 10.f) {

    struct bpart bp;
    bzero(&bp, sizeof(struct bpart));
    bp.h = h;
    bp.mass = 1.f;
    bp.subgrid_mass = 1.f;
    bp.rho_gas = 1.f;
    bp.sound_speed_gas = 1.f;
    bp.ngb_mass = 1.f;
    bp.num_ngbs = 1;

    /* This is how the circular velocity is defined in
     * black_holes_end_density() */
    bp.circular_velocity_gas[2] = SPEC_ANG_MOM / h;

    black_holes_prepare_feedback(&bp, &props, &prog_const, &cosmo,
                                 /*cooling=*/NULL, /*floor_props=*/NULL,
                                 /*time=*/0., /*with_cosmology=*/0, DT,
                                 /*ti_begin=*/0);

    const float expected = SPEC_ANG_MOM * bp.total_accreted_mass;
    message("h=%5.1f accreted mass=%e angular momentum=%e expected=%e", h,
            bp.total_accreted_mass, bp.accreted_angular_momentum[2], expected);
    if (expected <= 0.f ||
        fabsf(bp.accreted_angular_momentum[2] - expected) > 1e-4f * expected)
      failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the EAGLE black hole model, nothing to test.\n");
  return 77;
}

#endif /* BLACK_HOLES_EAGLE */
