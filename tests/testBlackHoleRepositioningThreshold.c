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
 * @file testBlackHoleRepositioningThreshold.c
 *
 * @brief Checks the maximal velocity of the neighbours the black holes can be
 * repositioned to in cosmological runs.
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

/* Not included by swift.h */
#include "black_holes_iact.h"

#if defined(BLACK_HOLES_EAGLE) || defined(BLACK_HOLES_SPIN_JET)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct black_holes_props props;
  bzero(&props, sizeof(struct black_holes_props));
  props.max_reposition_distance_ratio = 100.f;
  props.with_reposition_velocity_threshold = 1;
  props.max_reposition_velocity_ratio = 0.5f;
  struct gravity_props grav_props;
  bzero(&grav_props, sizeof(struct gravity_props));
  grav_props.epsilon_baryon_cur = 1.f;
  struct entropy_floor_properties floor_props;
  bzero(&floor_props, sizeof(struct entropy_floor_properties));

  /* A gas neighbour moving at 0.4 and 0.6 times the sound speed */
  const float cs_phys = 1.f;
  int failed = 0;
  for (int i = 1; i <= 100; i *= 10) {
    for (int j = 0; j < 2; ++j) {

      struct cosmology cosmo;
      cosmology_init_no_cosmo(&cosmo);
      cosmo.a = 1. / i;
      cosmo.a_inv = i;
      cosmo.a2_inv = i * i;
      cosmo.a_factor_sound_speed = pow(cosmo.a, -1.5 * hydro_gamma_minus_one);

      struct bpart bi;
      bzero(&bi, sizeof(struct bpart));
      bi.sound_speed_gas = cs_phys / cosmo.a_factor_sound_speed;
      bi.reposition.min_potential = FLT_MAX;
      struct xpart xpj;
      bzero(&xpj, sizeof(struct xpart));
      struct part pj;
      bzero(&pj, sizeof(struct part));
      pj.v[0] = (j == 0 ? 0.4f : 0.6f) * cs_phys * cosmo.a;
      pj.black_holes_data.potential = -1.f;

      const float dx[3] = {0.1f, 0.f, 0.f};
      runner_iact_nonsym_bh_gas_repos(0.01f, dx, 1.f, 1.f, &bi, &pj, &xpj, 1,
                                      &cosmo, &grav_props, &props, &floor_props,
                                      0, 0.);

      const int found = bi.reposition.min_potential < 0.f;
      message("a=%f v / c_s=%f: used for repositioning=%d expected=%d", cosmo.a,
              j == 0 ? 0.4 : 0.6, found, j == 0);
      if (found != (j == 0)) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the EAGLE or spin and jet models, nothing to test.\n");
  return 77;
}

#endif
