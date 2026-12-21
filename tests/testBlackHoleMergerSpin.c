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
 * @file testBlackHoleMergerSpin.c
 *
 * @brief Checks the spin of the remnant of a black hole merger against known
 * results.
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

#ifdef BLACK_HOLES_SPIN_JET

/* Some model-specific headers */
#include "black_holes/SPIN_JET/black_holes_spin.h"

/**
 * @brief Merge two black holes orbiting each other in the x-y plane.
 *
 * @param mass_ratio The mass ratio.
 * @param spin The spin of both black holes, along the z-axis.
 * @param expected The expected spin of the remnant.
 *
 * @return 1 if the remnant has the expected spin, 0 otherwise.
 */
static int test_merger(const float mass_ratio, const float spin,
                       const float expected) {

  struct phys_const prog_const;
  bzero(&prog_const, sizeof(struct phys_const));
  prog_const.const_newton_G = 1.;
  prog_const.const_speed_light_c = 1000.;

  struct bpart bpi, bpj;
  bzero(&bpi, sizeof(struct bpart));
  bzero(&bpj, sizeof(struct bpart));
  bpi.subgrid_mass = 1.f;
  bpj.subgrid_mass = mass_ratio;
  bpi.spin = spin;
  bpj.spin = spin;
  bpi.angular_momentum_direction[2] = 1.f;
  bpj.angular_momentum_direction[2] = 1.f;
  bpi.x[0] = 1.;
  bpj.x[0] = 2.;
  bpj.v[1] = 1.f;

  black_hole_merger_spin_evolve(&bpi, &bpj, &prog_const);

  message("q=%f a=%f: final spin=%f expected=%f direction=[%f %f %f]",
          mass_ratio, spin, bpi.spin, expected,
          bpi.angular_momentum_direction[0], bpi.angular_momentum_direction[1],
          bpi.angular_momentum_direction[2]);

  return fabsf(bpi.spin - expected) < 0.02f &&
         bpi.angular_momentum_direction[2] > 0.99f;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* The remnant of two equal-mass black holes without any spin has a = 0.69.
   * For small mass ratios the spin of the primary does not change. */
  int failed = 0;
  if (!test_merger(1.f, 0.001f, 0.69f)) failed = 1;
  if (!test_merger(0.001f, 0.001f, 0.f)) failed = 1;
  if (!test_merger(0.001f, 0.7f, 0.7f)) failed = 1;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the spin and jet model, nothing to test.\n");
  return 77;
}

#endif /* BLACK_HOLES_SPIN_JET */
