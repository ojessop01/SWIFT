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
 * @file testPressureEntropyBalsara.c
 *
 * @brief Checks the Balsara switch of the pressure-entropy scheme in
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

#if defined(HOPKINS_PE_SPH)

/**
 * @brief Compute the Balsara switch of a particle.
 *
 * @param a The scale-factor.
 * @param H The Hubble parameter.
 * @param div_v The peculiar velocity divergence.
 * @param curl_v The peculiar velocity curl.
 */
static float get_balsara(const float a, const float H, const float div_v,
                         const float curl_v) {

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = a;
  cosmo.a_inv = 1. / a;
  cosmo.a2_inv = 1. / (a * a);
  cosmo.H = H;

  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.viscosity.alpha = 1.f;
  hydro_props.h_max = FLT_MAX;
  struct pressure_floor_props pressure_floor;
  bzero(&pressure_floor, sizeof(struct pressure_floor_props));
  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));

  struct part p;
  bzero(&p, sizeof(struct part));
  p.h = 1.f;
  p.mass = 1.f;
  p.entropy = 1e-10f;
  p.entropy_one_over_gamma = pow_one_over_gamma(p.entropy);
  p.density.div_v = div_v * kernel_root;
  p.density.rot_v[0] = curl_v * kernel_root;

  hydro_end_density(&p, &cosmo);
  hydro_prepare_force(&p, &xp, &cosmo, &hydro_props, &pressure_floor, 0.f, 0.f);
  return p.force.balsara;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;

  /* The ratio of the divergence and curl does not depend on the redshift */
  for (int i = 1; i <= 100; i *= 10) {
    const float balsara = get_balsara(1.f / i, 0.f, 1.f, 1.f);
    message("a=%f |div v| = |curl v|: balsara=%f expected=%f", 1.f / i, balsara,
            0.5f);
    if (fabsf(balsara - 0.5f) > 1e-3f) failed = 1;
  }

  /* Gas at rest in physical coordinates */
  const float balsara = get_balsara(1.f, 1.f, -hydro_dimension, 1.f);
  message("Gas at rest: balsara=%f expected=%f", balsara, 0.f);
  if (fabsf(balsara) > 1e-3f) failed = 1;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the pressure-entropy scheme, nothing to test.\n");
  return 77;
}

#endif
