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
 * @file testBalsaraKimKick.c
 *
 * @brief Checks that the supernovae of the Balsara-Kim forcing push the gas
 * outwards.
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

#if defined(FORCING_BALSARAKIM)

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
  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.cosmology = &cosmo;
  e.hydro_properties = &hydro_props;
  e.pressure_floor_props = &pressure_floor;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  s.periodic = 1;
  s.dim[0] = s.dim[1] = s.dim[2] = 1.;

  /* One explosion close to the edge of the box */
  double time = 0., x_SN = 0.95, y_SN = 0.5, z_SN = 0.5;
  struct forcing_terms terms;
  bzero(&terms, sizeof(struct forcing_terms));
  terms.times = &time;
  terms.x_SN = &x_SN;
  terms.y_SN = &y_SN;
  terms.z_SN = &z_SN;
  terms.num_supernovae = 1;
  terms.r_inj = 0.2;
  terms.V_inj = 1.;
  terms.E_inj = 1.;
  terms.vel_inj = 1.f;

  const enum mechanism models[2] = {forcing_balsara_kim_mechanism_set_v,
                                    forcing_balsara_kim_mechanism_set_const_v};
  int failed = 0;

  for (int i = 0; i < 2; ++i) {
    for (int j = -1; j <= 1; j += 2) {

      terms.injection_model = models[i];

      struct xpart xp;
      bzero(&xp, sizeof(struct xpart));
      struct part p;
      bzero(&p, sizeof(struct part));
      p.x[0] = box_wrap(x_SN + 0.1 * j, 0., s.dim[0]);
      p.x[1] = y_SN;
      p.x[2] = z_SN;
      p.rho = 1.f;
      p.h = 0.1f;
      hydro_set_mass(&p, 1.f);

      forcing_hydro_terms_apply(0., &terms, &s, &phys_const, &p, &xp);

      message("model=%d x-x_SN=%f: v=[%f %f %f]", models[i], 0.1 * j,
              xp.v_full[0], xp.v_full[1], xp.v_full[2]);
      if (xp.v_full[0] * j <= 0.f) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Balsara-Kim forcing, nothing to test.\n");
  return 77;
}

#endif
