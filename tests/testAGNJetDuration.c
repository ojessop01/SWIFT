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
 * @file testAGNJetDuration.c
 *
 * @brief Checks that the idealized AGN jet stops after the time given in the
 * parameter file.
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

#if defined(FORCING_IDEALIZED_AGN_JET)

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

  /* Launch 10 particles per unit time during 2 units of time */
  const int num_parts = 100;
  struct forcing_terms terms;
  bzero(&terms, sizeof(struct forcing_terms));
  terms.boundary_particle_max_id = num_parts;
  terms.enable_fixed_position = 1;
  terms.jet_velocity = 1.f;
  terms.jet_power = 5.f;
  terms.jet_duration = 2.f;

  int failed = 0;
  for (int time = 1; time <= 5; ++time) {

    int num_launched = 0;
    for (int i = 1; i <= num_parts; ++i) {

      struct xpart xp;
      bzero(&xp, sizeof(struct xpart));
      struct part p;
      bzero(&p, sizeof(struct part));
      p.id = i;
      p.h = 1.f;
      p.rho = 1.f;
      hydro_set_mass(&p, 1.f);

      forcing_hydro_terms_apply(time, &terms, &s, &phys_const, &p, &xp);
      if (p.id != i) ++num_launched;
    }

    const int expected = time < 2 ? 10 : 20;
    message("time=%d: launched=%d expected=%d", time, num_launched, expected);
    if (num_launched != expected) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the idealized AGN jet, nothing to test.\n");
  return 77;
}

#endif
