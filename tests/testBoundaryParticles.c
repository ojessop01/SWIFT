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
 * @file testBoundaryParticles.c
 *
 * @brief Checks that the boundary particles do not move.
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

#if defined(FORCING_BOUNDARY_PARTICLES) || defined(FORCING_IDEALIZED_AGN_JET)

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

  struct forcing_terms terms;
  bzero(&terms, sizeof(struct forcing_terms));
  terms.boundary_particle_max_id = 1;
  terms.enable_fixed_position = 1;
#ifdef FORCING_IDEALIZED_AGN_JET
  terms.jet_velocity = 1.f;
#endif

  /* A boundary particle and a normal one */
  int failed = 0;
  for (int i = 1; i <= 2; ++i) {

    struct xpart xp;
    bzero(&xp, sizeof(struct xpart));
    struct part p;
    bzero(&p, sizeof(struct part));
    p.id = i;
    p.h = 1.f;
    p.rho = 1.f;
    hydro_set_mass(&p, 1.f);
    p.a_hydro[0] = 1.f;
    xp.v_full[0] = 1.f;

    forcing_hydro_terms_apply(0., &terms, &s, &phys_const, &p, &xp);

    const float expected = i == 1 ? 0.f : 1.f;
    message("id=%d: a=%f v=%f expected=%f", i, p.a_hydro[0], xp.v_full[0],
            expected);
    if (p.a_hydro[0] != expected || xp.v_full[0] != expected) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using boundary particles, nothing to test.\n");
  return 77;
}

#endif
