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
 * @file testSinkMaximalDensity.c
 *
 * @brief Checks that the gas above the maximal density forms a sink in the GEAR
 * model.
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

#if defined(SINK_GEAR) && defined(COOLING_GRACKLE_MODE) && \
    COOLING_GRACKLE_MODE == 0

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct sink_props sink_props;
  bzero(&sink_props, sizeof(struct sink_props));
  sink_props.use_fixed_r_cut = 1;
  sink_props.age_threshold_unlimited = FLT_MAX;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.dim[0] = s.dim[1] = s.dim[2] = 1.;
  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.s = &s;
  s.e = &e;

  struct xpart xpi;
  bzero(&xpi, sizeof(struct xpart));
  struct part pi;
  bzero(&pi, sizeof(struct part));
  hydro_set_mass(&pi, 1.f);
  pi.rho = 1.f;
  pi.u = 1.f;
  pi.h = 0.1f;
  pi.sink_data.can_form_sink = 1;

  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_proton_mass = 1.;
  phys_const.const_boltzmann_k = 1.;
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.mu_neutral = 1.f;
  hydro_props.mu_ionised = 1.f;
  hydro_props.hydrogen_ionization_temperature = 1.f;

  /* Hot gas, well above the maximal density */
  sink_props.density_threshold = 0.01f;
  sink_props.maximal_density_threshold = 0.1f;
  sink_props.temperature_threshold = 1e-5f;
  pi.sink_data.N_neighbours = 1;

  int failed = 0;
  for (int criterion = 0; criterion < 2; ++criterion) {
    for (int overlap = 0; overlap < 2; ++overlap) {
      sink_props.sink_formation_overlapping_sink_criterion = criterion;
      pi.sink_data.is_overlapping_sink = overlap;
      const int is_forming =
          sink_is_forming(&pi, &xpi, &sink_props, &phys_const, &cosmo,
                          &hydro_props, NULL, NULL, NULL);
      const int expected = !(criterion && overlap);
      message("criterion=%d overlap=%d: sink=%d expected=%d", criterion,
              overlap, is_forming, expected);
      if (is_forming != expected) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the GEAR sinks, nothing to test.\n");
  return 77;
}

#endif
