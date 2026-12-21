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
 * @file testSinkCutOffRadius.c
 *
 * @brief Checks the radius used by the sink formation criteria of the GEAR
 * model when it depends on the smoothing length.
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

#if defined(SINK_GEAR)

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

  struct xpart xpi, xpj;
  bzero(&xpi, sizeof(struct xpart));
  bzero(&xpj, sizeof(struct xpart));
  struct part pi;
  bzero(&pi, sizeof(struct part));
  hydro_set_mass(&pi, 1.f);
  pi.rho = 1.f;
  pi.u = 1.f;
  pi.h = 0.1f;
  pi.sink_data.can_form_sink = 1;
  struct part pj = pi;

  /* The fixed radius is not read from the parameter file in this case */
  sink_props.use_fixed_r_cut = 0;

  /* One neighbour within the kernel and one outside of it */
  pj.x[0] = 0.9 * pi.h * kernel_gamma;
  sink_prepare_part_sink_formation_gas_criteria(&e, &pi, &xpi, &pj, &xpj,
                                                &cosmo, &sink_props);
  pj.x[0] = 1.1 * pi.h * kernel_gamma;
  sink_prepare_part_sink_formation_gas_criteria(&e, &pi, &xpi, &pj, &xpj,
                                                &cosmo, &sink_props);

  /* Same for a sink of the same size */
  struct sink sj;
  bzero(&sj, sizeof(struct sink));
  sj.x[0] = 1.9 * pi.h * kernel_gamma;
  sj.h = pi.h;
  sink_prepare_part_sink_formation_sink_criteria(&e, &pi, &xpi, &sj, 0, &cosmo,
                                                 &sink_props, 0.);

  message("Number of gas neighbours=%d, overlapping a sink=%d",
          pi.sink_data.N_neighbours, pi.sink_data.is_overlapping_sink);
  return pi.sink_data.N_neighbours != 1 ||
         pi.sink_data.is_overlapping_sink != 1;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the GEAR sinks, nothing to test.\n");
  return 77;
}

#endif
