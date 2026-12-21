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
 * @file testBasicSinkMerger.c
 *
 * @brief Checks the merger criterion of the Basic sinks in an expanding
 * universe.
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

#if defined(SINK_BASIC)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.H = 10.;
  struct gravity_props grav_props;
  bzero(&grav_props, sizeof(struct gravity_props));
  grav_props.G_Newton = 1.f;
  grav_props.epsilon_baryon_cur = 0.01f;
  struct sink_props sink_props;
  bzero(&sink_props, sizeof(struct sink_props));

  int failed = 0;
  for (int i = 0; i < 2; ++i) {

    struct gpart gp;
    bzero(&gp, sizeof(struct gpart));
    struct sink si, sj;
    bzero(&si, sizeof(struct sink));
    bzero(&sj, sizeof(struct sink));
    si.id = 2;
    sj.id = 1;
    si.mass = 2.f;
    sj.mass = 1.f;
    si.gpart = &gp;
    sj.gpart = &gp;
    sj.x[0] = 1.;

    /* No relative velocity, in physical or in comoving coordinates */
    if (i == 0) sj.v[0] = -cosmo.H * sj.x[0];

    const float dx[3] = {-1.f, 0.f, 0.f};
    runner_iact_nonsym_sinks_sink_swallow(1.f, dx, 1.f, 1.f, &si, &sj, 1,
                                          &cosmo, &grav_props, &sink_props, 0,
                                          0., 0.);

    /* Only the first pair is bound */
    const int merger = sj.merger_data.swallow_id == si.id;
    message("%s: merger=%d expected=%d",
            i == 0 ? "At rest in physical coordinates" : "Hubble flow", merger,
            i == 0);
    if (merger != (i == 0)) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the Basic sinks, nothing to test.\n");
  return 77;
}

#endif
