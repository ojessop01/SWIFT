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
 * @file testKineticFeedback.c
 *
 * @brief Checks that all the energy of the kicks that can not be done is used
 * to heat the gas in the EAGLE kinetic feedback.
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
#include "feedback_iact.h"

#if defined(FEEDBACK_EAGLE_KINETIC)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));

  struct feedback_props *fb_props =
      (struct feedback_props *)calloc(1, sizeof(struct feedback_props));
  struct spart *si = (struct spart *)calloc(1, sizeof(struct spart));
  if (fb_props == NULL || si == NULL) error("Failed to allocate memory.");

  /* One gas particle found by the original rays of all the events. None of
   * the kicks is allowed. */
  const double energy = 10.;
  int failed = 0;
  for (int num_events = 1; num_events <= eagle_SNII_feedback_num_of_rays;
       num_events *= 2) {

    struct xpart xpj;
    bzero(&xpj, sizeof(struct xpart));
    struct part pj;
    bzero(&pj, sizeof(struct part));
    pj.id = 1;
    pj.h = 1.f;
    pj.rho = 1.f;
    hydro_set_mass(&pj, 1.f);

    si->feedback_data.to_distribute.SNII_E_kinetic = energy;
    si->feedback_data.to_distribute.SNII_num_of_kinetic_energy_inj = num_events;
    for (int i = 0; i < num_events; ++i) {
      si->feedback_data.SNII_rays_true[i].id_min_length = pj.id;
      si->feedback_data.SNII_rays_mirr[i].id_min_length = pj.id + 1;
      si->feedback_data.SNII_rays_ext_true[i].status =
          ray_feedback_kick_non_allowed;
      si->feedback_data.SNII_rays_ext_mirr[i].status =
          ray_feedback_kick_non_allowed;
    }

    const float dx[3] = {0.1f, 0.f, 0.f};
    runner_iact_nonsym_feedback_apply(0.01f, dx, 1.f, 1.f, si, &pj, &xpj,
                                      &cosmo, &hydro_props, fb_props, 0);

    /* The other half goes to the particles found by the mirror rays */
    const double u = hydro_get_physical_internal_energy(&pj, &xpj, &cosmo);
    message("%d events: energy received=%f expected=%f", num_events, u,
            0.5 * energy);
    if (fabs(u - 0.5 * energy) > 1e-4 * energy) failed = 1;
  }

  free(si);
  free(fb_props);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the EAGLE kinetic feedback, nothing to test.\n");
  return 77;
}

#endif
