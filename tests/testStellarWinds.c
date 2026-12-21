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
 * @file testStellarWinds.c
 *
 * @brief Checks that the stellar winds of the GEAR model conserve the momentum
 * and the energy for a moving star.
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

#if defined(FEEDBACK_GEAR)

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
  struct feedback_props *fb_props =
      (struct feedback_props *)calloc(1, sizeof(struct feedback_props));
  if (fb_props == NULL) error("Failed to allocate the feedback properties");
  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.cosmology = &cosmo;
  e.pressure_floor_props = &pressure_floor;

  /* Winds from a star at rest, and then the same in a moving frame */
  const float v_frame[2][3] = {{0.f, 0.f, 0.f}, {3.f, -2.f, 1.f}};
  const double m_ej = 0.1, E_ej = 0.5, m_gas = 1., u_gas = 100.;
  int failed = 0;
  for (int i = 0; i < 2; ++i) {

    struct spart si;
    bzero(&si, sizeof(struct spart));
    struct part pj;
    bzero(&pj, sizeof(struct part));
    struct xpart xpj;
    bzero(&xpj, sizeof(struct xpart));
    for (int k = 0; k < 3; ++k) {
      si.v[k] = v_frame[i][k];
      pj.v[k] = xpj.v_full[k] = v_frame[i][k];
    }
    hydro_set_mass(&pj, m_gas);
    pj.rho = 1.f;
    pj.h = 1.f;
    hydro_set_physical_internal_energy(&pj, &xpj, &cosmo, u_gas);

    /* This particle gets everything */
    const float dx[3] = {-0.5f, 0.f, 0.f};
    const float r2 = 0.25f;
    float wi;
    kernel_eval(0.5f, &wi);
    si.feedback_data.enrichment_weight = m_gas * wi;
    si.feedback_data.winds.mass_ejected = m_ej;
    si.feedback_data.winds.energy_ejected = E_ej;

    runner_iact_nonsym_feedback_apply(r2, dx, 1.f, 1.f, &si, &pj, &xpj, &cosmo,
                                      &hydro_props, fb_props, 0);
    feedback_update_part(&pj, &xpj, &e);

    /* The ejecta moves along +x in the frame of the star */
    const double p_ej = sqrt(2. * m_ej * E_ej);
    const double m_new = hydro_get_mass(&pj);
    double v2_new = 0., v2 = 0.;
    for (int k = 0; k < 3; ++k) {
      const double expected =
          (m_gas + m_ej) * v_frame[i][k] + (k == 0 ? p_ej : 0.);
      const double momentum = m_new * xpj.v_full[k];
      message("frame %d: momentum along %d=%f expected=%f", i, k, momentum,
              expected);
      if (fabs(momentum - expected) > 1e-4) failed = 1;
      v2_new += xpj.v_full[k] * xpj.v_full[k];
      v2 += v_frame[i][k] * v_frame[i][k];
    }

    const double energy =
        m_new *
        (hydro_get_physical_internal_energy(&pj, &xpj, &cosmo) + 0.5 * v2_new);
    const double expected =
        m_gas * u_gas + 0.5 * (m_gas + m_ej) * v2 + E_ej + p_ej * v_frame[i][0];
    message("frame %d: energy=%f expected=%f", i, energy, expected);
    if (fabs(energy - expected) > 1e-3) failed = 1;
  }

  free(fb_props);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the GEAR feedback, nothing to test.\n");
  return 77;
}

#endif
