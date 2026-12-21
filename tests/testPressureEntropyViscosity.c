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
 * @file testPressureEntropyViscosity.c
 *
 * @brief Checks that the energy dissipated by the viscosity of the
 * pressure-entropy scheme is converted to heat at all redshifts.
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
 * @brief Compute the work of the forces and the heating of two particles.
 *
 * @param a The scale-factor.
 * @param balsara The Balsara switch, 0 to switch the viscosity off.
 * @param work (return) Change of kinetic energy.
 * @param heat (return) Change of thermal energy because of the viscosity.
 */
static void get_energies(const float a, const float balsara, float *work,
                         float *heat) {

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = a;
  cosmo.a_inv = 1. / a;
  cosmo.a2_inv = 1. / (a * a);

  struct part pi, pj;
  bzero(&pi, sizeof(struct part));
  pi.h = 1.f;
  pi.mass = 1.f;
  pi.rho = 1.f;
  pi.rho_bar = 1.f;
  pi.entropy = 1.f;
  pi.entropy_one_over_gamma = 1.f;
  pi.force.P_over_rho2 = 1.f;
  pi.force.soundspeed = 1.f;
  pi.force.balsara = balsara;
  pj = pi;
  pj.x[0] = 1.;
  pi.v[0] = 1.f;

  const float dx[3] = {-1.f, 0.f, 0.f};
  runner_iact_force(1.f, dx, pi.h, pj.h, &pi, &pj, a, /*H=*/0.f);

  *work = pi.mass * pi.v[0] * pi.a_hydro[0] + pj.mass * pj.v[0] * pj.a_hydro[0];

  hydro_end_force(&pi, &cosmo);
  hydro_end_force(&pj, &cosmo);
  *heat =
      pi.mass * gas_internal_energy_from_entropy(pi.rho_bar, pi.entropy_dt) +
      pj.mass * gas_internal_energy_from_entropy(pj.rho_bar, pj.entropy_dt);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* With gamma = 5/3, the time-steps used to integrate the velocities and
   * energies are the same (dt / a^2), we can compare the terms directly. */
  int failed = 0;
  for (int i = 1; i <= 100; i *= 10) {
    const float a = 1.f / i;
    float work, work_no_visc, heat, heat_no_visc;
    get_energies(a, 1.f, &work, &heat);
    get_energies(a, 0.f, &work_no_visc, &heat_no_visc);

    const float lost = work_no_visc - work;
    message("a=%f: kinetic energy lost=%f heating=%f", a, lost, heat);
    if (fabsf(heat - lost) > 1e-3f * lost || heat_no_visc != 0.f) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the pressure-entropy scheme, nothing to test.\n");
  return 77;
}

#endif
