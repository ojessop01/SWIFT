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
 * @file testThermochemistry.c
 *
 * @brief Checks that the result of the thermochemistry of SPHM1RT does not
 * depend on the time-step.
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

#if defined(RT_SPHM1RT)

/* The function to test */
void rt_do_thermochemistry(struct part *restrict p, struct xpart *restrict xp,
                           struct rt_props *rt_props,
                           const struct cosmology *restrict cosmo,
                           const struct hydro_props *hydro_props,
                           const struct phys_const *restrict phys_const,
                           const struct unit_system *restrict us,
                           const double dt);

/**
 * @brief Compute the internal energy of ionised gas after some time.
 *
 * @param time The time in s.
 * @param num_steps The number of steps to use.
 */
static double get_energy(const double time, const int num_steps) {

  struct unit_system us;
  units_init_cgs(&us);
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_proton_mass = 1.6726e-24;
  phys_const.const_boltzmann_k = 1.3807e-16;
  struct hydro_props hydro_props;
  bzero(&hydro_props, sizeof(struct hydro_props));
  hydro_props.minimal_temperature = 10.f;

  /* Always use the implicit solver */
  struct rt_props rt_props;
  bzero(&rt_props, sizeof(struct rt_props));
  rt_props.coolingon = 1;
  rt_props.onthespot = 1;
  rt_props.explicitRelTolerance = 0.;
  rt_props.relativeTolerance = 1e-6;
  rt_props.absoluteTolerance = 1e-10;
  for (int i = 0; i < 3; ++i) rt_props.ionizing_photon_energy_cgs[i] = 3e-11;

  struct xpart xp;
  bzero(&xp, sizeof(struct xpart));
  struct part p;
  bzero(&p, sizeof(struct part));
  hydro_set_mass(&p, 1.f);
  p.h = 1.f;
  p.rho = 1.6726e-24f;
  hydro_set_physical_internal_energy(&p, &xp, &cosmo, 5e12f);
  p.rt_data.params.cred_phys = 3e8f;
  p.rt_data.tchem.metal_mass_fraction[rt_chemistry_element_H] = 1.f;
  p.rt_data.tchem.abundances[rt_sp_elec] = 1.f;
  p.rt_data.tchem.abundances[rt_sp_HII] = 1.f;

  for (int i = 0; i < num_steps; ++i)
    rt_do_thermochemistry(&p, &xp, &rt_props, &cosmo, &hydro_props, &phys_const,
                          &us, time / num_steps);

  return hydro_get_physical_internal_energy(&p, &xp, &cosmo);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  for (double time = 1e11; time < 2e13; time *= 10.) {
    const double u = get_energy(time, 1);
    const double expected = get_energy(time, 1000);
    message("t=%e s: u=%e in one step, %e in 1000 steps", time, u, expected);
    if (fabs(u - expected) > 0.02 * expected) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the SPHM1RT scheme, nothing to test.\n");
  return 77;
}

#endif
