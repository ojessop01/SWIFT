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
 * @file testPhotonGroups.c
 *
 * @brief Checks that the thermochemistry of SPHM1RT does not change the energy
 * of the photon groups it does not use.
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

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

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

  struct rt_props rt_props;
  bzero(&rt_props, sizeof(struct rt_props));
  rt_props.coolingon = 1;
  rt_props.onthespot = 1;
  rt_props.relativeTolerance = 1e-6;
  rt_props.absoluteTolerance = 1e-10;
  for (int i = 0; i < 3; ++i) rt_props.ionizing_photon_energy_cgs[i] = 3e-11;

  /* Try the explicit and the implicit solvers */
  int failed = 0;
  for (int implicit = 0; implicit < 2; ++implicit) {
    rt_props.explicitRelTolerance = implicit ? 0. : 0.1;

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

    /* Only use the groups that do not ionise the gas */
    for (int g = 0; g < RT_NGROUPS; ++g)
      p.rt_data.conserved[g].urad = (g == 0 || g > 3) ? 1e10f : 0.f;

    rt_do_thermochemistry(&p, &xp, &rt_props, &cosmo, &hydro_props, &phys_const,
                          &us, 1e8);

    for (int g = 0; g < RT_NGROUPS; ++g) {
      if (g > 0 && g <= 3) continue;
      const float urad = p.rt_data.conserved[g].urad;
      message("%s solver, group %d: urad=%e expected=%e",
              implicit ? "Implicit" : "Explicit", g, urad, 1e10);
      if (urad != 1e10f) failed = 1;
    }
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the SPHM1RT scheme, nothing to test.\n");
  return 77;
}

#endif
