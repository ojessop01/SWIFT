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
 * @file testSubgridBondi.c
 *
 * @brief Checks that the subgrid Bondi model only changes the density of the
 * gas on the equation of state.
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

#if defined(BLACK_HOLES_EAGLE) && defined(COOLING_PS2020)

/**
 * @brief Allocate a table and fill it with a constant.
 */
static float *make_table(const size_t size, const float value) {
  float *table = NULL;
  if (posix_memalign((void **)&table, SWIFT_STRUCT_ALIGNMENT,
                     size * sizeof(float)) != 0)
    error("Failed to allocate a table");
  for (size_t i = 0; i < size; ++i) table[i] = value;
  return table;
}

/**
 * @brief Allocate a table with a constant spacing.
 */
static float *make_axis(const int size, const float min, const float delta) {
  float *table = make_table(size, 0.f);
  for (int i = 0; i < size; ++i) table[i] = min + i * delta;
  return table;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Everything in cgs units */
  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_newton_G = 6.674e-8;
  phys_const.const_speed_light_c = 2.998e10;
  phys_const.const_proton_mass = 1.6726e-24;
  phys_const.const_thomson_cross_section = 6.652e-25;
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);

  const int N_z = colibre_cooling_N_redshifts;
  const int N_Z = colibre_cooling_N_metallicity;
  const int N_n = colibre_cooling_N_density;
  const int N_u = colibre_cooling_N_internalenergy;
  struct cooling_function_data *cooling =
      (struct cooling_function_data *)calloc(
          1, sizeof(struct cooling_function_data));
  if (cooling == NULL) error("Failed to allocate the cooling data");
  cooling->Redshifts = make_axis(N_z, 0.f, 0.2f);
  cooling->Metallicity = make_axis(N_Z, -4.f, 0.5f);
  cooling->nH = make_axis(N_n, -8.f, 0.2f);
  cooling->Therm = make_axis(N_u, 9.f, 0.05f);
  cooling->Temp = make_axis(colibre_cooling_N_temperature, 1.f, 0.1f);
  cooling->dlogT_EOS = 0.3f;
  cooling->internal_energy_to_cgs = 1.;
  cooling->pressure_to_cgs = 1.;
  cooling->number_density_to_cgs = 1.;
  cooling->density_to_cgs = 1.;
  cooling->density_from_cgs = 1.;
  cooling->proton_mass_cgs = phys_const.const_proton_mass;
  cooling->log10_kB_cgs = log10(1.3807e-16);

  /* Equilibrium temperature of 100 K at all densities */
  const size_t size_eq = (size_t)N_z * N_Z * N_n;
  cooling->table.T_from_U = make_table(size_eq * N_u, 4.f);
  cooling->table.logTeq = make_table(size_eq, 2.f);
  cooling->table.logPeq = make_table(size_eq, 0.f);
  for (size_t i = 0; i < size_eq; ++i)
    cooling->table.logPeq[i] = cooling->nH[i % N_n] + 2.f - 15.86f;

  /* Heating dominates for the coldest gas and cooling for all the other
   * temperatures. We only need the first two redshifts. */
  const size_t size_n = (size_t)N_Z * N_n;
  const size_t size_u = 2 * size_n * N_u;
  cooling->table.Uelectron_fraction =
      make_table(size_u * colibre_cooling_N_electrontypes, 0.f);
  cooling->table.Ucooling =
      make_table(size_u * colibre_cooling_N_cooltypes, 0.f);
  cooling->table.Uheating =
      make_table(size_u * colibre_cooling_N_heattypes, -5.f);
  for (size_t i = 0; i < size_u * colibre_cooling_N_heattypes; ++i) {
    const size_t u_index = (i / (size_n * colibre_cooling_N_heattypes)) % N_u;
    if (u_index < 2) cooling->table.Uheating[i] = 5.f;
  }

  /* Equation of state with u = 10^12 erg / g (about 10^4 K) */
  const float rho = 1e-24f, u_EOS = 1e12f;
  struct entropy_floor_properties floor_props;
  bzero(&floor_props, sizeof(struct entropy_floor_properties));
  floor_props.Jeans_density_threshold = 0.1f * rho;
  floor_props.Jeans_density_threshold_inv = 10.f / rho;
  floor_props.Jeans_gamma_effective = 1.f;
  floor_props.Jeans_pressure_norm =
      0.1f * gas_pressure_from_internal_energy(rho, u_EOS);
  floor_props.Cool_density_threshold = FLT_MAX;

  struct black_holes_props props;
  bzero(&props, sizeof(struct black_holes_props));
  props.use_subgrid_bondi = 1;
  props.f_Edd = 1.f;
  props.epsilon_r = 0.1f;
  props.epsilon_f = 0.1f;
  props.num_ngbs_to_heat = 1.f;

  /* Gas on the equation of state and hot gas */
  const float u[2] = {u_EOS, 1000.f * u_EOS};
  int failed = 0;
  for (int i = 0; i < 2; ++i) {

    struct gpart gp;
    bzero(&gp, sizeof(struct gpart));
    struct bpart bp;
    bzero(&bp, sizeof(struct bpart));
    bp.gpart = &gp;
    bp.h = 1.f;
    bp.mass = 1e30f;
    bp.subgrid_mass = 1e30f;
    bp.rho_gas = rho;
    bp.internal_energy_gas = u[i];
    bp.sound_speed_gas = gas_soundspeed_from_internal_energy(rho, u[i]);
    bp.num_ngbs = 1;
    bp.ngb_mass = 1e30f;

    black_holes_prepare_feedback(&bp, &props, &phys_const, &cosmo, cooling,
                                 &floor_props, 0., 0, 1., 0);

    message("%s gas: subgrid density / density=%f", i == 0 ? "EOS" : "Hot",
            bp.rho_subgrid_gas / rho);
    if (i == 0 && bp.rho_subgrid_gas < 2.f * rho) failed = 1;
    if (i == 1 && bp.rho_subgrid_gas != rho) failed = 1;
  }

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the EAGLE black holes with PS2020, nothing to test.\n");
  return 77;
}

#endif
