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
 * @file testDisplacementTimestep.c
 *
 * @brief Checks the time-step computed from the RMS displacement of the
 * particles when only one of the baryonic species is moving.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/* Number of particles of the moving species and of the dark matter */
#define N_PARTS 8
#define N_DM 64

/* Mass and squared velocity of the particles. The time-step is set by the
 * baryons for the slow dark matter and by the dark matter for the fast one. */
#define MASS 2.f
#define VEL2_BARYONS 9.f
#define VEL2_DM_SLOW 0.25f
#define VEL2_DM_FAST 100.f

/* Values used for the cosmology */
#define OMEGA_B 0.05
#define OMEGA_CDM 0.25
#define HUBBLE_0 0.1
#define SCALE_FACTOR 0.5

/**
 * @brief Compare the time-step to the expected value.
 *
 * @param e The #engine.
 * @param name The name of the moving species.
 * @param vel2_dm The squared velocity of the dark matter particles.
 *
 * @return 1 if the values match, 0 otherwise.
 */
static int check(struct engine *e, const char *name, const float vel2_dm) {

  bzero(e->mesh, sizeof(struct pm_mesh));
  e->total_nr_gparts = N_PARTS + N_DM;
  e->s->sum_gpart_vel_norm = N_DM * vel2_dm;
  engine_recompute_displacement_constraint(e);

  /* The time-step is the smallest of the ones of the two species */
  const double rho_crit0 = 3. * HUBBLE_0 * HUBBLE_0 / (8. * M_PI);
  const double a2 = SCALE_FACTOR * SCALE_FACTOR;
  const double dt_b =
      a2 * cbrt(MASS / (OMEGA_B * rho_crit0)) / sqrt(VEL2_BARYONS);
  const double dt_dm =
      a2 * cbrt(MASS / (OMEGA_CDM * rho_crit0)) / sqrt(vel2_dm);
  const double dt = min(dt_b, dt_dm);

  message("%-12s vel2_dm=%e dt=%e expected=%e", name, vel2_dm,
          e->dt_max_RMS_displacement, dt);
  return fabs(e->dt_max_RMS_displacement - dt) < 1e-5 * dt;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build the infrastructure */
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.Omega_b = OMEGA_B;
  cosmo.Omega_cdm = OMEGA_CDM;
  cosmo.H0 = HUBBLE_0;
  cosmo.a = SCALE_FACTOR;

  struct phys_const prog_const;
  bzero(&prog_const, sizeof(struct phys_const));
  prog_const.const_newton_G = 1.;

  struct pm_mesh mesh;

  struct space s;
  bzero(&s, sizeof(struct space));

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.policy = engine_policy_cosmology;
  e.s = &s;
  e.mesh = &mesh;
  e.cosmology = &cosmo;
  e.physical_constants = &prog_const;
  e.max_RMS_displacement_factor = 1.f;
  e.dt_max = 1.;
  e.time_base = 1. / max_nr_timesteps;
  e.time_base_inv = max_nr_timesteps;

  int failed = 0;
  const char *names[4] = {"gas", "sinks", "stars", "black holes"};
  for (int i = 0; i < 4; i++) {

    /* The dark matter is always present */
    s.min_part_mass = FLT_MAX;
    s.min_gpart_mass = MASS;
    s.min_sink_mass = FLT_MAX;
    s.min_spart_mass = FLT_MAX;
    s.min_bpart_mass = FLT_MAX;

    /* Add one species of baryons */
    float *min_mass[4] = {&s.min_part_mass, &s.min_sink_mass, &s.min_spart_mass,
                          &s.min_bpart_mass};
    float *vel_norm[4] = {&s.sum_part_vel_norm, &s.sum_sink_vel_norm,
                          &s.sum_spart_vel_norm, &s.sum_bpart_vel_norm};
    long long *count[4] = {&e.total_nr_parts, &e.total_nr_sinks,
                           &e.total_nr_sparts, &e.total_nr_bparts};
    for (int j = 0; j < 4; j++) {
      *vel_norm[j] = (i == j) ? N_PARTS * VEL2_BARYONS : 0.f;
      *count[j] = (i == j) ? N_PARTS : 0;
    }
    *min_mass[i] = MASS;

    if (!check(&e, names[i], VEL2_DM_SLOW)) failed = 1;
    if (!check(&e, names[i], VEL2_DM_FAST)) failed = 1;
  }

  return failed;
}
