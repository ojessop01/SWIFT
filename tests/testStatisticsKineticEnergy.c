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
 * @file testStatisticsKineticEnergy.c
 *
 * @brief Checks the kinetic energy and momentum of all the particle types in
 * the global statistics of a cosmological run.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "statistics.h"
#include "swift.h"

/* Properties of the particle */
#define MASS 3.f
#define VEL 2.f

/* Current scale-factor */
#define SCALE_FACTOR 0.25

/**
 * @brief Collect the statistics of a space containing a single particle.
 *
 * The velocities of the particles are stored as v = a^2 dx/dt. The momentum and
 * the energy are computed using the peculiar velocity, a dx/dt.
 *
 * @return 1 if the values are the expected ones, 0 otherwise.
 */
static int check(const struct space *s, const char *type) {

  struct statistics stats;
  stats_init(&stats);
  stats_collect(s, &stats);

  const double v_pec = VEL / SCALE_FACTOR;
  const double mom = MASS * v_pec;
  const double E_kin = 0.5 * MASS * v_pec * v_pec;
  message("%-12s p=%e expected=%e E_kin=%e expected=%e", type, stats.mom[0],
          mom, stats.E_kin, E_kin);

  return fabs(stats.mom[0] - mom) < 1e-5 * mom &&
         fabs(stats.E_kin - E_kin) < 1e-5 * E_kin;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build the infrastructure */
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.a = SCALE_FACTOR;
  cosmo.a_inv = 1. / SCALE_FACTOR;

  struct phys_const prog_const;
  bzero(&prog_const, sizeof(struct phys_const));

  struct engine e;
  bzero(&e, sizeof(struct engine));
  threadpool_init(&e.threadpool, /*num_threads=*/1);
  e.cosmology = &cosmo;
  e.physical_constants = &prog_const;
  e.ti_current = 8;
  e.time_base = 1e-3;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  e.s = &s;
  for (int k = 0; k < 3; k++) s.dim[k] = 1.;

  /* One particle of each type */
  if (posix_memalign((void **)&s.parts, part_align, sizeof(struct part)) != 0 ||
      posix_memalign((void **)&s.xparts, xpart_align, sizeof(struct xpart)) !=
          0 ||
      posix_memalign((void **)&s.gparts, gpart_align, sizeof(struct gpart)) !=
          0 ||
      posix_memalign((void **)&s.sparts, spart_align, sizeof(struct spart)) !=
          0 ||
      posix_memalign((void **)&s.bparts, bpart_align, sizeof(struct bpart)) !=
          0 ||
      posix_memalign((void **)&s.sinks, sink_align, sizeof(struct sink)) != 0)
    error("Couldn't allocate the particles");
  bzero(s.parts, sizeof(struct part));
  bzero(s.xparts, sizeof(struct xpart));
  bzero(s.gparts, sizeof(struct gpart));
  bzero(s.sparts, sizeof(struct spart));
  bzero(s.bparts, sizeof(struct bpart));
  bzero(s.sinks, sizeof(struct sink));

  hydro_set_mass(s.parts, MASS);
  s.xparts->v_full[0] = VEL;
  s.parts->time_bin = 1;
  s.gparts->mass = MASS;
  s.gparts->v_full[0] = VEL;
  s.gparts->type = swift_type_dark_matter;
  s.gparts->time_bin = 1;
  s.sparts->gpart = s.gparts;
  s.sparts->mass = MASS;
  s.sparts->v[0] = VEL;
  s.sparts->time_bin = 1;
  s.bparts->gpart = s.gparts;
  s.bparts->mass = MASS;
  s.bparts->v[0] = VEL;
  s.bparts->time_bin = 1;
  s.sinks->gpart = s.gparts;
  s.sinks->mass = MASS;
  s.sinks->v[0] = VEL;
  s.sinks->time_bin = 1;

  /* Present the types one at a time */
  int failed = 0;
  s.nr_parts = 1;
  if (!check(&s, "gas")) failed = 1;
  s.nr_parts = 0;
  s.nr_gparts = 1;
  if (!check(&s, "dark matter")) failed = 1;
  s.nr_gparts = 0;
  s.nr_sparts = 1;
  if (!check(&s, "stars")) failed = 1;
  s.nr_sparts = 0;
  s.nr_bparts = 1;
  if (!check(&s, "black holes")) failed = 1;
  s.nr_bparts = 0;
  s.nr_sinks = 1;
  if (!check(&s, "sinks")) failed = 1;

  free(s.parts);
  free(s.xparts);
  free(s.gparts);
  free(s.sparts);
  free(s.bparts);
  free(s.sinks);
  threadpool_clean(&e.threadpool);

  return failed;
}
