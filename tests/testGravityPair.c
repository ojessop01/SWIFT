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
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "gravity_iact.h"
#include "multipole.h"
#include "multipole_accept.h"
#include "runner_doiact_grav.h"
#include "swift.h"

/* Number of particles sourcing the gravity field */
#define num_sources 16

/* Maximal number of particles receiving forces */
#define max_sinks 1000

/* Maximal relative error on the forces and potential */
#define rel_tol 5e-6

/* Same for the softened multipoles. The high-order derivatives of the softened
 * potential suffer from cancellations just within the softening length. */
#define rel_tol_softened 5e-5

/* Time of the calculation */
#define ti_test 8

/**
 * @brief Boundary conditions and type of potential to test.
 */
enum test_mode {
  test_mode_non_periodic, /*!< Newtonian forces, no box wrapping */
  test_mode_periodic,     /*!< Newtonian forces with box wrapping */
  test_mode_truncated,    /*!< Truncated forces with box wrapping */
  test_mode_small_box,    /*!< Same but with cells half a box apart */
  test_mode_count
};

/**
 * @brief Prepares a cell for a gravity calculation.
 *
 * @param c The #cell.
 * @param loc_x The position of the cell along the x-axis.
 * @param count The number of particles in the cell.
 */
static void init_cell(struct cell *c, const double loc_x, const int count) {

  bzero(c, sizeof(struct cell));
  c->nodeID = 0;
  c->width[0] = 1.;
  c->width[1] = 1.;
  c->width[2] = 1.;
  c->loc[0] = loc_x;
  c->grav.count = count;
  c->grav.ti_old_part = ti_test;
  c->grav.ti_old_multipole = ti_test;
  c->grav.ti_end_min = ti_test;

  if (posix_memalign((void **)&c->grav.multipole, SWIFT_CACHE_ALIGNMENT,
                     sizeof(struct gravity_tensors)) != 0)
    error("Error allocating the multipole");
  bzero(c->grav.multipole, sizeof(struct gravity_tensors));

  if (posix_memalign((void **)&c->grav.parts, gpart_align,
                     count * sizeof(struct gpart)) != 0)
    error("Error allocating the gparts");
  bzero(c->grav.parts, count * sizeof(struct gpart));
}

/**
 * @brief Prepares a particle for a gravity calculation.
 *
 * @param gp The #gpart.
 * @param id The ID of the particle.
 * @param mass The mass of the particle.
 * @param epsilon The softening length of the particle.
 */
static void init_gpart(struct gpart *gp, const long long id, const float mass,
                       const float epsilon) {

  gp->mass = mass;
  gp->time_bin = 1;
  gp->type = swift_type_dark_matter;
  gp->id_or_neg_offset = id;
#ifdef MULTI_SOFTENING_GRAVITY
  gp->epsilon = epsilon;
#endif
#ifdef SWIFT_DEBUG_CHECKS
  gp->ti_drift = ti_test;
  gp->initialised = 1;
#endif
}

/**
 * @brief Compare the forces computed by runner_dopair_grav_pp() to the ones
 * obtained by applying the M2P and P2P kernels to the particles one by one.
 *
 * @param r The #runner.
 * @param mode The boundary conditions and type of potential.
 * @param num_sinks The number of particles receiving forces.
 * @param theta_crit The opening angle.
 * @param epsilon The softening length.
 * @param fraction_active The fraction of the particles that are active.
 * @param counts (return) Number of particles using the multipole, of these
 * the ones that are softened, and of particles not using the multipole.
 */
static void test_pair(struct runner *r, const enum test_mode mode,
                      const int num_sinks, const double theta_crit,
                      const float epsilon, const double fraction_active,
                      int counts[3]) {

  const struct engine *e = r->e;
  struct gravity_props *props = (struct gravity_props *)e->gravity_properties;
  struct pm_mesh *mesh = e->mesh;

  const int periodic = (mode != test_mode_non_periodic);
  const int truncated =
      (mode == test_mode_truncated || mode == test_mode_small_box);
  mesh->periodic = periodic;
  e->s->periodic = periodic;
  mesh->r_cut_min = truncated ? 0. : FLT_MAX;
  for (int k = 0; k < 3; ++k) {
    mesh->dim[k] = (mode == test_mode_small_box) ? 2. : 10.;
    e->s->dim[k] = mesh->dim[k];
  }

  props->theta_crit = theta_crit;
  props->epsilon_DM_cur = epsilon;
  props->epsilon_baryon_cur = epsilon;

  /* Put the sources in the cell next to the sinks. In the periodic cases, the
   * two cells are on opposite sides of the box. */
  struct cell ci, cj;
  init_cell(&ci, 0., num_sinks);
  init_cell(&cj, periodic ? mesh->dim[0] - 1. : 1., num_sources);

  for (int i = 0; i < num_sinks; ++i) {
    struct gpart *gp = &ci.grav.parts[i];
    init_gpart(gp, i + 1, 1.f, epsilon);
    for (int k = 0; k < 3; ++k) gp->x[k] = ci.loc[k] + random_uniform(0., 1.);
    if (random_uniform(0., 1.) >= fraction_active) gp->time_bin = num_time_bins;
  }
  for (int j = 0; j < num_sources; ++j) {
    struct gpart *gp = &cj.grav.parts[j];
    init_gpart(gp, num_sinks + j + 1, 0.5f + random_uniform(0., 1.), epsilon);
    for (int k = 0; k < 3; ++k)
      gp->x[k] = cj.loc[k] + 0.4 + 0.2 * random_uniform(0., 1.);
  }

  gravity_reset(cj.grav.multipole);
  gravity_P2M(cj.grav.multipole, cj.grav.parts, num_sources, props);
  gravity_multipole_compute_power(&cj.grav.multipole->m_pole);
  ci.grav.multipole->r_max = 1.;

  /* Compute the forces on the particles in ci only */
  runner_dopair_grav_pp(r, &ci, &cj, /*symmetric=*/0, /*allow_mpole=*/1);

  /* Now verify the particles one by one */
  const struct gravity_tensors *multi_j = cj.grav.multipole;
  for (int i = 0; i < num_sinks; ++i) {

    const struct gpart *gp = &ci.grav.parts[i];
    double acc[3] = {0., 0., 0.};
    double pot = 0.;
    double tol = rel_tol;

    if (gp->time_bin <= e->max_active_bin) {

      /* Distance to the multipole */
      float dx[3];
      for (int k = 0; k < 3; ++k) {
        double dist = multi_j->CoM[k] - gp->x[k];
        if (periodic) dist = nearest(dist, mesh->dim[k]);
        dx[k] = dist;
      }
      const float r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];

      if (gravity_M2P_accept(props, gp, multi_j, r2, periodic)) {

        float f[3], pot_ij;
        if (truncated)
          runner_iact_grav_pm_truncated(
              dx[0], dx[1], dx[2], r2, epsilon, 1.f / epsilon, mesh->r_s_inv,
              &multi_j->m_pole, &f[0], &f[1], &f[2], &pot_ij);
        else
          runner_iact_grav_pm_full(dx[0], dx[1], dx[2], r2, epsilon,
                                   1.f / epsilon, &multi_j->m_pole, &f[0],
                                   &f[1], &f[2], &pot_ij);

        for (int k = 0; k < 3; ++k) acc[k] = f[k];
        pot = pot_ij;

        counts[0]++;
        if (r2 < epsilon * epsilon) {
          counts[1]++;
          tol = rel_tol_softened;
        }

      } else {

        for (int j = 0; j < num_sources; ++j) {
          const struct gpart *gpj = &cj.grav.parts[j];
          float dx_j[3];
          for (int k = 0; k < 3; ++k) {
            double dist = gpj->x[k] - gp->x[k];
            if (periodic) dist = nearest(dist, mesh->dim[k]);
            dx_j[k] = dist;
          }
          const float r2_j =
              dx_j[0] * dx_j[0] + dx_j[1] * dx_j[1] + dx_j[2] * dx_j[2];
          const float h_inv = 1.f / epsilon;

          float f_ij, pot_ij;
          if (truncated)
            runner_iact_grav_pp_truncated(r2_j, epsilon * epsilon, h_inv,
                                          h_inv * h_inv * h_inv, gpj->mass,
                                          mesh->r_s_inv, &f_ij, &pot_ij);
          else
            runner_iact_grav_pp_full(r2_j, epsilon * epsilon, h_inv,
                                     h_inv * h_inv * h_inv, gpj->mass, &f_ij,
                                     &pot_ij);

          for (int k = 0; k < 3; ++k) acc[k] += f_ij * dx_j[k];
          pot += pot_ij;
        }
        counts[2]++;
      }
    }

    /* Note that this also verifies that the inactive particles have not been
     * touched. */
    const double norm =
        sqrt(acc[0] * acc[0] + acc[1] * acc[1] + acc[2] * acc[2]);
    for (int k = 0; k < 3; ++k)
      if (fabs(gp->a_grav[k] - acc[k]) > tol * norm)
        error(
            "Invalid acceleration! mode=%d num_sinks=%d i=%d k=%d "
            "SWIFT:%12.15e true:%12.15e",
            mode, num_sinks, i, k, gp->a_grav[k], acc[k]);

#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    if (fabs(gp->potential - pot) > tol * fabs(pot))
      error(
          "Invalid potential! mode=%d num_sinks=%d i=%d SWIFT:%12.15e "
          "true:%12.15e",
          mode, num_sinks, i, gp->potential, pot);
#endif
  }

  free(ci.grav.parts);
  free(cj.grav.parts);
  free(ci.grav.multipole);
  free(cj.grav.multipole);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Get some reproducible randomness going */
  srand(1234);

  struct space s;
  bzero(&s, sizeof(struct space));

  struct pm_mesh mesh;
  bzero(&mesh, sizeof(struct pm_mesh));
  mesh.r_s = 0.5;
  mesh.r_s_inv = 1. / mesh.r_s;
  mesh.r_cut_max = FLT_MAX;

  /* Use the geometric MAC and allow for the use of softened multipoles */
  struct gravity_props props;
  bzero(&props, sizeof(struct gravity_props));
  props.use_tree_below_softening = 1;

  struct engine e;
  bzero(&e, sizeof(struct engine));
  e.max_active_bin = 1;
  e.time = 0.1f;
  e.ti_current = ti_test;
  e.time_base = 1e-10;
  e.nodeID = 0;
  e.s = &s;
  e.mesh = &mesh;
  e.gravity_properties = &props;

  struct runner r;
  bzero(&r, sizeof(struct runner));
  r.e = &e;
  gravity_cache_init(&r.ci_gravity_cache, max_sinks + VEC_SIZE);
  gravity_cache_init(&r.cj_gravity_cache, num_sources + VEC_SIZE);

  /* Go around the lengths of the vectors */
  const int num_sinks[] = {1, 2, 7, 8, 9, 15, 16, 17, 31, 32, 33, max_sinks};
  const int num_sizes = sizeof(num_sinks) / sizeof(num_sinks[0]);

  for (int mode = 0; mode < test_mode_count; ++mode) {

    int counts[3] = {0, 0, 0};

    for (int n = 0; n < num_sizes; ++n) {

      /* All the particles use the multipole */
      test_pair(&r, mode, num_sinks[n], /*theta_crit=*/10., /*epsilon=*/0.01f,
                /*fraction_active=*/1., counts);

      /* Mix of M2P and P2P, of active and inactive particles, and of softened
       * and un-softened multipoles */
      test_pair(&r, mode, num_sinks[n], /*theta_crit=*/0.15, /*epsilon=*/1.2f,
                /*fraction_active=*/0.6, counts);
    }

    message("mode=%d: verified %d M2P (%d softened) and %d P2P particles", mode,
            counts[0], counts[1], counts[2]);

    /* Make sure we tested what we wanted to test */
    if (counts[0] == counts[1] || counts[1] == 0 || counts[2] == 0)
      error("Some of the cases have not been tested!");
  }

  gravity_cache_clean(&r.ci_gravity_cache);
  gravity_cache_clean(&r.cj_gravity_cache);

  return 0;
}
