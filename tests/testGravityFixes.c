/*******************************************************************************
 * This file is part of SWIFT.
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

/* Config parameters. */
#include <config.h>

/* System includes. */
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "adaptive_softening.h"
#include "gravity_cache.h"
#include "mesh_gravity_sort.h"
#include "multipole_accept.h"
#include "threadpool.h"
/* clang-format on */

/* 1. Verify gravity_cache_populate_foreign grows the cache dynamically. */
static void test_foreign_gravity_cache_growth(void) {
  const int gcount = 64;
  const int gcount_padded = ((gcount + VEC_SIZE - 1) / VEC_SIZE) * VEC_SIZE;

  struct gravity_cache cache;
  memset(&cache, 0, sizeof(cache));
  /* Start smaller than gcount_padded to force reallocation. */
  gravity_cache_init(&cache, VEC_SIZE);

  struct gpart_foreign *gparts =
      (struct gpart_foreign *)calloc((size_t)gcount, sizeof(*gparts));
  if (gparts == NULL) error("Failed to allocate gparts_foreign");
  for (int i = 0; i < gcount; i++) {
    gparts[i].x[0] = 0.1 * (double)i;
    gparts[i].x[1] = 0.2 * (double)i;
    gparts[i].x[2] = 0.3 * (double)i;
    gparts[i].mass = 1.0f + (float)i;
    gparts[i].type = swift_type_dark_matter;
    gparts[i].time_bin = 1;
  }

  struct cell cell;
  memset(&cell, 0, sizeof(cell));
  cell.nodeID = engine_rank + 1;
  cell.width[0] = cell.width[1] = cell.width[2] = 10.0;

  struct gravity_props gp;
  memset(&gp, 0, sizeof(gp));
  gp.epsilon_DM_cur = 0.1f;

  const float dim[3] = {100.0f, 100.0f, 100.0f};
  const double shift[3] = {0.0, 0.0, 0.0};
  gravity_cache_populate_foreign(0, dim, &cache, gparts, gcount, gcount_padded,
                                 shift, &cell, &gp);

  if (cache.count < gcount_padded)
    error("Foreign gravity cache did not grow: count=%d < %d", cache.count,
          gcount_padded);
  for (int i = 0; i < gcount; i++) {
    if (fabsf(cache.m[i] - gparts[i].mass) > 1e-6f)
      error("Foreign gravity cache mass mismatch at %d: %g vs %g", i,
            cache.m[i], gparts[i].mass);
  }

  gravity_cache_clean(&cache);
  free(gparts);
}

/* 2. Verify mesh bucket sorts handle count == 0 and N == 0 without OOB read. */
static void test_mesh_bucket_sort_empty(void) {
  struct threadpool tp;
  threadpool_init(&tp, 2);

  size_t offsets[5] = {99, 99, 99, 99, 99};
  struct mesh_key_value_rho dummy_rho;
  struct mesh_key_value_pot dummy_pot;
  memset(&dummy_rho, 0, sizeof(dummy_rho));
  memset(&dummy_pot, 0, sizeof(dummy_pot));

  bucket_sort_mesh_key_value_rho(&dummy_rho, 0, 4, &tp, &dummy_rho, offsets);
  bucket_sort_mesh_key_value_pot(&dummy_pot, 0, 4, &tp, &dummy_pot, offsets);
  bucket_sort_mesh_key_value_rho(NULL, 0, 0, &tp, NULL, NULL);
  bucket_sort_mesh_key_value_pot(NULL, 0, 0, &tp, NULL, NULL);

  threadpool_clean(&tp);
}

/* 3. Verify gravity_M2L_min_accept_distance returns finite distance for both
 * adaptive MAC variants. */
static void test_m2l_min_accept_distance(void) {
  struct gravity_props gp;
  memset(&gp, 0, sizeof(gp));
  gp.use_advanced_MAC = 1;
  gp.use_gadget_tolerance = 0;
  gp.adaptive_tolerance = 1e-3f;
  gp.theta_crit = 0.7f;

  float mpole_power[SELF_GRAVITY_MULTIPOLE_ORDER + 1];
  for (int i = 0; i <= SELF_GRAVITY_MULTIPOLE_ORDER; i++) {
    mpole_power[i] = 1.0f;
  }

  const float d_fmm =
      gravity_M2L_min_accept_distance(&gp, 1.0f, 0.1f, 1.0f, mpole_power, 0);
  if (!isfinite(d_fmm) || d_fmm <= 0.0f)
    error("gravity_M2L_min_accept_distance (FMM MAC) returned invalid %g",
          d_fmm);

  gp.use_gadget_tolerance = 1;
  const float d_gad =
      gravity_M2L_min_accept_distance(&gp, 1.0f, 0.1f, 1.0f, mpole_power, 0);
  if (!isfinite(d_gad) || d_gad <= 0.0f)
    error("gravity_M2L_min_accept_distance (Gadget MAC) returned invalid %g",
          d_gad);
}

#ifdef ADAPTIVE_SOFTENING
/* 4. Verify adaptive_softening_end_density zeroes zeta when clamped. */
static void test_adaptive_softening_clamp(void) {
  struct gravity_props gp;
  memset(&gp, 0, sizeof(gp));
  gp.min_adaptive_softening = 0.5f;
  gp.max_adaptive_softening = 5.0f;

  struct part p;
  memset(&p, 0, sizeof(p));
  p.h = 0.1f / kernel_gamma;
  p.adaptive_softening_data.zeta = 42.0f;
  adaptive_softening_end_density(&p, &gp);
  if (p.adaptive_softening_data.zeta != 0.0f)
    error("Expected zeta=0 when clamped at min softening, got %g",
          p.adaptive_softening_data.zeta);

  p.h = 10.0f / kernel_gamma;
  p.adaptive_softening_data.zeta = 42.0f;
  adaptive_softening_end_density(&p, &gp);
  if (p.adaptive_softening_data.zeta != 0.0f)
    error("Expected zeta=0 when clamped at max softening, got %g",
          p.adaptive_softening_data.zeta);
}
#endif

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_foreign_gravity_cache_growth();
  test_mesh_bucket_sort_empty();
  test_m2l_min_accept_distance();
#ifdef ADAPTIVE_SOFTENING
  test_adaptive_softening_clamp();
#endif

  message("All gravity/PM mesh regression checks passed.");
  return 0;
}
