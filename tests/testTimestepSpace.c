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
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "space_unique_id.h"
#include "swift.h"
#include "timeline.h"
#include "timestep.h"
#include "timestep_limiter.h"

/* 1. Verify get_time_bin guards non-positive time_step without clzll(0) UB. */
static void test_get_time_bin_edge_cases(void) {
  if (get_time_bin(0) != 0) error("get_time_bin(0) must return 0");
  if (get_time_bin(-1) != 0) error("get_time_bin(-1) must return 0");
  if (get_time_bin(-1000) != 0) error("get_time_bin(-1000) must return 0");
  if (get_time_bin(get_integer_timestep(1)) != 1)
    error("get_time_bin(get_integer_timestep(1)) must return 1");
  if (get_time_bin(get_integer_timestep(10)) != 10)
    error("get_time_bin(get_integer_timestep(10)) must return 10");
}

/* 2. Verify make_integer_timestep clamps huge values without signed-int UB. */
static void test_make_integer_timestep_clamping(void) {
  const double time_base_inv = 1.0e12;
  const integertime_t ti_current = 0;

  /* FLT_MAX * time_base_inv exceeds INT64_MAX; must clamp cleanly to
   * max_nr_timesteps instead of overflowing integertime_t. */
  const integertime_t dti_huge = make_integer_timestep(
      FLT_MAX, num_time_bins, num_time_bins, ti_current, time_base_inv);
  if (dti_huge <= 0 || dti_huge > max_nr_timesteps)
    error("make_integer_timestep(FLT_MAX) returned out-of-range %lld",
          dti_huge);

#ifndef SWIFT_DEBUG_CHECKS
  /* In non-debug builds, NaN and negative timesteps clamp to 0 rather than
   * causing float-to-integer UB. */
  const integertime_t dti_nan =
      make_integer_timestep(NAN, 10, 10, ti_current, time_base_inv);
  if (dti_nan != 0)
    error("make_integer_timestep(NAN) expected 0, got %lld", dti_nan);

  const integertime_t dti_neg =
      make_integer_timestep(-5.0f, 10, 10, ti_current, time_base_inv);
  if (dti_neg != 0)
    error("make_integer_timestep(-5) expected 0, got %lld", dti_neg);
#endif
}

/* 3. Verify timestep_limit_part handles >32-bit bin jumps in O(1) without
 * signed int overflow or hanging. */
static void test_timestep_limiter_large_jump(void) {
  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 1.0;
  cosmo.a_inv = 1.0;

  struct hydro_props hp;
  memset(&hp, 0, sizeof(hp));

  struct pressure_floor_props pf;
  memset(&pf, 0, sizeof(pf));

  struct engine e;
  memset(&e, 0, sizeof(e));
  e.time_base = 1.0e-12;
  e.cosmology = &cosmo;
  e.hydro_properties = &hp;
  e.pressure_floor_props = &pf;
  e.min_active_bin = 1;
  e.max_active_bin = 1;
  /* Pick ti_current so (ti_current - ti_beg_old) / dti_new > INT_MAX. */
  e.ti_current = (1LL << 38) + 7;

  struct part p;
  struct xpart xp;
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));
  p.time_bin = 40;
  /* new_bin = -wakeup + 2 = 2 -> dti_new = 4. */
  p.limiter_data.wakeup = 0;
#ifdef SWIFT_DEBUG_CHECKS
  p.ti_kick = get_integer_timestep(40) / 2;
#endif

  const integertime_t ti_end_new = timestep_limit_part(&p, &xp, &e);
  const integertime_t dti_new = get_integer_timestep(2);
  const integertime_t expected_beg = (e.ti_current / dti_new) * dti_new;
  const integertime_t expected_end = expected_beg + dti_new;

  if (p.time_bin != 2)
    error("Expected new time_bin=2, got %d", (int)p.time_bin);
  if (ti_end_new != expected_end)
    error("Expected ti_end_new=%lld, got %lld", expected_end, ti_end_new);
}

/* 4. Verify space_init_unique_id scans sinks so new IDs never collide with
 * existing sink IDs. */
static void test_unique_id_includes_sinks(void) {
  struct space s;
  memset(&s, 0, sizeof(s));

  struct part parts[2];
  struct spart sparts[1];
  struct sink sinks[2];
  memset(parts, 0, sizeof(parts));
  memset(sparts, 0, sizeof(sparts));
  memset(sinks, 0, sizeof(sinks));

  parts[0].id = 10;
  parts[1].id = 25;
  sparts[0].id = 100;
  sinks[0].id = 50000;
  sinks[1].id = 123456;

  s.parts = parts;
  s.nr_parts = 2;
  s.sparts = sparts;
  s.nr_sparts = 1;
  s.sinks = sinks;
  s.nr_sinks = 2;
  s.nr_cells = 8;

  space_init_unique_id(&s, 1);

  if (s.unique_id.global_next_id <= 123456)
    error("space_init_unique_id ignored sink IDs: global_next_id=%lld",
          s.unique_id.global_next_id);
}

/* 5. Verify cell_getid clamps boundary/out-of-range indices to [0, cdim-1]. */
static void test_cell_getid_clamping(void) {
  const int cdim[3] = {4, 5, 6};
  const int max_id = cdim[0] * cdim[1] * cdim[2] - 1;
  if (cell_getid(cdim, -1, -2, -3) != 0)
    error("cell_getid failed to clamp negative indices to 0");
  if (cell_getid(cdim, 4, 5, 6) != max_id)
    error("cell_getid failed to clamp upper-boundary indices to %d", max_id);
  if (cell_getid(cdim, 2, 3, 4) != 4 + 6 * (3 + 5 * 2))
    error("cell_getid returned wrong interior index");
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_get_time_bin_edge_cases();
  test_make_integer_timestep_clamping();
  test_timestep_limiter_large_jump();
  test_unique_id_includes_sinks();
  test_cell_getid_clamping();

  message("All timestep/space regression checks passed.");
  return 0;
}
