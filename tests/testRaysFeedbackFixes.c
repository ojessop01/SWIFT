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
/* clang-format off */
#include "swift.h"
#include "rays_struct.h"
#include "rays.h"
#include "feedback/GEAR/interpolation.h"
/* clang-format on */

/* 1. Verify ray_arclength and ray_minimise_arclength never return NaN on
 * antipodal points, coincident particles (r == 0), or 1-ULP |dx[2]/r| > 1. */
static void test_rays_edge_cases(void) {
  const float arc_anti =
      ray_arclength(-M_PI_2, 0.0, M_PI_2, M_PI, /*r_sphere=*/1.0f);
  if (!isfinite(arc_anti) || fabsf(arc_anti - (float)M_PI) > 1e-4f)
    error("ray_arclength antipodal expected ~pi, got %g", arc_anti);

  struct ray_data ray;
  struct ray_data_extra ray_ext;
  memset(&ray, 0, sizeof(ray));
  memset(&ray_ext, 0, sizeof(ray_ext));
  ray.min_length = FLT_MAX;
  ray.id_min_length = -1;

  /* Coincident particle (r == 0) previously divided -dx[2] / 0.f -> NaN. */
  const float dx_zero[3] = {0.0f, 0.0f, 0.0f};
  const float v[3] = {0.0f, 0.0f, 0.0f};
  ray_minimise_arclength(dx_zero, 0.0f, &ray, ray_feedback_thermal, 42, 0.5,
                         0.5, 1.0f, &ray_ext, v);
  if (!isfinite(ray.min_length) || ray.id_min_length != 42)
    error("ray_minimise_arclength failed on r=0: min_length=%g id=%lld",
          ray.min_length, ray.id_min_length);

  /* Slightly rounded |dx[2]| > r previously passed |cos| > 1 to acos(). */
  ray.min_length = FLT_MAX;
  ray.id_min_length = -1;
  const float dx_pole[3] = {0.0f, 0.0f, -1.000001f};
  ray_minimise_arclength(dx_pole, 1.0f, &ray, ray_feedback_thermal, 99, 0.75,
                         0.25, 1.0f, &ray_ext, v);
  if (!isfinite(ray.min_length) || ray.id_min_length != 99)
    error("ray_minimise_arclength failed on |dx[2]|>r: min_length=%g id=%lld",
          ray.min_length, ray.id_min_length);
}

/* 2. Verify interpolate_1d_init handles x_j == N_data - 1 and x_j > N_data - 1
 * (including at i == 0) without out-of-bounds reads. */
static void test_gear_interpolation_bounds(void) {
  const float src_data[4] = {10.0f, 20.0f, 30.0f, 40.0f};
  struct interpolation_1d interp;
  memset(&interp, 0, sizeof(interp));

  /* Range spans [0.0, 5.0] while src_data covers [0.0, 3.0]: hits exact
   * upper endpoint x_j == 3 == N_data - 1 AND extrapolated x_j > N_data - 1. */
  interpolate_1d_init(&interp, 0.0f, 5.0f, 6, 0.0f, 1.0f, 4, src_data,
                      boundary_condition_const);

  const float expected[6] = {10.0f, 20.0f, 30.0f, 40.0f, 40.0f, 40.0f};
  for (int i = 0; i < 6; i++) {
    if (fabsf(interp.data[i] - expected[i]) > 1e-5f)
      error("interpolate_1d_init mismatch at i=%d: got %g expected %g", i,
            interp.data[i], expected[i]);
  }
  interpolate_1d_free(&interp);

  /* Range entirely above src_data so even i == 0 hits x_j > N_data - 1
   * (previously read interp->data[-1]). */
  memset(&interp, 0, sizeof(interp));
  interpolate_1d_init(&interp, 4.0f, 6.0f, 3, 0.0f, 1.0f, 4, src_data,
                      boundary_condition_const);
  for (int i = 0; i < 3; i++) {
    if (fabsf(interp.data[i] - 40.0f) > 1e-5f)
      error("interpolate_1d_init upper-extrap mismatch at i=%d: got %g", i,
            interp.data[i]);
  }
  interpolate_1d_free(&interp);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_rays_edge_cases();
  test_gear_interpolation_bounds();

  message("All rays and feedback interpolation regression checks passed.");
  return 0;
}
