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
#include "chemistry.h"
#include "sink.h"
#include "sink_iact.h"
#include "stars.h"
/* clang-format on */

#ifdef SINK_BASIC
/* 1. Verify Basic sink_swallow_part wraps periodic displacements cleanly and
 * runner_iact_nonsym_sinks_gas_swallow keeps linked gparts in sync during
 * nibbling. */
static void test_basic_sink_fixes(void) {
  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 1.0f;
  cosmo.a_inv = 1.0f;
  cosmo.a2_inv = 1.0f;
  cosmo.a3_inv = 1.0f;

  /* 1a. Periodic wrapping in sink_swallow_part: sink at x=0.05, gas at x=9.95
   * in a box of size 10 -> minimum image dx = +0.1 (not -9.9). */
  struct sink sp;
  struct gpart gp_s;
  struct part p;
  struct xpart xp;
  memset(&sp, 0, sizeof(sp));
  memset(&gp_s, 0, sizeof(gp_s));
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));

  sp.x[0] = 0.05;
  sp.mass = 2.0f;
  sp.gpart = &gp_s;
  gp_s.mass = 2.0f;

  p.x[0] = 9.95;
  p.v[1] = 1.0f;
  hydro_set_mass(&p, 1.0f);

  const double dim[3] = {10.0, 10.0, 10.0};
  sink_swallow_part(&sp, &p, &xp, &cosmo, /*periodic=*/1, dim);

  /* dx = (+0.1, 0, 0), dv = sp.v - p.v = (0, -1, 0) => L_z = m * (0.1 * -1) =
   * -0.1. Without periodic wrapping dx[0] was -9.9 -> L_z = +9.9. */
  if (fabsf(sp.swallowed_angular_momentum[2] - (-0.1f)) > 1e-4f)
    error("sink_swallow_part periodic L_z mismatch: got %g expected -0.1",
          sp.swallowed_angular_momentum[2]);

  /* 1b. Nibbling must sync si->gpart->mass, pj->gpart->mass, and
   * si->gpart->v_full. */
  struct sink si;
  struct gpart gp_si;
  struct part pj;
  struct gpart gp_pj;
  memset(&si, 0, sizeof(si));
  memset(&gp_si, 0, sizeof(gp_si));
  memset(&pj, 0, sizeof(pj));
  memset(&gp_pj, 0, sizeof(gp_pj));

  si.id = 1;
  si.mass = 10.0f;
  si.mass_at_start_of_step = 10.0f;
  si.subgrid_mass = 12.0f;
  si.v[0] = 0.0f;
  si.gpart = &gp_si;
  gp_si.mass = 10.0f;

  pj.id = 2;
  pj.v[0] = 5.0f;
  hydro_set_mass(&pj, 4.0f);
  pj.gpart = &gp_pj;
  gp_pj.mass = 4.0f;

  float w0 = 0.0f;
  kernel_eval(0.0f, &w0);
  const float hi = 1.0f;
  si.rho_gas = w0 * 4.0f; /* makes particle_weight = 1.0 */

  struct sink_props sprops;
  memset(&sprops, 0, sizeof(sprops));
  sprops.use_nibbling = 1;
  sprops.min_gas_mass_for_nibbling = 1.0f;

  struct gravity_props gprops;
  memset(&gprops, 0, sizeof(gprops));

  const float dx[3] = {0.0f, 0.0f, 0.0f};
  runner_iact_nonsym_sinks_gas_swallow(0.0f, dx, hi, 1.0f, &si, &pj, 0, &cosmo,
                                       &gprops, &sprops, 0, 0.0, 1.0);

  if (fabsf(si.mass - 12.0f) > 1e-5f || fabsf(gp_si.mass - si.mass) > 1e-5f)
    error("Nibbling failed to sync sink gpart mass: si=%g gpart=%g", si.mass,
          gp_si.mass);
  if (fabsf(hydro_get_mass(&pj) - 2.0f) > 1e-5f ||
      fabsf(gp_pj.mass - hydro_get_mass(&pj)) > 1e-5f)
    error("Nibbling failed to sync gas gpart mass: pj=%g gpart=%g",
          hydro_get_mass(&pj), gp_pj.mass);
  if (fabsf(gp_si.v_full[0] - si.v[0]) > 1e-5f || si.v[0] <= 0.0f)
    error("Nibbling failed to sync sink gpart velocity: si.v=%g gpart.v=%g",
          si.v[0], gp_si.v_full[0]);
}
#endif

#ifdef STARS_EAGLE
/* 2. Verify EAGLE stars_get_luminosities returns zero for background stars
 * (birth_time == -1) without querying cosmology at negative scale factor. */
static void test_eagle_background_star_luminosity(void) {
  struct spart sp;
  memset(&sp, 0, sizeof(sp));
  sp.birth_time = -1.f;

  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 1.0f;

  struct phys_const pc;
  memset(&pc, 0, sizeof(pc));
  struct stars_props props;
  memset(&props, 0, sizeof(props));

  float lum[luminosity_bands_count];
  for (int i = 0; i < (int)luminosity_bands_count; i++) lum[i] = -999.0f;

  stars_get_luminosities(&sp, /*with_cosmology=*/1, &cosmo, /*time=*/1.0, &pc,
                         &props, lum);
  for (int i = 0; i < (int)luminosity_bands_count; i++) {
    if (lum[i] != 0.0f)
      error("Background star luminosity band %d expected 0, got %g", i, lum[i]);
  }
}
#endif

#ifdef CHEMISTRY_GEAR_DIFFUSION
/* 3. Verify GEAR_DIFFUSION chemistry_timestep enforces CFL * h_phys^2 / D and
 * chemistry_end_force applies dt without double-multiplying by 1/h^(d+1). */
static void test_gear_diffusion_chemistry(void) {
  struct phys_const pc;
  struct cosmology cosmo;
  struct unit_system us;
  struct hydro_props hprops;
  struct chemistry_global_data cd;
  struct part p;
  struct xpart xp;
  memset(&pc, 0, sizeof(pc));
  memset(&cosmo, 0, sizeof(cosmo));
  memset(&us, 0, sizeof(us));
  memset(&hprops, 0, sizeof(hprops));
  memset(&cd, 0, sizeof(cd));
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));

  cosmo.a = 0.5f;
  hprops.CFL_condition = 0.2f;
  p.h = 4.0f; /* h_phys = 2.0 */
  hydro_set_mass(&p, 1.0f);

  p.chemistry_data.diff_coef = 0.0f;
  if (chemistry_timestep(&pc, &cosmo, &us, &hprops, &cd, &p) != FLT_MAX)
    error("Expected FLT_MAX chemistry_timestep when diff_coef == 0");

  p.chemistry_data.diff_coef = 0.4f;
  const float dt = chemistry_timestep(&pc, &cosmo, &us, &hprops, &cd, &p);
  const float expected_dt = 0.2f * 4.0f / 0.4f; /* 2.0 */
  if (fabsf(dt - expected_dt) > 1e-5f)
    error("chemistry_timestep mismatch: got %g expected %g", dt, expected_dt);

  p.chemistry_data.metal_mass[0] = 0.1f;
  p.chemistry_data.metal_mass[GEAR_CHEMISTRY_ELEMENT_COUNT - 1] = 0.1f;
  p.chemistry_data.metal_mass_dt[0] = 999.0f;
  chemistry_prepare_force(&p, &xp, &cosmo, 0.1f, 0.1f, &cd);
  if (p.chemistry_data.metal_mass_dt[0] != 0.0f)
    error("chemistry_prepare_force did not zero metal_mass_dt");

  p.chemistry_data.metal_mass_dt[0] = 0.05f;
  p.chemistry_data.metal_mass_dt[GEAR_CHEMISTRY_ELEMENT_COUNT - 1] = 0.05f;
  chemistry_end_force(&p, &cosmo, 0, 0.0, 2.0, &cd);
  if (fabsf(p.chemistry_data.metal_mass[0] - 0.2f) > 1e-5f)
    error("chemistry_end_force updated metal_mass to %g, expected 0.2",
          p.chemistry_data.metal_mass[0]);
}
#endif

#ifdef SINK_GEAR
/* 4. Verify GEAR sink_is_forming allows formation above
 * maximal_density_threshold when overlapping criterion is disabled. */
static void test_gear_sink_maximal_density(void) {
  struct part p;
  struct xpart xp;
  struct sink_props sprops;
  struct phys_const pc;
  struct cosmology cosmo;
  struct hydro_props hprops;
  struct unit_system us;
  struct cooling_function_data cooling;
  struct entropy_floor_properties floor_props;
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));
  memset(&sprops, 0, sizeof(sprops));
  memset(&pc, 0, sizeof(pc));
  memset(&cosmo, 0, sizeof(cosmo));
  memset(&hprops, 0, sizeof(hprops));
  memset(&us, 0, sizeof(us));
  memset(&cooling, 0, sizeof(cooling));
  memset(&floor_props, 0, sizeof(floor_props));

  cosmo.a = 1.0f;
  cosmo.a_inv = 1.0f;
  cosmo.a3_inv = 1.0f;
  p.id = 7;
  p.h = 1.0f;
  p.rho = 100.0f;
  p.sink_data.can_form_sink = 1;
  p.sink_data.N_neighbours = 10;
  p.sink_data.is_overlapping_sink = 1;

  sprops.density_threshold = 1.0f;
  sprops.maximal_density_threshold = 10.0f;
  sprops.sink_formation_overlapping_sink_criterion = 0;

  if (sink_is_forming(&p, &xp, &sprops, &pc, &cosmo, &hprops, &us, &cooling,
                      &floor_props) != 1)
    error("sink_is_forming failed above maximal_density_threshold");
}
#endif

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

#ifdef SINK_BASIC
  test_basic_sink_fixes();
#endif
#ifdef STARS_EAGLE
  test_eagle_background_star_luminosity();
#endif
#ifdef CHEMISTRY_GEAR_DIFFUSION
  test_gear_diffusion_chemistry();
#endif
#ifdef SINK_GEAR
  test_gear_sink_maximal_density();
#endif

  message("All sink, star, and chemistry regression checks passed.");
  return 0;
}
