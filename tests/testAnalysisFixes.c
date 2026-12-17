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
#include "lightcone/projected_kernel.h"
#include "statistics.h"
#include "threadpool.h"
/* clang-format on */

/* 1. Verify stats_collect computes kinetic energy as 1/2 m v_pec^2 without an
 * extraneous 1/a^2 factor at a != 1. */
static void test_statistics_kinetic_energy_scale_factor(void) {
  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 0.5;
  cosmo.a_inv = 2.0;
  cosmo.a2_inv = 4.0;
  cosmo.a3_inv = 8.0;
  cosmo.a_factor_internal_energy = 1.0;

  struct engine e;
  memset(&e, 0, sizeof(e));
  e.cosmology = &cosmo;
  threadpool_init(&e.threadpool, 2);
  e.nr_threads = 2;
  e.policy = engine_policy_hydro | engine_policy_self_gravity;

  struct part p;
  struct xpart xp;
  struct gpart gp_gas, gp_dm;
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));
  memset(&gp_gas, 0, sizeof(gp_gas));
  memset(&gp_dm, 0, sizeof(gp_dm));

  /* Gas particle: internal v_full = (2, 0, 0) -> peculiar v = v_full * a_inv =
   * (4, 0, 0), mass = 2 -> E_kin = 0.5 * 2 * 16 = 16. */
  p.mass = 2.0f;
  p.rho = 1.0f;
  p.h = 1.0f;
  p.u = 0.0f;
  p.time_bin = 1;
  xp.v_full[0] = 2.0f;
  p.gpart = &gp_gas;
  gp_gas.type = swift_type_gas;
  gp_gas.mass = 2.0f;
  gp_gas.v_full[0] = 2.0f;
  gp_gas.time_bin = 1;

  /* DM gpart: mass = 3, v_full = (2, 0, 0) -> v_pec = (4, 0, 0) -> E_kin =
   * 0.5 * 3 * 16 = 24. Total E_kin must be 40 (not 40 * a_inv^2 = 160). */
  gp_dm.type = swift_type_dark_matter;
  gp_dm.mass = 3.0f;
  gp_dm.v_full[0] = 2.0f;
  gp_dm.time_bin = 1;

  struct gpart gparts[2] = {gp_gas, gp_dm};
  p.gpart = &gparts[0];

  struct space s;
  memset(&s, 0, sizeof(s));
  s.e = &e;
  e.s = &s;
  s.dim[0] = s.dim[1] = s.dim[2] = 10.0;
  s.parts = &p;
  s.xparts = &xp;
  s.nr_parts = 1;
  s.gparts = gparts;
  s.nr_gparts = 2;

  struct gravity_props gprops;
  memset(&gprops, 0, sizeof(gprops));
  e.gravity_properties = &gprops;
  struct phys_const pc;
  memset(&pc, 0, sizeof(pc));
  e.physical_constants = &pc;

  struct statistics stats;
  stats_init(&stats);
  stats_collect(&s, &stats);

  const double expected_ekin = 40.0;
  if (fabs(stats.E_kin - expected_ekin) > 1e-5 * expected_ekin)
    error("stats_collect E_kin mismatch at a=0.5: got %.6g, expected %.6g",
          stats.E_kin, expected_ekin);

  threadpool_clean(&e.threadpool);
}

/* 2. Verify projected_kernel_eval does not read past tab->value[n-1] for u
 * arbitrarily close to u_max. */
static void test_projected_kernel_upper_bound(void) {
  struct projected_kernel_table tab;
  projected_kernel_init(&tab);

  const double u_near_max = nextafter(tab.u_max, 0.0);
  const double val_near = projected_kernel_eval(&tab, u_near_max);
  if (!isfinite(val_near) || val_near < 0.0)
    error("projected_kernel_eval(nextafter(u_max, 0)) returned invalid %g",
          val_near);

  const double val_at_max = projected_kernel_eval(&tab, tab.u_max);
  if (val_at_max != 0.0)
    error("projected_kernel_eval(u_max) expected 0.0, got %g", val_at_max);

  const double val_zero = projected_kernel_eval(&tab, 0.0);
  if (!isfinite(val_zero) || val_zero <= 0.0)
    error("projected_kernel_eval(0.0) expected positive value, got %g",
          val_zero);

  projected_kernel_clean(&tab);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_statistics_kinetic_energy_scale_factor();
  test_projected_kernel_upper_bound();

  message("All analysis regression checks passed.");
  return 0;
}
