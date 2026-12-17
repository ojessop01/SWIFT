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
#include <string.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "cooling.h"
#include "rt.h"
/* clang-format on */

#ifdef COOLING_CONST_DU
static void test_const_du_cooling_floor_and_zero_dt(void) {
  struct unit_system us;
  units_init_cgs(&us);
  struct phys_const pc;
  phys_const_init(&us, NULL, &pc);

  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 1.0;
  cosmo.a_inv = 1.0;
  cosmo.a_factor_internal_energy = 1.0;
  cosmo.a_factor_sound_speed = 1.0;

  struct hydro_props hp;
  memset(&hp, 0, sizeof(hp));
  hp.minimal_internal_energy = 0.0f;

  struct pressure_floor_props pf;
  memset(&pf, 0, sizeof(pf));

  struct cooling_function_data cooling;
  memset(&cooling, 0, sizeof(cooling));
  cooling.cooling_rate = 10.0f;
  cooling.min_energy = 1.0f;
  cooling.cooling_tstep_mult = 0.1f;

  struct part p;
  struct xpart xp;
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));
  p.rho = 1.0f;
  p.mass = 1.0f;
  p.h = 1.0f;
  p.u = 2.0f;
  xp.u_full = 2.0f;

  /* 1. dt == 0 must be a clean no-op (previously divided by dt = 0 -> NaN). */
  cooling_cool_part(&pc, &us, &cosmo, &hp, NULL, &pf, &cooling, &p, &xp, 0.0f,
                    0.0f, 0.0);
  if (!isfinite(p.u_dt) || fabsf(p.u_dt) > 1e-6f)
    error("const_du cooling_cool_part(dt=0) corrupted u_dt=%g", p.u_dt);

  /* 2. Cooling below min_energy must clamp du/dt to (u_floor - u_old)/dt = -1,
   * not +1 (previously had inverted sign (u_old - u_floor)/dt). */
  cooling_cool_part(&pc, &us, &cosmo, &hp, NULL, &pf, &cooling, &p, &xp, 1.0f,
                    1.0f, 0.0);
  const float du_dt_after = hydro_get_physical_internal_energy_dt(&p, &cosmo);
  if (!isfinite(du_dt_after) || fabsf(du_dt_after - (-1.0f)) > 1e-5f)
    error("const_du cooling floor clamp failed: du_dt=%g (expected -1.0)",
          du_dt_after);

  /* 3. cooling_rate == 0 must return FLT_MAX without dividing by zero. */
  cooling.cooling_rate = 0.0f;
  const float dt_cool =
      cooling_timestep(&cooling, &pc, &cosmo, &us, &hp, &p, &xp);
  if (dt_cool != FLT_MAX)
    error("const_du cooling_timestep(rate=0) expected FLT_MAX, got %g",
          dt_cool);
}
#endif /* COOLING_CONST_DU */

#ifdef RT_GEAR
static void test_gear_rt_high_flux_double_norm(void) {
  struct part p;
  memset(&p, 0, sizeof(p));
  p.id = 1;

  /* Choose flux components whose float squares (1e50) overflow FLT_MAX
   * (~3.4e38) while flux_norm = 1e25 <= c * energy_density = 3e30 is valid. */
  float energy_density = 1.0e20f;
  float flux[3] = {1.0e25f, 0.0f, 0.0f};
  const double c = 3.0e10;
  rt_check_unphysical_state_ICs(&p, 0, &energy_density, flux, c);
}
#endif /* RT_GEAR */

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

#ifdef COOLING_CONST_DU
  test_const_du_cooling_floor_and_zero_dt();
#endif
#ifdef RT_GEAR
  test_gear_rt_high_flux_double_norm();
#endif

  message("All cooling/RT regression checks passed.");
  return 0;
}
