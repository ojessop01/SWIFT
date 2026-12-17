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
#include <string.h>

/* Local headers. */
#include "hydro.h"
#include "swift.h"

#if defined(SPHENIX_SPH)
#include "hydro/SPHENIX/hydro_iact.h"
static void test_sphenix_zero_guards_and_diffusion_scaling(void) {
  struct cosmology cosmo;
  memset(&cosmo, 0, sizeof(cosmo));
  cosmo.a = 1.0;
  cosmo.a_inv = 1.0;
  cosmo.a2_inv = 1.0;
  cosmo.a3_inv = 1.0;
  cosmo.a_factor_sound_speed = 1.0;
  cosmo.a_factor_internal_energy = 1.0;
  cosmo.a_factor_mu = 1.0;

  struct hydro_props hp;
  memset(&hp, 0, sizeof(hp));
  hp.viscosity.alpha_max = 0.0f;
  hp.viscosity.alpha_min = 0.0f;
  hp.viscosity.length = 0.1f;
  hp.diffusion.alpha_max = 1.0f;
  hp.diffusion.alpha_min = 0.0f;
  hp.diffusion.beta = 1.0f;

  struct pressure_floor_props pf;
  memset(&pf, 0, sizeof(pf));

  /* 1. Zero u, zero soundspeed, zero viscosity.alpha_max must not yield NaN. */
  struct part p;
  struct xpart xp;
  memset(&p, 0, sizeof(p));
  memset(&xp, 0, sizeof(xp));
  p.h = 1.0f;
  p.rho = 1.0f;
  p.mass = 1.0f;
  p.u = 0.0f;
  p.force.soundspeed = 0.0f;
  p.force.pressure = 0.0f;
  p.force.alpha_visc_max_ngb = 0.5f;
  p.viscosity.alpha = 0.1f;
  p.diffusion.alpha = 0.2f;

  hydro_prepare_force(&p, &xp, &cosmo, &hp, &pf, 0.01f, 0.01f);
  if (!isfinite(p.viscosity.alpha) || !isfinite(p.diffusion.alpha) ||
      !isfinite(p.force.pressure) || !isfinite(p.force.soundspeed))
    error(
        "SPHENIX hydro_prepare_force produced non-finite values on zero state");

  /* 2. Zero pressures in runner_iact_force / nonsym must not produce NaN. */
  struct part pi, pj, pi_ns;
  memset(&pi, 0, sizeof(pi));
  memset(&pj, 0, sizeof(pj));
  pi.id = 1;
  pj.id = 2;
  pi.h = pj.h = 1.0f;
  pi.rho = pj.rho = 1.0f;
  pi.mass = pj.mass = 1.0f;
  pi.u = 2.0f;
  pj.u = 1.0f;
  pi.force.pressure = 0.0f;
  pj.force.pressure = 0.0f;
  pi.force.soundspeed = 1.0f;
  pj.force.soundspeed = 1.0f;
  pi.force.f = pj.force.f = 1.0f;
  pi.diffusion.alpha = 0.5f;
  pj.diffusion.alpha = 0.5f;
  pi_ns = pi;

  const float dx[3] = {0.5f, 0.0f, 0.0f};
  const float r2 = 0.25f;
  runner_iact_force(r2, dx, pi.h, pj.h, &pi, &pj, 1.0f, 0.0f);
  runner_iact_nonsym_force(r2, dx, pi_ns.h, pj.h, &pi_ns, &pj, 1.0f, 0.0f);
  if (!isfinite(pi.u_dt) || !isfinite(pj.u_dt) || !isfinite(pi_ns.u_dt))
    error("SPHENIX runner_iact_force produced NaN/Inf for zero pressures");
  if (fabsf(pi.u_dt - pi_ns.u_dt) > 1e-6f)
    error("SPHENIX sym vs nonsym u_dt mismatch: %g vs %g", pi.u_dt, pi_ns.u_dt);

  /* 3. Verify cosmological 1/fac_mu scaling of thermal diffusion at a != 1. */
  const float a_test = 0.25f;
  const float fac_mu = pow_three_gamma_minus_five_over_two(a_test);
  struct part p1_a1, p2_a1, p1_ax, p2_ax;
  memset(&p1_a1, 0, sizeof(p1_a1));
  memset(&p2_a1, 0, sizeof(p2_a1));
  p1_a1.h = p2_a1.h = 1.0f;
  p1_a1.rho = p2_a1.rho = 1.0f;
  p1_a1.mass = p2_a1.mass = 1.0f;
  p1_a1.u = 3.0f;
  p2_a1.u = 1.0f;
  p1_a1.force.pressure = 2.0f;
  p2_a1.force.pressure = 1.0f;
  p1_a1.force.soundspeed = 1.0f;
  p2_a1.force.soundspeed = 1.0f;
  p1_a1.force.f = p2_a1.force.f = 1.0f;
  p1_a1.diffusion.alpha = 0.5f;
  p2_a1.diffusion.alpha = 0.5f;
  p1_ax = p1_a1;
  p2_ax = p2_a1;

  runner_iact_force(r2, dx, p1_a1.h, p2_a1.h, &p1_a1, &p2_a1, 1.0f, 0.0f);
  runner_iact_force(r2, dx, p1_ax.h, p2_ax.h, &p1_ax, &p2_ax, a_test, 0.0f);

  /* With identical velocities and H=0, du/dt comes purely from thermal
   * diffusion and must scale as 1 / fac_mu. */
  const float expected_udt = p1_a1.u_dt / fac_mu;
  if (fabsf(p1_ax.u_dt - expected_udt) > 1e-5f * fabsf(expected_udt))
    error(
        "SPHENIX thermal diffusion failed 1/fac_mu scaling: got %g expected %g",
        p1_ax.u_dt, expected_udt);
}
#endif /* SPHENIX_SPH */

#if defined(GIZMO_MFV_SPH) || defined(GIZMO_MFM_SPH)
static void test_gizmo_slope_limiter_and_advection(void) {
  /* Isolated particle (maxr = 0) must flatten gradient to 0 without NaN. */
  float grad[3] = {1.0f, -2.0f, 3.0f};
  hydro_slope_limit_quantity(grad, 0.0f, 5.0f, 4.0f, 6.0f);
  if (grad[0] != 0.0f || grad[1] != 0.0f || grad[2] != 0.0f)
    error("Gizmo slope limiter failed to zero gradient for maxr=0");

  /* Local extremum (valmax < value) must flatten gradient, never invert it. */
  grad[0] = 1.0f;
  grad[1] = 2.0f;
  grad[2] = 3.0f;
  hydro_slope_limit_quantity(grad, 1.0f, 10.0f, 1.0f, 5.0f);
  if (grad[0] != 0.0f || grad[1] != 0.0f || grad[2] != 0.0f)
    error("Gizmo slope limiter failed to flatten local extremum gradient");
}
#endif /* GIZMO_MFV_SPH || GIZMO_MFM_SPH */

#if defined(PLANETARY_SPH) || defined(REMIX_SPH)
static void test_planetary_vsig_reset(void) {
  struct part p;
  memset(&p, 0, sizeof(p));
  p.force.soundspeed = 3.5f;
  hydro_reset_acceleration(&p);
  if (fabsf(p.force.v_sig - 7.0f) > 1e-6f)
    error("Planetary/REMIX hydro_reset_acceleration v_sig=%g, expected 7.0",
          p.force.v_sig);
}
#endif /* PLANETARY_SPH || REMIX_SPH */

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

#if defined(SPHENIX_SPH)
  test_sphenix_zero_guards_and_diffusion_scaling();
#endif
#if defined(GIZMO_MFV_SPH) || defined(GIZMO_MFM_SPH)
  test_gizmo_slope_limiter_and_advection();
#endif
#if defined(PLANETARY_SPH) || defined(REMIX_SPH)
  test_planetary_vsig_reset();
#endif

  message("All hydro scheme regression checks passed.");
  return 0;
}
