/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2020 Loic Hausammann (loic.hausammann@epfl.ch)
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
#ifndef SWIFT_GEAR_DIFFUSION_CHEMISTRY_IACT_H
#define SWIFT_GEAR_DIFFUSION_CHEMISTRY_IACT_H

/**
 * @file GEAR/chemistry_iact.h
 * @brief Smooth metal interaction + diffusion functions following the GEAR
 * version of smooth metalicity.
 */

/**
 * @brief do chemistry computation after the runner_iact_density (symmetric
 * version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 */
__attribute__((always_inline)) INLINE static void runner_iact_chemistry(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H) {

  struct chemistry_part_data *chi = &pi->chemistry_data;
  struct chemistry_part_data *chj = &pj->chemistry_data;

  float wi, wi_dx;
  float wj, wj_dx;

  /* Get the masses. */
  const float mj = hydro_get_mass(pj);
  const float mi = hydro_get_mass(pi);

  /* Get r */
  const float r = sqrtf(r2);
  const float r_inv = (r > 0.f) ? 1.f / r : 0.f;

  /* Compute the kernel function for pi */
  const float ui = r / hi;
  kernel_deval(ui, &wi, &wi_dx);

  /* Compute the kernel function for pj */
  const float uj = r / hj;
  kernel_deval(uj, &wj, &wj_dx);

  const float wi_dr = wi_dx * r_inv;
  const float mj_wi_dr = mj * wi_dr;

  const float wj_dr = wj_dx * r_inv;
  const float mi_wj_dr = mi * wj_dr;

  /* Compute contribution to the smooth metallicity */
  for (int i = 0; i < GEAR_CHEMISTRY_ELEMENT_COUNT; i++) {
    chi->smoothed_metal_mass_fraction[i] += chj->metal_mass[i] * wi;
    chj->smoothed_metal_mass_fraction[i] += chi->metal_mass[i] * wj;
  }

  /* Compute the shear tensor */
  for (int i = 0; i < 3; i++) {
    chi->S[i][0] += (pj->v[0] - pi->v[0]) * dx[i] * mj_wi_dr;
    chi->S[i][1] += (pj->v[1] - pi->v[1]) * dx[i] * mj_wi_dr;
    chi->S[i][2] += (pj->v[2] - pi->v[2]) * dx[i] * mj_wi_dr;

    chj->S[i][0] -= (pj->v[0] - pi->v[0]) * dx[i] * mi_wj_dr;
    chj->S[i][1] -= (pj->v[1] - pi->v[1]) * dx[i] * mi_wj_dr;
    chj->S[i][2] -= (pj->v[2] - pi->v[2]) * dx[i] * mi_wj_dr;
  }
}

/**
 * @brief do chemistry computation after the runner_iact_density (non symmetric
 * version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle (not updated).
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 */
__attribute__((always_inline)) INLINE static void runner_iact_nonsym_chemistry(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, const struct part *restrict pj, const float a,
    const float H) {

  struct chemistry_part_data *chi = &pi->chemistry_data;
  const struct chemistry_part_data *chj = &pj->chemistry_data;

  float wi, wi_dx;

  /* Get the masses. */
  const float mj = hydro_get_mass(pj);

  /* Get r */
  const float r = sqrtf(r2);
  const float r_inv = (r > 0.f) ? 1.f / r : 0.f;

  /* Compute the kernel function for pi */
  const float ui = r / hi;
  kernel_deval(ui, &wi, &wi_dx);

  const float wi_dr = wi_dx * r_inv;
  const float mj_wi_dr = mj * wi_dr;

  /* Compute contribution to the smooth metallicity */
  for (int i = 0; i < GEAR_CHEMISTRY_ELEMENT_COUNT; i++) {
    chi->smoothed_metal_mass_fraction[i] += chj->metal_mass[i] * wi;
  }

  /* Compute the shear tensor */
  for (int i = 0; i < 3; i++) {
    chi->S[i][0] += (pj->v[0] - pi->v[0]) * dx[i] * mj_wi_dr;
    chi->S[i][1] += (pj->v[1] - pi->v[1]) * dx[i] * mj_wi_dr;
    chi->S[i][2] += (pj->v[2] - pi->v[2]) * dx[i] * mj_wi_dr;
  }
}

/**
 * @brief do metal diffusion computation in the force loop
 * (symmetric version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_gradient_diffusion(const float r2, const float dx[3],
                               const float hi, const float hj,
                               struct part *restrict pi,
                               struct part *restrict pj, const float a,
                               const float H) {}

/**
 * @brief do metal diffusion computation in the <GRADIENT LOOP>
 * (nonsymmetric version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 */
__attribute__((always_inline)) INLINE static void
runner_iact_nonsym_gradient_diffusion(const float r2, const float dx[3],
                                      const float hi, const float hj,
                                      struct part *restrict pi,
                                      struct part *restrict pj, const float a,
                                      const float H) {}

/**
 * @brief do metal diffusion computation in the force loop
 * (symmetric version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 * @param time_base The time base used in order to convert integer to float
 * time.
 * @param ti_current The current time (in integer)
 * @param cosmo The #cosmology.
 * @param with_cosmology Are we running with cosmology?
 *
 */
__attribute__((always_inline)) INLINE static void runner_iact_diffusion(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const float time_base, const integertime_t t_current,
    const struct cosmology *cosmo, const int with_cosmology) {

  struct chemistry_part_data *chi = &pi->chemistry_data;
  struct chemistry_part_data *chj = &pj->chemistry_data;

  /* No need to diffuse if neither particle has a positive diffusion
   * coefficient, or if the particles coincide. */
  if ((chi->diff_coef > 0.f || chj->diff_coef > 0.f) && r2 > 0.f) {

    /* Get masses and physical densities */
    const float mi = hydro_get_mass(pi);
    const float mj = hydro_get_mass(pj);
    const float rhoi = hydro_get_physical_density(pi, cosmo);
    const float rhoj = hydro_get_physical_density(pj, cosmo);

    float wi, wj, dwi_dx, dwj_dx;

    /* Get comoving r and physical 1/r */
    const float r = sqrtf(r2);
    const float r_phys_inv = cosmo->a_inv / r;

    /* Physical smoothing lengths: h_phys = a * h => 1 / h_phys = a_inv / h */
    const float hi_inv = 1.0f / hi;
    const float hj_inv = 1.0f / hj;
    const float hi_phys_inv = cosmo->a_inv * hi_inv;
    const float hj_phys_inv = cosmo->a_inv * hj_inv;
    const float hi_phys_inv_dim_plus_one = pow_dimension_plus_one(hi_phys_inv);
    const float hj_phys_inv_dim_plus_one = pow_dimension_plus_one(hj_phys_inv);

    /* Compute the kernel derivatives for pi and pj */
    const float xi = r * hi_inv;
    kernel_deval(xi, &wi, &dwi_dx);
    const float xj = r * hj_inv;
    kernel_deval(xj, &wj, &dwj_dx);

    /* Symmetrized physical kernel gradient divided by physical distance */
    const float dW_bar_dr = 0.5f *
                            (dwi_dx * hi_phys_inv_dim_plus_one +
                             dwj_dx * hj_phys_inv_dim_plus_one) *
                            r_phys_inv;

    /* Symmetric pairwise diffusion prefactor for d(metal_mass)/dt following
     * Shen et al. (2010) */
    const float coef = 2.f * mi * mj * (chi->diff_coef + chj->diff_coef) /
                       (rhoi + rhoj) * dW_bar_dr;

    /* Compute the conservative pairwise metal mass rate */
    const float inv_mi = 1.f / mi;
    const float inv_mj = 1.f / mj;
    for (int i = 0; i < GEAR_CHEMISTRY_ELEMENT_COUNT; i++) {
      const double mi_frac = chi->metal_mass[i] * inv_mi;
      const double mj_frac = chj->metal_mass[i] * inv_mj;
      const double delta = coef * (mi_frac - mj_frac);
      chi->metal_mass_dt[i] += delta;
      chj->metal_mass_dt[i] -= delta;
    }
  }
}

/**
 * @brief do metal diffusion computation in the force loop
 * (nonsymmetric version)
 *
 * @param r2 Comoving square distance between the two particles.
 * @param dx Comoving vector separating both particles (pi - pj).
 * @param hi Comoving smoothing-length of particle i.
 * @param hj Comoving smoothing-length of particle j.
 * @param pi First particle.
 * @param pj Second particle.
 * @param a Current scale factor.
 * @param H Current Hubble parameter.
 * @param time_base The time base used in order to convert integer to float
 * time.
 * @param ti_current The current time (in integer)
 * @param cosmo The #cosmology.
 * @param with_cosmology Are we running with cosmology?
 *
 */
__attribute__((always_inline)) INLINE static void runner_iact_nonsym_diffusion(
    const float r2, const float dx[3], const float hi, const float hj,
    struct part *restrict pi, struct part *restrict pj, const float a,
    const float H, const float time_base, const integertime_t t_current,
    const struct cosmology *cosmo, const int with_cosmology) {

  struct chemistry_part_data *chi = &pi->chemistry_data;
  struct chemistry_part_data *chj = &pj->chemistry_data;

  if ((chi->diff_coef > 0.f || chj->diff_coef > 0.f) && r2 > 0.f) {

    /* Get masses and physical densities */
    const float mi = hydro_get_mass(pi);
    const float mj = hydro_get_mass(pj);
    const float rhoi = hydro_get_physical_density(pi, cosmo);
    const float rhoj = hydro_get_physical_density(pj, cosmo);

    float wi, wj, dwi_dx, dwj_dx;

    /* Get comoving r and physical 1/r */
    const float r = sqrtf(r2);
    const float r_phys_inv = cosmo->a_inv / r;

    /* Physical smoothing lengths: h_phys = a * h => 1 / h_phys = a_inv / h */
    const float hi_inv = 1.0f / hi;
    const float hj_inv = 1.0f / hj;
    const float hi_phys_inv = cosmo->a_inv * hi_inv;
    const float hj_phys_inv = cosmo->a_inv * hj_inv;
    const float hi_phys_inv_dim_plus_one = pow_dimension_plus_one(hi_phys_inv);
    const float hj_phys_inv_dim_plus_one = pow_dimension_plus_one(hj_phys_inv);

    /* Compute the kernel derivatives for pi and pj */
    const float xi = r * hi_inv;
    kernel_deval(xi, &wi, &dwi_dx);
    const float xj = r * hj_inv;
    kernel_deval(xj, &wj, &dwj_dx);

    /* Symmetrized physical kernel gradient divided by physical distance */
    const float dW_bar_dr = 0.5f *
                            (dwi_dx * hi_phys_inv_dim_plus_one +
                             dwj_dx * hj_phys_inv_dim_plus_one) *
                            r_phys_inv;

    /* Symmetric pairwise diffusion prefactor for d(metal_mass)/dt following
     * Shen et al. (2010) */
    const float coef = 2.f * mi * mj * (chi->diff_coef + chj->diff_coef) /
                       (rhoi + rhoj) * dW_bar_dr;

    /* Compute the time derivative */
    const float inv_mi = 1.f / mi;
    const float inv_mj = 1.f / mj;
    for (int i = 0; i < GEAR_CHEMISTRY_ELEMENT_COUNT; i++) {
      const double mi_frac = chi->metal_mass[i] * inv_mi;
      const double mj_frac = chj->metal_mass[i] * inv_mj;
      const double delta = coef * (mi_frac - mj_frac);
      chi->metal_mass_dt[i] += delta;
    }
  }
}

#endif /* SWIFT_GEAR_DIFFUSION_CHEMISTRY_IACT_H */
