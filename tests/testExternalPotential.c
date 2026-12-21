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
 * @file testExternalPotential.c
 *
 * @brief Checks that the acceleration, the potential and the potential energy
 * of the external potential SWIFT was compiled with are consistent.
 *
 * The acceleration has to be minus the gradient of both the potential given to
 * the particles and of the potential energy used for the statistics.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#if !defined(EXTERNAL_POTENTIAL_NONE) && !defined(EXTERNAL_POTENTIAL_AGAMA)

/* Number of positions tested */
#define N_TESTS 1000

/* Size of the region containing the positions, in kpc */
#define BOX_SIZE 20.

/* Displacement used to compute the gradients */
#define DELTA 0.05

/* Tolerance on the acceleration, relative to its norm */
#define TOLERANCE 0.02

/**
 * @brief Set the parameters of all the potentials.
 */
static void set_params(struct swift_params *params) {

  parser_init("", params);
  parser_set_param(params, "PointMassPotential:position:0,0,0");
  parser_set_param(params, "PointMassPotential:useabspos:1");
  parser_set_param(params, "PointMassPotential:mass:1.");
  parser_set_param(params, "PointMassPotential:softening:2.");
  parser_set_param(params, "IsothermalPotential:position:0,0,0");
  parser_set_param(params, "IsothermalPotential:useabspos:1");
  parser_set_param(params, "IsothermalPotential:vrot:200.");
  parser_set_param(params, "IsothermalPotential:epsilon:1.");
  parser_set_param(params, "HernquistPotential:position:0,0,0");
  parser_set_param(params, "HernquistPotential:useabspos:1");
  parser_set_param(params, "HernquistPotential:mass:100.");
  parser_set_param(params, "HernquistPotential:scalelength:10.");
  parser_set_param(params, "HernquistPotential:timestep_mult:0.01");
  parser_set_param(params, "HernquistPotential:epsilon:0.1");
  parser_set_param(params, "NFWPotential:position:0,0,0");
  parser_set_param(params, "NFWPotential:useabspos:1");
  parser_set_param(params, "NFWPotential:timestep_mult:0.01");
  parser_set_param(params, "NFWPotential:concentration:8.");
  parser_set_param(params, "NFWPotential:M_200:100.");
  parser_set_param(params, "NFWPotential:epsilon:0.1");
  parser_set_param(params, "NFWPotential:h:0.7");
  parser_set_param(params, "NFW_MNPotential:position:0,0,0");
  parser_set_param(params, "NFW_MNPotential:useabspos:1");
  parser_set_param(params, "NFW_MNPotential:timestep_mult:0.01");
  parser_set_param(params, "NFW_MNPotential:concentration:8.");
  parser_set_param(params, "NFW_MNPotential:M_200:100.");
  parser_set_param(params, "NFW_MNPotential:critical_density:1.4e-8");
  parser_set_param(params, "NFW_MNPotential:Mdisk:5.");
  parser_set_param(params, "NFW_MNPotential:Rdisk:3.");
  parser_set_param(params, "NFW_MNPotential:Zdisk:0.3");
  parser_set_param(params, "MWPotential2014Potential:position:0,0,0");
  parser_set_param(params, "MWPotential2014Potential:useabspos:1");
  parser_set_param(params, "MWPotential2014Potential:timestep_mult:0.01");
  parser_set_param(params, "MWPotential2014Potential:epsilon:0.01");
  parser_set_param(params,
                   "MWPotential2014Potential:potential_factors:0.4367,1.,0.5");
  parser_set_param(params, "DiscPatchPotential:surface_density:0.01");
  parser_set_param(params, "DiscPatchPotential:scale_height:5.");
  parser_set_param(params, "DiscPatchPotential:x_disc:0.");
  parser_set_param(params, "DiscPatchPotential:timestep_mult:0.01");
  parser_set_param(params, "SineWavePotential:amplitude:10.");
  parser_set_param(params, "ConstantPotential:g_cgs:1e-8,2e-8,-1e-8");
}

/**
 * @brief Compute the acceleration and potential at a given position.
 *
 * @param x The position.
 * @param pot The #external_potential.
 * @param phys_const The physical constants.
 * @param a (return) The acceleration (/G).
 * @param phi (return) The potential (/G) given to the particle.
 * @param energy (return) The potential energy per unit mass.
 */
static void evaluate(const double x[3], const struct external_potential *pot,
                     const struct phys_const *phys_const, double a[3],
                     double *phi, double *energy) {

  struct gpart gp;
  bzero(&gp, sizeof(struct gpart));
  gp.mass = 1.f;
  for (int k = 0; k < 3; k++) gp.x[k] = x[k];

  external_gravity_acceleration(/*time=*/0., pot, phys_const, &gp);
  for (int k = 0; k < 3; k++) a[k] = gp.a_grav[k];
  *phi = gravity_get_comoving_potential(&gp);
  *energy =
      external_gravity_get_potential_energy(/*time=*/0., pot, phys_const, &gp);
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Units of 10^10 Msun, kpc and km/s */
  struct unit_system us;
  units_init(&us, 1.98841e43, 3.08567758e21, 3.08567758e16, 1., 1.);

  struct swift_params *params = malloc(sizeof(struct swift_params));
  if (params == NULL) error("Couldn't allocate the parameters");
  set_params(params);

  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);
  const double G = phys_const.const_newton_G;

  struct space s;
  bzero(&s, sizeof(struct space));
  for (int k = 0; k < 3; k++) s.dim[k] = BOX_SIZE;

  struct external_potential pot;
  bzero(&pot, sizeof(struct external_potential));
  potential_init(params, &phys_const, &us, &s, &pot);
  potential_print(&pot);

  /* Use a smaller step for the sine wave as its wavelength is 1 */
#ifdef EXTERNAL_POTENTIAL_SINE_WAVE
  const double delta = 0.2 * DELTA;
#else
  const double delta = DELTA;
#endif

  srand(1234);

  int count_phi = 0, count_energy = 0;
  double max_error_phi = 0., max_error_energy = 0.;
  for (int n = 0; n < N_TESTS; n++) {

    /* Stay away from the centre, where the gradients are not well resolved */
    double x[3], r2 = 0.;
    do {
      r2 = 0.;
      for (int k = 0; k < 3; k++) {
        x[k] = random_uniform(-0.5 * BOX_SIZE, 0.5 * BOX_SIZE);
        r2 += x[k] * x[k];
      }
    } while (r2 < 1.);

    double a[3], phi, energy;
    evaluate(x, &pot, &phys_const, a, &phi, &energy);
    const double a_norm = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);

    /* Compute the gradients */
    double error_phi = 0., error_energy = 0.;
    for (int k = 0; k < 3; k++) {
      double x_m[3] = {x[0], x[1], x[2]}, x_p[3] = {x[0], x[1], x[2]};
      x_m[k] -= delta;
      x_p[k] += delta;
      double a_tmp[3], phi_m, phi_p, energy_m, energy_p;
      evaluate(x_m, &pot, &phys_const, a_tmp, &phi_m, &energy_m);
      evaluate(x_p, &pot, &phys_const, a_tmp, &phi_p, &energy_p);

      const double a_phi = -(phi_p - phi_m) / (2. * delta);
      const double a_energy = -(energy_p - energy_m) / (2. * delta * G);
      error_phi += (a_phi - a[k]) * (a_phi - a[k]);
      error_energy += (a_energy - a[k]) * (a_energy - a[k]);
    }
    error_phi = sqrt(error_phi) / a_norm;
    error_energy = sqrt(error_energy) / a_norm;

#ifdef EXTERNAL_POTENTIAL_SINE_WAVE
    /* The relative error is not defined close to the nodes */
    if (fabs(sin(2. * M_PI * x[0])) < 0.1) continue;
#endif

    if (error_phi > TOLERANCE) count_phi++;
    if (error_energy > TOLERANCE) count_energy++;
    max_error_phi = max(max_error_phi, error_phi);
    max_error_energy = max(max_error_energy, error_energy);
  }

  message("Potential: %d of %d positions inconsistent (max. rel. error: %e)",
          count_phi, N_TESTS, max_error_phi);
  message("Energy:    %d of %d positions inconsistent (max. rel. error: %e)",
          count_energy, N_TESTS, max_error_energy);

  free(params);

  return count_phi > 0 || count_energy > 0;
}

#else

int main(int argc, char *argv[]) {
  printf("No external potential to test.\n");
  return 77;
}

#endif
