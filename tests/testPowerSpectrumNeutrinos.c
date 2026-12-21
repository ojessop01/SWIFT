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
 * @file testPowerSpectrumNeutrinos.c
 *
 * @brief Checks the shot noise of the power spectra of one half of the
 * neutrinos.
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

#if defined(HAVE_FFTW) && !defined(NEUTRINO_NONE)

/**
 * @brief Read a power spectrum and return the ratio of the shot noise given
 * in the file and of the total power.
 *
 * @param name The name of the file.
 */
static double get_ratio(const char *name) {

  FILE *file = fopen(name, "r");
  if (file == NULL) error("Failed to open the file %s", name);

  char line[1024];
  double sum_shot = 0., sum_power = 0.;
  while (fgets(line, sizeof(line), file) != NULL) {
    double z, k, power, shot;
    if (line[0] == '#') continue;
    if (sscanf(line, "%lf %lf %lf %lf", &z, &k, &power, &shot) != 4) continue;
    sum_shot += shot;
    sum_power += power + shot;
  }
  fclose(file);
  return sum_shot / sum_power;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  srand(1234);

  struct swift_params *params =
      (struct swift_params *)malloc(sizeof(struct swift_params));
  if (params == NULL) error("Failed to allocate the parameters.");
  parser_init("", params);
  parser_set_param(params, "PowerSpectrum:grid_side_length:32");
  parser_set_param(params, "PowerSpectrum:num_folds:1");
  parser_set_param(params,
                   "PowerSpectrum:requested_spectra:[neutrino-neutrino, "
                   "neutrino0-neutrino0, neutrino1-neutrino1]");
  struct power_spectrum_data pow_data;
  bzero(&pow_data, sizeof(struct power_spectrum_data));
  power_spectrum_init(&pow_data, params, /*nr_threads=*/1);

  /* Neutrinos at random positions, i.e. only shot noise */
  const int count = 40000;
  struct gpart *gparts = NULL;
  if (posix_memalign((void **)&gparts, gpart_align,
                     count * sizeof(struct gpart)) != 0)
    error("Failed to allocate the particles");
  bzero(gparts, count * sizeof(struct gpart));
  for (int i = 0; i < count; ++i) {
    gparts[i].type = swift_type_neutrino;
    gparts[i].id_or_neg_offset = i;
    gparts[i].mass = 1.f;
    gparts[i].time_bin = 1;
    for (int k = 0; k < 3; ++k) gparts[i].x[k] = rand() / (RAND_MAX + 1.);
  }

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.Omega_cdm = 1.;
  cosmo.critical_density_0 = count;
  struct unit_system us;
  units_init_cgs(&us);
  struct phys_const phys_const;
  bzero(&phys_const, sizeof(struct phys_const));
  phys_const.const_electron_volt = 1.;
  struct neutrino_props neutrino_props;
  bzero(&neutrino_props, sizeof(struct neutrino_props));

  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));
  c->nodeID = engine_rank;
  c->width[0] = c->width[1] = c->width[2] = 1.;
  c->grav.count = count;
  c->grav.parts = gparts;

  struct engine e;
  bzero(&e, sizeof(struct engine));
  int local_cell = 0;
  struct space s;
  bzero(&s, sizeof(struct space));
  s.e = &e;
  s.periodic = 1;
  s.dim[0] = s.dim[1] = s.dim[2] = 1.;
  s.cdim[0] = s.cdim[1] = s.cdim[2] = 1;
  s.width[0] = s.width[1] = s.width[2] = 1.;
  s.nr_cells = 1;
  s.cells_top = c;
  s.gparts = gparts;
  s.nr_gparts = count;
  s.local_cells_top = &local_cell;
  s.nr_local_cells = 1;
  s.local_cells_with_particles_top = &local_cell;
  s.nr_local_cells_with_particles = 1;
  e.s = &s;
  e.cosmology = &cosmo;
  e.internal_units = &us;
  e.physical_constants = &phys_const;
  e.neutrino_properties = &neutrino_props;
  e.ti_current = 8;
  threadpool_init(&e.threadpool, 1);

  calc_all_power_spectra(&pow_data, &s, &e.threadpool, /*verbose=*/0);

  const char *names[3] = {"power_spectra/power_neutrino_0000.txt",
                          "power_spectra/power_neutrino0_0000.txt",
                          "power_spectra/power_neutrino1_0000.txt"};
  int failed = 0;
  for (int i = 0; i < 3; ++i) {
    const double ratio = get_ratio(names[i]);
    message("%s: shot noise / total power=%f expected=%f", names[i], ratio, 1.);
    if (fabs(ratio - 1.) > 0.1) failed = 1;
  }

  threadpool_clean(&e.threadpool);
  power_clean(&pow_data);
  free(c);
  free(gparts);
  free(params);
  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using FFTW or the neutrinos, nothing to test.\n");
  return 77;
}

#endif
