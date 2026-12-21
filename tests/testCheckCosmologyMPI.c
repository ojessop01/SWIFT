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
 * @file testCheckCosmologyMPI.c
 *
 * @brief Checks that the presence of background particles on any rank is
 * enough for space_check_cosmology() to accept matter components that do not
 * individually match the cosmology.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

#ifdef WITH_MPI

/* Values used for the cosmology */
#define OMEGA_B 0.05
#define OMEGA_CDM 0.25
#define RHO_CRIT 1.

int main(int argc, char *argv[]) {

  MPI_Init(&argc, &argv);

  int nr_nodes;
  MPI_Comm_rank(MPI_COMM_WORLD, &engine_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &nr_nodes);

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  cosmo.Omega_b = OMEGA_B;
  cosmo.Omega_cdm = OMEGA_CDM;
  cosmo.critical_density = RHO_CRIT;
  cosmo.H0 = 1.;
  cosmo.H = 1.;

  /* One particle per rank. The total mass is the one expected from the
   * cosmology, but it is all in dark matter as in a zoom simulation where most
   * of the volume is sampled by background particles. */
  struct gpart *gp = NULL;
  if (posix_memalign((void **)&gp, gpart_align, sizeof(struct gpart)) != 0)
    error("Couldn't allocate the gpart");
  bzero(gp, sizeof(struct gpart));
  gp->mass = (OMEGA_B + OMEGA_CDM) * RHO_CRIT / nr_nodes;

  struct space s;
  bzero(&s, sizeof(struct space));
  for (int k = 0; k < 3; k++) s.dim[k] = 1.;
  s.gparts = gp;
  s.nr_gparts = 1;

  /* Only one of the ranks has a background particle. The check aborts if the
   * background particles are not found. */
  for (int rank = 0; rank < nr_nodes; rank++) {
    gp->type = (engine_rank == rank) ? swift_type_dark_matter_background
                                     : swift_type_dark_matter;
    if (engine_rank == 0) message("Background particle on rank %d", rank);
    space_check_cosmology(&s, &cosmo, /*with_hydro=*/1, engine_rank,
                          /*check_neutrinos=*/0);
  }

  free(gp);

  MPI_Finalize();
  return 0;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with MPI support, nothing to test.\n");
  return 0;
}

#endif /* WITH_MPI */
