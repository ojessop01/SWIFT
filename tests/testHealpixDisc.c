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
 * @file testHealpixDisc.c
 *
 * @brief Checks the pixels found by healpix_query_disc_range() against a loop
 * over all the pixels of the map.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "lightcone/healpix_util.h"
#include "swift.h"

#ifdef HAVE_CHEALPIX
#include <chealpix.h>

/* Resolution of the map */
#define NSIDE 16

/* Number of random directions */
#define N_TESTS 200

/**
 * @brief Compare the pixels in a disc to the brute-force ones.
 *
 * @return The number of pixels which are missing.
 */
static int count_missing(double vec[3], const double radius) {

  pixel_index_t pix_min, pix_max;
  int nr_ranges;
  struct pixel_range *range;
  healpix_query_disc_range(NSIDE, vec, radius, &pix_min, &pix_max, &nr_ranges,
                           &range);

  const int npix = 12 * NSIDE * NSIDE;
  char *found = (char *)calloc(npix, sizeof(char));
  if (found == NULL) error("Couldn't allocate the map");
  for (int i = 0; i < nr_ranges; i++)
    for (pixel_index_t pix = range[i].first; pix <= range[i].last; pix++)
      found[pix] = 1;

  /* Stay slightly within the disc to avoid any rounding issue */
  int count = 0;
  for (int pix = 0; pix < npix; pix++) {
    double x[3];
    pix2vec_ring64(NSIDE, pix, x);
    const double dot = x[0] * vec[0] + x[1] * vec[1] + x[2] * vec[2];
    if (dot > cos(0.999 * radius) && !found[pix]) count++;
  }

  free(found);
  free(range);
  return count;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  srand(1234);

  /* Directions close to the pole, such that some rings are within the disc. Use
   * the centres of the pixels first and then random ones. */
  int failed = 0;
  const double radius = 0.3;
  int missing_centres = 0, missing_random = 0;
  for (int pix = 0; pix < N_TESTS; pix++) {
    double vec[3];
    pix2vec_ring64(NSIDE, pix, vec);
    missing_centres += count_missing(vec, radius);
  }
  for (int i = 0; i < N_TESTS; i++) {
    const double z = random_uniform(0.95, 1.);
    const double phi = random_uniform(0., 2. * M_PI);
    double vec[3] = {sqrt(1. - z * z) * cos(phi), sqrt(1. - z * z) * sin(phi),
                     z};
    missing_random += count_missing(vec, radius);
  }

  message("Missing pixels for %d directions at the centre of a pixel: %d",
          N_TESTS, missing_centres);
  message("Missing pixels for %d random directions: %d", N_TESTS,
          missing_random);
  if (missing_centres > 0 || missing_random > 0) failed = 1;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("SWIFT was not compiled with HEALPix, nothing to test.\n");
  return 77;
}

#endif /* HAVE_CHEALPIX */
