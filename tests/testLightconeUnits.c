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
 * @file testLightconeUnits.c
 *
 * @brief Checks the scale-factor exponents of the gas fields written by the
 * lightcones.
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

/* Not included by swift.h */
#include "lightcone/lightcone.h"
#include "lightcone/lightcone_particle_io.h"

#if defined(WITH_LIGHTCONE)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  struct lightcone_io_field_list list;
  lightcone_io_field_list_init(&list);
  lightcone_io_append_gas_output_fields(&list);

  /* All the lengths are comoving */
  int num_lengths = 0, failed = 0;
  for (struct lightcone_io_field *f = list.first; f != NULL; f = f->next) {
    if (f->units != UNIT_CONV_LENGTH) continue;
    message("%s: scale-factor exponent=%f expected=%f", f->name,
            f->scale_factor_exponent, 1.f);
    if (f->scale_factor_exponent != 1.f) failed = 1;
    ++num_lengths;
  }

  lightcone_io_field_list_clean(&list);
  return failed || num_lengths == 0;
}

#else

int main(int argc, char *argv[]) {
  printf("Not using the lightcones, nothing to test.\n");
  return 77;
}

#endif
