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
 * @file testMagneticUnits.c
 *
 * @brief Checks the units of the magnetic helicities.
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

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  float velocity[5], field[5], cross_helicity[5];
  units_get_base_unit_exponents_array(velocity, UNIT_CONV_VELOCITY);
  units_get_base_unit_exponents_array(field, UNIT_CONV_MAGNETIC_FIELD);
  units_get_base_unit_exponents_array(cross_helicity,
                                      UNIT_CONV_MAGNETIC_CROSS_HELICITY);

  /* The cross helicity is v . B */
  int failed = 0;
  for (int i = 0; i < 5; ++i) {
    message("Base unit %d: exponent=%f expected=%f", i, cross_helicity[i],
            velocity[i] + field[i]);
    if (cross_helicity[i] != velocity[i] + field[i]) failed = 1;
  }

  return failed;
}
