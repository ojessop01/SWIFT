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
 * @file testLustreStore.c
 *
 * @brief Checks that no OSTs are found if SWIFT is not compiled with the Lustre
 * API.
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
#include "swift_lustre_api.h"

#if !defined(HAVE_LUSTREAPI)

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* This is on the stack and not initialised when writing the snapshots */
  struct swift_ost_store ost_infos;
  memset(&ost_infos, 0x11, sizeof(struct swift_ost_store));

  char filename[] = "./testLustreStore.hdf5";
  swift_ost_select(&ost_infos, filename, /*minfree=*/0, /*writetest=*/0,
                   /*verbose=*/0);

  message("Number of OSTs: %d", ost_infos.count);
  return ost_infos.count != 0;
}

#else

int main(int argc, char *argv[]) {
  printf("Compiled with the Lustre API, nothing to test.\n");
  return 77;
}

#endif
