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
 * @file testParserInvalidLine.c
 *
 * @brief Checks that the parser refuses the lines of a parameter file that are
 * neither a parameter nor a section.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

/* Local headers. */
#include "swift.h"

/* Name of the file written by the test */
#define FILE_NAME "testParserInvalidLine.yml"

/**
 * @brief Read a parameter file containing a given line.
 *
 * The parser aborts when it finds an error, so this is done in another process.
 *
 * @param line The line to add to an otherwise valid file.
 * @param valid Is this line valid?
 *
 * @return 1 if the parser behaves as expected, 0 otherwise.
 */
static int test_line(const char *line, const int valid) {

  FILE *file = fopen(FILE_NAME, "w");
  if (file == NULL) error("Couldn't create the file '%s'", FILE_NAME);
  fprintf(file, "---\n");
  fprintf(file, "Cosmology:\n");
  fprintf(file, "  Omega_cdm: 0.25\n");
  fprintf(file, "%s\n", line);
  fprintf(file, "  h: 0.7   # A comment\n");
  fprintf(file, "...\n");
  fclose(file);

  fflush(stdout);
  const pid_t pid = fork();
  if (pid < 0) error("Couldn't create a new process");
  if (pid == 0) {
    struct swift_params *params = malloc(sizeof(struct swift_params));
    parser_read_file(FILE_NAME, params);
    const double h = parser_get_param_double(params, "Cosmology:h");
    _exit(h == 0.7 ? 0 : 2);
  }

  int status;
  waitpid(pid, &status, 0);
  const int accepted = WIFEXITED(status) && WEXITSTATUS(status) == 0;

  message("'%s' is %s, expected: %s", line, accepted ? "accepted" : "refused",
          valid ? "accepted" : "refused");
  return accepted == valid;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  int failed = 0;
  if (!test_line("  Omega_b: 0.05", 1)) failed = 1;
  if (!test_line("", 1)) failed = 1;
  if (!test_line("   ", 1)) failed = 1;
  if (!test_line("# Omega_b 0.05", 1)) failed = 1;
  if (!test_line("--- ", 1)) failed = 1;
  if (!test_line("  Omega_b 0.05", 0)) failed = 1;
  if (!test_line("  Omega_b = 0.05", 0)) failed = 1;

  remove(FILE_NAME);

  return failed;
}
