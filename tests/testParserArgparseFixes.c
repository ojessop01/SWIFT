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
#include <fcntl.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "argparse.h"
#include "output_list.h"
/* clang-format on */

/* 1. Verify parser_read_file isolates per-file state across sequential calls
 * and safely skips comments longer than PARSER_MAX_LINE_SIZE. */
static void test_parser_state_isolation_and_long_comments(void) {
  char fname_a[256];
  char fname_b[256];
  snprintf(fname_a, sizeof(fname_a), "testParserFixA_%ld.yml", (long)getpid());
  snprintf(fname_b, sizeof(fname_b), "testParserFixB_%ld.yml", (long)getpid());

  FILE *fa = fopen(fname_a, "w");
  if (fa == NULL) error("Failed to create %s", fname_a);
  fprintf(fa, "SectionA:\n  alpha: 11\n");
  fclose(fa);

  FILE *fb = fopen(fname_b, "w");
  if (fb == NULL) error("Failed to create %s", fname_b);
  /* Write a >300-byte comment line followed by a clean section. Previously,
   * the comment tail was fed to parse_line() as a new YAML line and stale
   * static section state from file A leaked into file B. */
  fputc('#', fb);
  for (int i = 0; i < 320; i++) fputc('x', fb);
  fputc('\n', fb);
  fprintf(fb, "SectionB:\n  beta: 29\n");
  fclose(fb);

  struct swift_params pa, pb;
  parser_read_file(fname_a, &pa);
  parser_read_file(fname_b, &pb);

  remove(fname_a);
  remove(fname_b);

  if (parser_get_param_int(&pa, "SectionA:alpha") != 11)
    error("SectionA:alpha mismatch");
  if (pb.sectionCount != 1)
    error("Expected 1 section in file B, got %d", pb.sectionCount);
  if (parser_get_param_int(&pb, "SectionB:beta") != 29)
    error("SectionB:beta mismatch");
}

/* Helper: run argparse_parse in a child process and return whether it exited
 * cleanly with non-zero status (i.e. rejected invalid input without crashing).
 */
static int argparse_rejects_in_child(int argc, const char **argv) {
  fflush(stdout);
  fflush(stderr);
  const pid_t pid = fork();
  if (pid < 0) error("fork() failed");
  if (pid == 0) {
    const int devnull = open("/dev/null", O_WRONLY);
    if (devnull >= 0) {
      dup2(devnull, STDERR_FILENO);
      dup2(devnull, STDOUT_FILENO);
      close(devnull);
    }
    int n = 0;
    float f = 0.0f;
    struct argparse_option opts[] = {
        OPT_INTEGER('n', "num", &n, "integer", NULL, 0, 0),
        OPT_FLOAT('f', "flt", &f, "float", NULL, 0, 0),
        OPT_END(),
    };
    struct argparse ap;
    argparse_init(&ap, opts, NULL, 0);
    argparse_parse(&ap, argc, argv);
    _exit(0);
  }
  int status = 0;
  if (waitpid(pid, &status, 0) < 0) error("waitpid() failed");
  return WIFEXITED(status) && WEXITSTATUS(status) != 0;
}

/* 2. Verify argparse accepts valid int/float values and rejects empty strings,
 * missing option values, and LP64 int-overflow values cleanly. */
static void test_argparse_validation(void) {
  int n = 0;
  float f = 0.0f;
  struct argparse_option opts[] = {
      OPT_INTEGER('n', "num", &n, "integer", NULL, 0, 0),
      OPT_FLOAT('f', "flt", &f, "float", NULL, 0, 0),
      OPT_END(),
  };
  struct argparse ap;
  const char *good_argv[] = {"prog", "-n", "42", "-f", "2.5"};
  argparse_init(&ap, opts, NULL, 0);
  argparse_parse(&ap, 5, good_argv);
  if (n != 42 || fabsf(f - 2.5f) > 1e-6f)
    error("argparse valid parse failed: n=%d f=%g", n, f);

  /* Empty string previously parsed as 0 because s[0] == '\0'. */
  const char *empty_int[] = {"prog", "-n", ""};
  if (!argparse_rejects_in_child(3, empty_int))
    error("argparse failed to reject empty integer argument");

  const char *empty_flt[] = {"prog", "-f", ""};
  if (!argparse_rejects_in_child(3, empty_flt))
    error("argparse failed to reject empty float argument");

  /* Missing value previously continued into uninitialised endptr s. */
  const char *missing_int[] = {"prog", "-n"};
  if (!argparse_rejects_in_child(2, missing_int))
    error("argparse failed to reject missing integer value");

  /* Overflow past INT_MAX previously truncated silently on LP64. */
  const char *overflow_int[] = {"prog", "-n", "9999999999999"};
  if (!argparse_rejects_in_child(3, overflow_int))
    error("argparse failed to reject INT_MAX overflow");
}

/* 3. Verify output_list_read_file parses select-output + labels and
 * output_list_read_next_time initializes *ti_next = -1 when all outputs are
 * past time_end. */
static void test_output_list_fixes(void) {
  char fname[256];
  snprintf(fname, sizeof(fname), "testOutputList_%ld.txt", (long)getpid());
  FILE *fp = fopen(fname, "w");
  if (fp == NULL) error("Failed to create %s", fname);
  fprintf(fp, "# Time, Select Output, Label\n");
  fprintf(fp, "2.0, Default, 10\n");
  fprintf(fp, "3.0, Full, 20\n");
  fclose(fp);

  struct output_list *list =
      (struct output_list *)calloc(1, sizeof(struct output_list));
  if (list == NULL) error("calloc failed");
  list->output_list_on = 1;

  output_list_read_file(list, fname, /*cosmo=*/NULL);
  remove(fname);

  if (list->size != 2 || list->snapshot_labels[0] != 10 ||
      list->snapshot_labels[1] != 20)
    error("output_list_read_file parsed labels incorrectly");

  /* Engine ends at time_end = 1.0, before the first output at 2.0. Previously
   * *ti_next was left uninitialised and checked against max_nr_timesteps. */
  struct engine e;
  memset(&e, 0, sizeof(e));
  e.time_begin = 0.0;
  e.time_end = 1.0;
  e.time_base = 1.0 / (double)max_nr_timesteps;
  e.ti_current = 0;

  integertime_t ti_next = 123456;
  output_list_read_next_time(list, &e, "Snapshots", &ti_next);
  if (ti_next != -1)
    error("Expected ti_next == -1 when all outputs > time_end, got %lld",
          (long long)ti_next);

  output_list_clean(&list);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_parser_state_isolation_and_long_comments();
  test_argparse_validation();
  test_output_list_fixes();

  message("All parser, argparse, and output_list regression checks passed.");
  return 0;
}
