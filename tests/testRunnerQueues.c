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
 * @file testRunnerQueues.c
 *
 * @brief Checks that the runners use existing queues when they are pinned to a
 * subset of the cores of the node.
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
#include <sched.h>

#if defined(HAVE_SETAFFINITY) && !defined(WITH_CSDS)

#define NUM_THREADS 4
#define NUM_QUEUES 2

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Only use the last cores available, as if other ranks used the first ones.
   * This has to be done before the first call to the engine. */
  cpu_set_t all, last;
  CPU_ZERO(&all);
  CPU_ZERO(&last);
  if (sched_getaffinity(0, sizeof(cpu_set_t), &all) != 0)
    error("Failed to get the affinity");
  int num_cores = 0, first_core = -1;
  for (int c = CPU_SETSIZE - 1; c >= 0 && num_cores < NUM_THREADS; --c) {
    if (CPU_ISSET(c, &all)) {
      CPU_SET(c, &last);
      first_core = c;
      ++num_cores;
    }
  }
  if (num_cores < NUM_THREADS || first_core < NUM_THREADS) {
    message("Not enough cores to run the test");
    return 77;
  }
  if (sched_setaffinity(0, sizeof(cpu_set_t), &last) != 0)
    error("Failed to set the affinity");

  /* Configure an engine with fewer queues than threads. We use the mode for the
   * stand-alone FOF as it does not need the physics modules. */
  struct swift_params *params =
      (struct swift_params *)calloc(1, sizeof(struct swift_params));
  struct engine *e = (struct engine *)calloc(1, sizeof(struct engine));
  struct space *s = (struct space *)calloc(1, sizeof(struct space));
  if (params == NULL || e == NULL || s == NULL)
    error("Failed to allocate the engine");
  char param[32];
  sprintf(param, "Scheduler:nr_queues:%d", NUM_QUEUES);
  parser_set_param(params, param);
  e->s = s;
  e->policy = engine_policy_setaffinity;
  engine_config(/*restart=*/0, /*fof=*/1, e, params, /*nr_nodes=*/1,
                /*nodeID=*/0, NUM_THREADS, /*nr_pool_threads=*/1,
                /*with_aff=*/1, /*verbose=*/0, /*restart_dir=*/NULL,
                /*restart_file=*/NULL, /*reparttype=*/NULL);

  /* Check the queues. The threads are still waiting for the first launch and
   * end with the program. */
  int failed = 0, count[NUM_QUEUES] = {0};
  for (int k = 0; k < NUM_THREADS; ++k) {
    const int qid = e->runners[k].qid;
    message("Runner %d on core %d: queue %d (number of queues: %d)", k,
            e->runners[k].cpuid, qid, NUM_QUEUES);
    if (qid < 0 || qid >= NUM_QUEUES)
      failed = 1;
    else
      ++count[qid];
  }

  /* All the queues should have the same number of runners */
  for (int k = 0; k < NUM_QUEUES; ++k)
    if (count[k] != NUM_THREADS / NUM_QUEUES) failed = 1;

  return failed;
}

#else

int main(int argc, char *argv[]) {
  printf("Cannot set the affinity of the threads, nothing to test.\n");
  return 77;
}

#endif
