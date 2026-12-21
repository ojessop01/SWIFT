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
 * @file testSplitTasks.c
 *
 * @brief Checks that splitting a hydro self task creates the tasks of the
 * progeny that only contain black holes.
 *
 * One progeny holds gas and another one a single black hole. The two are
 * neighbours, so the split must lead to a pair task between them, no matter in
 * which order the progeny are stored.
 */

/* Config parameters. */
#include <config.h>

/* Some standard headers. */
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "swift.h"

/**
 * @brief Allocate a zeroed cell of a given size.
 */
static struct cell *make_cell(const double loc[3], const double width) {

  struct cell *c = NULL;
  if (posix_memalign((void **)&c, cell_align, sizeof(struct cell)) != 0)
    error("Couldn't allocate the cell");
  bzero(c, sizeof(struct cell));

  for (int k = 0; k < 3; k++) {
    c->loc[k] = loc[k];
    c->width[k] = width;
  }
  c->dmin = width;
  return c;
}

/**
 * @brief Split the self task of a cell with one gas and one BH progeny.
 *
 * @param e The #engine.
 * @param tp The #threadpool.
 * @param ind_gas Index of the progeny containing the gas.
 * @param ind_bh Index of the progeny containing the black hole.
 *
 * @return 1 if the gas-BH pair task and the two self tasks were created.
 */
static int test_split(struct engine *e, struct threadpool *tp,
                      const int ind_gas, const int ind_bh) {

  const double loc[3] = {0., 0., 0.};
  struct cell *c = make_cell(loc, 1.);
  c->split = 1;
  c->hydro.count = space_subsize_self_hydro;
  c->black_holes.count = 1;

  const int ind[2] = {ind_gas, ind_bh};
  for (int k = 0; k < 2; k++) {
    const double loc_k[3] = {0.5 * ((ind[k] >> 2) & 1),
                             0.5 * ((ind[k] >> 1) & 1), 0.5 * (ind[k] & 1)};
    c->progeny[ind[k]] = make_cell(loc_k, 0.5);
    c->progeny[ind[k]]->parent = c;
  }
  struct cell *c_gas = c->progeny[ind_gas];
  struct cell *c_bh = c->progeny[ind_bh];
  c_gas->hydro.count = c->hydro.count;
  c_bh->black_holes.count = c->black_holes.count;

  struct scheduler s;
  bzero(&s, sizeof(struct scheduler));
  scheduler_init(&s, e->s, /*nr_tasks=*/100, /*nr_queues=*/1, /*flags=*/0,
                 /*nodeID=*/0, tp);
  scheduler_addtask(&s, task_type_self, task_subtype_density, 0, 0, c, NULL);
  scheduler_splittasks(&s, /*fof_tasks=*/0, /*verbose=*/0);

  /* Count the tasks we expect */
  int self_gas = 0, self_bh = 0, pair = 0;
  for (int i = 0; i < s.nr_tasks; i++) {
    const struct task *t = &s.tasks[i];
    if (t->type == task_type_self && t->ci == c_gas) self_gas++;
    if (t->type == task_type_self && t->ci == c_bh) self_bh++;
    if (t->type == task_type_pair && ((t->ci == c_gas && t->cj == c_bh) ||
                                      (t->ci == c_bh && t->cj == c_gas)))
      pair++;
  }

  message(
      "gas in progeny %d, BH in progeny %d: self(gas)=%d self(BH)=%d pair=%d",
      ind_gas, ind_bh, self_gas, self_bh, pair);

  scheduler_clean(&s);
  free(c_gas);
  free(c_bh);
  free(c);

  return self_gas == 1 && self_bh == 1 && pair == 1;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  /* Build the infrastructure */
  struct space space;
  bzero(&space, sizeof(struct space));
  for (int k = 0; k < 3; k++) space.dim[k] = 1.;

  struct engine engine;
  bzero(&engine, sizeof(struct engine));
  engine.policy = engine_policy_hydro | engine_policy_black_holes;
  engine.s = &space;
  space.e = &engine;

  struct threadpool tp;
  threadpool_init(&tp, /*num_threads=*/1);

  /* The first non-empty progeny is treated separately from the others when
   * splitting, so test both orderings. */
  int failed = 0;
  if (!test_split(&engine, &tp, /*ind_gas=*/0, /*ind_bh=*/7)) failed = 1;
  if (!test_split(&engine, &tp, /*ind_gas=*/7, /*ind_bh=*/0)) failed = 1;

  threadpool_clean(&tp);

  return failed;
}
