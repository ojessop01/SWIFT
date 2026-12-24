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
#include <pthread.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Local headers. */
#include "barrier.h"
#include "hashmap.h"
#include "lock.h"
#include "queue.h"
#include "scheduler.h"
#include "swift.h"
#include "threadpool.h"

/* 1. Verify lock_trylock returns non-zero without deadlocking when held. */
static void test_lock_trylock(void) {
  swift_lock_type l;
  if (lock_init(&l) != 0) error("lock_init failed");
  if (lock_lock(&l) != 0) error("lock_lock failed");
  if (lock_trylock(&l) == 0)
    error("lock_trylock succeeded on an already-locked lock");
  if (lock_unlock(&l) != 0) error("lock_unlock failed");
  if (lock_trylock(&l) != 0) error("lock_trylock failed on an unlocked lock");
  if (lock_unlock(&l) != 0) error("lock_unlock failed after trylock");
  if (lock_destroy(&l) != 0) error("lock_destroy failed");
}

/* 2. Verify swift_barrier_wait across many back-to-back generations. */
struct barrier_ctx {
  swift_barrier_t *barrier;
  int rounds;
  int nr_threads;
  volatile int *phase_counts;
};

static void *barrier_worker(void *arg) {
  struct barrier_ctx *ctx = (struct barrier_ctx *)arg;
  for (int r = 0; r < ctx->rounds; r++) {
    __atomic_fetch_add(&ctx->phase_counts[r], 1, __ATOMIC_RELAXED);
    swift_barrier_wait(ctx->barrier);
    if (__atomic_load_n(&ctx->phase_counts[r], __ATOMIC_ACQUIRE) !=
        ctx->nr_threads)
      error("Barrier phase %d saw %d threads instead of %d", r,
            ctx->phase_counts[r], ctx->nr_threads);
    swift_barrier_wait(ctx->barrier);
  }
  return NULL;
}

static void test_barrier_reuse(void) {
  const int nr_threads = 8;
  const int rounds = 100;
  swift_barrier_t b;
  if (swift_barrier_init(&b, NULL, nr_threads) != 0)
    error("swift_barrier_init failed");

  volatile int *phase_counts =
      (volatile int *)calloc((size_t)rounds, sizeof(int));
  if (phase_counts == NULL) error("Failed to allocate phase_counts");

  struct barrier_ctx ctx = {&b, rounds, nr_threads, phase_counts};
  pthread_t tids[8];
  for (int i = 0; i < nr_threads; i++) {
    if (pthread_create(&tids[i], NULL, barrier_worker, &ctx) != 0)
      error("pthread_create failed");
  }
  for (int i = 0; i < nr_threads; i++) {
    if (pthread_join(tids[i], NULL) != 0) error("pthread_join failed");
  }

  free((void *)phase_counts);
  if (swift_barrier_destroy(&b) != 0) error("swift_barrier_destroy failed");
}

/* 3. Verify 64-bit hashmap keys sharing identical low 32 bits do not collide
 * catastrophically and resolve accurately. */
static void test_hashmap_64bit_keys(void) {
  const int nkeys = 4096;
  hashmap_t m;
  hashmap_init(&m);

  for (int i = 0; i < nkeys; i++) {
    const hashmap_key_t key = ((uint64_t)(i + 1) << 32) | 0x12345678ULL;
    hashmap_value_t val;
    val.value_st = (long long)(i * 7 + 3);
    hashmap_put(&m, key, val);
  }

  /* Also check edge keys 0 and UINT64_MAX. */
  hashmap_value_t v0, vmax;
  v0.value_st = 42;
  vmax.value_st = 99;
  hashmap_put(&m, 0ULL, v0);
  hashmap_put(&m, UINT64_MAX, vmax);

  for (int i = 0; i < nkeys; i++) {
    const hashmap_key_t key = ((uint64_t)(i + 1) << 32) | 0x12345678ULL;
    hashmap_value_t *got = hashmap_lookup(&m, key);
    if (got == NULL || got->value_st != (long long)(i * 7 + 3))
      error("Hashmap lookup mismatch for 64-bit key %d", i);
  }
  hashmap_value_t *g0 = hashmap_lookup(&m, 0ULL);
  hashmap_value_t *gmax = hashmap_lookup(&m, UINT64_MAX);
  if (g0 == NULL || g0->value_st != 42) error("Hashmap lookup failed for 0");
  if (gmax == NULL || gmax->value_st != 99)
    error("Hashmap lookup failed for UINT64_MAX");

  /* Absent key sharing low 32 bits must return NULL. */
  const hashmap_key_t absent = ((uint64_t)(nkeys + 99) << 32) | 0x12345678ULL;
  if (hashmap_lookup(&m, absent) != NULL)
    error("Hashmap returned non-NULL for absent 64-bit key");

  hashmap_free(&m);
}

/* 4. Verify concurrent queue_insert / queue_gettask does not underflow
 * count_incoming or lose tasks. */
struct queue_stress_ctx {
  struct queue *q;
  struct task *tasks;
  int start;
  int end;
};

static void *queue_producer(void *arg) {
  struct queue_stress_ctx *ctx = (struct queue_stress_ctx *)arg;
  for (int i = ctx->start; i < ctx->end; i++) {
    queue_insert(ctx->q, &ctx->tasks[i]);
  }
  return NULL;
}

static void test_queue_concurrent(void) {
  const int ntasks = 2000;
  const int nprod = 4;
  struct task *tasks = (struct task *)calloc((size_t)ntasks, sizeof(*tasks));
  if (tasks == NULL) error("Failed to allocate tasks");
  for (int i = 0; i < ntasks; i++) {
    tasks[i].type = task_type_none;
    tasks[i].weight = 1;
    tasks[i].rank = 0;
  }

  struct queue q;
  queue_init(&q, tasks);

  pthread_t tids[4];
  struct queue_stress_ctx ctx[4];
  const int chunk = ntasks / nprod;
  for (int p = 0; p < nprod; p++) {
    ctx[p].q = &q;
    ctx[p].tasks = tasks;
    ctx[p].start = p * chunk;
    ctx[p].end = (p == nprod - 1) ? ntasks : (p + 1) * chunk;
    if (pthread_create(&tids[p], NULL, queue_producer, &ctx[p]) != 0)
      error("pthread_create failed for queue producer");
  }

  /* Concurrently drain tasks while producers insert. */
  int popped = 0;
  int guard = 0;
  while (popped < ntasks && guard < 10000000) {
    struct task *t = queue_gettask(&q, NULL, 0);
    if (t != NULL) {
      popped++;
    } else {
      guard++;
    }
  }
  for (int p = 0; p < nprod; p++) {
    if (pthread_join(tids[p], NULL) != 0) error("pthread_join failed");
  }
  while (popped < ntasks) {
    struct task *t = queue_gettask(&q, NULL, 0);
    if (t == NULL) break;
    popped++;
  }

  if (popped != ntasks)
    error("Expected %d tasks from queue, popped %d (count=%d incoming=%u)",
          ntasks, popped, q.count, q.count_incoming);
  if (q.count != 0 || q.count_incoming != 0)
    error("Queue not empty after draining (count=%d incoming=%u)", q.count,
          q.count_incoming);

  queue_clean(&q);
  free(tasks);
}

/* 5. Verify concurrent scheduler_addunlock across multiple unlocks buffer
 * doublings (scheduler_extend_unlocks). */
struct unlock_ctx {
  struct scheduler *s;
  struct task *tasks;
  int count;
};

static void *unlock_worker(void *arg) {
  struct unlock_ctx *ctx = (struct unlock_ctx *)arg;
  for (int i = 0; i < ctx->count; i++) {
    scheduler_addunlock(ctx->s, &ctx->tasks[0], &ctx->tasks[1]);
  }
  return NULL;
}

static void test_scheduler_unlock_growth(void) {
  const int nthreads = 8;
  const int per_thread = 1000;
  struct threadpool tp;
  threadpool_init(&tp, 2);

  struct engine e;
  struct space sp;
  memset(&e, 0, sizeof(e));
  memset(&sp, 0, sizeof(sp));
  sp.e = &e;

  struct scheduler s;
  memset(&s, 0, sizeof(s));
  /* Start with a tiny task/unlock capacity to force multiple doublings. */
  scheduler_init(&s, &sp, 4, 1, 0, 0, &tp);

  struct task *ta = scheduler_addtask(&s, task_type_none, task_subtype_none, 0,
                                      0, NULL, NULL);
  struct task *tb = scheduler_addtask(&s, task_type_none, task_subtype_none, 0,
                                      0, NULL, NULL);
  if (ta == NULL || tb == NULL) error("scheduler_addtask failed");

  struct unlock_ctx ctx = {&s, s.tasks, per_thread};
  pthread_t tids[8];
  for (int i = 0; i < nthreads; i++) {
    if (pthread_create(&tids[i], NULL, unlock_worker, &ctx) != 0)
      error("pthread_create failed for unlock worker");
  }
  for (int i = 0; i < nthreads; i++) {
    if (pthread_join(tids[i], NULL) != 0) error("pthread_join failed");
  }

  const size_t expected = (size_t)nthreads * (size_t)per_thread;
  if (s.nr_unlocks != expected)
    error("Expected %zu unlocks, got %zu", expected, s.nr_unlocks);
  if (s.completed_unlock_writes != expected)
    error("Expected %zu completed unlock writes, got %zu", expected,
          s.completed_unlock_writes);
  for (size_t i = 0; i < expected; i++) {
    if (s.unlocks[i] != tb) error("Corrupted unlock entry at index %zu", i);
  }

  scheduler_clean(&s);
  threadpool_clean(&tp);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_lock_trylock();
  test_barrier_reuse();
  test_hashmap_64bit_keys();
  test_queue_concurrent();
  test_scheduler_unlock_growth();

  message("All scheduler/locking regression checks passed.");
  return 0;
}
