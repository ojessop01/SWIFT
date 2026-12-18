/*******************************************************************************
 * This file is part of SWIFT.
 * Copyright (c) 2016 Matthieu Schaller (schaller@strw.leidenuniv.nl)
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

/* This object's header. */
#include "mesh_gravity_sort.h"

/* Local includes. */
#include "align.h"
#include "error.h"
#include "row_major_id.h"
#include "threadpool.h"

/**
 * @brief Choose chunk count for lock-free two-pass parallel bucket sorting.
 *
 * Caps the per-chunk histogram table to ~16 MiB and ensures the prefix-sum
 * pass stays negligible relative to the number of elements being sorted.
 */
static int bucket_sort_nchunks(const struct threadpool *tp, const size_t count,
                               const size_t stride) {
  if (tp->num_threads <= 1 || count < 4096 || stride == 0) return 1;
  int nchunks = tp->num_threads;
  const size_t max_by_work = count / (4u * stride);
  const size_t max_by_mem = (2u * 1024u * 1024u) / stride;
  size_t limit = (max_by_work < max_by_mem) ? max_by_work : max_by_mem;
  if (limit < 1u) limit = 1u;
  if ((size_t)nchunks > limit) nchunks = (int)limit;
  if ((size_t)nchunks > count) nchunks = (int)count;
  return nchunks;
}

/**
 * @brief Convert per-chunk histograms [nchunks][stride] into disjoint
 * per-chunk write cursors and (optionally) per-bucket starting offsets.
 */
static size_t bucket_sort_prefix_sum(size_t *chunk_offsets, const int nchunks,
                                     const int N, const size_t stride,
                                     size_t *bucket_offsets) {
  size_t running = 0;
  for (int b = 0; b < N; ++b) {
    if (bucket_offsets != NULL) bucket_offsets[b] = running;
    for (int c = 0; c < nchunks; ++c) {
      const size_t slot = (size_t)c * stride + (size_t)b;
      const size_t cnt = chunk_offsets[slot];
      chunk_offsets[slot] = running;
      running += cnt;
    }
  }
  return running;
}

#ifdef SWIFT_DEBUG_CHECKS
#define CHECK_BUCKET_BOUNDS(b, N) \
  if ((b) < 0 || (b) >= (N)) error("Invalid bucket index %d (N=%d)", (b), (N))
#else
#define CHECK_BUCKET_BOUNDS(b, N) ((void)0)
#endif

/* Generate lock-free two-pass (private chunk histogram + parallel stable
 * scatter) bucket-sort helpers for each (key, value) type and bucket key. */
#define DEFINE_BUCKET_SORT_HELPERS(SUFFIX, TYPE, BUCKET_EXPR)                  \
  struct bucket_sort_##SUFFIX##_data {                                         \
    const TYPE *array_in;                                                      \
    TYPE *array_out;                                                           \
    size_t count;                                                              \
    size_t stride;                                                             \
    int N;                                                                     \
    int nchunks;                                                               \
    size_t *chunk_offsets;                                                     \
  };                                                                           \
                                                                               \
  static void bucket_sort_##SUFFIX##_count(void *map_data, int num_elements,   \
                                           void *extra_data) {                 \
    const int *chunk_ids = (const int *)map_data;                              \
    struct bucket_sort_##SUFFIX##_data *data =                                 \
        (struct bucket_sort_##SUFFIX##_data *)extra_data;                      \
    const TYPE *const array_in = data->array_in;                               \
    const size_t count = data->count;                                          \
    const size_t stride = data->stride;                                        \
    const int N = data->N;                                                     \
    (void)N;                                                                   \
    const size_t nchunks = (size_t)data->nchunks;                              \
    for (int idx = 0; idx < num_elements; ++idx) {                             \
      const size_t c = (size_t)chunk_ids[idx];                                 \
      const size_t lo = (count * c) / nchunks;                                 \
      const size_t hi = (count * (c + 1)) / nchunks;                           \
      size_t *const my_counts = data->chunk_offsets + c * stride;              \
      for (size_t i = lo; i < hi; ++i) {                                       \
        const TYPE *const elem = &array_in[i];                                 \
        const int bucket = (BUCKET_EXPR);                                      \
        CHECK_BUCKET_BOUNDS(bucket, N);                                        \
        my_counts[bucket]++;                                                   \
      }                                                                        \
    }                                                                          \
  }                                                                            \
                                                                               \
  static void bucket_sort_##SUFFIX##_scatter(void *map_data, int num_elements, \
                                             void *extra_data) {               \
    const int *chunk_ids = (const int *)map_data;                              \
    struct bucket_sort_##SUFFIX##_data *data =                                 \
        (struct bucket_sort_##SUFFIX##_data *)extra_data;                      \
    const TYPE *const array_in = data->array_in;                               \
    TYPE *const array_out = data->array_out;                                   \
    const size_t count = data->count;                                          \
    const size_t stride = data->stride;                                        \
    const int N = data->N;                                                     \
    (void)N;                                                                   \
    const size_t nchunks = (size_t)data->nchunks;                              \
    for (int idx = 0; idx < num_elements; ++idx) {                             \
      const size_t c = (size_t)chunk_ids[idx];                                 \
      const size_t lo = (count * c) / nchunks;                                 \
      const size_t hi = (count * (c + 1)) / nchunks;                           \
      size_t *const my_offsets = data->chunk_offsets + c * stride;             \
      for (size_t i = lo; i < hi; ++i) {                                       \
        const TYPE *const elem = &array_in[i];                                 \
        const int bucket = (BUCKET_EXPR);                                      \
        array_out[my_offsets[bucket]++] = *elem;                               \
      }                                                                        \
    }                                                                          \
  }                                                                            \
                                                                               \
  static void bucket_sort_##SUFFIX##_run(                                      \
      const TYPE *array_in, const size_t count, const int N,                   \
      struct threadpool *tp, TYPE *array_out, size_t *bucket_offsets) {        \
    if (count == 0 || N == 0) {                                                \
      if (N > 0 && bucket_offsets != NULL)                                     \
        memset(bucket_offsets, 0, (size_t)N * sizeof(size_t));                 \
      return;                                                                  \
    }                                                                          \
    /* Pad per-chunk row stride to 64-byte cache lines to prevent false        \
     * sharing when N is small. */                                             \
    const size_t stride = ((size_t)N + 7u) & ~(size_t)7u;                      \
    const int nchunks = bucket_sort_nchunks(tp, count, stride);                \
    size_t *chunk_offsets =                                                    \
        (size_t *)calloc((size_t)nchunks * stride, sizeof(size_t));            \
    int *chunk_ids = (int *)malloc((size_t)nchunks * sizeof(int));             \
    if (chunk_offsets == NULL || chunk_ids == NULL)                            \
      error("Failed to allocate bucket sort workspace.");                      \
    for (int c = 0; c < nchunks; ++c) chunk_ids[c] = c;                        \
    struct bucket_sort_##SUFFIX##_data data;                                   \
    data.array_in = array_in;                                                  \
    data.array_out = array_out;                                                \
    data.count = count;                                                        \
    data.stride = stride;                                                      \
    data.N = N;                                                                \
    data.nchunks = nchunks;                                                    \
    data.chunk_offsets = chunk_offsets;                                        \
    if (nchunks == 1) {                                                        \
      bucket_sort_##SUFFIX##_count(chunk_ids, 1, &data);                       \
    } else {                                                                   \
      threadpool_map(tp, bucket_sort_##SUFFIX##_count, chunk_ids, nchunks,     \
                     sizeof(int), 1, &data);                                   \
    }                                                                          \
    const size_t total = bucket_sort_prefix_sum(chunk_offsets, nchunks, N,     \
                                                stride, bucket_offsets);       \
    if (total != count) error("Bucket count is not matching");                 \
    if (nchunks == 1) {                                                        \
      bucket_sort_##SUFFIX##_scatter(chunk_ids, 1, &data);                     \
    } else {                                                                   \
      threadpool_map(tp, bucket_sort_##SUFFIX##_scatter, chunk_ids, nchunks,   \
                     sizeof(int), 1, &data);                                   \
    }                                                                          \
    free(chunk_ids);                                                           \
    free(chunk_offsets);                                                       \
  }

DEFINE_BUCKET_SORT_HELPERS(rho, struct mesh_key_value_rho,
                           get_xcoord_from_padded_row_major_id(elem->key, N))

DEFINE_BUCKET_SORT_HELPERS(pot, struct mesh_key_value_pot,
                           get_xcoord_from_padded_row_major_id(elem->key, N))

DEFINE_BUCKET_SORT_HELPERS(pot_index, struct mesh_key_value_pot,
                           cell_index_extract_patch_index(elem->cell_index))

void bucket_sort_mesh_key_value_rho(const struct mesh_key_value_rho *array_in,
                                    const size_t count, const int N,
                                    struct threadpool *tp,
                                    struct mesh_key_value_rho *array_out,
                                    size_t *bucket_offsets) {
  bucket_sort_rho_run(array_in, count, N, tp, array_out, bucket_offsets);
#ifdef SWIFT_DEBUG_CHECKS
  if (count > 0) {
    int last_mesh_x = get_xcoord_from_padded_row_major_id(array_out[0].key, N);
    for (size_t i = 1; i < count; ++i) {
      const int mesh_x =
          get_xcoord_from_padded_row_major_id(array_out[i].key, N);
      if (mesh_x < last_mesh_x) error("Unsorted array!");
      last_mesh_x = mesh_x;
    }
  }
#endif
}

void bucket_sort_mesh_key_value_pot(const struct mesh_key_value_pot *array_in,
                                    const size_t count, const int N,
                                    struct threadpool *tp,
                                    struct mesh_key_value_pot *array_out,
                                    size_t *bucket_offsets) {
  bucket_sort_pot_run(array_in, count, N, tp, array_out, bucket_offsets);
#ifdef SWIFT_DEBUG_CHECKS
  if (count > 0) {
    int last_mesh_x = get_xcoord_from_padded_row_major_id(array_out[0].key, N);
    for (size_t i = 1; i < count; ++i) {
      const int mesh_x =
          get_xcoord_from_padded_row_major_id(array_out[i].key, N);
      if (mesh_x < last_mesh_x) error("Unsorted array!");
      last_mesh_x = mesh_x;
    }
  }
#endif
}

void bucket_sort_mesh_key_value_pot_index(
    const struct mesh_key_value_pot *array_in, const size_t count, const int N,
    struct threadpool *tp, struct mesh_key_value_pot *array_out) {
  bucket_sort_pot_index_run(array_in, count, N, tp, array_out, NULL);
}
