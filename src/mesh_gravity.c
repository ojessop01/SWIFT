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

#ifdef HAVE_FFTW
#include <fftw3.h>
#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)
#include <fftw3-mpi.h>
#endif
#endif

/* This object's header. */
#include "mesh_gravity.h"

/* Local includes. */
#include "active.h"
#include "debug.h"
#include "engine.h"
#include "error.h"
#include "gravity_properties.h"
#include "kernel_long_gravity.h"
#include "mesh_gravity_mpi.h"
#include "mesh_gravity_patch.h"
#include "neutrino.h"
#include "part.h"
#include "restart.h"
#include "row_major_id.h"
#include "runner.h"
#include "space.h"
#include "threadpool.h"

/* Standard includes */
#include <math.h>

#ifdef HAVE_FFTW

/**
 * @brief Shared data for parallel zeroing of a double array.
 */
struct mesh_zero_data {
  double *array;
  size_t count;
  int nchunks;
};

/**
 * @brief Threadpool mapper that zeroes a contiguous slice of a double array.
 */
static void mesh_zero_mapper(void *map_data, int num_elements,
                             void *extra_data) {
  const int *chunk_ids = (const int *)map_data;
  const struct mesh_zero_data *data = (const struct mesh_zero_data *)extra_data;
  const size_t count = data->count;
  const size_t nchunks = (size_t)data->nchunks;

  for (int idx = 0; idx < num_elements; ++idx) {
    const size_t c = (size_t)chunk_ids[idx];
    const size_t lo = (count * c) / nchunks;
    const size_t hi = (count * (c + 1)) / nchunks;
    if (hi > lo) memset(data->array + lo, 0, (hi - lo) * sizeof(double));
  }
}

/**
 * @brief Zero a double array in parallel using the threadpool.
 */
static void mesh_zero_parallel(struct threadpool *tp, double *array,
                               const size_t count) {
  if (count == 0) return;

  /* Avoid threadpool wake-up overhead for tiny arrays. */
  if (tp->num_threads <= 1 || count < 16384) {
    memset(array, 0, count * sizeof(double));
    return;
  }

  const int nchunks = tp->num_threads;
  int *chunk_ids = (int *)malloc((size_t)nchunks * sizeof(int));
  if (chunk_ids == NULL) error("Failed to allocate chunk_ids for mesh zero.");
  for (int c = 0; c < nchunks; ++c) chunk_ids[c] = c;

  struct mesh_zero_data zdata;
  zdata.array = array;
  zdata.count = count;
  zdata.nchunks = nchunks;

  threadpool_map(tp, mesh_zero_mapper, chunk_ids, nchunks, sizeof(int), 1,
                 &zdata);
  free(chunk_ids);
}

/**
 * @brief Interpolate a value to a mesh using CIC.
 *
 * @param mesh The mesh to write to
 * @param N The side-length of the mesh
 * @param i The index of the cell along x
 * @param j The index of the cell along y
 * @param k The index of the cell along z
 * @param tx First CIC coefficient along x
 * @param ty First CIC coefficient along y
 * @param tz First CIC coefficient along z
 * @param dx Second CIC coefficient along x
 * @param dy Second CIC coefficient along y
 * @param dz Second CIC coefficient along z
 * @param value The value to interpolate.
 */
__attribute__((always_inline)) INLINE static void CIC_set(
    double *mesh, const int N, const int i, const int j, const int k,
    const double tx, const double ty, const double tz, const double dx,
    const double dy, const double dz, const double value) {

  /* Classic CIC interpolation */
  atomic_add_d(&mesh[row_major_id_periodic(i + 0, j + 0, k + 0, N)],
               value * tx * ty * tz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 0, j + 0, k + 1, N)],
               value * tx * ty * dz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 0, j + 1, k + 0, N)],
               value * tx * dy * tz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 0, j + 1, k + 1, N)],
               value * tx * dy * dz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 1, j + 0, k + 0, N)],
               value * dx * ty * tz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 1, j + 0, k + 1, N)],
               value * dx * ty * dz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 1, j + 1, k + 0, N)],
               value * dx * dy * tz);
  atomic_add_d(&mesh[row_major_id_periodic(i + 1, j + 1, k + 1, N)],
               value * dx * dy * dz);
}

/**
 * @brief Assigns a given #gpart to a density mesh using the CIC method.
 *
 * @param gp The #gpart.
 * @param rho The density mesh.
 * @param N the size of the mesh along one axis.
 * @param fac The width of a mesh cell.
 * @param dim The dimensions of the simulation box.
 * @param nu_model Struct with neutrino constants
 */
INLINE static void gpart_to_mesh_CIC(const struct gpart *gp, double *rho,
                                     const int N, const double fac,
                                     const double dim[3],
                                     const struct neutrino_model *nu_model) {

  /* Box wrap the multipole's position */
  const double pos_x = box_wrap(gp->x[0], 0., dim[0]);
  const double pos_y = box_wrap(gp->x[1], 0., dim[1]);
  const double pos_z = box_wrap(gp->x[2], 0., dim[2]);

  /* Workout the CIC coefficients */
  int i = (int)(fac * pos_x);
  if (i >= N) i = N - 1;
  const double dx = fac * pos_x - i;
  const double tx = 1. - dx;

  int j = (int)(fac * pos_y);
  if (j >= N) j = N - 1;
  const double dy = fac * pos_y - j;
  const double ty = 1. - dy;

  int k = (int)(fac * pos_z);
  if (k >= N) k = N - 1;
  const double dz = fac * pos_z - k;
  const double tz = 1. - dz;

#ifdef SWIFT_DEBUG_CHECKS
  if (gp->time_bin == time_bin_not_created)
    error("Found an extra particle in mesh CIC.");

  if (i < 0 || i >= N) error("Invalid gpart position in x");
  if (j < 0 || j >= N) error("Invalid gpart position in y");
  if (k < 0 || k >= N) error("Invalid gpart position in z");
#endif

  /* Compute weight (for neutrino delta-f weighting) */
  double weight = 1.0;
  if (gp->type == swift_type_neutrino)
    gpart_neutrino_weight_mesh_only(gp, nu_model, &weight);

  const double mass = gp->mass;
  const double value = mass * weight;

  /* CIC ! */
  CIC_set(rho, N, i, j, k, tx, ty, tz, dx, dy, dz, value);
}

/**
 * @brief Assigns all the #gpart of a #cell to a density mesh using the CIC
 * method.
 *
 * @param c The #cell.
 * @param rho The density mesh.
 * @param N the size of the mesh along one axis.
 * @param fac The width of a mesh cell.
 * @param dim The dimensions of the simulation box.
 * @param nu_model Struct with neutrino constants
 */
void cell_gpart_to_mesh_CIC(const struct cell *c, double *rho, const int N,
                            const double fac, const double dim[3],
                            const struct neutrino_model *nu_model) {

  const int gcount = c->grav.count;
  const struct gpart *gparts = c->grav.parts;

  /* Assign all the gpart of that cell to the mesh */
  for (int i = 0; i < gcount; ++i) {
    if (gparts[i].time_bin == time_bin_inhibited) continue;
    gpart_to_mesh_CIC(&gparts[i], rho, N, fac, dim, nu_model);
  }
}

/**
 * @brief Shared information about the mesh to be used by all the threads in the
 * pool.
 */
struct cic_mapper_data {
  const struct cell *cells;
  double *rho;
  double *potential;
  int N;
  int use_local_patches;
  double fac;
  double dim[3];
  float const_G;
  struct neutrino_model *nu_model;
};

void gpart_to_mesh_CIC_mapper(void *map_data, int num, void *extra) {

  const struct cic_mapper_data *data = (struct cic_mapper_data *)extra;
  double *rho = data->rho;
  const int N = data->N;
  const double fac = data->fac;
  const double dim[3] = {data->dim[0], data->dim[1], data->dim[2]};
  const struct neutrino_model *nu_model = data->nu_model;

  /* Pointer to the chunk to be processed */
  const struct gpart *gparts = (const struct gpart *)map_data;

  for (int i = 0; i < num; ++i) {
    if (gparts[i].time_bin == time_bin_inhibited) continue;
    gpart_to_mesh_CIC(&gparts[i], rho, N, fac, dim, nu_model);
  }
}

/**
 * @brief Threadpool mapper function for the mesh CIC assignment of a cell.
 *
 * @param map_data A chunk of the list of local cells.
 * @param num The number of cells in the chunk.
 * @param extra The information about the mesh and cells.
 */
void cell_gpart_to_mesh_CIC_mapper(void *map_data, int num, void *extra) {

  /* Unpack the shared information */
  const struct cic_mapper_data *data = (struct cic_mapper_data *)extra;
  const struct cell *cells = data->cells;
  double *rho = data->rho;
  const int N = data->N;
  const double fac = data->fac;
  const double dim[3] = {data->dim[0], data->dim[1], data->dim[2]};
  const struct neutrino_model *nu_model = data->nu_model;

  /* Pointer to the chunk to be processed */
  int *local_cells = (int *)map_data;

  /* A temporary patch of the global mesh */
  struct pm_mesh_patch patch;

  /* Loop over the elements assigned to this thread */
  for (int i = 0; i < num; ++i) {

    /* Pointer to local cell */
    const struct cell *c = &cells[local_cells[i]];

    /* Skip empty cells */
    if (c->grav.count == 0) continue;

    if (data->use_local_patches) {

      /* Do a CIC interpolation of all the particles in this cell onto
         the local patch (allocates memory in the patch) */
      accumulate_cell_to_local_patch(N, fac, dim, c, &patch, nu_model);

      /* Copy the local patch values back onto the global mesh */
      pm_add_patch_to_global_mesh(rho, &patch);

      /* Free the allocated memory */
      pm_mesh_patch_clean(&patch);

    } else {

      /* Assign this cell's content directly atomically to the mesh */
      cell_gpart_to_mesh_CIC(c, rho, N, fac, dim, nu_model);
    }
  }
}

/**
 * @brief Computes the potential on a gpart from a given mesh using the CIC
 * method.
 *
 * Debugging routine.
 *
 * @param gp The #gpart.
 * @param pot The potential mesh.
 * @param N the size of the mesh along one axis.
 * @param fac width of a mesh cell.
 * @param dim The dimensions of the simulation box.
 */
void mesh_to_gpart_CIC(struct gpart *gp, const double *pot, const int N,
                       const double fac, const double dim[3]) {

  /* Box wrap the gpart's position */
  const double pos_x = box_wrap(gp->x[0], 0., dim[0]);
  const double pos_y = box_wrap(gp->x[1], 0., dim[1]);
  const double pos_z = box_wrap(gp->x[2], 0., dim[2]);

  int i = (int)(fac * pos_x);
  if (i >= N) i = N - 1;
  const double dx = fac * pos_x - i;
  const double tx = 1. - dx;

  int j = (int)(fac * pos_y);
  if (j >= N) j = N - 1;
  const double dy = fac * pos_y - j;
  const double ty = 1. - dy;

  int k = (int)(fac * pos_z);
  if (k >= N) k = N - 1;
  const double dz = fac * pos_z - k;
  const double tz = 1. - dz;

#ifdef SWIFT_DEBUG_CHECKS
  if (gp->time_bin == time_bin_not_created)
    error("Found an extra particle when computing gravity from mesh.");

  if (i < 0 || i >= N) error("Invalid gpart position in x");
  if (j < 0 || j >= N) error("Invalid gpart position in y");
  if (k < 0 || k >= N) error("Invalid gpart position in z");
#endif

#ifdef SWIFT_GRAVITY_FORCE_CHECKS
  if (gp->a_grav_mesh[0] != 0.) error("Particle with non-initalised stuff");
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
  if (gp->potential_mesh != 0.) error("Particle with non-initalised stuff");
#endif
#endif

  /* Fold the 4th-order finite-difference stencil into the 1D CIC weights
   * along each axis (6 taps at offsets -2, -1, 0, +1, +2, +3). Because CIC
   * interpolation and the finite difference are linear and shift-invariant,
   * they commute: only the 56 cross-stencil mesh nodes actually read by the
   * potential and 3 gradient components need to be touched (instead of copying
   * a 6x6x6 = 216-node cube and evaluating 13 separate CIC interpolations). */
  const double wx[6] = {
      -(1. / 12.) * tx, (2. / 3.) * tx - (1. / 12.) * dx, (2. / 3.) * dx,
      -(2. / 3.) * tx,  (1. / 12.) * tx - (2. / 3.) * dx, (1. / 12.) * dx};
  const double wy[6] = {
      -(1. / 12.) * ty, (2. / 3.) * ty - (1. / 12.) * dy, (2. / 3.) * dy,
      -(2. / 3.) * ty,  (1. / 12.) * ty - (2. / 3.) * dy, (1. / 12.) * dy};
  const double wz[6] = {
      -(1. / 12.) * tz, (2. / 3.) * tz - (1. / 12.) * dz, (2. / 3.) * dz,
      -(2. / 3.) * tz,  (1. / 12.) * tz - (2. / 3.) * dz, (1. / 12.) * dz};
  const double w0[2] = {tx, dx};
  const double w1[2] = {ty, dy};

  /* Periodic wrapping once per axis, then unit-step with wrap-around. */
  const size_t stride_y = (size_t)N;
  const size_t stride_x = stride_y * stride_y;
  int cx = (i >= 2) ? (i - 2) : (((i - 2) % N) + N) % N;
  int cy = (j >= 2) ? (j - 2) : (((j - 2) % N) + N) % N;
  int cz = (k >= 2) ? (k - 2) : (((k - 2) % N) + N) % N;
  size_t ox[6], oy[6], oz[6];
  for (int t = 0; t < 6; ++t) {
    ox[t] = (size_t)cx * stride_x;
    oy[t] = (size_t)cy * stride_y;
    oz[t] = (size_t)cz;
    if (++cx == N) cx = 0;
    if (++cy == N) cy = 0;
    if (++cz == N) cz = 0;
  }

  /* Accumulate along z first:
   *  - Core 2x2 z-pencils (offsets 2..3 in x and y): feeds pot, a_z, a_x, a_y
   *  - x-wings (offsets {0,1,4,5} in x, {2,3} in y): feeds a_x (2 z-nodes)
   *  - y-wings (offsets {2,3} in x, {0,1,4,5} in y): feeds a_y (2 z-nodes) */
  double Rc[6] = {0., 0., 0., 0., 0., 0.};
  double Rx[2] = {0., 0.};
  double Ry[2] = {0., 0.};
  const int zcontig = (oz[5] == oz[0] + 5);

  for (int ii = 2; ii < 4; ++ii) {
    for (int jj = 2; jj < 4; ++jj) {
      const double *const row = pot + ox[ii] + oy[jj];
      const double c_core = w0[ii - 2] * w1[jj - 2];
      const double c_x = wx[ii] * w1[jj - 2];
      const double c_y = w0[ii - 2] * wy[jj];
      if (zcontig) {
        const double *const z = row + oz[0];
        for (int kk = 0; kk < 6; ++kk) Rc[kk] += c_core * z[kk];
        Rx[0] += c_x * z[2];
        Rx[1] += c_x * z[3];
        Ry[0] += c_y * z[2];
        Ry[1] += c_y * z[3];
      } else {
        for (int kk = 0; kk < 6; ++kk) Rc[kk] += c_core * row[oz[kk]];
        Rx[0] += c_x * row[oz[2]];
        Rx[1] += c_x * row[oz[3]];
        Ry[0] += c_y * row[oz[2]];
        Ry[1] += c_y * row[oz[3]];
      }
    }
  }

  static const int wings[4] = {0, 1, 4, 5};
  for (int wi = 0; wi < 4; ++wi) {
    const int ii = wings[wi];
    for (int jj = 2; jj < 4; ++jj) {
      const double *const row = pot + ox[ii] + oy[jj];
      const double c_x = wx[ii] * w1[jj - 2];
      Rx[0] += c_x * row[oz[2]];
      Rx[1] += c_x * row[oz[3]];
    }
  }

  for (int ii = 2; ii < 4; ++ii) {
    for (int wj = 0; wj < 4; ++wj) {
      const int jj = wings[wj];
      const double *const row = pot + ox[ii] + oy[jj];
      const double c_y = w0[ii - 2] * wy[jj];
      Ry[0] += c_y * row[oz[2]];
      Ry[1] += c_y * row[oz[3]];
    }
  }

  const double p = tz * Rc[2] + dz * Rc[3];
  const double ax = tz * Rx[0] + dz * Rx[1];
  const double ay = tz * Ry[0] + dz * Ry[1];
  double az = 0.;
  for (int kk = 0; kk < 6; ++kk) az += wz[kk] * Rc[kk];

  /* Store things back */
  gp->a_grav_mesh[0] = fac * ax;
  gp->a_grav_mesh[1] = fac * ay;
  gp->a_grav_mesh[2] = fac * az;
  gravity_add_comoving_mesh_potential(gp, p);
}

void cell_mesh_to_gpart_CIC(const struct cell *c, const double *potential,
                            const int N, const double fac, const float const_G,
                            const double dim[3]) {

  const int gcount = c->grav.count;
  struct gpart *gparts = c->grav.parts;

  /* Assign all the gpart of that cell to the mesh */
  for (int i = 0; i < gcount; ++i) {

    struct gpart *gp = &gparts[i];

    if (gp->time_bin == time_bin_inhibited) continue;

    gp->a_grav_mesh[0] = 0.f;
    gp->a_grav_mesh[1] = 0.f;
    gp->a_grav_mesh[2] = 0.f;
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    gp->potential_mesh = 0.f;
#endif

    mesh_to_gpart_CIC(gp, potential, N, fac, dim);

    gp->a_grav_mesh[0] *= const_G;
    gp->a_grav_mesh[1] *= const_G;
    gp->a_grav_mesh[2] *= const_G;
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    gp->potential_mesh *= const_G;
#endif
  }
}

void mesh_to_gpart_CIC_mapper(void *map_data, int num, void *extra) {

  /* Unpack the shared information */
  const struct cic_mapper_data *data = (struct cic_mapper_data *)extra;
  const double *const potential = data->potential;
  const int N = data->N;
  const double fac = data->fac;
  const double dim[3] = {data->dim[0], data->dim[1], data->dim[2]};
  const float const_G = data->const_G;

  /* Pointer to the chunk to be processed */
  struct gpart *gparts = (struct gpart *)map_data;

  /* Loop over the elements assigned to this thread */
  for (int i = 0; i < num; ++i) {

    struct gpart *gp = &gparts[i];
    if (gp->time_bin == time_bin_inhibited) continue;

    gp->a_grav_mesh[0] = 0.f;
    gp->a_grav_mesh[1] = 0.f;
    gp->a_grav_mesh[2] = 0.f;
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    gp->potential_mesh = 0.f;
#endif

    mesh_to_gpart_CIC(gp, potential, N, fac, dim);

    gp->a_grav_mesh[0] *= const_G;
    gp->a_grav_mesh[1] *= const_G;
    gp->a_grav_mesh[2] *= const_G;
#ifndef SWIFT_GRAVITY_NO_POTENTIAL
    gp->potential_mesh *= const_G;
#endif
  }
}

/**
 * @brief Threadpool mapper function for the mesh CIC assignment of a cell.
 *
 * @param map_data A chunk of the list of local cells.
 * @param num The number of cells in the chunk.
 * @param extra The information about the mesh and cells.
 */
void cell_mesh_to_gpart_CIC_mapper(void *map_data, int num, void *extra) {

  /* Unpack the shared information */
  const struct cic_mapper_data *data = (struct cic_mapper_data *)extra;
  const struct cell *cells = data->cells;
  const double *const potential = data->potential;
  const int N = data->N;
  const double fac = data->fac;
  const double dim[3] = {data->dim[0], data->dim[1], data->dim[2]};
  const float const_G = data->const_G;

  /* Pointer to the chunk to be processed */
  int *local_cells = (int *)map_data;

  /* Loop over the elements assigned to this thread */
  for (int i = 0; i < num; ++i) {

    /* Pointer to local cell */
    const struct cell *c = &cells[local_cells[i]];

    /* Assign this cell's content to the mesh */
    cell_mesh_to_gpart_CIC(c, potential, N, fac, const_G, dim);
  }
}

/**
 * @brief Shared information about the Green function to be used by all the
 * threads in the pool.
 */
struct Green_function_data {

  int N;
  fftw_complex *frho;
  double green_fac;
  double a_smooth2;
  int slice_offset;
  int slice_width;
  const double *sinc_inv4;
  const double *k2_1d;
#ifdef GADGET2_LONG_RANGE_CORRECTION
  const double *exp_1d;
  const double *sz_ez;
#endif
};

/**
 * @brief Mapper function for the application of the Green function.
 *
 * Iterates over (i, j) rows of the local slice so threads stay utilised even
 * when slice_width < nr_threads under distributed MPI, and uses precomputed 1D
 * separable sinc^-4 and smoothing tables to avoid inner-loop sin()/exp() calls.
 *
 * @param map_data Pointer to the first (i, j) row in this thread's chunk.
 * @param num The number of (i, j) rows to process.
 * @param extra The properties of the Green function.
 */
void mesh_apply_Green_function_mapper(void *map_data, const int num,
                                      void *extra) {

  const struct Green_function_data *data =
      (const struct Green_function_data *)extra;

  /* Unpack the array */
  fftw_complex *const frho = data->frho;
  const int N = data->N;
  const int N_half = N / 2;
  const size_t row_stride = (size_t)(N_half + 1);

  /* Unpack precomputed 1D tables and Green function properties */
  const double green_fac = data->green_fac;
  const int slice_offset = data->slice_offset;
  const double *const sinc_inv4 = data->sinc_inv4;
  const double *const k2_1d = data->k2_1d;
#ifdef GADGET2_LONG_RANGE_CORRECTION
  const double *const exp_1d = data->exp_1d;
  const double *const sz_ez = data->sz_ez;
#else
  const double a_smooth2 = data->a_smooth2;
#endif

  /* Starting (i_local, j) row index within this rank's slice */
  const size_t row_start =
      (size_t)((fftw_complex *)map_data - frho) / row_stride;

  /* Loop over the (i, j) rows assigned to this thread */
  for (int r = 0; r < num; ++r) {
    const size_t row_idx = row_start + (size_t)r;
    const int i = (int)(row_idx / (size_t)N) + slice_offset;
    const int j = (int)(row_idx % (size_t)N);
    fftw_complex *restrict row = frho + row_idx * row_stride;

    const double xy_k2 = k2_1d[i] + k2_1d[j];
#ifdef GADGET2_LONG_RANGE_CORRECTION
    /* Gaussian long-range filter exp(-k^2 * a_smooth^2) and CIC deconvolution
     * sinc^-4(k) are both separable along x, y, z, leaving a branchless inner
     * loop that auto-vectorises across k. */
    const double xy_fac =
        green_fac * sinc_inv4[i] * sinc_inv4[j] * exp_1d[i] * exp_1d[j];
    for (int k = 0; k < N_half + 1; ++k) {
      const double k2 = xy_k2 + k2_1d[k];
      const double denom = (k2 > 0.) ? k2 : 1.;
      const double total_cor = (k2 > 0.) ? (xy_fac * sz_ez[k] / denom) : 0.;
      row[k][0] *= total_cor;
      row[k][1] *= total_cor;
    }
#else
    const double xy_fac = green_fac * sinc_inv4[i] * sinc_inv4[j];
    for (int k = 0; k < N_half + 1; ++k) {
      const double k2 = xy_k2 + k2_1d[k];
      if (k2 == 0.) continue;
      double W = 1.;
      fourier_kernel_long_grav_eval(k2 * a_smooth2, &W);
      const double total_cor = (xy_fac * W / (k2 + FLT_MIN)) * sinc_inv4[k];
      row[k][0] *= total_cor;
      row[k][1] *= total_cor;
    }
#endif
  }
}

/**
 * @brief Apply the Green function in Fourier space to the density
 * array to get the potential.
 *
 * Also deconvolves the CIC kernel.
 *
 * @param tp The threadpool.
 * @param frho The NxNx(N/2) complex array of the Fourier transform of the
 * density field.
 * @param slice_offset The x coordinate of the start of the slice on this MPI
 * rank
 * @param slice_width The width of the local slice on this MPI rank
 * @param N The dimension of the array.
 * @param r_s The Green function smoothing scale.
 * @param box_size The physical size of the simulation box.
 */
void mesh_apply_Green_function(struct threadpool *tp, fftw_complex *frho,
                               const int slice_offset, const int slice_width,
                               const int N, const double r_s,
                               const double box_size) {

  if (slice_width <= 0) return;

  const int N_half = N / 2;
  const double a_smooth2 = 4. * M_PI * M_PI * r_s * r_s / (box_size * box_size);
  const double k_fac = M_PI / (double)N;

  /* Precompute 1D tables along each axis once (length N) instead of calling
   * sin() and exp() N*N*(N/2+1) times inside the 3D loop. */
#ifdef GADGET2_LONG_RANGE_CORRECTION
  const size_t table_len = 3 * (size_t)N + (size_t)(N_half + 1);
#else
  const size_t table_len = 2 * (size_t)N;
#endif
  double *table = (double *)malloc(table_len * sizeof(double));
  if (table == NULL) error("Failed to allocate 1D Green function tables.");

  double *sinc_inv4 = table;
  double *k2_1d = sinc_inv4 + N;
#ifdef GADGET2_LONG_RANGE_CORRECTION
  double *exp_1d = k2_1d + N;
  double *sz_ez = exp_1d + N;
#endif

  for (int q = 0; q < N; ++q) {
    const int n = (q > N_half) ? (q - N) : q;
    const double nd = (double)n;
    const double f = k_fac * nd;
    const double s = (n != 0) ? f / (sin(f) + FLT_MIN) : 1.;
    const double s2 = s * s;
    sinc_inv4[q] = s2 * s2;
    k2_1d[q] = nd * nd;
#ifdef GADGET2_LONG_RANGE_CORRECTION
    exp_1d[q] = exp(-k2_1d[q] * a_smooth2);
#endif
  }
#ifdef GADGET2_LONG_RANGE_CORRECTION
  for (int k = 0; k < N_half + 1; ++k) {
    sz_ez[k] = sinc_inv4[k] * exp_1d[k];
  }
#endif

  /* Some common factors */
  struct Green_function_data data;
  data.frho = frho;
  data.N = N;
  data.green_fac = -1. / (M_PI * box_size);
  data.a_smooth2 = a_smooth2;
  data.slice_offset = slice_offset;
  data.slice_width = slice_width;
  data.sinc_inv4 = sinc_inv4;
  data.k2_1d = k2_1d;
#ifdef GADGET2_LONG_RANGE_CORRECTION
  data.exp_1d = exp_1d;
  data.sz_ez = sz_ez;
#endif

  /* Parallelise across all slice_width * N rows of length (N/2 + 1) complex
   * elements so threads are never starved when slice_width < nr_threads. */
  const size_t nr_rows = (size_t)slice_width * (size_t)N;
  const int row_bytes = (N_half + 1) * (int)sizeof(fftw_complex);
  threadpool_map(tp, mesh_apply_Green_function_mapper, frho, nr_rows, row_bytes,
                 threadpool_auto_chunk_size, &data);

  free(table);

  /* Correct singularity at (0,0,0) */
  if (slice_offset == 0 && slice_width > 0) {
    frho[0][0] = 0.;
    frho[0][1] = 0.;
  }
}

#endif

/**
 * @brief Compute the mesh forces and potential, including periodic correction
 *
 * Interpolates the top-level multipoles on-to a mesh, move to Fourier space,
 * compute the potential including short-range correction and move back
 * to real space. We use CIC for the interpolation.
 *
 * The potential is stored as a hashmap containing the potential mesh cells
 * which will be needed on this MPI rank. This is stored in
 * mesh->potential_local. The FFTW MPI library is used to do the FFTs.
 *
 * The particles mesh accelerations and potentials are also updated.
 *
 * @param mesh The #pm_mesh used to store the potential.
 * @param s The #space containing the particles.
 * @param tp The #threadpool object used for parallelisation.
 * @param verbose Are we talkative?
 */
void compute_potential_distributed(struct pm_mesh *mesh, const struct space *s,
                                   struct threadpool *tp, const int verbose) {

#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)

  const double r_s = mesh->r_s;
  const double box_size = s->dim[0];
  const double dim[3] = {s->dim[0], s->dim[1], s->dim[2]};
  const int nr_local_cells = s->nr_local_cells;

  if (r_s <= 0.) error("Invalid value of a_smooth");
  if (mesh->dim[0] != dim[0] || mesh->dim[1] != dim[1] ||
      mesh->dim[2] != dim[2])
    error("Domain size does not match the value stored in the space.");

  /* Some useful constants */
  const int N = mesh->N;
  const double cell_fac = N / box_size;

  ticks tic = getticks();

  /* Create an array of mesh patches. One per local top-level cell. */
  struct pm_mesh_patch *local_patches = (struct pm_mesh_patch *)malloc(
      nr_local_cells * sizeof(struct pm_mesh_patch));
  if (local_patches == NULL)
    error("Could not allocate array of local mesh patches!");
  memset(local_patches, 0, nr_local_cells * sizeof(struct pm_mesh_patch));

  /* Calculate contributions to density field on this MPI rank */
  mpi_mesh_accumulate_gparts_to_local_patches(tp, N, cell_fac, s,
                                              local_patches);
  if (verbose)
    message("Accumulating mass to local patches took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* Ask FFTW what slice of the density field we need to store on this task.
     Note that fftw_mpi_local_size_3d works in terms of the size of the complex
     output. The last dimension of the real input is padded to 2*(N/2+1). */
  ptrdiff_t local_n0, local_0_start;
  ptrdiff_t nalloc =
      fftw_mpi_local_size_3d((ptrdiff_t)N, (ptrdiff_t)N, (ptrdiff_t)(N / 2 + 1),
                             MPI_COMM_WORLD, &local_n0, &local_0_start);
  if (verbose)
    message("Local density field slice has thickness %d.", (int)local_n0);
  if (verbose)
    message("local patch size = %d, local mesh cells = %lld", nr_local_cells,
            (long long)(local_n0 * N * N));
  if (verbose)
    message("Planning the FFT took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* Allocate storage for mesh slices.
   *
   * Note: nalloc is the number of *complex* values.
   */
  double *rho_slice = (double *)fftw_malloc(2 * nalloc * sizeof(double));
  mesh_zero_parallel(tp, rho_slice, 2 * (size_t)nalloc);

  tic = getticks();

  /* Construct density field slices from contributions stored in the local
   * patches.
   * Note: This cleans up the local_patches entries. */
  mpi_mesh_local_patches_to_slices(N, (int)local_n0, local_patches,
                                   nr_local_cells, rho_slice, tp, verbose);
  if (verbose)
    message("Assembling mesh slices took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* Allocate storage for the slices of the FFT of the density mesh */
  fftw_complex *frho_slice =
      (fftw_complex *)fftw_malloc(nalloc * sizeof(fftw_complex));

  /* Carry out the MPI Fourier transform. We can save a bit of time
   * if we allow FFTW to transpose the first two dimensions of the output.
   *
   * Layout of the MPI FFTW input and output:
   *
   * Input mesh contains N*N*N reals, padded to N*N*(2*(N/2+1)).
   * Output Fourier transform is N*N*(N/2+1) complex values.
   *
   * The first two dimensions of the transform are transposed in
   * the output. Each MPI rank has slice of thickness local_n0
   * starting at local_0_start in the first dimension.
   */
  fftw_plan mpi_plan = fftw_mpi_plan_dft_r2c_3d(
      N, N, N, rho_slice, frho_slice, MPI_COMM_WORLD,
      FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_OUT | FFTW_DESTROY_INPUT);
  fftw_execute(mpi_plan);
  fftw_destroy_plan(mpi_plan);
  if (verbose)
    message("MPI Forward Fourier transform took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* Apply Green function to local slice of the MPI mesh */
  mesh_apply_Green_function(tp, frho_slice, local_0_start, local_n0, N, r_s,
                            box_size);
  if (verbose)
    message("Applying Green function took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* If using linear response neutrinos, apply to local slice of the MPI mesh */
  if (s->e->neutrino_properties->use_linear_response) {
    neutrino_response_compute(s, mesh, tp, frho_slice, local_0_start, local_n0,
                              verbose);

    if (verbose)
      message("Applying neutrino response took %.3f %s.",
              clocks_from_ticks(getticks() - tic), clocks_getunit());

    tic = getticks();
  }

  /* Carry out the reverse MPI Fourier transform */
  fftw_plan mpi_inverse_plan = fftw_mpi_plan_dft_c2r_3d(
      N, N, N, frho_slice, rho_slice, MPI_COMM_WORLD,
      FFTW_ESTIMATE | FFTW_MPI_TRANSPOSED_IN | FFTW_DESTROY_INPUT);
  fftw_execute(mpi_inverse_plan);
  fftw_destroy_plan(mpi_inverse_plan);

  if (verbose)
    message("MPI Reverse Fourier transform took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* We can now free the Fourier-space data */
  fftw_free(frho_slice);

  tic = getticks();

  /* Fetch MPI mesh entries we need on this rank from other ranks */
  mpi_mesh_fetch_potential(N, cell_fac, s, local_0_start, local_n0, rho_slice,
                           local_patches, tp, verbose);

  if (verbose)
    message("Fetching local potential took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* Free the local slice of the potential */
  fftw_free(rho_slice);

  tic = getticks();

  /* Compute accelerations and potentials for the gparts */
  mpi_mesh_update_gparts(local_patches, s, tp, N, cell_fac);

  /* Clean the local patches array */
  for (int i = 0; i < nr_local_cells; ++i)
    pm_mesh_patch_clean(&local_patches[i]);
  free(local_patches);

  if (verbose)
    message("Computing mesh accelerations took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

#else
  error("No FFTW MPI library available. Cannot compute distributed mesh.");
#endif
}

/**
 * @brief Compute the mesh forces and potential, including periodic correction.
 *
 * Interpolates the top-level multipoles on-to a mesh, move to Fourier space,
 * compute the potential including short-range correction and move back
 * to real space. We use CIC for the interpolation.
 *
 * This version stores the full N*N*N mesh on each MPI rank and uses the
 * non-MPI version of FFTW.
 *
 * The particles mesh accelerations and potentials are also updated.
 *
 * @param mesh The #pm_mesh used to store the potential.
 * @param s The #space containing the particles.
 * @param tp The #threadpool object used for parallelisation.
 * @param verbose Are we talkative?
 */
void compute_potential_global(struct pm_mesh *mesh, const struct space *s,
                              struct threadpool *tp, const int verbose) {

#ifdef HAVE_FFTW

  const double r_s = mesh->r_s;
  const double box_size = s->dim[0];
  const double dim[3] = {s->dim[0], s->dim[1], s->dim[2]};
  const int *local_cells = s->local_cells_top;
  const int nr_local_cells = s->nr_local_cells;

  if (r_s <= 0.) error("Invalid value of a_smooth");
  if (mesh->dim[0] != dim[0] || mesh->dim[1] != dim[1] ||
      mesh->dim[2] != dim[2])
    error("Domain size does not match the value stored in the space.");

  /* Some useful constants */
  const int N = mesh->N;
  const int N_half = N / 2;
  const double cell_fac = N / box_size;

  /* Use the memory allocated for the potential to temporarily store rho */
  double *restrict rho = mesh->potential_global;
  if (rho == NULL) error("Error allocating memory for density mesh");

  /* Allocates some memory for the mesh in Fourier space */
  fftw_complex *restrict frho =
      (fftw_complex *)fftw_malloc(sizeof(fftw_complex) * N * N * (N_half + 1));
  if (frho == NULL)
    error("Error allocating memory for transform of density mesh");
  memuse_log_allocation("fftw_frho", frho, 1,
                        sizeof(fftw_complex) * N * N * (N_half + 1));

  /* Prepare the FFT library */
  fftw_plan forward_plan = fftw_plan_dft_r2c_3d(
      N, N, N, rho, frho, FFTW_ESTIMATE | FFTW_DESTROY_INPUT);
  fftw_plan inverse_plan = fftw_plan_dft_c2r_3d(
      N, N, N, frho, rho, FFTW_ESTIMATE | FFTW_DESTROY_INPUT);

  ticks tic = getticks();

  /* Zero the mesh in parallel across the threadpool */
  mesh_zero_parallel(tp, rho, (size_t)N * (size_t)N * (size_t)N);

  /* Gather some neutrino constants if using delta-f weighting on the mesh */
  struct neutrino_model nu_model;
  bzero(&nu_model, sizeof(struct neutrino_model));
  if (s->e->neutrino_properties->use_delta_f_mesh_only)
    gather_neutrino_consts(s, &nu_model);

  /* Gather the mesh shared information to be used by the threads */
  struct cic_mapper_data data;
  data.cells = s->cells_top;
  data.rho = rho;
  data.potential = NULL;
  data.N = N;
  data.use_local_patches = mesh->use_local_patches;
  data.fac = cell_fac;
  data.dim[0] = dim[0];
  data.dim[1] = dim[1];
  data.dim[2] = dim[2];
  data.const_G = 0.f;
  data.nu_model = &nu_model;

  if (nr_local_cells == 0) {

    /* We don't have a cell infrastructure in place so we need to
     * directly loop over the particles */
    threadpool_map(tp, gpart_to_mesh_CIC_mapper, s->gparts, s->nr_gparts,
                   sizeof(struct gpart), threadpool_auto_chunk_size,
                   (void *)&data);

  } else { /* Normal case */

    /* Do a parallel CIC mesh assignment of the gparts but only using
     * the local top-level cells */
    threadpool_map(tp, cell_gpart_to_mesh_CIC_mapper, (void *)local_cells,
                   nr_local_cells, sizeof(int), threadpool_auto_chunk_size,
                   (void *)&data);
  }

  if (verbose)
    message("Gpart assignment took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

#ifdef WITH_MPI

  MPI_Barrier(MPI_COMM_WORLD);
  tic = getticks();

  /* Merge everybody's share of the density mesh */
  MPI_Allreduce(MPI_IN_PLACE, rho, N * N * N, MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);

  if (verbose)
    message("Mesh MPI-reduction took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());
#endif

  // message("\n\n\n DENSITY");
  // print_array(rho, N);

  tic = getticks();

  /* Fourier transform to go to magic-land */
  fftw_execute(forward_plan);

  if (verbose)
    message("Forward Fourier transform took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* frho now contains the Fourier transform of the density field */
  /* frho contains NxNx(N/2+1) complex numbers */

  tic = getticks();

  /* Now de-convolve the CIC kernel and apply the Green function */
  mesh_apply_Green_function(tp, frho, /*slice_offset=*/0, /*slice_width=*/N,
                            /* mesh_size=*/N, r_s, box_size);

  if (verbose)
    message("Applying Green function took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  tic = getticks();

  /* If using linear response neutrinos, apply the response to the mesh */
  if (s->e->neutrino_properties->use_linear_response) {
    neutrino_response_compute(s, mesh, tp, frho, /*slice_offset=*/0,
                              /*slice_width=*/N, verbose);

    if (verbose)
      message("Applying neutrino response took %.3f %s.",
              clocks_from_ticks(getticks() - tic), clocks_getunit());

    tic = getticks();
  }

  /* Fourier transform to come back from magic-land */
  fftw_execute(inverse_plan);

  if (verbose)
    message("Reverse Fourier transform took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* rho now contains the potential */
  /* This array is now again NxNxN real numbers */

  /* Let's store it in the structure */
  mesh->potential_global = rho;

  /* message("\n\n\n POTENTIAL"); */
  /* print_array(mesh->potential_global, N); */

  tic = getticks();

  /* Gather the mesh shared information to be used by the threads */
  data.cells = s->cells_top;
  data.rho = NULL;
  data.potential = mesh->potential_global;
  data.N = N;
  data.fac = cell_fac;
  data.dim[0] = dim[0];
  data.dim[1] = dim[1];
  data.dim[2] = dim[2];
  data.const_G = s->e->physical_constants->const_newton_G;

  if (nr_local_cells == 0) {

    /* We don't have a cell infrastructure in place so we need to
     * directly loop over the particles */
    threadpool_map(tp, mesh_to_gpart_CIC_mapper, s->gparts, s->nr_gparts,
                   sizeof(struct gpart), threadpool_auto_chunk_size,
                   (void *)&data);

  } else { /* Normal case */

    /* Do a parallel CIC mesh interpolation onto the gparts but only using
       the local top-level cells */
    threadpool_map(tp, cell_mesh_to_gpart_CIC_mapper, (void *)local_cells,
                   nr_local_cells, sizeof(int), threadpool_auto_chunk_size,
                   (void *)&data);
  }

  if (verbose)
    message("Computing mesh accelerations took %.3f %s.",
            clocks_from_ticks(getticks() - tic), clocks_getunit());

  /* Clean-up the mess */
  fftw_destroy_plan(forward_plan);
  fftw_destroy_plan(inverse_plan);
  memuse_log_allocation("fftw_frho", frho, 0, 0);
  fftw_free(frho);

#else
  error("No FFTW library found. Cannot compute periodic long-range forces.");
#endif
}

/**
 * @brief Compute the mesh forces and potential, including periodic correction.
 *
 * Interpolates the top-level multipoles on-to a mesh, move to Fourier space,
 * compute the potential including short-range correction and move back
 * to real space. We use CIC for the interpolation.
 *
 * This function calls the appropriate implementation depending on whether
 * we're using the MPI version of FFTW.
 *
 * @param mesh The #pm_mesh used to store the potential.
 * @param s The #space containing the particles.
 * @param tp The #threadpool object used for parallelisation.
 * @param verbose Are we talkative?
 */
void pm_mesh_compute_potential(struct pm_mesh *mesh, const struct space *s,
                               struct threadpool *tp, const int verbose) {
  if (mesh->distributed_mesh) {
    compute_potential_distributed(mesh, s, tp, verbose);
  } else {
    compute_potential_global(mesh, s, tp, verbose);
  }
}

/**
 * @brief Allocates the potential grid to be ready for an FFT calculation
 *
 * @param mesh The #pm_mesh structure.
 */
void pm_mesh_allocate(struct pm_mesh *mesh) {

#ifdef HAVE_FFTW

  if (mesh->distributed_mesh) {

  } else {
    const int N = mesh->N;

    /* Allocate the memory for the combined density and potential array */
    mesh->potential_global = (double *)fftw_malloc(sizeof(double) * N * N * N);
    if (mesh->potential_global == NULL)
      error("Error allocating memory for the long-range gravity mesh.");
    memuse_log_allocation("fftw_mesh.potential", mesh->potential_global, 1,
                          sizeof(double) * N * N * N);
  }
#else
  error("No FFTW library found. Cannot compute periodic long-range forces.");
#endif
}

/**
 * @brief Frees the potential grid.
 *
 * @param mesh The #pm_mesh structure.
 */
void pm_mesh_free(struct pm_mesh *mesh) {

#ifdef HAVE_FFTW

  if (!mesh->distributed_mesh && mesh->potential_global) {
    memuse_log_allocation("fftw_mesh.potential", mesh->potential_global, 0, 0);
    fftw_free(mesh->potential_global);
    mesh->potential_global = NULL;
  }

#else
  error("No FFTW library found. Cannot compute periodic long-range forces.");
#endif
}

/**
 * @brief Initialises FFTW for MPI and thread usage as necessary
 *
 * @param N The size of the FFT mesh
 */
void initialise_fftw(int N, int nr_threads) {

#ifdef HAVE_THREADED_FFTW
  /* Initialise the thread-parallel FFTW version */
  if (N >= 64) fftw_init_threads();
#endif
#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)
  /* Initialize FFTW MPI support - must be called after fftw_init_threads() */
  fftw_mpi_init();
#endif
#ifdef HAVE_THREADED_FFTW
  /* Set  number of threads to use */
  if (N >= 64) fftw_plan_with_nthreads(nr_threads);
#endif
}

/**
 * @brief Initialises the mesh used for the long-range periodic forces
 *
 * @param mesh The #pm_mesh to initialise.
 * @param props The propoerties of the gravity scheme.
 * @param dim The (comoving) side-lengths of the simulation volume.
 * @param nr_threads The number of threads on this MPI rank.
 */
void pm_mesh_init(struct pm_mesh *mesh, const struct gravity_props *props,
                  const double dim[3], int nr_threads) {

#ifdef HAVE_FFTW

  if (dim[0] != dim[1] || dim[0] != dim[2])
    error("Doing mesh-gravity on a non-cubic domain");

  const int N = props->mesh_size;
  const double box_size = dim[0];

  mesh->nr_threads = nr_threads;
  mesh->periodic = 1;
  mesh->N = N;
  mesh->distributed_mesh = props->distributed_mesh;
  mesh->use_local_patches = props->mesh_uses_local_patches;
  mesh->dim[0] = dim[0];
  mesh->dim[1] = dim[1];
  mesh->dim[2] = dim[2];
  mesh->cell_fac = N / box_size;
  mesh->r_s = props->a_smooth * box_size / N;
  mesh->r_s_inv = 1. / mesh->r_s;
  mesh->r_cut_max = mesh->r_s * props->r_cut_max_ratio;
  mesh->r_cut_min = mesh->r_s * props->r_cut_min_ratio;
  mesh->potential_global = NULL;
  mesh->ti_beg_mesh_last = -1;
  mesh->ti_end_mesh_last = -1;
  mesh->ti_beg_mesh_next = -1;
  mesh->ti_end_mesh_next = -1;

  if (!mesh->distributed_mesh && mesh->N > 1290)
    error(
        "Mesh too big. The number of cells is larger than 2^31. "
        "Use a mesh side-length <= 1290 or a distributed mesh.");

  if (2. * mesh->r_cut_max > box_size)
    error("Mesh too small or r_cut_max too big for this box size");

  initialise_fftw(N, mesh->nr_threads);

  pm_mesh_allocate(mesh);

#else
  error("No FFTW library found. Cannot compute periodic long-range forces.");
#endif
}

/**
 * @brief Initialises the mesh for the case where we don't do mesh gravity
 * calculations
 *
 * Crucially this set the 'periodic' propoerty to 0 and all the relevant values
 * to a
 * state where all calculations will default to pure non-periodic Newtonian.
 *
 * @param mesh The #pm_mesh to initialise.
 * @param dim The (comoving) side-lengths of the simulation volume.
 */
void pm_mesh_init_no_mesh(struct pm_mesh *mesh, double dim[3]) {

  bzero(mesh, sizeof(struct pm_mesh));

  /* Fill in non-zero properties */
  mesh->dim[0] = dim[0];
  mesh->dim[1] = dim[1];
  mesh->dim[2] = dim[2];
  mesh->r_s = FLT_MAX;
  mesh->r_cut_min = FLT_MAX;
  mesh->r_cut_max = FLT_MAX;
  mesh->ti_beg_mesh_last = -1;
  mesh->ti_end_mesh_last = -1;
  mesh->ti_beg_mesh_next = -1;
  mesh->ti_end_mesh_next = -1;
}

/**
 * @brief Frees the memory allocated for the long-range mesh.
 */
void pm_mesh_clean(struct pm_mesh *mesh) {

#ifdef HAVE_THREADED_FFTW
  fftw_cleanup_threads();
#endif
#if defined(WITH_MPI) && defined(HAVE_MPI_FFTW)
  fftw_mpi_cleanup();
#endif

  pm_mesh_free(mesh);
}

/**
 * @brief Write a #pm_mesh struct to the given FILE as a stream of bytes.
 *
 * @param mesh the struct
 * @param stream the file stream
 */
void pm_mesh_struct_dump(const struct pm_mesh *mesh, FILE *stream) {
  restart_write_blocks((void *)mesh, sizeof(struct pm_mesh), 1, stream,
                       "gravity", "gravity props");
}

/**
 * @brief Restore a #pm_mesh struct from the given FILE as a stream of
 * bytes.
 *
 * @param mesh the struct
 * @param stream the file stream
 */
void pm_mesh_struct_restore(struct pm_mesh *mesh, FILE *stream) {

  restart_read_blocks((void *)mesh, sizeof(struct pm_mesh), 1, stream, NULL,
                      "gravity props");

  if (mesh->periodic) {

#ifdef HAVE_FFTW
    const int N = mesh->N;

    initialise_fftw(N, mesh->nr_threads);
    pm_mesh_allocate(mesh);

#else
    error("No FFTW library found. Cannot compute periodic long-range forces.");
#endif
  }
}
