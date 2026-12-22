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

#ifndef SWIFT_MESH_GRAVITY_PATCH_H
#define SWIFT_MESH_GRAVITY_PATCH_H

/* Config parameters. */
#include <config.h>

/* Includes. */
#include "align.h"
#include "error.h"
#include "inline.h"

/* Forward declarations */
struct cell;

/**
 * @brief Data structure for a patch of mesh covering a cell
 */
struct pm_mesh_patch {

  /*! Size of the full mesh */
  int N;

  /*! Inverse of the mesh cell size */
  double fac;

  /*! Minimum of coordinate range into which particles should be wrapped */
  double wrap_min[3];

  /*! Maximum of coordinate range into which particles should be wrapped */
  double wrap_max[3];

  /*! Size of the mesh in each dimension */
  int mesh_size[3];

  /*! Minimum integer coordinate of the mesh in each dimension */
  int mesh_min[3];

  /*! Maximum integer coordinate of the mesh in each dimension */
  int mesh_max[3];

  /*! Pointer to the mesh data */
  double *mesh;
};

void pm_mesh_patch_init(struct pm_mesh_patch *patch, const struct cell *cell,
                        const int N, const double fac, const double dim[3],
                        const int boundary_size);

void pm_mesh_patch_zero(struct pm_mesh_patch *patch);

void pm_mesh_patch_clean(struct pm_mesh_patch *patch);

/**
 * @brief Return the array index in the patch corresponding to
 * coordinates in the full mesh
 *
 * @param patch Pointer to the patch
 * @param i Integer x coordinate in the full mesh
 * @param j Integer y coordinate in the full mesh
 * @param k Integer z coordinate in the full mesh
 *
 */
__attribute__((always_inline)) INLINE static int pm_mesh_patch_index(
    const struct pm_mesh_patch *patch, const int i, const int j, const int k) {

#ifdef SWIFT_DEBUG_CHECKS
  if (i < 0 || i >= patch->mesh_size[0])
    error("Coordinate in local mesh out of range!");
  if (j < 0 || j >= patch->mesh_size[1])
    error("Coordinate in local mesh out of range!");
  if (k < 0 || k >= patch->mesh_size[2])
    error("Coordinate in local mesh out of range!");
#endif

  return (i * patch->mesh_size[1] * patch->mesh_size[2]) +
         (j * patch->mesh_size[2]) + k;
}

/**
 * @brief Interpolate the potential and accelerations from the mesh to the
 * position of a particle.
 *
 * We use CIC for the interpolation and a 5-point stencil along each axis for
 * the accelerations. As both are linear operations, we combine their weights
 * along each axis. The mesh then only has to be read along the three lines of
 * cells crossing at the position of the particle.
 *
 * @param mesh The mesh containing the potential.
 * @param offset For each axis, the offset in the mesh array of the cells -2 to
 * +3 away from the one containing the particle.
 * @param t First CIC coefficient along each axis.
 * @param d Second CIC coefficient along each axis.
 * @param pot (return) The potential.
 * @param acc (return) The accelerations in units of the mesh cell size.
 */
__attribute__((always_inline)) INLINE static void mesh_interpolate_CIC(
    const double *mesh, const size_t offset[3][6], const double t[3],
    const double d[3], double *pot, double acc[3]) {

  /* Combined weights of the CIC and of the 5-point stencil along each axis */
  double w[3][6];
  for (int n = 0; n < 3; ++n) {
    w[n][0] = -(1. / 12.) * t[n];
    w[n][1] = (2. / 3.) * t[n] - (1. / 12.) * d[n];
    w[n][2] = (2. / 3.) * d[n];
    w[n][3] = -(2. / 3.) * t[n];
    w[n][4] = (1. / 12.) * t[n] - (2. / 3.) * d[n];
    w[n][5] = (1. / 12.) * d[n];
  }

  /* Weights of the CIC only */
  const double c[3][2] = {{t[0], d[0]}, {t[1], d[1]}, {t[2], d[2]}};

  *pot = 0.;
  acc[0] = 0.;
  acc[1] = 0.;
  acc[2] = 0.;

  /* Loop over the 2x2 cells used by the CIC perpendicular to each axis */
  for (int i = 0; i < 2; ++i) {
    for (int j = 0; j < 2; ++j) {

      const double *line_x = &mesh[offset[1][i + 2] + offset[2][j + 2]];
      const double *line_y = &mesh[offset[0][i + 2] + offset[2][j + 2]];
      const double *line_z = &mesh[offset[0][i + 2] + offset[1][j + 2]];

      for (int n = 0; n < 6; ++n) {
        acc[0] += c[1][i] * c[2][j] * w[0][n] * line_x[offset[0][n]];
        acc[1] += c[0][i] * c[2][j] * w[1][n] * line_y[offset[1][n]];
        acc[2] += c[0][i] * c[1][j] * w[2][n] * line_z[offset[2][n]];
      }

      *pot += c[0][i] * c[1][j] *
              (t[2] * line_z[offset[2][2]] + d[2] * line_z[offset[2][3]]);
    }
  }
}

/**
 * @brief Cloud in cell assignment to the mesh patch
 *
 * @param patch Pointer to the patch
 * @param i Integer x coordinate in the mesh patch
 * @param j Integer y coordinate in the mesh patch
 * @param k Integer z coordinate in the mesh patch
 * @param tx CIC parameter in the x direction
 * @param ty CIC parameter in the y direction
 * @param tz CIC parameter in the z direction
 * @param dx CIC parameter in the x direction
 * @param dy CIC parameter in the y direction
 * @param dz CIC parameter in the z direction
 * @param value The value to set
 */
__attribute__((always_inline)) INLINE static void pm_mesh_patch_CIC_set(
    const struct pm_mesh_patch *patch, const int i, const int j, const int k,
    const double tx, const double ty, const double tz, const double dx,
    const double dy, const double dz, const double value) {

  /* Remind the compiler that the arrays are nicely aligned */
  swift_declare_aligned_ptr(double, mesh, patch->mesh, SWIFT_CACHE_ALIGNMENT);

  /* Classic 3D CIC */
  mesh[pm_mesh_patch_index(patch, i + 0, j + 0, k + 0)] += value * tx * ty * tz;
  mesh[pm_mesh_patch_index(patch, i + 0, j + 0, k + 1)] += value * tx * ty * dz;
  mesh[pm_mesh_patch_index(patch, i + 0, j + 1, k + 0)] += value * tx * dy * tz;
  mesh[pm_mesh_patch_index(patch, i + 0, j + 1, k + 1)] += value * tx * dy * dz;
  mesh[pm_mesh_patch_index(patch, i + 1, j + 0, k + 0)] += value * dx * ty * tz;
  mesh[pm_mesh_patch_index(patch, i + 1, j + 0, k + 1)] += value * dx * ty * dz;
  mesh[pm_mesh_patch_index(patch, i + 1, j + 1, k + 0)] += value * dx * dy * tz;
  mesh[pm_mesh_patch_index(patch, i + 1, j + 1, k + 1)] += value * dx * dy * dz;
}

void pm_add_patch_to_global_mesh(double *const global_mesh,
                                 const struct pm_mesh_patch *patch);

#endif
