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
 * @file testLineOfSight.c
 *
 * @brief Checks that all the particles along the lines of sight are found.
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
#include "periodic.h"

#define TEST_NAME "testLineOfSight"

#if defined(HAVE_HDF5) && defined(COOLING_NONE) && defined(CHEMISTRY_NONE) && \
    defined(RT_NONE) && defined(HYDRO_DIMENSION_3D)

/* Number of cells and of particles per cell along each axis */
#define NUM_CELLS 3
#define NUM_PARTS 4
#define NUM_LINES 20

/**
 * @brief Write lines of sight through a box with particles on a lattice and
 * compare the number of particles found to a direct search.
 *
 * @param periodic Is the box periodic?
 * @return The number of lines with a wrong number of particles.
 */
static int check_lines(const int periodic) {

  const int nr_cells = NUM_CELLS * NUM_CELLS * NUM_CELLS;
  const int count = NUM_PARTS * NUM_PARTS * NUM_PARTS;
  const double width = 1. / NUM_CELLS, dx = width / NUM_PARTS;

  struct space s;
  bzero(&s, sizeof(struct space));
  s.periodic = periodic;
  s.nr_parts = nr_cells * count;
  for (int k = 0; k < 3; ++k) {
    s.dim[k] = 1.;
    s.cdim[k] = NUM_CELLS;
  }
  s.nr_cells = s.nr_local_cells_with_particles = nr_cells;

  int *local_cells = (int *)malloc(nr_cells * sizeof(int));
  if (posix_memalign((void **)&s.cells_top, cell_align,
                     nr_cells * sizeof(struct cell)) != 0 ||
      posix_memalign((void **)&s.parts, part_align,
                     s.nr_parts * sizeof(struct part)) != 0 ||
      posix_memalign((void **)&s.xparts, xpart_align,
                     s.nr_parts * sizeof(struct xpart)) != 0 ||
      posix_memalign((void **)&s.gparts, gpart_align,
                     s.nr_parts * sizeof(struct gpart)) != 0 ||
      local_cells == NULL)
    error("Failed to allocate the space");
  bzero(s.cells_top, nr_cells * sizeof(struct cell));
  bzero(s.parts, s.nr_parts * sizeof(struct part));
  bzero(s.xparts, s.nr_parts * sizeof(struct xpart));
  bzero(s.gparts, s.nr_parts * sizeof(struct gpart));
  s.local_cells_with_particles_top = local_cells;

  /* The lines cross the kernel of a few columns of particles */
  const float h = dx / kernel_gamma;
  for (int cid = 0; cid < nr_cells; ++cid) {
    struct cell *c = &s.cells_top[cid];
    local_cells[cid] = cid;
    c->loc[0] = (cid / (NUM_CELLS * NUM_CELLS)) * width;
    c->loc[1] = ((cid / NUM_CELLS) % NUM_CELLS) * width;
    c->loc[2] = (cid % NUM_CELLS) * width;
    for (int k = 0; k < 3; ++k) c->width[k] = width;
    c->hydro.count = count;
    c->hydro.h_max = h;
    c->hydro.parts = &s.parts[cid * count];
    c->hydro.xparts = &s.xparts[cid * count];

    for (int i = 0; i < count; ++i) {
      struct part *p = &c->hydro.parts[i];
      p->x[0] = c->loc[0] + (i / (NUM_PARTS * NUM_PARTS) + 0.5) * dx;
      p->x[1] = c->loc[1] + ((i / NUM_PARTS) % NUM_PARTS + 0.5) * dx;
      p->x[2] = c->loc[2] + (i % NUM_PARTS + 0.5) * dx;
      p->h = h;
      p->id = cid * count + i;
      p->time_bin = 1;
      p->gpart = &s.gparts[p->id];
      p->gpart->type = swift_type_gas;
      p->gpart->id_or_neg_offset = -p->id;
    }
  }

  /* Lines of sight along the z axis */
  struct los_props los;
  bzero(&los, sizeof(struct los_props));
  los.num_along_z = los.num_tot = NUM_LINES;
  los.allowed_losrange_x[1] = los.allowed_losrange_y[1] = 1.;
  los.range_when_shooting_down_axis[simulation_z_axis][1] = 1.;
  sprintf(los.basename, "%s", TEST_NAME);

  /* The rest of the engine is only used to write the file */
  struct engine *e = (struct engine *)calloc(1, sizeof(struct engine));
  struct swift_params *params =
      (struct swift_params *)calloc(1, sizeof(struct swift_params));
  if (e == NULL || params == NULL) error("Failed to allocate the engine");
  struct unit_system us;
  units_init_cgs(&us);
  struct phys_const phys_const;
  phys_const_init(&us, params, &phys_const);
  struct cosmology cosmo;
  cosmology_init_no_cosmo(&cosmo);
  struct ic_info ics_metadata;
  bzero(&ics_metadata, sizeof(struct ic_info));
  strcpy(ics_metadata.group_name, "NoSUCH");
  e->s = &s;
  s.e = e;
  sprintf(e->run_name, "%s", TEST_NAME);
  e->los_properties = &los;
  e->parameter_file = params;
  e->internal_units = e->snapshot_units = &us;
  e->physical_constants = &phys_const;
  e->cosmology = &cosmo;
  e->ics_metadata = &ics_metadata;
  threadpool_init(&e->threadpool, 1);

  do_line_of_sight(e);

  /* Read the file and check all the lines */
  char filename[256];
  sprintf(filename, "%s_0000.hdf5", TEST_NAME);
  const hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
  if (file < 0) error("Failed to open '%s'", filename);

  int num_wrong = 0;
  for (int j = 0; j < NUM_LINES; ++j) {

    /* Lines without any particle are not written */
    char name[32];
    sprintf(name, "LOS_%04d", j);
    if (H5Lexists(file, name, H5P_DEFAULT) <= 0) {
      ++num_wrong;
      continue;
    }

    int found;
    double x, y;
    const hid_t grp = H5Gopen(file, name, H5P_DEFAULT);
    io_read_attribute(grp, "NumParts", INT, &found);
    io_read_attribute(grp, "Xpos", DOUBLE, &x);
    io_read_attribute(grp, "Ypos", DOUBLE, &y);
    H5Gclose(grp);

    int expected = 0;
    for (size_t i = 0; i < s.nr_parts; ++i) {
      double dist[2] = {s.parts[i].x[0] - x, s.parts[i].x[1] - y};
      if (periodic)
        for (int k = 0; k < 2; ++k) dist[k] = nearest(dist[k], 1.);
      const double hsml = s.parts[i].h * kernel_gamma;
      if (dist[0] * dist[0] + dist[1] * dist[1] <= hsml * hsml) ++expected;
    }
    if (found != expected) ++num_wrong;
  }
  H5Fclose(file);
  remove(filename);

  message("periodic=%d: %d / %d lines have a wrong number of particles",
          periodic, num_wrong, NUM_LINES);

  threadpool_clean(&e->threadpool);
  free(params);
  free(e);
  free(local_cells);
  free(s.cells_top);
  free(s.gparts);
  free(s.xparts);
  free(s.parts);
  return num_wrong;
}

int main(int argc, char *argv[]) {

  /* Initialize CPU frequency, this also starts time. */
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  const int num_wrong = check_lines(/*periodic=*/1);
  return num_wrong + check_lines(/*periodic=*/0) != 0;
}

#else

int main(int argc, char *argv[]) {
  printf("Needs HDF5 and a run without subgrid models, nothing to test.\n");
  return 77;
}

#endif
