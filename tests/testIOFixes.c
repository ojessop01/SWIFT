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
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Local headers. */
/* clang-format off */
#include "swift.h"
#include "common_io.h"
#include "xmf.h"
/* clang-format on */

/* 1. Verify io_sizeof_type, io_hdf5_type, and io_fill_default_value handle
 * BOOL and SIZE_T cleanly. */
static void test_io_types_and_defaults(void) {
  if (io_sizeof_type(BOOL) != sizeof(bool))
    error("io_sizeof_type(BOOL) returned %zu, expected %zu",
          io_sizeof_type(BOOL), sizeof(bool));
  if (io_sizeof_type(SIZE_T) != sizeof(size_t))
    error("io_sizeof_type(SIZE_T) returned %zu, expected %zu",
          io_sizeof_type(SIZE_T), sizeof(size_t));

#ifdef HAVE_HDF5
  if (io_hdf5_type(SIZE_T) <= 0)
    error("io_hdf5_type(SIZE_T) returned invalid hid_t");
#endif

  bool bvals[3] = {false, false, false};
  io_fill_default_value(bvals, BOOL, 3, 1.0);
  for (int i = 0; i < 3; i++) {
    if (!bvals[i]) error("io_fill_default_value(BOOL) failed at %d", i);
  }

  size_t svals[2] = {0, 0};
  io_fill_default_value(svals, SIZE_T, 2, 42.0);
  for (int i = 0; i < 2; i++) {
    if (svals[i] != 42)
      error("io_fill_default_value(SIZE_T) returned %zu at %d", svals[i], i);
  }
}

/* 2. Verify xmf_write_line supports all IO_DATA_TYPE enum values (UINT, LONG,
 * ULONG, UINT64, BOOL, SIZE_T) and labels dim != 1,3 as Matrix. */
static void test_xmf_types_and_dim(void) {
  FILE *fp = tmpfile();
  if (fp == NULL) error("tmpfile() failed");

  const enum IO_DATA_TYPE types[] = {UINT, LONG, ULONG, UINT64, BOOL, SIZE_T};
  const int ntypes = (int)(sizeof(types) / sizeof(types[0]));
  for (int i = 0; i < ntypes; i++) {
    xmf_write_line(fp, "snap.hdf5", 0, "PartType0", "Field", 10, 1, types[i]);
  }
  xmf_write_line(fp, "snap.hdf5", 0, "PartType0", "TensorField", 10, 6, FLOAT);

  if (fseek(fp, 0, SEEK_END) != 0) error("fseek failed");
  const long sz = ftell(fp);
  if (sz <= 0) error("xmf_write_line wrote empty output");
  rewind(fp);

  char *buf = (char *)malloc((size_t)sz + 1);
  if (buf == NULL) error("malloc failed");
  const size_t nread = fread(buf, 1, (size_t)sz, fp);
  buf[nread] = '\0';
  fclose(fp);

  if (strstr(buf, "Name=\"TensorField\" AttributeType=\"Matrix\"") == NULL)
    error("xmf_write_line did not emit AttributeType=\"Matrix\" for dim=6");
  free(buf);
}

#ifdef HAVE_HDF5
/* 3. Verify HDF5 attribute fixes: empty/NULL string attributes, boolean
 * attribute round-trip via hbool_t, scalar ndims==0 element counting,
 * io_read_attribute_max, and io_read_attribute_graceful safety. */
static void test_hdf5_attributes(void) {
  char fname[256];
  snprintf(fname, sizeof(fname), "testIOFixes_%ld.hdf5", (long)getpid());

  const hid_t h_file =
      H5Fcreate(fname, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (h_file < 0) error("Failed to create temporary HDF5 file %s", fname);

  /* Empty and NULL string attributes previously failed H5Tset_size(..., 0). */
  io_write_attribute_s(h_file, "EmptyStr", "");
  io_write_attribute_s(h_file, "NullStr", NULL);

  /* Boolean attribute previously passed &int to H5T_NATIVE_HBOOL. */
  io_write_attribute_b(h_file, "FlagTrue", 1);
  io_write_attribute_b(h_file, "FlagFalse", 0);

  hbool_t b_true = 0;
  hbool_t b_false = 1;
  io_read_attribute(h_file, "FlagTrue", BOOL, &b_true);
  io_read_attribute(h_file, "FlagFalse", BOOL, &b_false);
  if (!b_true || b_false)
    error("Boolean attribute round-trip failed: true=%d false=%d", (int)b_true,
          (int)b_false);

  /* Scalar dataspace (ndims == 0) element count must be 1 without UB. */
  const hid_t h_attr = H5Aopen(h_file, "EmptyStr", H5P_DEFAULT);
  if (h_attr < 0) error("Failed to reopen EmptyStr attribute");
  const hsize_t nel = io_get_number_element_in_attribute(h_attr);
  H5Aclose(h_attr);
  if (nel != 1)
    error("Scalar attribute element count expected 1, got %llu",
          (unsigned long long)nel);

  /* Array attribute read via io_read_attribute_max and ignored by graceful
   * scalar reader. */
  const int arr_in[3] = {7, 11, 13};
  io_write_attribute(h_file, "IntVec", INT, arr_in, 3);

  int arr_out[4] = {0, 0, 0, -1};
  io_read_attribute_max(h_file, "IntVec", INT, arr_out, 4);
  if (arr_out[0] != 7 || arr_out[1] != 11 || arr_out[2] != 13 ||
      arr_out[3] != -1)
    error("io_read_attribute_max mismatch");

  int scalar_sentinel = 12345;
  io_read_attribute_graceful(h_file, "IntVec", INT, &scalar_sentinel);
  if (scalar_sentinel != 12345)
    error("io_read_attribute_graceful overwrote scalar from vector attribute");
  io_read_attribute_graceful(h_file, "DoesNotExist", INT, &scalar_sentinel);
  if (scalar_sentinel != 12345)
    error("io_read_attribute_graceful modified value for missing attribute");

  H5Fclose(h_file);
  remove(fname);
}
#endif

/* 4. Verify io_get_snapshot_filename formats xmf_filename using default_subdir
 * rather than subdir. */
static void test_snapshot_filename(void) {
  char fname[FILENAME_BUFFER_SIZE];
  char xmf[FILENAME_BUFFER_SIZE];

  io_get_snapshot_filename(fname, xmf, /*output_list=*/NULL,
                           /*snapshots_invoke_stf=*/0, /*stf_count=*/0,
                           /*snap_count=*/3, /*default_subdir=*/"",
                           /*subdir=*/"snaps", /*default_basename=*/"snap",
                           /*basename=*/"snap");
  if (strcmp(fname, "snaps/snap_0003.hdf5") != 0)
    error("Unexpected snapshot filename: %s", fname);
  if (strcmp(xmf, "snap.xmf") != 0)
    error("Unexpected xmf filename (expected 'snap.xmf'): %s", xmf);

  io_get_snapshot_filename(fname, xmf, /*output_list=*/NULL,
                           /*snapshots_invoke_stf=*/0, /*stf_count=*/0,
                           /*snap_count=*/3, /*default_subdir=*/"xmf_dir",
                           /*subdir=*/"", /*default_basename=*/"snap",
                           /*basename=*/"snap");
  if (strcmp(fname, "snap_0003.hdf5") != 0)
    error("Unexpected snapshot filename (empty subdir): %s", fname);
  if (strcmp(xmf, "xmf_dir/snap.xmf") != 0)
    error("Unexpected xmf filename (non-empty default_subdir): %s", xmf);
}

int main(int argc, char *argv[]) {
  unsigned long long cpufreq = 0;
  clocks_set_cpufreq(cpufreq);

  test_io_types_and_defaults();
  test_xmf_types_and_dim();
#ifdef HAVE_HDF5
  test_hdf5_attributes();
#endif
  test_snapshot_filename();

  message("All I/O, HDF5, and XMF regression checks passed.");
  return 0;
}
