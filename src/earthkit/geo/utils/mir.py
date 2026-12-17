#!/usr/bin/env python

# (C) Copyright 2025- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
from scipy.sparse import csr_array, save_npz

from .stream import Stream


def dtype_uint(little_endian, size):
    order = "<" if little_endian else ">"
    return np.dtype({4: np.uint32}[size]).newbyteorder(order)


def dtype_float(little_endian, size):
    order = "<" if little_endian else ">"
    return np.dtype({4: np.float32, 8: np.float64}[size]).newbyteorder(order)


def mir_cached_matrix_to_array(path):
    with open(path, "rb") as f:
        s = Stream(f)
        rows = s.read_unsigned_long()  # rows
        cols = s.read_unsigned_long()  # cols
        s.read_unsigned_long()  # non-zeros, ignored

        little_endian = s.read_int() != 0  # little_endian
        index_item_size = s.read_unsigned_long()  # sizeof(index)
        scalar_item_size = s.read_unsigned_long()  # sizeof(scalar)
        s.read_unsigned_long()  # sizeof(size), ignored

        outer = s.read_large_blob()  # outer
        inner = s.read_large_blob()  # inner
        data = s.read_large_blob()  # data

        outer = np.frombuffer(
            outer,
            dtype=dtype_uint(little_endian, index_item_size),
        )

        inner = np.frombuffer(
            inner,
            dtype=dtype_uint(little_endian, index_item_size),
        )

        data = np.frombuffer(
            data,
            dtype=dtype_float(little_endian, scalar_item_size),
        )

        return csr_array((data, inner, outer), shape=(rows, cols))


def mir_cached_matrix_to_file(path, target):
    if not target.suffix == ".npz":
        raise ValueError("target must end with .npz")

    z = mir_cached_matrix_to_array(path)
    save_npz(target, z)


def _grid(grid, lat, lon, what):
    if grid is not None and lat is None and lon is None:
        return grid

    if grid is None and lat is not None and lon is not None:
        import mir

        # mir identifies the grid by its points, there are no files to write or names to make up
        return mir.Grid(latitudes=np.asarray(lat).ravel(), longitudes=np.asarray(lon).ravel())

    raise ValueError(f"mir_make_matrix: {what} grid or lats/lons must be provided.")


def mir_make_matrix(
    in_grid: Optional[Dict] = None,
    in_lat: Optional[List] = None,
    in_lon: Optional[List] = None,
    out_grid: Optional[Dict] = None,
    out_lat: Optional[List] = None,
    out_lon: Optional[List] = None,
    output=None,
    **kwargs,
):
    """Interpolation matrix from the input to the output grid, each given either as a gridspec or as lats/lons.

    The matrix is returned (scipy.sparse.csr_array) if output is None, otherwise it is written to output (.mat or
    .npz) and nothing is returned. Other arguments are mir options (e.g. interpolation="linear").
    """
    if output is not None:
        output = Path(output)
        if output.suffix not in (".mat", ".npz"):
            raise ValueError("mir_make_matrix: output must have extension .mat or .npz")

    from mir.weight_matrix import WeightMatrix

    try:
        matrix = WeightMatrix.from_regrid(
            _grid(in_grid, in_lat, in_lon, "input"),
            _grid(out_grid, out_lat, out_lon, "output"),
            kwargs,
        )
    except RuntimeError as e:
        raise RuntimeError(f"mir_make_matrix: error: {e}") from e

    if output is None:
        return matrix.to_csr()

    matrix.to_file(output)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Convert MIR matrix to npz")
    parser.add_argument("input", help="Path to MIR matrix", type=Path)
    parser.add_argument("output", help="Path to output npz file", type=Path)
    args = parser.parse_args()

    mir_cached_matrix_to_file(args.input, args.output)
