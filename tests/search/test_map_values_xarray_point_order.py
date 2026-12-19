# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Regression tests for the loader flags the xarray value mapping honours.

:meth:`XarrayDataHandler.map_values` (reached through the shared resolver
:func:`map_values_from_data`, which :func:`earthkit.geo.search.nearest_values`
uses) hands ``func`` the values of a variable numbered in the point order of
its grid. For a grid DETECTED from the data two loader flags decide how the
values have to be laid onto it (see
:func:`earthkit.geo.grids.xarray.loader.variables`):

- ``point_order``: the points of a CF reduced Gaussian sub-area sit in the
  order of the file's increasing global index, which the eckit grid of its
  area may scan in another order (the regrid handler's decision A2);
- ``repeated_lon_dim``: a longitude axis holding both edges of the globe
  repeats its first meridian as its last column, which the eckit grid counts
  as that meridian rather than as one of its own points.

The two flags only ever come with a grid DETECTED from the data -- but the
detection must also survive the user naming the grid dimensions with
``in_dims``, which overrides the detected names and order without defeating
the loader: the tests give the dimensions explicitly and check that the
mapped values are then the same ones, reordered and trimmed the same way.

The datasets here are the synthetic ones develop's regrid tests build (their
builders are duplicated, as test folders do not import each other's modules):
CF reduced Gaussian sub-areas whose detection yields a NON-identity
``point_order``, and a global mesh with the repeated edge column. Every value
names its own point (its position in the file, respectively the index of its
row and column), so the tests check, keying on the grid's own latitudes and
longitudes, that the values handed to ``func`` number the points in the
grid's order, and that they number exactly ``grid.size()`` of them -- the
repeated column cut. An explicit ``in_grid`` takes the data as it stands
(decision A8): the reduced Gaussian test named for it checks that no
reordering happens there. No download and no backend is involved.
"""

import numpy as np
import pytest

from earthkit.geo.grids._data import map_values_from_data
from earthkit.geo.grids.xarray.loader import variables as get_variables

xr = pytest.importorskip("xarray")


def _global_grid_points(name: str) -> tuple:
    """The flat ``(lat, lon)`` points of the global grid ``name``, in its index order.

    (Copied from ``tests/regrid/regrid_mir/test_regrid_xarray_cf_reduced_gg.py``,
    where the same helper builds the reference files' structure.)
    """
    from eckit.geo import Grid

    lat, lon = Grid({"grid": name}).to_latlons()
    return np.asarray(lat, dtype=np.float64).reshape(-1), np.asarray(lon, dtype=np.float64).reshape(-1)


def _cf_subarea_dataset(name: str, area: list) -> tuple:
    """A synthetic CF reduced Gaussian dataset on an ``area`` sub-area of the grid ``name``.

    Mirrors ``t2m_O32.nc``: the variable ``air_temperature`` is indexed by a
    ``reduced_gaussian_index`` dimension and a ``time`` of size 2, and the grid
    is described by the scalar mapping variable and the points-per-latitude
    table it names. Its points sit in the increasing global index order a CF
    file must hold them in, and the value of every point is THE POSITION OF
    THAT POINT IN THE FILE, the second time slice offset by ``ROW_OFFSET`` so
    both slices can be checked: after a correct reorder every value still
    names its own file point, wherever the eckit grid scans it.

    Returns
    -------
    Tuple[xr.Dataset, np.ndarray, np.ndarray]
        The dataset, and the flat ``(lat, lon)`` points in the order the file
        holds them.
    """
    from eckit.geo import Grid

    from earthkit.geo.grids.xarray.reduced_gaussian import cf_reduced_gaussian_encoding

    ROW_OFFSET = 1_000_000.0  # values below it number the file points exactly

    global_encoding = cf_reduced_gaussian_encoding(Grid({"grid": name}))
    assert global_encoding is not None, name

    encoding = cf_reduced_gaussian_encoding(Grid({"grid": name, "area": area}))
    assert encoding is not None, (name, area)
    indices = np.asarray(encoding.indices, dtype=np.int64)
    if encoding.order is not None:
        # the area grid holds its points in eckit order; a CF file must not
        indices = indices[np.asarray(encoding.order)]
    n = indices.size

    point_lat, point_lon = _global_grid_points(name)
    values = np.stack([np.arange(n, dtype=np.float64), ROW_OFFSET + np.arange(n, dtype=np.float64)])

    ds = xr.Dataset(
        {
            "air_temperature": xr.Variable(
                ("time", "reduced_gaussian_index"), values, attrs={"grid_mapping": "reduced_gaussian"}
            ),
            "pl": xr.Variable(("lat",), np.asarray(global_encoding.pl)),
        },
        coords={
            "time": ("time", np.array(["2026-01-01", "2026-01-02"], dtype="datetime64[ns]")),
            "reduced_gaussian_index": (
                "reduced_gaussian_index",
                indices,
                {"standard_name": "reduced_gaussian_index", "units": "1"},
            ),
            "lat": ("lat", np.asarray(global_encoding.latitudes), {"standard_name": "latitude"}),
        },
    )
    ds["reduced_gaussian"] = xr.DataArray(
        0,
        attrs={
            "grid_mapping_name": "reduced_gaussian",
            "grid_subtype": global_encoding.subtype,
            "latitude_dimension": "lat",
            "points_per_latitude": "pl",
        },
    )
    return ds, point_lat[indices], point_lon[indices]


class Recorder:
    """A ``func`` that records its (grid, values) calls and returns the values it was given."""

    def __init__(self):
        self.calls = []

    def __call__(self, grid, values):
        self.calls.append((grid, values))
        return values


def _grid_latlons(grid) -> tuple:
    """The flat ``(lat, lon)`` points of an eckit grid, in its own order."""
    lat, lon = grid.to_latlons()
    return np.asarray(lat, dtype=np.float64).reshape(-1), np.asarray(lon, dtype=np.float64).reshape(-1)


def _aligned(positions: np.ndarray, file_lat: np.ndarray, file_lon: np.ndarray, grid_lat, grid_lon) -> bool:
    """Whether the point ``positions[p]`` of the file is the point ``p`` of the grid, for every p.

    Longitudes are compared modulo 360: the eckit area grid and the CF index
    may state the same meridian under different names.
    """
    dlat = file_lat[positions] - grid_lat
    dlon = (file_lon[positions] - grid_lon + 180.0) % 360.0 - 180.0
    return bool(np.abs(dlat).max() < 1e-9 and np.abs(dlon).max() < 1e-9)


# The sub-areas whose detection yields a non-identity point order: the file's
# increasing index starts every latitude line at longitude 0, eckit at the
# western edge of the area, so the two orders differ as soon as the area
# crosses that meridian (as in develop's CF_MATRIX_INPUTS).
CROSSING_AREAS = [
    pytest.param("O16", [60, -10, 30, 40], id="crossing-O16"),
    pytest.param("O32", [60, -10, 30, 40], id="crossing-O32"),
    pytest.param("O32", [60, 80, 30, 438], id="wide-east-O32"),
]


@pytest.mark.parametrize("name,area", CROSSING_AREAS)
def test_cf_reduced_gaussian_subarea_values_follow_point_order(name, area):
    """The mapped values of a crossing sub-area number the eckit grid points, not the file rows."""
    ds, file_lat, file_lon = _cf_subarea_dataset(name, area)

    # the fixture must exercise the flag: a detected grid with a NON-identity order
    (variable,) = get_variables(ds)
    assert variable.point_order is not None, (name, area)
    order = np.asarray(variable.point_order)
    grid = variable.ek_grid
    grid_lat, grid_lon = _grid_latlons(grid)
    assert not np.array_equal(order, np.arange(order.size))
    # a reorder that was not applied (the file's own order) does NOT put every
    # value on its own point: this test really fails without the permutation
    assert not _aligned(np.arange(order.size, dtype=np.int64), file_lat, file_lon, grid_lat, grid_lon)

    func = Recorder()
    result = map_values_from_data(ds, func)

    assert list(result) == ["air_temperature"]
    assert len(func.calls) == 1
    called_grid, values = func.calls[0]
    assert called_grid.uid == grid.uid

    # SIZE: the leading time dimension kept, the points on the last axis
    assert values.shape == (2, grid.size())
    assert int(called_grid.size()) == order.size

    # ORDER: every value names its own file point at the grid point it sits on
    positions = (values % 1_000_000.0).astype(np.int64)
    assert _aligned(positions[0], file_lat, file_lon, grid_lat, grid_lon)
    assert _aligned(positions[1], file_lat, file_lon, grid_lat, grid_lon)
    # the two slices were permuted the same way, and the result of func is the data
    np.testing.assert_array_equal(positions[0], positions[1])
    np.testing.assert_array_equal(result["air_temperature"], values)


def test_cf_reduced_gaussian_nearest_values_end_to_end():
    """search.nearest_values on a crossing sub-area returns every point's own value."""
    ds, file_lat, file_lon = _cf_subarea_dataset("O32", [60, -10, 30, 40])
    (variable,) = get_variables(ds)
    grid = variable.ek_grid
    grid_lat, grid_lon = _grid_latlons(grid)

    from earthkit.geo.search import nearest_values

    # every grid point as a target: its nearest point is itself, so the result
    # must hold, at p, the value of the point the grid scans as p
    result = nearest_values(ds, (grid_lat, grid_lon))
    values = result["air_temperature"]

    assert values.shape == (2, grid.size())
    positions = (values % 1_000_000.0).astype(np.int64)
    assert _aligned(positions[0], file_lat, file_lon, grid_lat, grid_lon)


def test_cf_reduced_gaussian_explicit_in_grid_takes_the_file_order():
    """An explicit in_grid on the same dataset takes the values as they stand (decision A8)."""
    ds, file_lat, file_lon = _cf_subarea_dataset("O16", [60, -10, 30, 40])
    (variable,) = get_variables(ds)
    spec = variable.xr_grid.grid_spec
    assert variable.point_order is not None  # the DETECTED grid would reorder

    func = Recorder()
    map_values_from_data(ds, func, in_grid=spec)

    assert len(func.calls) == 1
    called_grid, values = func.calls[0]
    assert called_grid.size() == values.shape[-1]
    # no permutation: the values number the given grid exactly as the file holds them
    positions = (values % 1_000_000.0).astype(np.int64)
    np.testing.assert_array_equal(positions[0], np.arange(positions.shape[-1]))


@pytest.mark.parametrize("name,area", CROSSING_AREAS)
def test_cf_reduced_gaussian_subarea_in_dims_matches_the_detection(name, area):
    """Naming the index dimension in in_dims changes nothing: same grid, same point order.

    The flags which reorder the values come from a detection which a CF
    reduced Gaussian sub-area only survives with its grid mapping and the
    table of points per latitude it names: in_dims must not cut them away.
    """
    ds, file_lat, file_lon = _cf_subarea_dataset(name, area)

    plain = Recorder()
    detected = map_values_from_data(ds, plain)
    (grid, values) = plain.calls[0]
    assert grid is not None

    named = Recorder()
    result = map_values_from_data(ds, named, in_dims=["reduced_gaussian_index"])

    assert list(result) == ["air_temperature"]
    assert len(named.calls) == 1
    called_grid, called_values = named.calls[0]
    assert called_grid.uid == grid.uid

    # the same shape, the same values: in dims naming the detected dimension
    # cannot silently drop the reorder which lays them on the grid
    assert called_values.shape == values.shape == (2, grid.size())
    np.testing.assert_array_equal(called_values, values)
    np.testing.assert_array_equal(result["air_temperature"], detected["air_temperature"])

    # and the values still number the grid points in the grid's own order
    positions = (called_values % 1_000_000.0).astype(np.int64)
    grid_lat, grid_lon = _grid_latlons(called_grid)
    assert not np.array_equal(positions[0], np.arange(positions.shape[1]))  # the reorder really ran
    assert _aligned(positions[0], file_lat, file_lon, grid_lat, grid_lon)
    assert _aligned(positions[1], file_lat, file_lon, grid_lat, grid_lon)


def test_cf_reduced_gaussian_in_dims_survives_a_variable_the_loader_cannot_read():
    """in_dims still finds the grid when another variable defeats the whole-dataset detection.

    A variable the guesser raises on loses the detection of none of the
    others: the sub-area is then detected on the dataset reduced to it and
    to the variables its CF references name -- its grid mapping and the
    table of points per latitude that mapping counts.
    """
    ds, file_lat, file_lon = _cf_subarea_dataset("O16", [60, -10, 30, 40])

    # a second variable on a 2-D latitude and a 1-D longitude whose dimensions
    # do not agree: not selectable by the in_dims below, and unreadable by the
    # loader, which therefore raises before returning any variable
    rows, cols = 2, 3
    poison = xr.Dataset(
        {
            "poison": xr.Variable(
                ("row", "col"),
                np.arange(rows * cols, dtype=np.float64).reshape(rows, cols),
                attrs={},
            )
        },
        coords={
            "latitude": (
                ("row", "col"),
                np.linspace(10.0, 50.0, rows * cols).reshape(rows, cols),
                {"standard_name": "latitude"},
            ),
            "longitude": ("col", np.linspace(-20.0, 40.0, cols), {"standard_name": "longitude"}),
        },
    )
    ds = ds.merge(poison)
    with pytest.raises(ValueError, match="Cannot establish grid"):
        get_variables(ds)

    clean = Recorder()
    map_values_from_data(_cf_subarea_dataset("O16", [60, -10, 30, 40])[0], clean)
    grid, values = clean.calls[0]

    func = Recorder()
    result = map_values_from_data(ds, func, in_dims=["reduced_gaussian_index"])

    assert list(result) == ["air_temperature"]  # the poison is on other dimensions
    assert len(func.calls) == 1
    called_grid, called_values = func.calls[0]
    assert called_grid.uid == grid.uid
    assert called_values.shape == (2, grid.size())
    np.testing.assert_array_equal(called_values, values)


# ---------------------------------------------------------------------------------------
# The repeated longitude edge
# ---------------------------------------------------------------------------------------

# A global 10 degree mesh holding both edges of the globe: 19 latitude rows,
# 36 distinct meridians and a 37th column repeating the first meridian (the
# structure of develop's _global_ll_dataset(n_extra_lon=1), which the
# detection reads as a regular_ll grid whose values must drop that column).
LAT_ROWS = 90.0 - 10.0 * np.arange(19)
LON_COLS = np.arange(-180.0, 180.0, 10.0)
N_COLS = LON_COLS.size  # 36: the meridians the eckit grid counts


def _wrapped_mesh_dataset() -> xr.Dataset:
    """The global mesh with the repeated edge, its values naming their own row and column."""
    lons = np.concatenate((LON_COLS, [-180.0]))  # the last column sits on the first meridian again
    # value = 100 * row + column, so every value identifies its cell and the
    # repeated column is the only one whose value is not a point of the grid
    values = (100 * np.arange(19)[:, None] + np.arange(lons.size)[None, :]).astype(np.float64)
    return xr.Dataset({"a": xr.Variable(["lat", "lon"], values)}, coords={"lat": LAT_ROWS, "lon": lons})


def test_repeated_lon_edge_size_and_order():
    """The mapped values of a mesh with both edges drop the repeated column and keep the grid order."""
    ds = _wrapped_mesh_dataset()

    # the fixture must exercise the flag: a detected grid whose lon axis repeats
    (variable,) = get_variables(ds)
    assert variable.repeated_lon_dim == "lon"
    grid = variable.ek_grid
    assert grid.type == "regular_ll"
    assert grid.size() == 19 * N_COLS  # the eckit grid holds no second 180th meridian
    assert ds["a"].size != grid.size()  # the file does: one column more

    func = Recorder()
    result = map_values_from_data(ds, func)

    assert list(result) == ["a"]
    assert len(func.calls) == 1
    called_grid, values = func.calls[0]
    assert called_grid.uid == grid.uid

    # SIZE: the repeated column cut, one value per point of the grid
    assert values.shape == (grid.size(),)
    assert not np.any(values % 100 == N_COLS)  # no value of the repeated column survived

    # ORDER: every value sits on the point of the mesh it names, in the order
    # the grid scans it (north to south, west to east from -180)
    rows = (values // 100).astype(int)
    cols = (values % 100).astype(int)
    grid_lat, grid_lon = _grid_latlons(grid)
    assert np.allclose(LAT_ROWS[rows], grid_lat)
    assert np.allclose((LON_COLS[cols] - grid_lon + 180.0) % 360.0 - 180.0, 0.0)
    # with no column cut the values would be the file's own 37-column flatten:
    # the untrimmed sequence is not what the grid's points are numbered with
    assert not np.array_equal(values, ds["a"].values.reshape(-1)[: values.size])
    np.testing.assert_array_equal(result["a"], values)


def test_repeated_lon_edge_in_dims_matches_the_detection():
    """in_dims naming the detected dimensions keeps the column cut and the grid order."""
    ds = _wrapped_mesh_dataset()
    (variable,) = get_variables(ds)
    assert variable.repeated_lon_dim == "lon"
    grid = variable.ek_grid

    plain = Recorder()
    map_values_from_data(ds, plain)
    (_, values) = plain.calls[0]

    func = Recorder()
    result = map_values_from_data(ds, func, in_dims=["lat", "lon"])

    assert list(result) == ["a"]
    assert len(func.calls) == 1
    called_grid, called_values = func.calls[0]
    assert called_grid.uid == grid.uid

    # SIZE: the repeated column cut, exactly as without in_dims
    assert called_values.shape == (grid.size(),)
    assert not np.any(called_values % 100 == N_COLS)  # no value of the repeated column survived
    np.testing.assert_array_equal(called_values, values)

    # ORDER: every value sits on the point of the mesh it names, in the order
    # the grid scans it (north to south, west to east from -180)
    rows = (called_values // 100).astype(int)
    cols = (called_values % 100).astype(int)
    grid_lat, grid_lon = _grid_latlons(called_grid)
    assert np.allclose(LAT_ROWS[rows], grid_lat)
    assert np.allclose((LON_COLS[cols] - grid_lon + 180.0) % 360.0 - 180.0, 0.0)


def test_repeated_lon_edge_nearest_values_end_to_end():
    """search.nearest_values on the wrapped mesh returns every point's own value."""
    ds = _wrapped_mesh_dataset()
    (variable,) = get_variables(ds)
    grid = variable.ek_grid
    grid_lat, grid_lon = _grid_latlons(grid)

    from earthkit.geo.search import nearest_values

    values = nearest_values(ds, (grid_lat, grid_lon))["a"]

    assert values.shape == (grid.size(),)
    rows = (values // 100).astype(int)
    cols = (values % 100).astype(int)
    assert np.allclose(LAT_ROWS[rows], grid_lat)
    assert np.allclose((LON_COLS[cols] - grid_lon + 180.0) % 360.0 - 180.0, 0.0)
