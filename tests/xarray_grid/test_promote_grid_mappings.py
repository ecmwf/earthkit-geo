# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

import warnings

import numpy as np
import pytest

from earthkit.geo.grids.xarray import promote_grid_mappings
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# a Lambert azimuthal equal-area projection on GRS80, and the geographic CRS
# an expanded form may name next to it, as CF grid mapping attributes
LAEA_CF = {
    "grid_mapping_name": "lambert_azimuthal_equal_area",
    "latitude_of_projection_origin": 52.0,
    "longitude_of_projection_origin": 10.0,
    "false_easting": 4321000.0,
    "false_northing": 3210000.0,
}

GEOGRAPHIC_CF = {
    "grid_mapping_name": "latitude_longitude",
    "semi_major_axis": 6378137.0,
    "inverse_flattening": 298.257223563,
}


def _metres_attrs(axis):
    """The CF attributes of a projection coordinate in the metres of the plane."""
    return {"standard_name": f"projection_{axis}_coordinate", "units": "m"}


def _projected_dataset(grid_mapping="crs", mappings=None, in_encoding=False):
    """A small synthetic dataset held on the two 1D axes of a projection plane.

    Parameters
    ----------
    grid_mapping : str
        The value of the data variable's ``grid_mapping`` reference.
    mappings : dict
        The grid mapping attributes to hold on a scalar data variable, per name.
    in_encoding : bool
        Whether to leave the reference in the encoding of the variable rather
        than its attributes, the way ``xr.open_dataset(..., decode_coords="all")``
        spells a reference to a mapping it has decoded into a coordinate. The
        mapping itself stays a data variable: the reference is only half read.

    Returns
    -------
    xr.Dataset
        The dataset, with a data variable "a" indexed ``(y, x)`` and the
        mappings among its data variables.
    """
    if mappings is None:
        mappings = {"crs": LAEA_CF}

    x = 4321000.0 + 5000.0 * np.arange(4)
    y = 3210000.0 - 5000.0 * np.arange(3)

    ds = xr.Dataset(
        {
            "a": xr.Variable(
                ["y", "x"],
                np.arange(len(x) * len(y), dtype=np.float64).reshape(len(y), len(x)),
                attrs={"grid_mapping": grid_mapping},
            )
        },
        coords={
            "x": (["x"], x, _metres_attrs("x")),
            "y": (["y"], y, _metres_attrs("y")),
        },
    )
    for name, attrs in mappings.items():
        ds[name] = xr.DataArray(0.0, attrs=dict(attrs))

    if in_encoding:
        ds["a"].encoding["grid_mapping"] = ds["a"].attrs.pop("grid_mapping")

    return ds


def _plain_dataset():
    """A dataset with no grid mapping anywhere: a regular lat/lon grid."""
    lat = np.array([50.0, 40.0, 30.0])
    lon = np.array([0.0, 10.0, 20.0])
    return xr.Dataset(
        {"a": xr.Variable(["lat", "lon"], np.arange(9, dtype=np.float64).reshape(3, 3))},
        coords={
            "lat": (["lat"], lat, {"standard_name": "latitude", "units": "degrees_north"}),
            "lon": (["lon"], lon, {"standard_name": "longitude", "units": "degrees_east"}),
        },
    )


def test_promote_grid_mappings_leaves_the_input_as_it_was():
    ds = _projected_dataset()
    promoted = promote_grid_mappings(ds)

    assert promoted is not ds

    # the dataset came through untouched: the mapping is still its data variable
    assert "crs" in ds.data_vars
    assert "crs" not in ds.coords

    assert "crs" in promoted.coords


def test_promote_grid_mappings_makes_the_mapping_a_coordinate_and_keeps_the_reference():
    ds = _projected_dataset()
    promoted = promote_grid_mappings(ds)

    assert "crs" in promoted.coords
    assert "crs" not in promoted.data_vars

    # the reference stays where it was, and the mapping keeps its attributes:
    # the variable selected from the dataset carries the coordinate with it
    assert promoted["a"].attrs["grid_mapping"] == "crs"
    assert "crs" in promoted["a"].coords
    assert dict(promoted["crs"].attrs) == dict(LAEA_CF)


def test_promote_grid_mappings_expanded_form_promotes_every_mapping():
    ds = _projected_dataset(
        grid_mapping="laea: x y geo: lon lat",
        mappings={"laea": LAEA_CF, "geo": GEOGRAPHIC_CF},
    )
    promoted = promote_grid_mappings(ds)

    assert "laea" in promoted.coords
    assert "geo" in promoted.coords
    assert "laea" not in promoted.data_vars
    assert "geo" not in promoted.data_vars
    assert promoted["a"].attrs["grid_mapping"] == "laea: x y geo: lon lat"


def test_promote_grid_mappings_promotes_a_mapping_named_only_in_the_encoding():
    # the reference sits in the encoding of the variable and nowhere else, while
    # the mapping it names is still a data variable: it is promoted all the same
    ds = _projected_dataset(in_encoding=True)
    assert "grid_mapping" not in ds["a"].attrs
    assert ds["a"].encoding["grid_mapping"] == "crs"

    promoted = promote_grid_mappings(ds)

    assert "crs" in promoted.coords
    assert promoted["a"].encoding["grid_mapping"] == "crs"
    assert "crs" in promoted["a"].coords


def test_promote_grid_mappings_ignores_names_which_are_no_variable():
    # a plain reference naming nothing: the dataset is returned as it was
    ds = _projected_dataset(grid_mapping="nowhere")
    assert promote_grid_mappings(ds).equals(ds)

    # an expanded form naming one mapping the dataset holds and one it does not:
    # the one it holds is promoted, the other is no error
    ds = _projected_dataset(grid_mapping="laea: x y nowhere: lon lat", mappings={"laea": LAEA_CF})
    promoted = promote_grid_mappings(ds)

    assert "laea" in promoted.coords
    assert "nowhere" not in promoted.variables


def test_promote_grid_mappings_without_any_mapping_returns_the_dataset_as_it_was():
    ds = _plain_dataset()
    promoted = promote_grid_mappings(ds)

    assert promoted.equals(ds)
    assert set(promoted.data_vars) == set(ds.data_vars)
    assert set(promoted.coords) == set(ds.coords)


def test_promote_grid_mappings_refuses_a_data_array():
    ds = _projected_dataset()

    with pytest.raises(TypeError, match="Dataset"):
        promote_grid_mappings(ds["a"])

    # and anything else which is no dataset
    with pytest.raises(TypeError):
        promote_grid_mappings(42)


def test_promote_grid_mappings_is_idempotent():
    ds = _projected_dataset()
    once = promote_grid_mappings(ds)
    twice = promote_grid_mappings(once)

    assert twice.equals(once)
    assert set(twice.coords) == set(once.coords)
    assert set(twice.data_vars) == set(once.data_vars)


def test_promote_grid_mappings_selected_variable_keeps_the_grid_of_the_dataset():
    # the point of the whole exercise: a variable selected from the promoted
    # dataset is detected on the grid the dataset itself describes, and the
    # detection loses nothing to a warning
    ds = _projected_dataset()

    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        (whole,) = get_variables(ds)
        (selected,) = get_variables(promote_grid_mappings(ds)["a"].to_dataset())

    assert selected.name == "a"
    assert whole.xr_grid.grid_type == "regular_xy"
    assert whole.xr_grid.grid_spec is not None
    assert selected.xr_grid.grid_type == "regular_xy"
    assert selected.xr_grid.grid_spec == whole.xr_grid.grid_spec
    assert selected.ek_grid.type == whole.ek_grid.type == "regular_xy"


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(90)
def test_promote_grid_mappings_swiss_lv95():
    # the fieldextra LV95 sample: its scalar "grid_mapping_1" data variable names
    # the Swiss projection of the file. Promoted to a coordinate, the variable
    # selected with it is detected on the very grid the dataset gives
    path = get_test_data("swiss_grid_lv95.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        assert "grid_mapping_1" in ds.data_vars

        (whole,) = get_variables(ds)
        expected = whole.xr_grid.grid_spec
        # the fieldextra name resolves to the projection eckit knows it by
        assert expected["projection"] == {"type": "proj", "target": "EPSG:2056"}

        promoted = promote_grid_mappings(ds)
        assert "grid_mapping_1" in promoted.coords
        assert "grid_mapping_1" not in promoted.data_vars

        with warnings.catch_warnings():
            # the mapping travels with the variable: nothing is missing
            warnings.simplefilter("error", UserWarning)
            (selected,) = get_variables(promoted["PS"].to_dataset())

        assert selected.name == "PS"
        assert selected.xr_grid.grid_type == "regular_xy"
        assert selected.xr_grid.grid_spec == expected
        assert selected.xr_grid.variable_dims == ("y_1", "x_1")
        assert selected.ek_grid.type == "regular_xy"
        assert selected.ek_grid.shape == (231, 361)
