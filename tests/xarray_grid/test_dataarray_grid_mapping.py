# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""The grid of a variable selected from every sample which names a CF grid mapping.

A file which locates its points on a projection holds that projection as a variable
of its own, named by the ``grid_mapping`` attribute of its data. Read the default
way it is a data variable of the dataset, and selecting one variable of the dataset
leaves it behind: only the name stays in the attributes of the selection, and the
grid it describes is lost to it. The two ways of keeping a mapping with the variable
which refers to it — :func:`~earthkit.geo.grids.xarray.promote_grid_mappings` making
it a coordinate, and ``xr.open_dataset(..., decode_coords="all")`` reading it as one
— are what these download tests hold against the whole dataset, sample by sample.
"""

import warnings

import numpy as np
import pytest

from earthkit.geo.grids.xarray import promote_grid_mappings
from earthkit.geo.grids.xarray.guesser import parse_grid_mapping
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# every sample whose data variables refer to a CF grid mapping, with the answer the
# whole dataset gives for them: the grid type of that detection and the dimensions a
# variable of the file is indexed by. The two controls give a plain lat/lon grid
# whichever way the data is read, and are here because "the same as the dataset" is
# only worth proving once the selection has something to lose.
#
# The two geostationary samples scan angles wider than the disk their
# perspective point height sees: they are detected as regular_xy grids on the
# points the disk holds, the off-disk ones staying NaN in the grid's latlons —
# the eckit grid cannot keep a gap and answers made-up finite points there.
# None is no gridspec at all, the answer no sample of the list gives today;
# these answers are here to be matched by the selections, not to be improved:
# a selection raising on what the dataset answers without a word is the bug
# this test is about.
SAMPLES = [
    ("cf_lambert_conformal_conic_2sp.nc", "regular_xy", ("y", "x")),
    ("cf_lambert_cylindrical_equal_area.nc", "regular_xy", ("y", "x")),
    ("cf_mercator_1sp.nc", "regular_xy", ("y", "x")),
    ("cf_mercator_2sp.nc", "regular_xy", ("y", "x")),
    ("cf_oblique_mercator.nc", "regular_xy", ("y", "x")),
    ("cf_orthographic.nc", "regular_xy", ("y", "x")),
    ("cf_polar_stereographic_a.nc", "regular_xy", ("y", "x")),
    ("cf_polar_stereographic_b.nc", "regular_xy", ("y", "x")),
    ("cf_rotated_latitude_longitude.nc", "regular_ll", ("rlat", "rlon")),
    ("cf_sinusoidal.nc", "regular_xy", ("y", "x")),
    ("cf_stereographic.nc", "regular_xy", ("y", "x")),
    ("cf_transverse_mercator.nc", "regular_xy", ("y", "x")),
    ("cf_vertical_perspective.nc", "regular_xy", ("y", "x")),
    ("cordex.nc", "regular_ll", ("rlat", "rlon")),
    ("efas.nc", "regular_xy", ("y", "x")),
    ("gdal_expanded_form_of_grid_mapping.nc", "regular_xy", ("y", "x")),
    ("ice_lambert_azimuthal_nh.nc", "regular_xy", ("yc", "xc")),
    ("ice_lambert_azimuthal_sh.nc", "regular_xy", ("yc", "xc")),
    ("swiss_grid_lv95.nc", "regular_xy", ("y_1", "x_1")),
    ("cf_transverse_mercator_xy_only.nc", "regular_xy", ("y", "x")),
    ("gdal_cf_aea2sp_invf.nc", "regular_xy", ("y", "x")),
    ("gdal_cf_lcc1sp.nc", "regular_xy", ("y", "x")),
    ("gdal_cf_lcc2sp.nc", "regular_xy", ("y", "x")),
    ("gdal_polar_stero_variant_a.nc", "regular_xy", ("y", "x")),
    ("gdal_polar_stero_variant_b.nc", "regular_xy", ("y", "x")),
    ("polar_stereo_north_amsr2.nc", "regular_xy", ("y", "x")),
    ("gdal_geos_microradian.nc", "regular_xy", ("y", "x")),
    ("gdal_geos_rad.nc", "regular_xy", ("y", "x")),
    ("cf_latitude_longitude.nc", "regular_ll", ("latitude", "longitude")),
    ("lai_subarea_latlon_1_per_30_jminus.nc", "regular_ll", ("lat", "lon")),
]

# the eckit grid a detection of each type hands out: the grid of the spec it found,
# or an unstructured grid of the points of the file where no spec was found
_EK_GRID_TYPE = {"regular_xy": "regular_xy", "regular_ll": "regular_ll", None: "unstructured_ll"}

# the points of a grid, the only answers of a detection which are arrays
_POINTS = ("lat", "lon")


def _grid_mapping_variables(ds):
    """The data variables of a dataset which refer to a CF grid mapping, in file order.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset, opened the default way: its references are still attributes
        describing the data, not the encoding a decoding leaves them in.

    Returns
    -------
    List[Tuple[str, str]]
        The ``(name, grid_mapping attribute)`` of every data variable which names
        a mapping, in the order of the dataset.
    """
    named = []
    for name in ds.data_vars:
        reference = ds[name].attrs.get("grid_mapping")
        if isinstance(reference, str) and reference.strip():
            named.append((str(name), reference))
    return named


def _detect(ds, what):
    """The geographical variables of ``ds``, detected with nothing reported as missing.

    Every mapping a variable of these objects refers to is a variable of it: a
    detection which reports one as missing is a grid the selection did not keep.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset to detect the variables of.
    what : str
        How to name it in the report of a warning, or of a detection which failed.

    Returns
    -------
    List[Variable]
        The variables :func:`~earthkit.geo.grids.xarray.loader.variables` found.
    """
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        found = get_variables(ds)

    reported = [str(w.message) for w in caught if issubclass(w.category, UserWarning)]
    assert not reported, f"{what}: the detection reported {reported}"
    return found


def _answer(variable):
    """Everything the detection of one variable answers about its grid.

    The type of grid, the gridspec behind it, the dimensions the variable is indexed
    by, the eckit grid built from the answer and the points of the grid itself: the
    answers two detections of one grid have to share.
    """
    grid = variable.xr_grid
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in grid.latlons)

    return {
        "name": variable.name,
        "grid_type": grid.grid_type,
        "grid_spec": grid.grid_spec,
        "variable_dims": grid.variable_dims,
        "geo_dims": variable.geo_dims,
        "ek_grid_type": variable.ek_grid.type,
        "ek_grid_shape": tuple(variable.ek_grid.shape),
        "lat": lat,
        "lon": lon,
    }


def _assert_same_grid(got, expected, what):
    """Two detections answer one and the same grid, points included.

    Parameters
    ----------
    got : dict
        The answers of the detection under test, from :func:`_answer`.
    expected : dict
        The answers of the detection of the whole dataset, from :func:`_answer`.
    what : str
        How to name the variable the two detections are of, in the report.
    """
    answers = {key: value for key, value in got.items() if key not in _POINTS}
    reference = {key: value for key, value in expected.items() if key not in _POINTS}

    assert answers == reference, f"{what} answers {answers}, the dataset answers {reference}"

    for key in _POINTS:
        values, points = got[key], expected[key]
        assert values.shape == points.shape, f"{what}: its {key} numbers {values.shape}, not {points.shape}"
        assert np.array_equal(values, points, equal_nan=True), f"{what}: its {key} are not the dataset's points"


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(300)
@pytest.mark.parametrize(
    "name,grid_type,variable_dims",
    [pytest.param(*entry) for entry in SAMPLES],
    ids=[entry[0] for entry in SAMPLES],
)
def test_selected_variable_keeps_the_grid_of_the_dataset(name, grid_type, variable_dims):
    # every sample whose variables name a CF grid mapping: a variable selected from
    # the dataset promoted to coordinates, and one selected from a file decoded all
    # the way, are detected on the very grid the whole dataset is — its type, its
    # gridspec, its dimensions, its eckit grid and its points — and neither reports a
    # mapping as missing
    path = get_test_data(name, subfolder="xr")

    with xr.open_dataset(path) as ds:
        references = _grid_mapping_variables(ds)
        assert references, f"{name}: no variable of the sample refers to a grid mapping"

        whole = {str(v.name): _answer(v) for v in _detect(ds, f"{name}: the dataset")}
        promoted = promote_grid_mappings(ds)

    with xr.open_dataset(path, decode_coords="all") as decoded:
        # the mappings the attributes name, in the plain and in the expanded form
        # alike, are coordinates of both objects: that is what travels with a
        # selection made from either of them
        for _, reference in references:
            for mapping, _coords in parse_grid_mapping(reference):
                assert mapping in promoted.coords, f"{name}: {mapping} is no coordinate of the promoted dataset"
                assert mapping in decoded.coords, f"{name}: {mapping} is no coordinate of the decoded dataset"

        for variable, reference in references:
            assert variable in whole, f"{name}: the dataset detected no grid for {variable}"
            expected = whole[variable]

            # what the dataset answers for the variable is the answer the sample is
            # expected to give at all: parity with a detection which lost its own
            # grid would prove nothing
            answer = f"{name}: {variable}: the dataset answers {expected['grid_type']}, not {grid_type}"
            assert expected["grid_type"] == grid_type, answer
            assert expected["ek_grid_type"] == _EK_GRID_TYPE[grid_type]
            assert expected["variable_dims"] == tuple(variable_dims)

            for how, source in (("promote_grid_mappings", promoted), ("decode_coords='all'", decoded)):
                found = _detect(source[variable].to_dataset(), f"{name}: {variable} of the {how} dataset")
                assert len(found) == 1, f"{name}: {variable} selected from {how} detected {len(found)} variables"

                where = f"{name}: {variable} of {how}, referring to {reference!r}"
                _assert_same_grid(_answer(found[0]), expected, where)


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_reduced_gaussian_data_array_reports_the_mapping_it_lost():
    # the one mapping no selection can keep: the grid mapping of a CF reduced
    # Gaussian sample names the table of points per latitude, which runs along the
    # latitudes of the grid and can therefore be no coordinate of the variable. The
    # dataset is detected as the reduced Gaussian grid it is; a variable of it has
    # nothing left to place itself with, and says so once rather than quietly
    path = get_test_data("t2m_N16.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        (whole,) = _detect(ds, "t2m_N16.nc: the dataset")
        assert whole.xr_grid.grid_type == "reduced_gg"
        assert whole.ek_grid.type == "reduced_gg"
        assert whole.geo_dims == ("reduced_gaussian_index",)

        references = _grid_mapping_variables(ds)
        assert [name for name, _ in references] == ["air_temperature"], references

        (variable, reference) = references[0]
        assert reference == "reduced_gaussian", reference

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            selected = get_variables(ds[variable].to_dataset())

        reported = [w for w in caught if issubclass(w.category, UserWarning)]
        assert len(reported) == 1, [str(w.message) for w in reported]

        message = str(reported[0].message)
        assert f"'{reference}'" in message, message
        assert f"'{variable}'" in message, message
        assert "reduced Gaussian" in message, message

        # no crash, and no grid either: without the table the mapping names, the
        # variable holds no coordinates which would place it by themselves
        assert selected == []

        # and keeping the mapping with the variable is no help here, which is why
        # this sample is none of the parity cases above: the promoted selection
        # carries a mapping whose table it still cannot reach, and is still no
        # geographical variable of its own
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            promoted = get_variables(promote_grid_mappings(ds)[variable].to_dataset())
        assert promoted == []


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(180)
def test_data_array_of_a_projected_sample_still_reports_its_mapping():
    # the sanity of all that parity: the variable of a projected file, selected from
    # a dataset nobody promoted or fully decoded, names a mapping the selection does
    # not hold. The report is made once, and the grid is the one the coordinates
    # alone have always given — the points of the file's own lat/lon field, with no
    # projection to place them with a spec of their own
    path = get_test_data("swiss_grid_lv95.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            (selected,) = get_variables(ds["PS"].to_dataset())

    reported = [w for w in caught if issubclass(w.category, UserWarning)]
    assert len(reported) == 1, [str(w.message) for w in reported]

    message = str(reported[0].message)
    assert "'grid_mapping_1'" in message, message
    assert "'PS'" in message, message
    assert "promote_grid_mappings" in message, message
    assert "decode_coords" in message, message

    assert selected.name == "PS"
    assert selected.xr_grid.grid_spec is None
    assert selected.xr_grid.grid_type is None
    assert selected.ek_grid.type == "unstructured_ll"
    assert selected.ek_grid.shape == (231 * 361,)
    assert selected.geo_dims == ("y_1", "x_1")

    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in selected.xr_grid.latlons)
    assert np.isfinite(lat).all() and np.isfinite(lon).all()
    assert 45.0 < lat.min() and lat.max() < 48.0
