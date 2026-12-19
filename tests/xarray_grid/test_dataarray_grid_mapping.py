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

The last section runs the same question on in-memory CF reduced Gaussian samples,
the one family whose mapping names a variable — the table of points per latitude —
which no selection can ever keep. A mapping which carries the draft CF
``gaussian_number`` names its grid from the mapping alone, so such a selection
keeps the grid the whole dataset has; the tests walk the precedence of the two
ways of naming it, the table winning where the data still holds one and a table
which is held and unusable naming no grid, number or none. The section ends on the
real sub-area sample of the download server whose mapping carries that number, read
with the default decoding and no promotion at all.
"""

import warnings

import numpy as np
import pytest

from earthkit.geo.grids.xarray import promote_grid_mappings
from earthkit.geo.grids.xarray.guesser import parse_grid_mapping
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.grids.xarray.reduced_gaussian import cf_reduced_gaussian_encoding
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")
eckit_geo = pytest.importorskip("eckit.geo")

# every sample whose data variables refer to a CF grid mapping, with the answer the
# whole dataset gives for them: the grid type of that detection and the dimensions a
# variable of the file is indexed by. The two controls give a plain lat/lon grid
# whichever way the data is read, and are here because "the same as the dataset" is
# only worth proving once the selection has something to lose.
#
# The two geostationary samples scan angles wider than the disk their
# perspective point height sees: their points past the limb are NaN in the
# grid's latlons, which eckit cannot echo back as the box of a regular_xy grid
# (see ECKIT_OFF_DISC_SPEC below), so no spec is claimed for them today and the
# pair is marked.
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


# The geostationary samples whose scan reaches past the disk: eckit 2.5.1.38 aborts
# — "Assertion failed: min_.lon() <= max_.lon() && min_.lat() <= max_.lat()"
# (BoundingBox.cc:69) — when the .spec of a geostationary regular_xy grid with
# off-disk points is read, because it answers the points past the limb with a NaN and
# takes the box of its own latlons. src therefore claims no spec for them (the abort
# guard of _grid_spec_matches), so neither the dataset nor a selection of it answers a
# grid type. The fix belongs in eckit, in answering a bounding box of the points it
# does not have; until then these samples are marked, not let pass untested
ECKIT_OFF_DISC_SPEC = {
    "gdal_geos_microradian.nc",
    "gdal_geos_rad.nc",
}


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(300)
@pytest.mark.parametrize(
    "name,grid_type,variable_dims",
    [
        pytest.param(
            *entry,
            marks=pytest.mark.xfail(
                strict=True,
                run=True,
                reason=(
                    f"eckit 2.5.1.38 aborts — 'Assertion failed: min_.lon() <= max_.lon() && "
                    "min_.lat() <= max_.lat()' (BoundingBox.cc:69) — when the .spec of a "
                    f"geostationary regular_xy grid with off-disk points is read, so src claims "
                    f"no spec for {entry[0]} and neither the dataset nor a selection of it "
                    "answers a grid type (see ECKIT_OFF_DISC_SPEC of test_cf_grid_mappings.py; "
                    "needs eckit to answer a bounding box of the points it does not have)"
                ),
            ),
        )
        if entry[0] in ECKIT_OFF_DISC_SPEC
        else pytest.param(*entry)
        for entry in SAMPLES
    ],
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


# ---------------------------------------------------------------------------------------
# The gaussian_number: the grid of a reduced Gaussian selection which lost its table
# ---------------------------------------------------------------------------------------

# The table of points per latitude a reduced Gaussian mapping names runs along the
# latitudes of the grid and can be no coordinate of the variable, so a variable cut
# from its dataset loses it — as t2m_N16.nc above does, which is why it stays
# undetected: its mapping carries no gaussian_number either. These in-memory samples
# give the mapping one, and the detection below reads the precedence the plan sets:
# the table names the grid when the data holds one (and a table which is held and
# unusable names no grid, number or none); the number names it when the data holds
# no table at all; a number which is there and contradicts the table, or is not a
# positive whole number, says no grid either.

# the ways a dataset may hold, or not, the table its mapping names
TABLE_MODES = ("named", "absent", "unheld", "not_1d", "wrong_latdim")


def _cf_indices(name: str, area=None) -> np.ndarray:
    """The increasing global CF index of the points of ``name``, or of its ``area``."""
    spec = {"grid": name} if area is None else {"grid": name, "area": area}
    encoding = cf_reduced_gaussian_encoding(eckit_geo.Grid(spec))
    assert encoding is not None, spec

    indices = np.asarray(encoding.indices, dtype=np.int64)
    return indices if encoding.order is None else indices[np.asarray(encoding.order)]


def _selective_index(name: str) -> np.ndarray:
    """The increasing global indices of a subset of ``name`` no area describes."""
    return np.union1d(_cf_indices(name, [80, -170, 60, -130]), _cf_indices(name, [-60, 10, -80, 50]))


def _cf_reduced_gaussian_dataset(
    name: str,
    area=None,
    index=None,
    *,
    number="auto",
    table: str = "named",
    accumulated: bool = False,
    pl=None,
) -> xr.Dataset:
    """A synthetic CF reduced Gaussian dataset whose mapping carries a ``gaussian_number``.

    The structure mirrors ``t2m_O1280.nc``: the field ``air_temperature`` is indexed
    by the ``reduced_gaussian_index`` and a ``time`` of size 2, and the grid is
    described by the ``reduced_gaussian`` mapping and the global table of points per
    latitude it names. The mapping is made a coordinate of the dataset, the way
    :func:`~earthkit.geo.grids.xarray.promote_grid_mappings` and
    ``xr.open_dataset(..., decode_coords="all")`` leave it, so that a variable
    selected from the dataset keeps it — and loses the table, which the selection
    is about.

    Parameters
    ----------
    name : str
        The eckit name of the global grid, e.g. ``"O8"`` or ``"N16"``.
    area : Optional[List]
        The ``[north, west, south, east]`` area whose points the dataset holds.
    index : Optional[np.ndarray]
        The increasing global indices the dataset holds; a subset no area describes.
        Mutually exclusive with ``area``.
    number : Any
        The ``gaussian_number`` written on the mapping: the string ``"auto"`` for
        the resolution of the grid (its rows of one hemisphere), ``None`` to leave
        the attribute off, anything else verbatim.
    table : str
        One of ``TABLE_MODES``: "named" holds the 1D ``pl`` variable the mapping
        names along its ``latitude_dimension``; "absent" names no table and holds
        none; "unheld" names one the dataset does not hold; "not_1d" holds the
        named table 2D; "wrong_latdim" holds it along another dimension than the
        one the mapping names.
    accumulated : bool
        Whether the named table is the accumulated points per latitude.
    pl : Optional[Any]
        The points per latitude the dataset holds under the name the mapping
        gives it, instead of the global table of the grid: content which is
        malformed — a dropped line, a broken mirror, a fractional count, a
        table following the octahedral rule of no grid — which no ``table``
        mode can say. The latitude lines go with it, so a table of another
        length still runs along the dimension the mapping names; no check
        reads the values of those lines, only their count.

    Returns
    -------
    xr.Dataset
    """
    assert not (area is not None and index is not None), "area and index are mutually exclusive"
    assert table in TABLE_MODES, table

    # the mapping and the table always describe the GLOBAL grid, whichever part of
    # it the dataset's index holds; a grid built without an area iterates exactly
    # the points the CF global index numbers, so its point i is the one i names
    global_encoding = cf_reduced_gaussian_encoding(eckit_geo.Grid({"grid": name}))
    point_lat = np.asarray(eckit_geo.Grid({"grid": name}).to_latlons()[0], dtype=np.float64).reshape(-1)

    indices = _cf_indices(name, area) if index is None else np.sort(np.asarray(index, dtype=np.int64))
    f = np.sin(np.deg2rad(point_lat[indices]))
    values = np.stack([f, 1.5 * f + 1.0])

    attrs = {"grid_mapping_name": "reduced_gaussian", "grid_subtype": global_encoding.subtype}
    if isinstance(number, str) and number == "auto":
        number = int(global_encoding.pl.size // 2)
    if number is not None:
        attrs["gaussian_number"] = number

    # the table the dataset holds: the global one of the grid, or whatever
    # content the caller says; its latitude lines go with it, of whichever
    # number — a table of another length still runs along a dimension the
    # mapping can name
    counts = np.asarray(global_encoding.pl) if pl is None else np.asarray(pl)
    latitudes = np.asarray(global_encoding.latitudes)
    if latitudes.size < counts.size:
        latitudes = np.concatenate((latitudes, np.full(counts.size - latitudes.size, latitudes[-1])))
    latitudes = latitudes[: counts.size]

    coords = {
        "time": ("time", np.array(["2026-01-01", "2026-01-02"], dtype="datetime64[ns]")),
        "reduced_gaussian_index": (
            "reduced_gaussian_index",
            indices,
            {"standard_name": "reduced_gaussian_index", "units": "1"},
        ),
        "lat": ("lat", latitudes, {"standard_name": "latitude", "units": "degrees_north"}),
    }

    ds = xr.Dataset(
        {
            "air_temperature": xr.Variable(
                ("time", "reduced_gaussian_index"),
                values,
                attrs={"standard_name": "air_temperature", "units": "K", "grid_mapping": "reduced_gaussian"},
            )
        },
        coords=coords,
    )

    if table != "absent":
        attrs["latitude_dimension"] = "lat"
        attrs["accumulated_points_per_latitude" if accumulated else "points_per_latitude"] = "pl"

    pl_values = np.cumsum(counts) if accumulated else counts
    if table == "named":
        ds["pl"] = xr.Variable(("lat",), pl_values, attrs={"long_name": "number of points per latitude", "units": "1"})
    elif table == "not_1d":
        ds["pl"] = xr.Variable(("x", "y"), pl_values.reshape(2, -1))
    elif table == "wrong_latdim":
        # a 1D table along a dimension the mapping does not name: present, and
        # still no table the reader can use
        ds["pl"] = xr.Variable(("lines",), pl_values)

    # "absent" and "unheld" hold no table variable: the mapping either names none,
    # or names one which is only ever gone from the data, as it is from any
    # selection made of a dataset which does hold it
    ds["reduced_gaussian"] = xr.DataArray(0, attrs=attrs)
    return ds.set_coords("reduced_gaussian")


def _selected(variable):
    """The variable alone, with its mapping coordinate and none of the tables."""
    return variable.to_dataset()


@pytest.mark.parametrize(
    "name,kwargs",
    [
        pytest.param("O8", {}, id="octahedral-global"),
        pytest.param("O16", {"area": [60, 10, 30, 40]}, id="octahedral-area"),
        pytest.param("O32", {"area": [60, -10, 30, 40]}, id="octahedral-crossing"),
        pytest.param("O32", {"index": _selective_index("O32")}, id="selective-O32"),
        pytest.param("N16", {}, id="normal-global"),
        pytest.param("N32", {"area": [50, 10, 20, 60]}, id="normal-area"),
    ],
)
def test_reduced_gaussian_selection_with_number_keeps_the_grid_of_the_dataset(name, kwargs):
    # the plan's target case, on the parity model of the download tests above: the
    # mapping names the table AND carries the number; the dataset is read through
    # its table, a variable selected from it keeps the mapping and loses the table
    # running along the latitudes, and the number names the very same grid for it —
    # including the permutation of a crossing area and the scattered points of a
    # selective subset, which are the index's business and not the naming's
    ds = _cf_reduced_gaussian_dataset(name, number="auto", table="named", **kwargs)

    da = ds["air_temperature"]
    assert "reduced_gaussian" in da.coords, "the mapping must travel with the selection"
    assert "pl" not in da.coords and "lat" not in da.coords, "the table must not travel with it"

    (whole,) = _detect(ds, f"{name}: the dataset")
    (selected,) = _detect(_selected(da), f"{name}: the selection")

    if "index" in kwargs:
        # the unstructured treatment of a selective subset: no spec, the points
        # themselves; which global grid numbers them is the number's, and the
        # parity below is what proves it the same one the table named
        assert selected.xr_grid.grid_spec is None
        assert selected.ek_grid.type == "unstructured_ll"
    else:
        assert selected.ek_grid.type == "reduced_gg"
        if "area" in kwargs:
            assert selected.xr_grid.grid_spec["grid"] == name and "area" in selected.xr_grid.grid_spec
        else:
            assert selected.xr_grid.grid_spec == {"grid": name}

    assert whole.xr_grid.grid_spec == selected.xr_grid.grid_spec
    _assert_same_grid(_answer(selected), _answer(whole), f"{name} {kwargs}: the selection")


@pytest.mark.parametrize(
    "name,table",
    [
        pytest.param("O8", "absent", id="octahedral-names-no-table"),
        pytest.param("O16", "unheld", id="octahedral-table-not-held"),
        pytest.param("N16", "absent", id="normal-names-no-table"),
        pytest.param("N16", "unheld", id="normal-table-not-held"),
    ],
)
def test_reduced_gaussian_number_without_a_table_names_the_grid(name, table):
    # a mapping which names no table, or names one the data does not hold: the
    # number stands in for it and names the global grid for the dataset as much
    # as for a selection of it
    ds = _cf_reduced_gaussian_dataset(name, number="auto", table=table)

    (whole,) = _detect(ds, f"{name}: the dataset, table '{table}'")
    (selected,) = _detect(_selected(ds["air_temperature"]), f"{name}: the selection, table '{table}'")

    assert whole.xr_grid.grid_spec == {"grid": name}
    assert selected.xr_grid.grid_spec == {"grid": name}
    assert selected.ek_grid.type == "reduced_gg"


@pytest.mark.parametrize("table", ["not_1d", "wrong_latdim"])
def test_reduced_gaussian_unusable_table_names_no_grid(table):
    # a table the data holds but cannot read says no grid, and the valid number
    # the same mapping carries cannot mend it: only a table which is not there at
    # all leaves the naming to the number
    ds = _cf_reduced_gaussian_dataset("O8", number="auto", table=table)
    assert _detect(ds, f"O8 with a '{table}' table and a valid number") == []


# the global table of O8, held whole in the datasets below, and its content made
# wrong in the ways a readable array can be: a line dropped from it, the mirror
# of its halves broken, a count which is no whole number, and a table which
# mirrors itself in an even number of lines but follows the rule of no grid
_OCTA8_PL = np.concatenate((20 + 4 * np.arange(8), (20 + 4 * np.arange(8))[::-1]))

_NOT_MIRRORED = _OCTA8_PL.copy()
_NOT_MIRRORED[1] += 4

_NO_RULE = _OCTA8_PL + 1

_FRACTIONAL = _OCTA8_PL.astype(np.float64)
_FRACTIONAL[3] += 0.5

MALFORMED_TABLE_CONTENT = [
    pytest.param(_OCTA8_PL[:-1], "line dropped", id="odd-rows"),
    pytest.param(_NOT_MIRRORED, "mirror broken", id="not-mirrored"),
    pytest.param(_NO_RULE, "no grid's rule", id="no-grid-follows-the-rule"),
    pytest.param(_FRACTIONAL, "fractional count", id="fractional-count"),
]


@pytest.mark.parametrize("accumulated", [False, True], ids=["plain", "accumulated"])
@pytest.mark.parametrize("pl,why", MALFORMED_TABLE_CONTENT)
def test_reduced_gaussian_malformed_table_content_names_no_grid(pl, why, accumulated):
    # a table the data holds and can read as an array, but whose content is the
    # table of no grid: it is still the held table which decides, and a table
    # which decides nothing leaves no grid behind — the valid number the same
    # mapping carries cannot mend a content which is there and wrong, plain or
    # accumulated
    ds = _cf_reduced_gaussian_dataset("O8", number="auto", table="named", accumulated=accumulated, pl=pl)
    assert _detect(ds, f"O8 with a {why} table and a valid number") == []

    # the very same mapping on a variable selected out of that dataset: there the
    # table is not held at all, and an absent table is exactly the one the number
    # stands in for — which is what tells the two rule-3 cases from the rule-2 one
    (selected,) = _detect(_selected(ds["air_temperature"]), f"selection of the {why} dataset")
    assert selected.xr_grid.grid_spec == {"grid": "O8"}


def test_reduced_gaussian_table_wins_and_the_number_must_agree():
    # the table of O8's sixteen lines names the grid; a number equal to its half
    # agrees with it and changes nothing
    ds = _cf_reduced_gaussian_dataset("O8", number=8, table="named")
    (whole,) = _detect(ds, "O8 table, matching number")
    assert whole.xr_grid.grid_spec == {"grid": "O8"}

    # a number which is there and is not the one the table holds contradicts it:
    # the metadata says no grid — not even the 6 of the number, nor the grid the
    # table alone would name
    for wrong in (6, 9, 16):
        ds = _cf_reduced_gaussian_dataset("O8", number=wrong, table="named")
        assert _detect(ds, f"O8 table against gaussian_number {wrong}") == []


def test_reduced_gaussian_accumulated_table():
    # the accumulated points per latitude is the table it decodes to: it names the
    # grid and the number has to agree with it, exactly as with a plain one
    ds = _cf_reduced_gaussian_dataset("O8", number=8, table="named", accumulated=True)
    (whole,) = _detect(ds, "accumulated O8 table, matching number")
    assert whole.xr_grid.grid_spec == {"grid": "O8"}

    # a selection never sees the accumulated table either: like every other
    # held table, the variable loses it and the number stands in for it
    (selected,) = _detect(_selected(ds["air_temperature"]), "selection of the accumulated dataset")
    assert selected.xr_grid.grid_spec == {"grid": "O8"}

    ds = _cf_reduced_gaussian_dataset("O8", number=9, table="named", accumulated=True)
    assert _detect(ds, "accumulated O8 table against gaussian_number 9") == []


@pytest.mark.parametrize(
    "number", [8, np.int64(8), np.int32(8), np.uint8(8), 8.0, np.float64(8.0), np.array(8), np.array(8.0)]
)
def test_reduced_gaussian_number_forms(number):
    # every spelling of a positive whole number is the same number of the same
    # grid, the 0D array of an int or a float included
    ds = _cf_reduced_gaussian_dataset("O8", number=number, table="absent")
    (variable,) = _detect(_selected(ds["air_temperature"]), f"gaussian_number {number!r}")
    assert variable.xr_grid.grid_spec == {"grid": "O8"}


@pytest.mark.parametrize(
    "number",
    [
        0,
        -8,
        "8",
        b"8",
        3.5,
        np.float32(3.5),
        np.nan,
        np.inf,
        -np.inf,
        True,
        False,
        np.bool_(True),
        pytest.param(np.array("8"), id="string-array"),
        pytest.param(np.array(True), id="bool-array"),
        pytest.param(np.array([8.0]), id="vector"),
        pytest.param(np.complex64(8 + 2j), id="complex64"),
        pytest.param(np.complex128(8 + 2j), id="complex128"),
        pytest.param(10**400, id="huge-int"),
        pytest.param(np.array(10**400), id="huge-int-array"),
    ],
)
def test_reduced_gaussian_invalid_number_names_no_grid(number):
    # with no table to stand in for, a number which is there and is not one names
    # no grid: nothing is detected, and nothing is raised — the 0D array of a
    # wrong type, the complex whose imaginary part a conversion would drop and
    # the integer too large to count anything included
    ds = _cf_reduced_gaussian_dataset("O8", number=number, table="absent")
    assert _detect(_selected(ds["air_temperature"]), f"invalid gaussian_number {number!r}") == []


@pytest.mark.parametrize(
    "number",
    [0, "8", np.nan, True, pytest.param(np.array("8"), id="string-array"), np.complex128(8 + 2j), 10**400],
)
def test_reduced_gaussian_invalid_number_voids_the_valid_table(number):
    # metadata which is there and wrong is worse than absent: with a valid table
    # beside it the grid is named by the table, but a number which contradicts
    # itself takes the whole mapping down with it
    ds = _cf_reduced_gaussian_dataset("O8", number=number, table="named")
    assert _detect(ds, f"valid O8 table against invalid gaussian_number {number!r}") == []


@pytest.mark.parametrize(
    "changes,detected",
    [
        pytest.param({"grid_subtype": "linear"}, False, id="bad-subtype"),
        pytest.param({"grid_subtype": None}, False, id="no-subtype"),
        pytest.param({"grid_mapping_name": "reduced_gaussian_grid"}, False, id="not-a-reduced-gaussian-name"),
        pytest.param({"longitude_of_first_meridian": 180.0}, False, id="meridian-off-greenwich"),
        pytest.param({"longitude_of_first_point": 10.0}, False, id="first-point-off-greenwich"),
        pytest.param({"longitude_of_first_point": 0.0}, True, id="first-point-at-greenwich"),
    ],
)
def test_reduced_gaussian_number_needs_the_mapping(changes, detected):
    # the number names a grid under the same mapping rules as the table: no valid
    # subtype, or a first meridian which is not Greenwich, leaves it with nothing.
    # A few files spell the meridian longitude_of_first_point: the guesser folds
    # it into the CF name before the check, on the number path as on the table's
    ds = _cf_reduced_gaussian_dataset("O8", number=8, table="absent")

    attrs = dict(ds["reduced_gaussian"].attrs)
    for key, value in changes.items():
        if value is None:
            del attrs[key]
        else:
            attrs[key] = value
    ds["reduced_gaussian"] = xr.DataArray(0, attrs=attrs)
    ds = ds.set_coords("reduced_gaussian")

    found = _detect(_selected(ds["air_temperature"]), f"mapping {changes}")
    assert bool(found) == detected
    if detected:
        assert found[0].xr_grid.grid_spec == {"grid": "O8"}


def test_reduced_gaussian_selection_without_table_or_number_names_nothing():
    # neither way of naming the grid: the old answer, unchanged — the selection is
    # no geographical variable, and reports no grid rather than guessing one (the
    # clear regrid error for it is held in tests/regrid/regrid_mir)
    ds = _cf_reduced_gaussian_dataset("O8", number=None, table="named")
    assert _detect(_selected(ds["air_temperature"]), "O8 selection with no table and no number") == []


# ---------------------------------------------------------------------------------------
# The number on a real file of the download server
# ---------------------------------------------------------------------------------------

# t2m_O1280_subarea_gaussian_number.nc lives in the test-data/xr/ folder of the ECMWF
# download server — the URL_ROOT of earthkit.geo.utils.testing which get_test_data
# downloads from — and is a rectangular cut of the real O1280 t2m sample: 39,277 of
# the 6,599,680 points of the grid, the area from 33.076 N, 33.301 E to 73.497 N,
# 44.945 E. Unlike t2m_O1280.nc, it names the gaussian_number of its grid on the
# mapping next to the global table of points per latitude, and writes that mapping as
# a coordinate of the field: the selection of the test is therefore one which keeps
# the number and loses the table, made from a dataset nobody promoted or fully
# decoded, exactly as a plain xr.open_dataset hands it over.
_O1280_SUBAREA_FILE = "t2m_O1280_subarea_gaussian_number.nc"

# the [north, west, south, east] of the cut, to the millidegree the sample says
_O1280_SUBAREA = [73.497, 33.301, 33.076, 44.945]


@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(300)
def test_reduced_gaussian_O1280_subarea_gaussian_number():
    # the plan's target case on the real file rather than a synthetic one: the
    # dataset is read through its table of points per latitude and a variable
    # selected from it, with the default decoding and no promotion, is read through
    # the gaussian_number alone — and both are the same O1280 area, point for point
    path = get_test_data(_O1280_SUBAREA_FILE, subfolder="xr")

    with xr.open_dataset(path) as ds:
        # what the file holds: the mapping as a coordinate of the field, its table
        # along the latitudes as a data variable the field cannot reach, and the
        # field indexed by the compress coordinate of the sub-area
        mapping = ds["reduced_gaussian"].attrs
        assert mapping["grid_mapping_name"] == "reduced_gaussian"
        assert mapping["grid_subtype"] == "octahedral"
        assert mapping["latitude_dimension"] == "lat"
        assert mapping["points_per_latitude"] == "pl"
        assert int(mapping["gaussian_number"]) == 1280

        da = ds["air_temperature"]
        assert da.dims == ("time", "height", "grid_points")
        assert da.sizes["grid_points"] == 39_277
        assert da.attrs["grid_mapping"] == "reduced_gaussian"

        # the mapping travels with the selection, the table does not: that is the
        # whole question these tests are about
        assert "reduced_gaussian" in da.coords, "the file writes the mapping as a coordinate"
        assert "pl" in ds.data_vars and "pl" not in ds.coords, "the table runs along the latitudes"

        selection = _selected(da)
        assert "pl" not in selection.variables, "the selection reaches no table"

        (whole,) = _detect(ds, f"{_O1280_SUBAREA_FILE}: the dataset")
        (selected,) = _detect(selection, f"{_O1280_SUBAREA_FILE}: the selection")

        for what, answer in (("the dataset", whole), ("the selection", selected)):
            spec = answer.xr_grid.grid_spec
            assert spec["grid"] == "O1280", f"{what} answers {spec}"
            assert spec["area"] == pytest.approx(_O1280_SUBAREA, abs=1e-3), f"{what} answers {spec}"
            assert answer.xr_grid.grid_type == "reduced_gg"
            assert answer.ek_grid.type == "reduced_gg"
            assert answer.geo_dims == ("grid_points",)

        assert whole.xr_grid.grid_spec == selected.xr_grid.grid_spec
        _assert_same_grid(_answer(selected), _answer(whole), f"{_O1280_SUBAREA_FILE}: the selection")
