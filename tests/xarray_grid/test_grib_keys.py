# (c) Copyright 2026 European Centre for Medium-Range Weather Forecasts (ECMWF).
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""The projected gridspecs of the GRIB keys a cfgrib variable carries.

The keys of a GRIB message describe the projection, the Earth, the extent and the
scanning mode of the grid it was written on, so a variable which carries them —
one decoded by cfgrib, or one read back from a NetCDF file written out of such a
dataset — can be recognised as a projected grid even after the CF grid mapping of
the file is gone. The CERRA sample of :func:`test_cerra_lambert_gridspec` is one
of those files; the grids of :func:`test_projected_grib_keys` are made for the
test, projecting a plane with pyproj the way the template of the same projection
would have laid it out.
"""

import numpy as np
import pytest

from earthkit.geo.grids.xarray.grib_keys import (
    grib_earth_strings,
    grib_grid_type,
    grib_gridspec_candidates,
    grib_proj_string,
    grib_value,
)
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# the sphere of the GRIB2 shape 6, which the parameterised templates and the
# ECMWF operational files are on: the Earth of a file which names none
DEFAULT_EARTH = "+R=6371229.0"

# one case per projected template: the PROJ definition the grid is made with, the
# GRIB keys which name that projection, and the first grid point of the message.
# The keys are the names ecCodes gives them, which are the ones cfgrib writes.
PROJECTED_GRIDS = {
    "lambert": dict(
        proj=f"+proj=lcc +lat_0=50 +lat_1=30 +lat_2=60 +lon_0=10 {DEFAULT_EARTH} +units=m +no_defs",
        keys={
            "GRIB_LaDInDegrees": 50.0,
            "GRIB_Latin1InDegrees": 30.0,
            "GRIB_Latin2InDegrees": 60.0,
            "GRIB_LoVInDegrees": 10.0,
        },
        first=(-4.0, 45.0),
    ),
    "polar_stereographic": dict(
        proj=f"+proj=stere +lat_ts=60 +lat_0=90 +lon_0=-100 +k_0=1 {DEFAULT_EARTH} +units=m +no_defs",
        keys={"GRIB_LaDInDegrees": 60.0, "GRIB_orientationOfTheGridInDegrees": -100.0},
        first=(-120.0, 55.0),
    ),
    "mercator": dict(
        proj=f"+proj=merc +lat_ts=20 +lat_0=0 +lon_0=0 {DEFAULT_EARTH} +units=m +no_defs",
        keys={"GRIB_LaDInDegrees": 20.0},
        first=(-30.0, 10.0),
    ),
    "lambert_azimuthal_equal_area": dict(
        proj=f"+proj=laea +lat_0=52 +lon_0=10 {DEFAULT_EARTH} +units=m +no_defs",
        keys={"GRIB_standardParallelInDegrees": 52.0, "GRIB_centralLongitudeInDegrees": 10.0},
        first=(5.0, 48.0),
    ),
}


# the Earths a message names, as the keys which name them and the PROJ definition
# they stand for: a file which lost the keys lost the Earth with them, and the
# ellipsoid of shape 2 is not one of the candidates of a file which names nothing
EARTHS = {
    "sphere of shape 6": ({"GRIB_shapeOfTheEarth": 6}, "+R=6371229.0"),
    "sphere of shape 0": ({"GRIB_shapeOfTheEarth": 0, "GRIB_radiusOfTheEarth": 6367470.0}, "+R=6367470.0"),
    "ellipsoid of shape 2": ({"GRIB_shapeOfTheEarth": 2}, "+a=6378160.0 +b=6356775.0"),
    "axes of the message": (
        {"GRIB_earthMajorAxisInMetres": 6378160.0, "GRIB_earthMinorAxisInMetres": 6356775.0},
        "+a=6378160.0 +b=6356775.0",
    ),
    # a radius no default of a file which names nothing stands for
    "sphere of the message": ({"GRIB_radiusOfTheEarth": 6378000.0}, "+R=6378000.0"),
}

SCANNING_MODES = [(False, True), (True, True), (False, False), (True, False)]


def projected_dataset(grid, nx=13, ny=9, dx=2e5, dy=2e5, scans=(False, True), earth=None):
    """A variable with the GRIB keys of a projected grid and its own latitudes and longitudes.

    Parameters
    ----------
    grid : str
        One of the keys of :data:`PROJECTED_GRIDS`.
    nx : int
        The number of points along the x axis of the grid.
    ny : int
        The number of points along its y axis.
    dx : float
        The spacing of the x axis, in metres.
    dy : float
        The spacing of the y axis, in metres.
    scans : (bool, bool)
        The two scanning bits of the template: whether the x axis is scanned from
        its east end, which is ``GRIB_iScansNegatively``, and whether the y axis is
        scanned from its south end, which is ``GRIB_jScansPositively``. Together
        they say which way the values of the variable run across the plane.
    earth : str, optional
        A key of :data:`EARTHS`, for a message which names its Earth; the grid is
        then made on that Earth. The default, None, makes it on the sphere of
        :data:`DEFAULT_EARTH` and writes no Earth key, the case of a file which
        lost them with the rest of the general section.

    Returns
    -------
    (xr.Dataset, (numpy.ndarray, numpy.ndarray))
        A dataset whose only variable carries the ``GRIB_*`` keys of the message
        and two dimensional ``latitude``/``longitude`` coordinates and holds no CF
        grid mapping — the shape of a NetCDF file written out of a cfgrib decoded
        dataset — and the ``(latitudes, longitudes)`` of its grid.
    """
    from pyproj import CRS, Transformer

    case = PROJECTED_GRIDS[grid]
    earth_keys, earth_proj = EARTHS[earth] if earth else ({}, DEFAULT_EARTH)

    crs = CRS.from_user_input(case["proj"].replace(DEFAULT_EARTH, earth_proj))
    to_plane = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
    to_frame = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)

    first_lon, first_lat = case["first"]
    x0, y0 = (float(value) for value in to_plane.transform(first_lon, first_lat))

    # the values of the variable run in the order the message scanned them: the
    # first point is the first value, and each axis runs from it its own way
    xs = x0 + np.arange(nx) * (dx if not scans[0] else -dx)
    ys = y0 + np.arange(ny) * (dy if scans[1] else -dy)
    lon, lat = (np.asarray(value) for value in to_frame.transform(*np.meshgrid(xs, ys)))
    lon = (lon + 180) % 360 - 180

    attrs = {"GRIB_gridType": grid, "GRIB_Nx": nx, "GRIB_Ny": ny, "GRIB_DxInMetres": dx, "GRIB_DyInMetres": dy}
    attrs.update(case["keys"])
    attrs.update({
        "GRIB_latitudeOfFirstGridPointInDegrees": float(lat[0, 0]),
        "GRIB_longitudeOfFirstGridPointInDegrees": float(lon[0, 0]),
        "GRIB_iScansNegatively": int(scans[0]),
        "GRIB_jScansPositively": int(scans[1]),
        "GRIB_numberOfPoints": nx * ny,
    })
    attrs.update(earth_keys)

    ds = xr.Dataset(
        {"t": (("y", "x"), np.ones((ny, nx), dtype=np.float32), attrs)},
        coords={"latitude": (("y", "x"), lat), "longitude": (("y", "x"), lon)},
    )
    return ds, (lat, lon)


def keys_of(ds, **changes):
    """A copy of ``ds`` whose variable carries the GRIB keys of its grid, with ``changes`` applied.

    A key given as None is left out of the attributes, which is how a file which
    never held one reads: a NetCDF file written out of a cfgrib dataset is free to
    keep any part of the general section of the message, or none of it.
    """
    attrs = dict(ds["t"].attrs)
    for key, value in changes.items():
        if value is None:
            attrs.pop(key, None)
        else:
            attrs[key] = value

    out = ds.copy()
    out["t"] = xr.DataArray(out["t"].values, dims=out["t"].dims, attrs=attrs)
    return out


def latlon_error(data, grid):
    """How far the points of the eckit grid ``grid`` sit from the coordinates of the variable ``data``."""
    latitudes, longitudes = (np.asarray(value) for value in grid.to_latlons())
    data_lat = data.latitude.values
    data_lon = data.longitude.values
    lat_error = float(np.max(np.abs(latitudes.reshape(data_lat.shape) - data_lat)))
    lon_error = float(np.max(np.abs((longitudes.reshape(data_lon.shape) - data_lon + 180) % 360 - 180)))
    return max(lat_error, lon_error)


@pytest.mark.parametrize("earth", sorted(EARTHS))
def test_projected_grib_keys_of_the_message_earth(earth):
    """A message which names its Earth is read on the Earth it names."""
    ds, _ = projected_dataset("lambert", earth=earth)
    keys, proj_earth = EARTHS[earth]

    # the Earth of the message comes before the ones a nameless file might be on
    assert grib_earth_strings(ds["t"].attrs)[0] == proj_earth

    (variable,) = get_variables(ds)
    assert variable.ek_grid.type == "regular_xy"
    assert latlon_error(ds["t"], variable.ek_grid) < 1e-3


def test_unnamed_earth_is_only_read_as_a_might_be():
    """A file which lost its Earth keys is read on an Earth it could be on, not on any.

    The sphere of a message which defined it itself is not one of the Earths a
    file which names none can stand for, and the tolerance of the point check
    leaves no room for the difference: the grid keeps its unstructured treatment
    rather than a projection on the wrong world.
    """
    ds, _ = projected_dataset("lambert", earth="sphere of the message")
    keys, _ = EARTHS["sphere of the message"]
    attrs = {k: None for k in keys}

    assert grib_earth_strings({k: v for k, v in ds["t"].attrs.items() if k not in keys}) == grib_earth_strings({})

    (variable,) = get_variables(keys_of(ds, **attrs))
    assert variable.ek_grid.type == "unstructured_ll"


@pytest.mark.parametrize("grid", sorted(PROJECTED_GRIDS))
def test_projected_grib_keys(grid):
    """The keys of a projected template make the grid of the variable's own points."""
    ds, _ = projected_dataset(grid)

    candidates = grib_gridspec_candidates(ds["t"].attrs)
    assert candidates, f"the keys of a {grid} grid make no gridspec"
    assert candidates[0]["type"] == "regular_xy"
    # the projection is the target of the eckit spec, which reads it as the PROJ
    # definition the keys make, EPSG code when it has one of those
    assert PROJECTED_GRIDS[grid]["proj"].split()[0] in candidates[0]["projection"]["target"]

    # the axes are those of the plane, from the first point of the scan, and the
    # message names no Earth so the sphere of the default is the one tried first
    assert candidates[0]["grid"] == [pytest.approx(2e5), pytest.approx(2e5)]
    assert "+R=6371229" in candidates[0]["projection"]["target"]

    (variable,) = get_variables(ds)
    assert variable.ek_grid.type == "regular_xy"
    assert variable.ek_grid.shape == (9, 13)
    assert latlon_error(ds["t"], variable.ek_grid) < 1e-3


@pytest.mark.parametrize(
    "grid, scans",
    [(grid, scans) for scans in SCANNING_MODES for grid in sorted(PROJECTED_GRIDS)],
)
def test_projected_grib_keys_scanning(grid, scans):
    """The scanning mode of the keys puts the axes of the grid the way the values run."""
    ds, _ = projected_dataset(grid, scans=scans)

    (variable,) = get_variables(ds)
    assert variable.ek_grid.type == "regular_xy"

    spec = variable.xr_grid.grid_spec
    # the new eckit regular_xy states the increments and the box it scans: the
    # way the axes run across the plane is the order of the grid, named for the
    # inner (x) axis first, and omitted when it is eckit's own i+j- default
    order = spec.get("order", "i+j-")
    assert (order[1] == "-") == scans[0]
    assert (order[3] == "+") == scans[1]
    assert latlon_error(ds["t"], variable.ek_grid) < 1e-3


def test_grib_keys_are_not_the_grid_of_the_variable():
    """Keys which disagree with the points leave the grid unstructured, and raise nothing.

    The keys of a message are the word of the file which wrote them, which a
    replaced attribute is free to contradict: the points of the data have the last
    word, and a gridspec which does not reproduce them is left out, whatever the
    keys said about it.
    """
    ds, _ = projected_dataset("lambert")
    attrs = ds["t"].attrs

    # the meridian of the projection is not the one of the grid
    (wrong,) = get_variables(keys_of(ds, GRIB_LoVInDegrees=attrs["GRIB_LoVInDegrees"] + 20))
    assert wrong.ek_grid.type == "unstructured_ll"

    # the spacing of the message is not the one of the grid
    (wrong,) = get_variables(keys_of(ds, GRIB_DxInMetres=attrs["GRIB_DxInMetres"] * 2))
    assert wrong.ek_grid.type == "unstructured_ll"

    # a grid which does not say how large it is
    (none,) = get_variables(keys_of(ds, GRIB_Nx=None, GRIB_DxInMetres=None))
    assert none.ek_grid.type == "unstructured_ll"


def test_earth_of_the_keys_does_not_veto_the_ones_a_file_might_be_on():
    """An Earth key the points contradict leaves the other candidates of the file standing.

    The Earth of the message is the likeliest one, but a file whose key was
    replaced is no different from one which lost it: the gridspecs the keys may
    mean are offered in order, and the points of the data choose between them.
    """
    ds, _ = projected_dataset("lambert")

    (variable,) = get_variables(
        keys_of(ds, GRIB_earthMajorAxisInMetres=6378160.0, GRIB_earthMinorAxisInMetres=6356775.0)
    )
    assert variable.ek_grid.type == "regular_xy"
    # the ellipsoid of those keys is not the one of the grid: the sphere of the
    # file which names no Earth is
    assert "+R=6371229" in variable.xr_grid.grid_spec["projection"]["target"]


def test_grid_mapping_of_the_variable_wins_over_the_keys():
    """A variable which carries a CF grid mapping is described by that mapping.

    A file which holds both describes its grid twice over, and the mapping is the
    description of the grid: the keys of the message it was written from are only
    read when the file holds no mapping for the variable to refer to.
    """
    ds, _ = projected_dataset("lambert")

    # a mapping of another projection, which does not describe these points: the
    # keys, which do, are not read behind it, and the grid keeps its points
    mapping = dict(
        grid_mapping_name="polar_stereographic",
        latitude_of_projection_origin=60.0,
        straight_vertical_longitude_from_pole=-100.0,
        earth_radius=6371229.0,
    )
    ds["mapping"] = xr.DataArray(0, attrs=mapping)
    ds["t"] = ds["t"].assign_attrs(grid_mapping="mapping")

    (variable,) = get_variables(ds)
    assert variable.ek_grid.type == "unstructured_ll"


def test_earth_of_the_keys():
    """The Earth the keys name comes first, and a file which names none offers candidates."""
    assert grib_earth_strings({})[0] == "+R=6371229.0"
    assert len(grib_earth_strings({})) == 3

    # the sphere or the ellipsoid of a documented shape
    assert grib_earth_strings({"GRIB_shapeOfTheEarth": 6})[0] == "+R=6371229.0"
    assert grib_earth_strings({"GRIB_shapeOfTheEarth": 8})[0] == "+R=6371200.0"
    assert grib_earth_strings({"GRIB_shapeOfTheEarth": 5})[0] == "+a=6378137.0 +b=6356752.314"

    # the Earth of the message itself, which beats the table of its shape
    assert grib_earth_strings({"GRIB_shapeOfTheEarth": 0, "GRIB_radiusOfTheEarth": 6367470.0})[0] == "+R=6367470.0"
    assert grib_earth_strings({"GRIB_earthMajorAxisInMetres": 6378160.0, "GRIB_earthMinorAxisInMetres": 6356775.0})[
        0
    ] == ("+a=6378160.0 +b=6356775.0")

    # a shape the codes do not define, which leaves nothing but the candidates
    assert grib_earth_strings({"GRIB_shapeOfTheEarth": 20}) == grib_earth_strings({})

    # every list of candidates is free of duplicates and bounded
    for attrs in (
        {},
        {"GRIB_shapeOfTheEarth": 6},
        {"GRIB_radius": 1.0},
        {"GRIB_shapeOfTheEarth": 3, "GRIB_radius": 2.0},
    ):
        found = grib_earth_strings(attrs)
        assert len(found) == len(set(found))
        assert 0 < len(found) <= 6


def test_proj_string_of_each_projection():
    """Each template becomes the PROJ definition ecCodes makes of the same keys."""
    keys = {
        "GRIB_LaDInDegrees": 50.0,
        "GRIB_Latin1InDegrees": 30.0,
        "GRIB_Latin2InDegrees": 60.0,
        "GRIB_LoVInDegrees": 10.0,
    }

    lcc = grib_proj_string("lambert", keys, DEFAULT_EARTH)
    assert lcc.startswith("+proj=lcc")
    for parameter in ("+lat_0=50", "+lat_1=30", "+lat_2=60", "+lon_0=10", "+R=6371229"):
        assert parameter in lcc, lcc

    # a tangential cone, whose two standard parallels are one, keeps both of them
    single = grib_proj_string("lambert", dict(keys, GRIB_Latin2InDegrees=30.0), DEFAULT_EARTH)
    assert "+lat_1=30" in single and "+lat_2=30" in single

    stere = grib_proj_string(
        "polar_stereographic", {"GRIB_LaDInDegrees": 60.0, "GRIB_LoVInDegrees": -100.0}, DEFAULT_EARTH
    )
    assert "+proj=stere" in stere and "+lat_0=90" in stere and "+lat_ts=60" in stere and "+lon_0=-100" in stere

    # the flag of the template names the south pole with its eighth bit
    south = grib_proj_string(
        "polar_stereographic",
        {"GRIB_LaDInDegrees": -60.0, "GRIB_orientationOfTheGridInDegrees": 12.0, "GRIB_projectionCentreFlag": 128},
        DEFAULT_EARTH,
    )
    assert "+lat_0=-90" in south and "+lon_0=12" in south

    merc = grib_proj_string("mercator", {"GRIB_LaDInDegrees": 20.0}, DEFAULT_EARTH)
    assert "+proj=merc" in merc and "+lat_ts=20" in merc

    laea = grib_proj_string(
        "lambert_azimuthal_equal_area",
        {"GRIB_standardParallelInDegrees": 52.0, "GRIB_centralLongitudeInDegrees": 10.0},
        DEFAULT_EARTH,
    )
    assert "+proj=laea" in laea and "+lat_0=52" in laea and "+lon_0=10" in laea

    # the parameters a projection needs, and a grid type which is not a projected one
    assert grib_proj_string("lambert", {}, DEFAULT_EARTH) is None
    assert grib_proj_string("regular_ll", keys, DEFAULT_EARTH) is None


def test_no_gridspec_from_keys_which_do_not_describe_a_grid():
    """Keys which do not make a projected grid make no candidate, and raise nothing."""
    case = PROJECTED_GRIDS["lambert"]
    attrs = dict(
        GRIB_gridType="lambert", GRIB_Nx=13, GRIB_Ny=9, GRIB_DxInMetres=2e5, GRIB_DyInMetres=2e5, **case["keys"]
    )
    attrs.update(GRIB_latitudeOfFirstGridPointInDegrees=45.0, GRIB_longitudeOfFirstGridPointInDegrees=0.0)

    # a grid type this module does not read, no grid type at all, or one held as bytes
    assert grib_gridspec_candidates(dict(attrs, GRIB_gridType="unstructured")) == []
    assert grib_gridspec_candidates({k: v for k, v in attrs.items() if k != "GRIB_gridType"}) == []
    assert grib_gridspec_candidates(dict(attrs, GRIB_gridType=b"lambert")) != []

    # a grid which does not say how large it is, nor how its axes are spaced
    for missing in ("GRIB_Nx", "GRIB_Ny", "GRIB_DxInMetres", "GRIB_DyInMetres"):
        assert grib_gridspec_candidates({k: v for k, v in attrs.items() if k != missing}) == [], missing
    assert grib_gridspec_candidates(dict(attrs, GRIB_DxInMetres=0.0)) == []

    # a projection whose parameters are not all there
    assert grib_gridspec_candidates({k: v for k, v in attrs.items() if k != "GRIB_Latin2InDegrees"}) == []

    # a grid whose values run along the y axis, which no (y, x) grid can follow
    assert grib_gridspec_candidates(dict(attrs, GRIB_jPointsAreConsecutive=1)) == []

    # an attribute which holds something else than a number
    assert grib_gridspec_candidates(dict(attrs, GRIB_Nx="thirteen")) == []
    assert grib_gridspec_candidates(None) == []


def test_malformed_keys_make_no_gridspec_and_raise_nothing():
    """Keys which hold no data, or no believable number, describe no grid and raise nothing.

    A file is free to write its attributes as it likes: a key left standing where
    a message did not carry one decodes to NaN, a writer which did not know the
    template may hold any type at all, and a count or an angle read off the NetCDF
    round-trip can be out of this Earth. The detection reads the keys only to
    recognise a grid, so a key which cannot be believed is a key which was never
    there: the variable keeps its unstructured treatment instead of raising.
    """
    case = PROJECTED_GRIDS["lambert"]
    attrs = dict(
        GRIB_gridType="lambert",
        GRIB_Nx=13,
        GRIB_Ny=9,
        GRIB_DxInMetres=2e5,
        GRIB_DyInMetres=2e5,
        GRIB_latitudeOfFirstGridPointInDegrees=45.0,
        GRIB_longitudeOfFirstGridPointInDegrees=0.0,
        GRIB_iScansNegatively=0,
        GRIB_jScansPositively=1,
        **case["keys"],
    )
    assert len(grib_gridspec_candidates(attrs)) > 0  # the keys, well held, do describe a grid

    # every key which sizes the grid or places and angles the projection
    essential = [
        "GRIB_Nx",
        "GRIB_Ny",
        "GRIB_DxInMetres",
        "GRIB_DyInMetres",
        "GRIB_latitudeOfFirstGridPointInDegrees",
        "GRIB_longitudeOfFirstGridPointInDegrees",
        "GRIB_LaDInDegrees",
        "GRIB_Latin1InDegrees",
        "GRIB_Latin2InDegrees",
        "GRIB_LoVInDegrees",
    ]
    for key in essential:
        for junk in (np.nan, np.inf, -np.inf, np.array(np.nan), "thirteen", None):
            assert grib_gridspec_candidates(dict(attrs, **{key: junk})) == [], (key, junk)

    # and a number which cannot be one: a grid cannot count a half of a point,
    # nor start off the Earth, nor run on a spacing which is not positive
    for bad in (0, -13, 13.5, np.array(-4.0)):
        assert grib_gridspec_candidates(dict(attrs, GRIB_Nx=bad)) == [], bad
        assert grib_gridspec_candidates(dict(attrs, GRIB_Ny=bad)) == [], bad
    for bad in (0.0, -2e5):
        assert grib_gridspec_candidates(dict(attrs, GRIB_DxInMetres=bad)) == [], bad
        assert grib_gridspec_candidates(dict(attrs, GRIB_DyInMetres=bad)) == [], bad
    assert grib_gridspec_candidates(dict(attrs, GRIB_latitudeOfFirstGridPointInDegrees=95.0)) == []
    assert grib_gridspec_candidates(dict(attrs, GRIB_longitudeOfFirstGridPointInDegrees=400.0)) == []
    assert grib_gridspec_candidates(dict(attrs, GRIB_LaDInDegrees=-91.0)) == []
    assert grib_gridspec_candidates(dict(attrs, GRIB_LoVInDegrees=1000.0)) == []


def test_malformed_earth_keys_are_read_as_no_earth_at_all():
    """An Earth key which holds no data says as little as a file which holds no Earth key.

    The shape of the Earth is a code of a table: no-data, a fraction of a code or
    a negative one names no Earth, and the file is tried on the default spheres,
    the point check deciding between them, exactly as it does for a message which
    named none.
    """
    defaults = grib_earth_strings({})
    assert len(defaults) > 1  # a nameless file leaves the spheres of the standard to be tried

    for junk in (np.nan, np.inf, -np.inf, np.array(np.nan), 2.5, -1, "sphere", None):
        assert grib_earth_strings({"GRIB_shapeOfTheEarth": junk}) == defaults, junk

    # so through the gridspec too: no-data on the Earth leaves the defaults standing
    case = PROJECTED_GRIDS["lambert"]
    attrs = dict(
        GRIB_gridType="lambert",
        GRIB_Nx=13,
        GRIB_Ny=9,
        GRIB_DxInMetres=2e5,
        GRIB_DyInMetres=2e5,
        GRIB_latitudeOfFirstGridPointInDegrees=45.0,
        GRIB_longitudeOfFirstGridPointInDegrees=0.0,
        **case["keys"],
    )
    assert grib_gridspec_candidates(dict(attrs, GRIB_shapeOfTheEarth=np.nan)) == grib_gridspec_candidates(attrs)


def test_grib_value_reads_only_finite_numbers():
    """A key holding NaN, an infinity or something unprintable reads as a key the file never held."""
    for junk in (np.nan, np.inf, -np.inf, np.array(np.nan), "thirteen", None, object()):
        assert grib_value({"GRIB_Nx": junk}, "Nx") is None, junk

    # a key which cannot be believed is passed over, and the next name is tried
    assert grib_value({"GRIB_DxInMetres": np.nan, "GRIB_DxInPentads": 5.0}, "DxInMetres", "DxInPentads") == 5.0

    # a finite zero dimensional value still reads
    assert grib_value({"GRIB_Nx": np.array(np.float64(13.0))}, "Nx") == 13.0


def test_variables_fall_back_on_malformed_keys_and_raise_nothing():
    """A variable whose message keys hold no data is still read: unstructured, not an exception.

    The keys are decoration for the detection: whatever they hold, a variable of
    a two dimensional lat/lon field is loaded and either detected from them or
    kept as unstructured points. An exception out of an attribute is not an
    answer to a file with strange metadata.
    """
    ds, _ = projected_dataset("lambert")
    (good,) = get_variables(ds)
    assert good.ek_grid.type == "regular_xy"

    for junk in (np.nan, np.inf, "fourteen", None):
        (v,) = get_variables(keys_of(ds, GRIB_Nx=junk))
        assert v.ek_grid.type == "unstructured_ll", junk

    # an Earth key gone wrong says nothing about the Earth: the file still reads,
    # on the default spheres, with the points of the variable as the referee
    (v,) = get_variables(keys_of(ds, GRIB_shapeOfTheEarth=np.inf))
    assert v.ek_grid.type == "regular_xy"


def test_axis_of_the_keys_starts_at_the_first_point_and_runs_with_the_scan():
    """The box of an axis starts at the first grid point of the message."""
    case = PROJECTED_GRIDS["lambert"]
    attrs = dict(
        GRIB_gridType="lambert", GRIB_Nx=5, GRIB_Ny=3, GRIB_DxInMetres=1000.0, GRIB_DyInMetres=1000.0, **case["keys"]
    )
    attrs.update(
        GRIB_latitudeOfFirstGridPointInDegrees=45.0,
        GRIB_longitudeOfFirstGridPointInDegrees=0.0,
        GRIB_iScansNegatively=0,
        GRIB_jScansPositively=1,
    )

    # the new eckit regular_xy states the increments of the plane and the box it
    # scans: the corner the scan starts from is the first grid point, stated
    # exactly, and the one it ends at lies half an increment past its last one
    (spec,) = grib_gridspec_candidates(attrs)[:1]
    assert spec["grid"] == [pytest.approx(1000), pytest.approx(1000)]
    west_start, south_start, east_end, north_end = spec["bounding_box_xy"]
    assert east_end - west_start == pytest.approx(4.5 * 1000)
    assert north_end - south_start == pytest.approx(2.5 * 1000)
    assert spec.get("order", "i+j-") == "i+j+"

    # the message scans the other way, and the axes follow it from the same point
    west = grib_gridspec_candidates(dict(attrs, GRIB_iScansNegatively=1))[0]
    assert west["bounding_box_xy"][2] == pytest.approx(west_start)
    assert west["bounding_box_xy"][0] == pytest.approx(west_start - 4.5 * 1000)
    assert west.get("order", "i+j-") == "i-j+"

    south = grib_gridspec_candidates(dict(attrs, GRIB_jScansPositively=0))[0]
    assert south["bounding_box_xy"][3] == pytest.approx(south_start)
    assert south["bounding_box_xy"][1] == pytest.approx(south_start - 2.5 * 1000)
    assert south.get("order", "i+j-") == "i+j-"

    # a message which does not say how it scans offers both ways of both axes
    unsaid = grib_gridspec_candidates({k: v for k, v in attrs.items() if "Scans" not in k})
    assert len(unsaid) > 1
    # the order names the inner (x) axis first, and eckit's own i+j- default is left out
    assert {value.get("order", "i+j-") for value in unsaid[:4]} == {"i+j+", "i+j-", "i-j+", "i-j-"}
    # the four first of them are the four ways of the first Earth of the list
    assert len({value["projection"]["target"] for value in unsaid[:4]}) == 1


def test_grid_type_and_values_of_the_keys():
    """The keys of a variable are read as the message wrote them."""
    assert grib_grid_type({"GRIB_gridType": "lambert"}) == "lambert"
    assert grib_grid_type({"GRIB_gridType": " Lambert "}) == "lambert"
    assert grib_grid_type({"GRIB_gridType": b"mercator"}) == "mercator"
    assert grib_grid_type({"GRIB_gridType": ""}) is None
    assert grib_grid_type({"GRIB_gridType": xr.DataArray(1.0)}) is None
    assert grib_grid_type({}) is None
    assert grib_grid_type(None) is None

    # a value read from a NetCDF file is a zero dimensional array, and the same
    # quantity is spelled differently by the editions of the codes
    assert grib_value({"GRIB_Nx": np.array(13)}, "Nx") == 13.0
    assert grib_value({"GRIB_Nx": xr.DataArray(13.0)}, "Nx") == 13.0
    assert grib_value({"GRIB_Ny": 1}, "Ny", "Nx") == 1.0
    assert grib_value({"GRIB_Nx": 13.0}, "Ny", "Nx") == 13.0
    assert grib_value({"GRIB_Nx": "thirteen"}, "Nx") is None
    assert grib_value({}, "Nx") is None
    assert grib_value(None, "Nx") is None


@pytest.mark.download
@pytest.mark.long_test
@pytest.mark.timeout(300)
def test_cerra_lambert_gridspec():
    """The CERRA file with the keys of its message and no CF grid mapping is a Lambert grid.

    The sample holds the ``GRIB_*`` keys of the message it comes from, and two
    dimensional latitudes and longitudes, but no grid mapping at all: the keys are
    the only description of its projection, and the points of the file the only
    check of what they mean. It names no Earth either, which leaves the sphere of
    the GRIB2 default to be tried first.
    """
    ds = xr.load_dataset(get_test_data("cerra_lambert_conformal_no_proj_info.nc", subfolder="xr"))
    variable = ds["t"]
    assert "grid_mapping" not in variable.attrs
    assert grib_grid_type(variable.attrs) == "lambert"
    assert not [key for key in variable.attrs if key.endswith(("OfTheEarth", "earthMajorAxisInMetres", "radius"))]

    candidates = grib_gridspec_candidates(variable.attrs)
    assert candidates[0]["projection"]["target"].startswith("+proj=lcc")

    (detected,) = [v for v in get_variables(ds) if v.name == "t"]
    assert detected.ek_grid.type == "regular_xy"
    assert detected.ek_grid.shape == (1069, 1069)

    spec = detected.xr_grid.grid_spec
    assert spec["type"] == "regular_xy"
    assert "lcc" in spec["projection"]["target"]
    # the message scans its points eastwards and northwards from its first one,
    # and the spacing of the axes is the one of the message
    assert spec["order"] == "i+j+"
    assert spec["grid"] == [pytest.approx(5500.0), pytest.approx(5500.0)]

    assert latlon_error(variable, detected.ek_grid) < 1e-3
