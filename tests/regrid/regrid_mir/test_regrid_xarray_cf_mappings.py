# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""MIR regridding of one sample of every grid the CF xarray reader detects.

Every grid mapping of CF 1.14 Appendix F, and every other grid the xarray reader has learned to
detect, is regridded end to end here: the file of that mapping is opened, the detection is checked
to find the grid it claims, and the field is handed to :func:`earthkit.geo.regrid` with no
``in_grid``, so that what reaches MIR is the gridspec the reader wrote. A projected mapping whose
PROJ description the reader could not use, or a HEALPix sphere it could not name, would come back
as the unstructured scatter of its points and regrid just the same: the detected grid type is
therefore the first thing each case asserts. The result is then checked to be the grid that was
asked for, to hold values over most of it, and to hold no value the input cannot account for.

MIR cannot fill a global output from a regional input (see the CORDEX test in
``test_regrid_xarray.py`` for the same note), so every regional sample is regridded onto a regular
lat/lon grid whose area lies well inside the footprint of that sample, at a step coarse enough to
keep the weight matrix small; only the two samples that really hold the whole globe -- the HEALPix
sphere and the ORCA025 T points -- are asked for a coarse global grid. The areas here are the ones
the files' own latitudes and longitudes allow: the footprint of a projected or rotated grid is a
curved quad in lat/lon, so the box of its extreme points is not inside it, and the geostationary,
polar stereographic and rotated samples are all regridded onto a box of their wedge rather than
onto the box of their extremes.

The values are checked by their range: a linear interpolation is a convex combination of the input
values it blends, so no regridded value may fall outside the minimum and the maximum of the field
it comes from. ``assert_nearest_ties``-style comparisons of one output point with one input point
are not possible here: the synthetic ``cf_*.nc`` fields are smooth functions of the *grid indices*
(see ``tools/test-data/make_cf_grid_mapping_files.py``), not of latitude and longitude, so a
regridded point has no analytic value to be compared with. That the scattered points of a
projected grid really are the grid of the data is checked value by value in
``test_regrid_xarray_laea_dataset_to_ll`` and ``test_regrid_xarray_polar_stereo_north_to_ll`` of
``test_regrid_xarray.py``; what this file adds is one sample per mapping.

Two of the newly detected grids are not here, because a regrid test of their own already runs the
same file end to end: the CF reduced Gaussian ``t2m_O32.nc`` (see
``test_regrid_xarray_cf_reduced_gaussian_t2m_O32_to_area`` in
``test_regrid_xarray_cf_reduced_gg.py``, which detects the file, regrids it onto an O16 sub-area and
compares every value with the array API) and the wrapped 1/30 degree LAI sub-area (see
``test_regrid_xarray_lai_wrapped_lon_to_ll``). Every other file of the list is a sample the
regrid tests had never opened, and all of them are marked ``download``: the synthetic ones are not
on the test data server yet.
"""

from dataclasses import dataclass

import numpy as np
import pytest
from regrid_common import MIR_NO_ROTATION_SPEC, data_path, expect_upstream_bug, requires_mir

from earthkit.geo import regrid
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import compare_dims

xr = pytest.importorskip("xarray")

# The name of the data variable every synthetic cf_*.nc file holds.
CF_VAR = "air_temperature"


def _ll(step, area=None):
    """The target spec of a regular lat/lon grid of ``step`` degrees, over ``area``.

    Parameters
    ----------
    step : float
        The resolution of the grid, in degrees, in both directions.
    area : list, optional
        The ``[north, west, south, east]`` area to cover; None for the whole globe.

    Returns
    -------
    dict
        The gridspec MIR is asked to regrid onto.
    """
    return {"grid": [step, step]} if area is None else {"grid": [step, step], "area": list(area)}


def _dims(north_south, west_east, **extra):
    """The sizes of a regridded result: ``north_south`` latitudes, ``west_east`` longitudes.

    Parameters
    ----------
    north_south : int
        The number of latitudes the result must hold.
    west_east : int
        The number of longitudes the result must hold.
    extra : int
        The size of every other dimension of the result (a ``time`` or a level axis the
        sample carries, which the regridding must leave alone).

    Returns
    -------
    dict
        The dimension sizes, for :func:`earthkit.geo.utils.testing.compare_dims`.
    """
    return dict({"latitude": north_south, "longitude": west_east}, **extra)


@dataclass(frozen=True)
class Case:
    """One sample of a detected grid, and the regridding this file runs on it.

    Attributes
    ----------
    file : str
        The name of the file, in the ``xr`` subfolder of the test data.
    var : str
        The data variable of the file the test regrids.
    id : str
        The name of the case in the test ids.
    grid : str
        The type the detection must find: any other one, ``unstructured_ll`` above all,
        is the silent fallback this test exists to catch.
    out_grid : dict
        The lat/lon target grid, over an area inside the footprint of the sample.
    out_dims : dict
        The sizes the result must have (see :func:`_dims`).
    proj : str
        The start of the PROJ definition the detected gridspec must name: either the
        ``+proj=<name>`` of the projection itself, or the authority code
        (:func:`~earthkit.geo.grids.xarray.grid_spec._proj_target` prefers the EPSG code
        pyproj resolves the definition to, once eckit's reading of that code puts the plane
        where the definition does).
    spec : dict or None
        Items the detected gridspec must carry, compared item by item, or None.
    min_finite : float
        The proportion of the output values that must not be NaN. 1.0 is what a
        sample whose field covers the whole target area gives; the ones below it
        are the samples with missing data (sea, land, or the cells a subset left
        out) and the areas that reach past the edge of a curved footprint.
    long : bool
        Whether the case is a long test: the samples whose field is big enough for
        MIR to spend seconds, not milliseconds, triangulating its input grid, and
        whose file is more than the synthetic few kilobytes of the others.
    timeout : int
        The timeout of the case, in seconds.
    """

    file: str
    var: str
    id: str
    grid: str
    out_grid: dict
    out_dims: dict
    proj: str | None = None
    spec: dict | None = None
    min_finite: float = 0.99
    long: bool = False
    timeout: int = 180


# The samples: every CF grid mapping once, and every other grid the reader detects. The synthetic
# cf_*.nc files are the 20 x 30 grids of tools/test-data/make_cf_grid_mapping_files.py, one file
# per spelling of a mapping: the second file of albers and of geostationary is the variant the
# first one does not carry -- the axes in kilometres, and the scanning angles of an instrument in
# radians, of a mapping whose other files all state their axes in metres.
CASES = [
    Case(
        "cf_albers_conical_equal_area.nc",
        CF_VAR,
        "albers",
        "regular_xy",
        _ll(1, [41, -108, 32, -82]),
        _dims(10, 27),
        proj="aea",
    ),
    Case(
        "cf_albers_conical_equal_area_km.nc",
        CF_VAR,
        "albers-km",
        "regular_xy",
        _ll(1, [41, -108, 32, -82]),
        _dims(10, 27),
        proj="aea",
    ),
    Case(
        "cf_azimuthal_equidistant.nc",
        CF_VAR,
        "azimuthal-equidistant",
        "regular_xy",
        _ll(1, [32, -32, 23, -10]),
        _dims(10, 23),
        proj="aeqd",
    ),
    Case(
        "cf_geostationary.nc",
        CF_VAR,
        "geostationary",
        "regular_xy",
        _ll(1, [8, -12, -8, 12]),
        _dims(17, 25),
        proj="geos",
    ),
    Case(
        "cf_geostationary_rad.nc",
        CF_VAR,
        "geostationary-rad",
        "regular_xy",
        _ll(2, [20, -110, -20, -40]),
        _dims(21, 36),
        proj="geos",
    ),
    Case(
        "cf_lambert_conformal_conic_2sp.nc",
        CF_VAR,
        "lambert-conformal-conic",
        "regular_xy",
        _ll(1, [46, -112, 36, -88]),
        _dims(11, 25),
        proj="lcc",
    ),
    Case(
        "cf_lambert_cylindrical_equal_area.nc",
        CF_VAR,
        "lambert-cylindrical-equal-area",
        "regular_xy",
        _ll(1, [14, -18, -14, 18]),
        _dims(29, 37),
        proj="cea",
    ),
    Case(
        "cf_mercator_1sp.nc",
        CF_VAR,
        "mercator",
        "regular_xy",
        _ll(1, [12, -12, -12, 30]),
        _dims(25, 43),
        proj="merc",
    ),
    Case(
        "cf_oblique_mercator.nc",
        CF_VAR,
        "oblique-mercator",
        "regular_xy",
        _ll(0.5, [48.5, 5, 45, 11]),
        _dims(8, 13),
        proj="omerc",
        min_finite=0.8,
    ),
    Case(
        "cf_orthographic.nc",
        CF_VAR,
        "orthographic",
        "regular_xy",
        _ll(1, [40, -23, 17, 23]),
        _dims(24, 47),
        proj="ortho",
    ),
    Case(
        "cf_polar_stereographic_b.nc",
        CF_VAR,
        "polar-stereographic",
        "regular_xy",
        # the annulus the south polar view of variant B maps its axes onto lies around the
        # NORTH pole, and the sector of it the file holds runs across the antimeridian
        _ll(1, [78, 160, 70, 200]),
        _dims(9, 41),
        proj="stere",
    ),
    Case(
        "cf_sinusoidal.nc",
        CF_VAR,
        "sinusoidal",
        "regular_xy",
        _ll(1, [13, -18, -13, 18]),
        _dims(27, 37),
        proj="sinu",
    ),
    Case(
        "cf_stereographic.nc",
        CF_VAR,
        "stereographic",
        "regular_xy",
        _ll(1, [55, -9, 47, 19]),
        _dims(9, 29),
        proj="stere",
    ),
    Case(
        "cf_transverse_mercator_xy_only.nc",
        CF_VAR,
        "transverse-mercator-xy-only",
        "regular_xy",
        # the file holds no latitude and longitude at all: only the mapping and its axes
        # can say where its points are
        _ll(1, [52, 6, 49, 12]),
        _dims(4, 7),
        proj="utm",
    ),
    Case(
        "cf_vertical_perspective.nc",
        CF_VAR,
        "vertical-perspective",
        "regular_xy",
        _ll(1, [26, -42, 13, -18]),
        _dims(14, 25),
        proj="nsper",
    ),
    Case(
        "ice_lambert_azimuthal_nh.nc",
        "ice_conc",
        "lambert-azimuthal-equal-area",
        "regular_xy",
        # the sea ice field is missing over the open sea: the Barents Sea corner of the
        # cap is the part of it that is nearly all there
        _ll(2, [75, -20, 60, 20]),
        _dims(8, 21, time=1),
        proj="laea",
        min_finite=0.7,
        long=True,
        timeout=300,
    ),
    Case(
        "cf_latitude_longitude.nc",
        CF_VAR,
        "latitude-longitude",
        "regular_ll",
        _ll(1, [40, 40, -40, 120]),
        _dims(81, 81),
        spec={"order": "i+j+"},
    ),
    Case(
        "cf_rotated_latitude_longitude.nc",
        CF_VAR,
        "rotated-latitude-longitude",
        "regular_ll",
        # a patch of the true (unrotated) globe the rotated grid covers: the wedge of the
        # rotated frame reaches far north of the pole of its rotation, and its bounding box
        # is a hemisphere, not a footprint
        _ll(2, [64, 155, 45, 175]),
        _dims(10, 11),
        spec={"projection": {"type": "rotation", "south_pole": [170.0, -40.0]}},
    ),
    Case(
        "cf_healpix_nested.nc",
        CF_VAR,
        "healpix-full",
        "HEALPix",
        _ll(10),
        _dims(19, 36),
        spec={"grid": "H4", "order": "nested"},
    ),
    Case(
        "cf_healpix_subset.nc",
        CF_VAR,
        "healpix-subset",
        "unstructured_ll",
        # the 160 cells of the subset are a scatter no eckit HEALPix grid describes, and the
        # strip of globe their centres triangulate is not the whole of the requested area
        _ll(5, [60, 0, -20, 340]),
        _dims(17, 69),
        min_finite=0.9,
    ),
    Case(
        "cerra_lambert_conformal_no_proj_info.nc",
        "t",
        "grib-keys-lambert",
        "regular_xy",
        _ll(1, [55, -10, 45, 15]),
        _dims(11, 26, valid_time=1, pressure_level=1),
        proj="lcc",
        long=True,
        timeout=600,
    ),
    Case(
        "sosaline_2d.nc",
        "sosaline",
        "orca025-t",
        "ORCA",
        _ll(10),
        _dims(19, 36, time_counter=1),
        spec={"grid": "ORCA025_T"},
        # the ORCA025 grid has no value at its land points
        min_finite=0.55,
        long=True,
        timeout=300,
    ),
    Case(
        "storm_track_id_latlon_1_per_60_jminus.nc",
        "decontaminated_footprint",
        "storm-sixtieths",
        "regular_ll",
        # the off-lattice 1/60 degree grid: its corners are half an increment away from the
        # meridian lattice, and its latitudes run south to north
        _ll(1, [69, 25, 60, 34]),
        _dims(10, 10, track_id=1),
        spec={"order": "i+j+"},
        # the field is the footprint of a storm track: most of it is missing
        min_finite=0.85,
        timeout=300,
    ),
]


# The cases a known upstream bug blocks from ever reaching the backend, by id: the strict
# xfail(raises=RuntimeError) mark of the registry in regrid_common takes them down -- the
# test regrids through regrid_common.expect_upstream_bug, so only the marked error is
# allowed to do it (the day upstream fixes the
# bug the case XPASSes, which is the failure that says to rerun the probes and delete the
# mark; see .ecmwf-multi-agents/notes/upstream-bugs.md).
BUGGED = {
    "rotated-latitude-longitude": MIR_NO_ROTATION_SPEC,  # G4: the rotated input spec never reaches mir
}


def _marks(case: Case) -> list:
    """The marks of one case: its timeout, the long mark of the big samples, its bug mark."""
    marks = [pytest.mark.timeout(case.timeout)]
    if case.long:
        marks.append(pytest.mark.long_test)
    bug = BUGGED.get(case.id)
    if bug is not None:
        marks.append(bug)
    return marks


PARAMS = [pytest.param(case, id=case.id, marks=_marks(case)) for case in CASES]


def _proj_name(target: str) -> str:
    """The name of the PROJ projection a gridspec ``target`` definition states.

    Parameters
    ----------
    target : str
        The ``target`` of the ``{"type": "proj"}`` projection of a gridspec: either a PROJ
        definition string, or the EPSG code the loader resolved that definition to.

    Returns
    -------
    str
        The ``+proj=`` name the definition states, the one pyproj gives the authority code,
        or an empty string when ``target`` names no projection at all.
    """
    if not target:
        return ""
    if target.startswith("+proj="):
        return target.split()[0][len("+proj=") :]

    import warnings

    from pyproj import CRS

    with warnings.catch_warnings():
        # to_dict() of a code pyproj cannot fully spell warns about losing information
        warnings.simplefilter("ignore")
        return str(CRS.from_user_input(target).to_dict().get("proj", ""))


def _field_and_mapping(ds, name):
    """The dataset, cut down to one field and the grid mapping variable it names.

    Parameters
    ----------
    ds : xr.Dataset
        The file.
    name : str
        The data variable the test regrids.

    Returns
    -------
    xr.Dataset
        The dataset holding only that variable, and its mapping when the file has one:
        a projected grid carried by 1D axes has no grid left without the mapping
        variable, and the samples of several fields (the ice cap) are not all regridded.
    """
    names = [name]
    mapping = str(ds[name].attrs.get("grid_mapping", ""))
    if mapping in ds:
        names.append(mapping)

    return ds[names]


@requires_mir
@pytest.mark.download
@pytest.mark.parametrize("case", PARAMS)
def test_regrid_xarray_cf_grid_to_ll(request, case):
    """Every grid the CF reader detects regrids through MIR onto a lat/lon grid inside its area."""
    with xr.open_dataset(data_path("legacy", case.file, subfolder="xr")) as ds:
        ds = _field_and_mapping(ds, case.var)

        (variable,) = [v for v in get_variables(ds) if v.name == case.var]

        # the grid of the file, as the reader found it: not the fallback scatter
        assert variable.ek_grid.type == case.grid, (case.file, variable.xr_grid.grid_spec)

        spec = variable.xr_grid.grid_spec or {}
        if case.proj is not None:
            # eckit 2.5.1 reads the definition of a PROJ projection under "target"; the loader
            # states an EPSG code whenever pyproj resolves the mapping to one eckit agrees with
            target = str((spec.get("projection") or {}).get("target", ""))
            assert _proj_name(target) == case.proj, (case.file, target)
        if case.spec is not None:
            assert spec.items() >= case.spec.items(), (case.file, spec)

        values = np.asarray(variable.variable.values, dtype=np.float64)
        low, high = float(np.nanmin(values)), float(np.nanmax(values))

        result = expect_upstream_bug(request, regrid, ds, out_grid=case.out_grid, interpolation="linear")

        assert isinstance(result, xr.Dataset)
        compare_dims(result, case.out_dims, sizes=True)

        # the grid of the result is the lat/lon grid the case asked for, and it counts every
        # value of the field: an output gridspec the backend misread would come back as a
        # different type, or as a grid over a different set of points
        (output,) = [v for v in get_variables(result) if v.name == case.var]
        assert output.ek_grid is not None
        assert output.ek_grid.type == "regular_ll", (case.id, output.ek_grid.type)
        assert tuple(output.ek_grid.shape) == tuple(result.sizes[d] for d in output.geo_dims), (
            case.id,
            output.ek_grid.shape,
            output.geo_dims,
        )

        latitudes = result.coords["latitude"].values
        longitudes = result.coords["longitude"].values
        assert float(latitudes[0]) > float(latitudes[-1])
        assert float(longitudes[0]) < float(longitudes[-1])

        regridded = np.asarray(result[case.var].values, dtype=np.float64)
        assert regridded.shape == tuple(case.out_dims[d] for d in result[case.var].dims)

        # the target points outside the coverage of the input hold no value ...
        finite = np.isfinite(regridded)
        assert float(finite.mean()) >= case.min_finite, (
            f"{case.file}: {int((~finite).sum())} of {regridded.size} output values are NaN"
        )

        # ... and none of the ones that do leaves the range of the field it interpolates
        assert low <= float(regridded[finite].min()) <= float(regridded[finite].max()) <= high, (
            f"{case.file}: output {float(regridded[finite].min())}..{float(regridded[finite].max())} "
            f"outside input {low}..{high}"
        )
