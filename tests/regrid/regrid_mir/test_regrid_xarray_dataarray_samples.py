# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.

"""Regridding one selected variable of every mapping sample, against regridding the Dataset.

:func:`~earthkit.geo.grids.xarray.promote_grid_mappings` and ``decode_coords="all"`` keep the
CF grid mapping of a file as a coordinate of the variables which refer to it, so a selection
of one of them knows the grid it sits on (see
``tests/xarray_grid/test_dataarray_grid_mapping.py``, whose list of samples this file reuses).
What that is worth on the way out is what these download tests measure: regridding such a
selected ``DataArray`` must give exactly the regridded variable of the whole ``Dataset`` —
same values (NaN at the same positions), same dimensions, same coordinates, same attributes —
because the mapping travels along with the selection and changes nothing about the grid the
values come from or the values themselves. Nothing of the mapping the input carried may
survive in the result, and a plain lat/lon target gets no mapping of its own (decision D4),
so a clean output of that target holds no ``grid_mapping`` at all, in the attributes or in
the encoding, and no mapping variable either.

The comparison runs on nearest-neighbour regridding, which only ever moves input values
around, and is made with ``xr.testing.assert_identical``: two regriddings of the same points
through the same backend must agree bit for bit, with no tolerance for a difference. One
difference is tolerated, in :func:`_assert_identical_up_to_bounds` and nowhere else:
``decode_coords="all"`` also decodes the ``bounds`` of a coordinate — xarray moves that
attribute into the encoding of the coordinate, where the default decoder leaves it in the
attributes — and the regridded outputs of the two paths inherit it on their ``time``
coordinate, like every non-geographical attribute they keep from the input. That belongs to
the opening of the file, not to the grid mapping: the comparison accepts it only where the
two objects become strictly identical once the attribute is removed from both of them.

The target of each sample is a coarse regular lat/lon grid computed from the points of its
detected grid: the bounding box of its finite latitudes and longitudes, shrunk at every edge
and snapped to a 1-2-5 degree step. MIR refuses a target area outside a regional input and
clips one past the curved edge of a projected or rotated footprint to what the input covers;
either way both paths of one comparison get the same grid, and a modest number of output
points keeps the weight matrices of the bigger samples small.

Two samples cannot be regridded in this environment at all: the data of the two
geostationary files is an int8 array, and MIR takes nothing but float32 and float64 as its
input; their parity is recorded as a strict ``xfail`` for that error. The efas sample is the
one file whose whole Dataset cannot be regridded over a variable which is not the selected
one — it holds an int8 land mask on the very grid of its float fields — and only for it, and
only while the regrid of the whole Dataset still fails with exactly that error, the
reference is taken from a Dataset reduced to the selected variable and its mappings (see
:data:`SUBSET_REFERENCE` and :func:`_regridded_reference`). Every other sample compares
against the regrid of its whole Dataset, with no fallback. Three cases are taken down by
the upstream-bug registry of ``regrid_common`` instead: the two rotated samples cannot
reach mir in a spec at all (G4, see :data:`KNOWN_BUGS`), and the Swiss ``regular_xy``
target of the last test is a grid type mir has no branch for (L-I).
"""

import importlib.util
import math
import re
from pathlib import Path

import numpy as np
import pytest
from regrid_common import MIR_NO_REGULAR_XY, MIR_NO_ROTATION_SPEC, expect_upstream_bug, requires_mir

from earthkit.geo import regrid
from earthkit.geo.grids.xarray import promote_grid_mappings
from earthkit.geo.grids.xarray.guesser import parse_grid_mapping
from earthkit.geo.grids.xarray.loader import variables as get_variables
from earthkit.geo.utils.testing import get_test_data

xr = pytest.importorskip("xarray")

# The samples: the 28 affected files and the 2 controls of
# tests/xarray_grid/test_dataarray_grid_mapping.py, read from that module rather than copied
# so that the two parity files cannot drift apart. Importing it has no side effect: the
# module only defines names, and the files are opened inside the tests.
_SAMPLES_FILE = Path(__file__).parents[2] / "xarray_grid" / "test_dataarray_grid_mapping.py"
_spec = importlib.util.spec_from_file_location("grid_mapping_samples", _SAMPLES_FILE)
_samples = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_samples)
SAMPLES = _samples.SAMPLES

# The nearest-neighbour regridding every comparison of this file runs on.
NN = "nearest-neighbour"

# The number of grid intervals the target of a sample spans at most; the 1-2-5 degree step
# the area is snapped to keeps the output of every sample at a few hundred points per field.
TARGET_INTERVALS = 20

# The samples which cannot be regridded at all here, with the exact error the backend
# raises for them (see the module docstring): the data of the two geostationary files is an
# int8 array and MIR takes nothing but float32 and float64 as its input, so neither the
# Dataset, nor a subset of it, nor a selection of it can reach the backend. Their cases run
# as a strict xfail for that error.
UNREGRIDDABLE = {
    "gdal_geos_microradian.nc": (RuntimeError, "ArrayInput: NumPy array must be float32 or float64."),
    "gdal_geos_rad.nc": (RuntimeError, "ArrayInput: NumPy array must be float32 or float64."),
}

# The samples whose whole Dataset cannot be regridded here over a variable which is not the
# selected one, with the error the whole-Dataset regrid must still raise for that to hold.
# Only the efas sample is here: it holds an int8 land mask on the very grid of its float
# fields, and that land mask, not the selected dis06, is what MIR refuses. The reference
# for such a sample comes from a Dataset reduced to the selected variable and the mappings
# it refers to — but only here, for this one named sample, and only after the regrid of the
# whole Dataset has been asserted to still fail with this exact error: should it ever start
# to succeed, or fail another way, the case fails and this setting has to go. Every other
# sample compares against ``regrid(ds)[variable]`` with no fallback.
SUBSET_REFERENCE = {
    "efas.nc": (RuntimeError, "ArrayInput: NumPy array must be float32 or float64."),
}

# The samples a known upstream bug of the registry in regrid_common blocks from regridding
# at all: their input grid is rotated, and mir refuses any spec carrying a projection (G4).
# The strict xfail(raises=RuntimeError) mark takes the case down, and the guard of
# regrid_common.expect_upstream_bug lets ONLY the registered error do it; the day upstream
# fixes the bug, the run XPASSes and says so (see .ecmwf-multi-agents/notes/upstream-bugs.md).
KNOWN_BUGS = {
    "cf_rotated_latitude_longitude.nc": MIR_NO_ROTATION_SPEC,  # G4: its rotated spec never reaches mir
    "cordex.nc": MIR_NO_ROTATION_SPEC,  # G4: the same, on the CORDEX rotated grid
}


def _regridded_reference(request, ds, variable: str, names: list, target: dict, broken: tuple | None):
    """The variable as the regrid of its Dataset gives it, of the whole or of a named subset.

    Parameters
    ----------
    request : pytest.FixtureRequest
        Passed to ``regrid_common.expect_upstream_bug``: a sample of :data:`KNOWN_BUGS` dies
        on the registered error inside this first regridding; for every other sample the
        guard has no registry mark to honour and runs the call unchanged.
    ds : xr.Dataset
        The dataset, opened the default way.
    variable : str
        The selected variable, the one every comparison of this file runs on.
    names : List[str]
        The mapping variables the selection refers to: a Dataset subset has to hold them
        for the variable in it to be detected on its own grid.
    target : dict
        The lat/lon grid everything is regridded onto.
    broken : Tuple[type, str] or None
        None, which is every sample but those of :data:`SUBSET_REFERENCE`: the reference is
        then the regrid of the whole Dataset, and an error in it is the failure of the case,
        never a reason to reach for a subset. Otherwise the ``(error, message)`` the regrid
        of the whole Dataset must still raise, for a variable which is not the selected one;
        the reference comes from ``ds[[variable, *names]]`` after the whole-Dataset regrid
        has failed exactly with that error. The handler regrids every variable on its own,
        so the subset gives the very output the whole Dataset would give for the variable
        itself — with the whole-Dataset error asserted, this setting records a refusal of
        the backend to touch the sample's int8 neighbour and nothing else.

    Returns
    -------
    xr.DataArray
        ``regrid(ds)[variable]``, or, for a named sample only,
        ``regrid(ds[[variable, *names]])[variable]``.
    """
    if broken is None:
        return expect_upstream_bug(request, regrid, ds, out_grid=target, interpolation=NN)[variable]

    error, message = broken
    with pytest.raises(error, match=re.escape(message)):
        regrid(ds, out_grid=target, interpolation=NN)
    return expect_upstream_bug(request, regrid, ds[[variable, *names]], out_grid=target, interpolation=NN)[variable]


def _cases() -> list:
    """The parametrism of the parity test: one case per sample, xfail-marked where needed.

    Returns
    -------
    List[pytest.param]
        One parameter, the name of the file, per entry of :data:`SAMPLES`, identified by it;
        a sample of :data:`UNREGRIDDABLE` carries a strict ``xfail`` for the exact error
        :func:`~earthkit.geo.regrid` raises for its data, and a sample of :data:`KNOWN_BUGS`
        the registry mark of the upstream bug that blocks it.
    """
    cases = []
    for name, _grid_type, _dims in SAMPLES:
        broken = UNREGRIDDABLE.get(name)
        bug = KNOWN_BUGS.get(name)
        if broken is None and bug is None:
            cases.append(pytest.param(name, id=name))
        elif broken is None:
            cases.append(pytest.param(name, id=name, marks=bug))
        else:
            error, message = broken
            cases.append(
                pytest.param(
                    name,
                    id=name,
                    marks=pytest.mark.xfail(
                        strict=True,
                        raises=error,
                        reason=f"its int8 field cannot be regridded, {error.__name__}: {message}",
                    ),
                )
            )
    return cases


def _first_mapping_variable(ds) -> str:
    """The name of the first data variable of a dataset which refers to a CF grid mapping.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset, opened the default way.

    Returns
    -------
    str
        The name of the first data variable with a non-empty ``grid_mapping`` attribute,
        in the order of the dataset.
    """
    for name in ds.data_vars:
        reference = ds[name].attrs.get("grid_mapping")
        if isinstance(reference, str) and reference.strip():
            return str(name)
    raise AssertionError(f"no variable of {list(ds.data_vars)} refers to a grid mapping")


def _mapping_names(ds, variable: str) -> list:
    """The variables named by the grid mapping of one variable, in the plain and the expanded form.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset the variable belongs to.
    variable : str
        The name of the variable whose ``grid_mapping`` is read, from its attributes as
        from its encoding: a file opened with ``decode_coords="all"`` leaves the reference
        in the encoding.

    Returns
    -------
    List[str]
        The sorted names of the mapping variables the references are made of; two files'
        references name more than one mapping, in the expanded form.
    """
    names = set()
    for holder in (ds[variable].attrs, ds[variable].encoding):
        reference = holder.get("grid_mapping")
        if isinstance(reference, str) and reference.strip():
            names.update(str(mapping) for mapping, _coords in parse_grid_mapping(reference))
    return sorted(names)


def _assert_no_mapping_trace(out, names: list, what: str) -> None:
    """Assert that a regridded variable holds no reference to a grid mapping and no mapping variable.

    Parameters
    ----------
    out : xr.DataArray
        The regridded variable, of a lat/lon target which CF describes with no mapping at
        all (decision D4): a target with a mapping of its own would be allowed to refer to
        that one, this one may refer to nothing.
    names : List[str]
        The names of the mapping variables the input referred to.
    what : str
        How to name this output in the report of a failure.
    """
    ds = out.to_dataset()

    references = [
        (str(name), where, reference)
        for name, var in ds.variables.items()
        for where, holder in (("attrs", var.attrs), ("encoding", var.encoding))
        if (reference := holder.get("grid_mapping")) is not None
    ]
    assert references == [], f"{what}: the output still refers to a grid mapping: {references}"

    for name in names:
        assert name not in ds.variables, f"{what}: the input mapping {name} travelled into the output"


def _assert_identical_up_to_bounds(out, reference, what: str) -> None:
    """Assert that two regridded DataArrays are identical, at most their coordinates' ``bounds`` apart.

    ``decode_coords="all"`` decodes the ``bounds`` of a coordinate the way the default
    decoder does not: the attribute lands in the encoding of the coordinate instead of its
    attributes, and the regridded outputs of the two paths keep it that way on the non-
    geographical coordinates they share with their inputs. This is the one difference these
    comparisons tolerate, and only as far as it explains itself: the two objects must be
    strictly identical once every coordinate's ``bounds`` attribute is removed from both of
    them, and one of them must actually have carried that attribute.

    Parameters
    ----------
    out : xr.DataArray
        The regridded selection.
    reference : xr.DataArray
        The variable as the whole Dataset came back from the same regridding.
    what : str
        How to name this comparison in the report of a failure.
    """
    if out.identical(reference):
        return

    held = []

    def stripped(obj):
        """A copy of ``obj`` with no coordinate carrying a ``bounds`` attribute."""
        cleaned = obj.copy()
        for name in obj.coords:
            attrs = obj.coords[name].attrs
            if "bounds" in attrs:
                held.append(str(name))
                kept = {key: value for key, value in attrs.items() if key != "bounds"}
                bare = obj.coords[name].copy()
                bare.attrs = kept
                cleaned = cleaned.assign_coords({str(name): bare})
        return cleaned

    out_bare = stripped(out)
    reference_bare = stripped(reference)

    xr.testing.assert_identical(out_bare, reference_bare)
    assert held, f"{what}: not identical, and no coordinate 'bounds' attribute to explain it"


def _nice_step(raw: float) -> float:
    """The smallest 1-2-5 multiple of a power of ten which is at least ``raw``.

    Parameters
    ----------
    raw : float
        The requested step, in degrees.

    Returns
    -------
    float
        A step of 1, 2 or 5 times a power of ten degrees, of the order of ``raw``: a value
        whose multiples of ten stay exact in the area and gridspec the backend reads.
    """
    exponent = int(math.floor(math.log10(raw)))
    for factor in (1.0, 2.0, 5.0):
        step = factor * 10.0**exponent
        if step >= raw:
            return step
    return 10.0 ** (exponent + 1)


def _inside(a: float, b: float, floor: float = 0.2) -> tuple:
    """An interval well inside ``[a, b]``: shrunk at both ends, or widened around its centre.

    Parameters
    ----------
    a, b : float
        The extremes of the interval, ``a`` the lower one.
    floor : float
        The width an interval of less than a degree is widened to around its centre.

    Returns
    -------
    Tuple[float, float]
        The inner interval: 5 % of the span away from each end for a span of a degree or
        more, ``floor`` wide around the centre otherwise. A point-like sample still has to
        be met by a grid, and an interval the shrinking has inverted is not met by anything:
        a target outside the data is exactly the error these cases must not fall into.
    """
    if b - a >= 1.0:
        margin = 0.05 * (b - a)
        return a + margin, b - margin
    centre = 0.5 * (a + b)
    return centre - floor / 2.0, centre + floor / 2.0


def _regular_ll_target(ds, variable: str) -> dict:
    """A coarse regular lat/lon grid whose area lies inside the points of one variable.

    The bounding box of the finite latitudes and longitudes of the detected grid of the
    variable, shrunk at every edge by :func:`_inside`, snapped to a 1-2-5 degree step and
    spanning at most :data:`TARGET_INTERVALS` intervals to a side.

    Parameters
    ----------
    ds : xr.Dataset
        The dataset, opened the default way: its mappings are variables of it, and the
        detection answers the grid of the file.
    variable : str
        The variable whose points bound the target.

    Returns
    -------
    dict
        A ``regular_ll`` gridspec with ``area`` and ``grid``, the steps of the latter in
        the order of an eckit regular grid, [west-east, south-north] degrees.
    """
    (found,) = [v for v in get_variables(ds) if v.name == variable]
    lat, lon = (np.asarray(a, dtype=np.float64).reshape(-1) for a in found.xr_grid.latlons)
    finite = np.isfinite(lat) & np.isfinite(lon)
    assert finite.any(), f"{variable}: its grid holds no finite point"
    lat = lat[finite]
    lon = (lon[finite] + 180.0) % 360.0 - 180.0

    south, north = _inside(float(lat.min()), float(lat.max()))
    west, east = _inside(float(lon.min()), float(lon.max()))

    dlat = _nice_step((north - south) / TARGET_INTERVALS)
    dlon = _nice_step((east - west) / TARGET_INTERVALS)
    south = math.ceil(south / dlat) * dlat
    north = south + max(int((north - south) // dlat), 2) * dlat
    west = math.ceil(west / dlon) * dlon
    east = west + max(int((east - west) // dlon), 2) * dlon

    return {"type": "regular_ll", "area": [north, west, south, east], "grid": [dlon, dlat]}


@requires_mir
@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(900)
@pytest.mark.parametrize("name", _cases())
def test_regridded_selection_matches_the_dataset(request, name):
    """A regridded promoted or decoded selection is the regridded variable of the whole Dataset.

    Every sample of :data:`SAMPLES` is regridded three times onto one lat/lon target inside
    its points: the whole Dataset, from which the variable is then selected (only the named
    entries of :data:`SUBSET_REFERENCE` use a Dataset reduced to the variable and its
    mappings as the reference, and only after the whole-Dataset regrid has been asserted to
    still raise the recorded error), the variable selected from
    :func:`~earthkit.geo.grids.xarray.promote_grid_mappings` and the variable selected from a
    file opened with ``decode_coords="all"``. Nearest-neighbour regridding moves input values
    and nothing else, so the three must come back identical — values and NaN positions,
    dimensions, coordinates and attributes alike, apart from the coordinate ``bounds``
    :func:`_assert_identical_up_to_bounds` explains — and none of them may hold anything of
    the grid mapping the input named.
    """
    path = get_test_data(name, subfolder="xr")

    with xr.open_dataset(path) as ds:
        variable = _first_mapping_variable(ds)
        names = _mapping_names(ds, variable)
        target = _regular_ll_target(ds, variable)

        reference = _regridded_reference(request, ds, variable, names, target, SUBSET_REFERENCE.get(name))
        _assert_no_mapping_trace(reference, names, f"{name}: the Dataset reference")

        promoted = expect_upstream_bug(
            request, regrid, promote_grid_mappings(ds)[variable], out_grid=target, interpolation=NN
        )
        xr.testing.assert_identical(promoted, reference)
        _assert_no_mapping_trace(promoted, names, f"{name}: the promoted output")

    with xr.open_dataset(path, decode_coords="all") as decoded:
        decoded_out = expect_upstream_bug(request, regrid, decoded[variable], out_grid=target, interpolation=NN)
    _assert_identical_up_to_bounds(decoded_out, reference, f"{name}: the decoded output")
    _assert_no_mapping_trace(decoded_out, names, f"{name}: the decoded output")


# The Swiss target of the last test: a 2 km grid in the plane of the same LV95 projection
# the swiss sample is on, over most of the area of the sample. Its axes are the step and
# the bounding box of the plane eckit 2.5.1 reads, and the projection names the CRS.
SWISS_TARGET = {
    "type": "regular_xy",
    "grid": [2000.0, 2000.0],
    "bounding_box_xy": [2500000.0, 1100000.0, 2800000.0, 1280000.0],
    "projection": {"type": "proj", "target": "EPSG:2056"},
}


@requires_mir
@pytest.mark.long_test
@pytest.mark.download
@pytest.mark.timeout(300)
@MIR_NO_REGULAR_XY  # L-I: mir has no regular_xy branch; the swiss target never reaches it
def test_swiss_sample_on_a_swiss_target_carries_the_target_mapping(request):
    """A variable regridded onto a projected target carries the CF mapping of that target back.

    The ``PS`` of the Swiss LV95 sample, kept as a coordinate of it by
    :func:`~earthkit.geo.grids.xarray.promote_grid_mappings`, is regridded onto a Swiss
    LV95 ``regular_xy`` grid. The result is indexed by the projected axes under the names
    CF gives them, it refers to a mapping the reader resolves back to the CRS of the
    target — EPSG:2056 — with the axes of the target, and of the ``grid_mapping_1`` the
    file carried nothing is left.
    """
    path = get_test_data("swiss_grid_lv95.nc", subfolder="xr")

    with xr.open_dataset(path) as ds:
        names = _mapping_names(ds, "PS")
        assert names == ["grid_mapping_1"], names
        out = expect_upstream_bug(
            request, regrid, promote_grid_mappings(ds)["PS"], out_grid=SWISS_TARGET, interpolation=NN
        )

    assert isinstance(out, xr.DataArray)
    assert out.dims[-2:] == ("y", "x"), out.dims
    assert out.attrs["grid_mapping"] == "oblique_mercator", out.attrs

    mapping = out.coords["oblique_mercator"]
    assert mapping.dims == (), mapping.dims
    assert mapping.attrs["grid_mapping_name"] == "oblique_mercator"
    for axis in ("y", "x"):
        coord = out.coords[axis]
        assert coord.dims == (axis,), axis
        assert coord.attrs["standard_name"], axis

    # nothing of the mapping of the input is left: the only reference in the result is the
    # mapping of the target, and the variable it names is that mapping
    assert "grid_mapping_1" not in out.to_dataset().variables
    references = {
        reference
        for var in out.to_dataset().variables.values()
        for holder in (var.attrs, var.encoding)
        if (reference := holder.get("grid_mapping")) is not None
    }
    assert references == {"oblique_mercator"}, references

    found = {str(v.name): v for v in get_variables(out.to_dataset())}
    assert sorted(found) == ["PS"], sorted(found)
    spec = found["PS"].xr_grid.grid_spec
    assert found["PS"].xr_grid.grid_type == "regular_xy", spec
    # the CRS the target named, read back out of the mapping the writer put on the
    # result, and the lattice it wrote the axes with. The extent is not asserted here:
    # the reader writes back the box the cells cover, half a step beyond the last
    # centre of each axis, and it is the axes themselves which say where the grid is
    assert spec["projection"] == {"type": "proj", "target": "EPSG:2056"}, spec
    assert spec["grid"] == [2000.0, 2000.0], spec
    np.testing.assert_allclose(out.coords["x"].to_numpy(), 2500000.0 + 2000.0 * np.arange(151))
    np.testing.assert_allclose(out.coords["y"].to_numpy(), 1280000.0 - 2000.0 * np.arange(91))
