# (C) Copyright 2026 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""The CF grid mapping of a regridded output, and nothing of the one the input carried.

Regridding moves values onto another grid, and leaves behind the description of the grid
they came from: a ``grid_mapping`` of the input would name a variable the result does not
hold, and a mapping decoded into a coordinate of the input — which is what
``xr.open_dataset(..., decode_coords="all")`` and
:func:`~earthkit.geo.grids.xarray.promote_grid_mappings` give a variable — would travel
into it and go on describing the grid the values left. :meth:`XarrayDataHandler.regrid`
removes both (decision A6), and writes the CF mapping of the target into the result
wherever CF describes one (decision D3): a scalar coordinate carrying the projection, the
axes the mapping needs as the dimension coordinates of the field, and a ``grid_mapping``
attribute on every regridded variable. What that is worth is what these tests measure:
:func:`~earthkit.geo.grids.xarray.variables` reads the target grid back out of the result
alone, of a Dataset and of a DataArray, holding nothing of the input it came from. A caller
who named the dimensions of its result is read the same way: the coordinates of the grid,
and the axes of the mapping, are written onto the names it gave them, and those names are
never renamed.

The targets CF describes this way are a rotated latitude/longitude grid, a grid in the
plane of a projection and a HEALPix one. The others are checked to carry no mapping: a
plain regular latitude/longitude or regular Gaussian target is located by its coordinates
alone (decision D4), a scattered one has nothing to say beyond its points, and a reduced
Gaussian one is written by the CF encoding of its index, which says more about the grid
than a mapping of the points can (decisions D2, D3 and A10).

The grids are small, and every target area sits inside the global 10 degree input it is
regridded from: MIR clips a requested area to the footprint of a regional gridded input,
so an input which holds the whole globe holds every target (see the note in
``test_regrid_xarray_cf_mappings.py``).
"""

from contextlib import nullcontext
from dataclasses import dataclass, field
from math import sqrt

import numpy as np
import pytest
from regrid_common import (
    MIR_NO_REGULAR_XY,
    MIR_NO_ROTATION_SPEC,
    expect_upstream_bug,
    requires_mir,
)

from earthkit.geo import regrid
from earthkit.geo.grids._regrid.data.utils import create_grid_object
from earthkit.geo.grids.xarray import promote_grid_mappings
from earthkit.geo.grids.xarray import variables as get_variables

xr = pytest.importorskip("xarray")

# the name of the grid mapping the input holds, and the variable which holds it
MAPPING = "input_mapping"

# The rotated target: a 1 degree grid over the area [60, -10, 30, 10] of the frame whose
# rotation puts its north pole at (40, 130).
ROTATED = {
    "type": "rotated_ll",
    "area": [60, -10, 30, 10],
    "grid": [1, 1],
    "projection": {"type": "rotation", "south_pole": [-50.0, -40.0]},
}
# The projected targets: a grid in the plane of a CRS named by its EPSG code, and one in
# the plane of a PROJ definition. eckit 2.5.1 describes a projected grid by the step of
# its lattice and the bounding box of its plane, and its projection names the CRS under
# "target" ("source" is the retired key, and a projection name of its own, such as
# "swisslv95", no longer has a place in the spec).
SWISS = {
    "type": "regular_xy",
    "grid": [20000.0, 20000.0],
    "bounding_box_xy": [2500000.0, 1100000.0, 2800000.0, 1200000.0],
    "projection": {"type": "proj", "target": "EPSG:2056"},
}
LAEA = {
    "type": "regular_xy",
    "grid": [500000.0, 500000.0],
    "bounding_box_xy": [-1000000.0, -1000000.0, 1000000.0, 1000000.0],
    "projection": {"type": "proj", "target": "+proj=laea +lat_0=52 +lon_0=10"},
}
HEALPIX = {"type": "healpix", "grid": "H4"}
HEALPIX_NESTED = {"type": "healpix", "grid": "H4", "order": "nested"}
# The reduced Gaussian target with a rotation of its own: no CF index covers it (A10).
ROTATED_REDUCED_GG = {"grid": "O32", "projection": {"type": "rotation", "south_pole": [18.0, -39.25]}}


@dataclass(frozen=True)
class Target:
    """A target grid with a CF mapping, and what the output written for it must hold.

    Attributes
    ----------
    spec : dict
        The grid the values are regridded onto.
    grid_type : str
        The type the reader must make of the regridded field.
    mapping : str
        The name of the grid mapping coordinate the output carries.
    grid_mapping_name : str
        The CF name the mapping coordinate must state.
    axes : Tuple[str, ...]
        The names of the axis coordinates the mapping writes.
    roles : Tuple[str, ...]
        The CF ``standard_name`` of each of those axes, outermost first: what an axis
        says about itself whichever name its dimension carries.
    dims : Tuple[str, ...]
        The geography dimensions of the regridded field.
    items : dict
        Entries the gridspec read back from the output must hold. The extent of a
        projected grid is not among them: the reader writes back the box its cells
        cover, half a step beyond the last centre of each axis, and where the grid
        really is gets checked on its points.
    projection : str or None
        A phrase the projection of that gridspec must contain, or None when the target
        is not a projection.
    """

    spec: dict
    grid_type: str
    mapping: str
    grid_mapping_name: str
    axes: tuple
    roles: tuple
    dims: tuple
    items: dict = field(default_factory=dict)
    projection: str | None = None


T_ROTATED = Target(
    spec=ROTATED,
    grid_type="regular_ll",
    mapping="rotated_latitude_longitude",
    grid_mapping_name="rotated_latitude_longitude",
    axes=("rlat", "rlon"),
    roles=("grid_latitude", "grid_longitude"),
    dims=("rlat", "rlon"),
    items={"grid": [1.0, 1.0], "area": [60.0, -10.0, 30.0, 10.0]},
    projection="rotation",
)
T_SWISS = Target(
    spec=SWISS,
    grid_type="regular_xy",
    mapping="oblique_mercator",
    grid_mapping_name="oblique_mercator",
    axes=("y", "x"),
    roles=("projection_y_coordinate", "projection_x_coordinate"),
    dims=("y", "x"),
    items={"grid": [20000.0, 20000.0]},
    projection="EPSG:2056",
)
T_LAEA = Target(
    spec=LAEA,
    grid_type="regular_xy",
    mapping="lambert_azimuthal_equal_area",
    grid_mapping_name="lambert_azimuthal_equal_area",
    axes=("y", "x"),
    roles=("projection_y_coordinate", "projection_x_coordinate"),
    dims=("y", "x"),
    items={"grid": [500000.0, 500000.0]},
    projection="+proj=laea",
)
T_HEALPIX = Target(
    spec=HEALPIX,
    grid_type="HEALPix",
    mapping="healpix",
    grid_mapping_name="healpix",
    axes=("healpix_index",),
    roles=("healpix_index",),
    dims=("values",),
    items={"grid": "H4"},
)
T_HEALPIX_NESTED = Target(
    spec=HEALPIX_NESTED,
    grid_type="HEALPix",
    mapping="healpix",
    grid_mapping_name="healpix",
    axes=("healpix_index",),
    roles=("healpix_index",),
    dims=("values",),
    items={"grid": "H4", "order": "nested"},
)

MAPPED_TARGETS = [
    pytest.param(target, id=name, marks=marks)
    for name, target, marks in [
        ("rotated", T_ROTATED, MIR_NO_ROTATION_SPEC),  # G4: no projection in a spec
        ("swiss", T_SWISS, MIR_NO_REGULAR_XY),  # L-I: no regular_xy branch in mir
        ("laea", T_LAEA, MIR_NO_REGULAR_XY),
        ("healpix-ring", T_HEALPIX, ()),
        ("healpix-nested", T_HEALPIX_NESTED, ()),
    ]
]

# The frames a caller named itself: the names it gave the dimensions of its result, with
# the target whose geography has to be written onto them.
NAMED_FRAMES = [
    pytest.param(T_ROTATED, ["rlat", "rlon"], id="rotated-under-its-cf-names", marks=MIR_NO_ROTATION_SPEC),  # G4
    pytest.param(T_ROTATED, ["a", "b"], id="rotated-under-names-of-its-own", marks=MIR_NO_ROTATION_SPEC),
    pytest.param(T_SWISS, ["a", "b"], id="swiss-under-names-of-its-own", marks=MIR_NO_REGULAR_XY),  # L-I
    pytest.param(T_LAEA, ["y", "x"], id="laea-under-the-names-of-the-plane", marks=MIR_NO_REGULAR_XY),
]


@dataclass(frozen=True)
class PlainTarget:
    """A target grid CF describes with coordinates alone, and what its output must be.

    Attributes
    ----------
    spec : dict
        The grid the values are regridded onto.
    grid_type : str
        The type the reader must make of the regridded field.
    dims : Tuple[str, ...]
        The geography dimensions of the regridded field.
    """

    spec: dict
    grid_type: str
    dims: tuple


# A plain regular grid is located by its latitude and longitude (D4); a scattered one has
# nothing to say beyond its points, which is what a rotated reduced Gaussian one is here.
NO_MAPPING = [
    pytest.param(PlainTarget({"grid": [10, 10]}, "regular_ll", ("latitude", "longitude")), id="regular_ll"),
    pytest.param(
        PlainTarget({"type": "regular_gg", "N": 9}, "regular_gg", ("latitude", "longitude")),
        id="regular_gg",
    ),
    pytest.param(
        PlainTarget(
            {"type": "unstructured_ll", "latitudes": [0.0, 30.0, 60.0], "longitudes": [0.0, 90.0, 180.0]},
            "unstructured_ll",
            ("values",),
        ),
        id="unstructured",
    ),
    pytest.param(
        PlainTarget(ROTATED_REDUCED_GG, "unstructured_ll", ("values",)),
        id="reduced_gg-rotated",
        marks=MIR_NO_ROTATION_SPEC,  # G4: the rotated spec never reaches the backend
    ),
]


def _ll_input(form: str = "dataset") -> xr.Dataset:
    """A global 10 degree Dataset which names the CF grid mapping of its own grid.

    Parameters
    ----------
    form : str
        How the mapping sits in the data: ``"dataset"`` and ``"expanded"`` hold it as a
        data variable of the dataset, which a variable selected out of it loses;
        ``"coordinate"`` makes it the coordinate of the two fields it describes, which is
        how :func:`~earthkit.geo.grids.xarray.promote_grid_mappings` and
        ``decode_coords="all"`` leave it and what a selected variable therefore carries
        with it. ``"expanded"`` refers to it in the expanded form of the CF attribute,
        which names the coordinates the mapping locates alongside its own name.

    Returns
    -------
    xr.Dataset
        The dataset, with the fields ``f`` and ``g`` and the mapping ``input_mapping``.
    """
    lats = np.linspace(90.0, -90.0, 19)
    lons = np.linspace(0.0, 350.0, 36)
    values = np.broadcast_to(lats[:, None] + 0.0 * lons[None, :], (19, 36)).astype("float32")

    da = xr.DataArray(
        values,
        dims=("latitude", "longitude"),
        coords={"latitude": lats, "longitude": lons},
        name="f",
        attrs={"grid_mapping": f"{MAPPING}: latitude longitude" if form == "expanded" else MAPPING},
    )
    ds = da.to_dataset()
    ds[MAPPING] = xr.Variable((), np.int64(0), {"grid_mapping_name": "latitude_longitude"})
    ds["g"] = ds["f"] * 2

    if form == "coordinate":
        ds = ds.set_coords(MAPPING)

    return ds


def _healpix_input(spec: dict) -> xr.Dataset:
    """A HEALPix field written the way a CF file writes one: its index, and its mapping.

    Parameters
    ----------
    spec : dict
        The HEALPix grid the points are the cells of.

    Returns
    -------
    xr.Dataset
        The dataset, its one variable ``f`` numbered by ``healpix_index`` and referring to
        a mapping named ``healpix`` — the name a HEALPix target writes its own mapping
        under.
    """
    grid = create_grid_object(spec)
    lat, lon = grid.to_latlons()
    nside = int(round(sqrt(len(lat) / 12)))

    scheme = "nested" if str(spec.get("order", "")).lower() == "nested" else "ring"
    ds = xr.Dataset(
        {
            "f": xr.Variable(
                ("values",),
                np.asarray(np.sin(np.radians(lat)), dtype="float32"),
                attrs={"grid_mapping": "healpix"},
            ),
            "healpix": xr.Variable(
                (),
                np.int64(0),
                {
                    "grid_mapping_name": "healpix",
                    "indexing_scheme": scheme,
                    "refinement_level": int(nside.bit_length() - 1),
                },
            ),
        },
        coords={
            "values": ("values", np.arange(len(lat), dtype=np.int32), {"standard_name": "healpix_index", "units": "1"}),
            "latitude": ("values", np.asarray(lat)),
            "longitude": ("values", np.asarray(lon)),
        },
    )
    return ds.rename_vars({"values": "healpix_index"}).set_coords("healpix")


def _gridded(out) -> dict:
    """The grid the reader finds for every variable of a regridded object.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The regridded data.

    Returns
    -------
    dict
        The type and the gridspec of the grid of each variable, keyed by its name; None
        where the reader found no grid.
    """
    ds = out if isinstance(out, xr.Dataset) else out.to_dataset()

    return {v.name: (v.ek_grid.type if v.ek_grid else None, v.xr_grid.grid_spec) for v in get_variables(ds)}


def _grid_of(out, name: str):
    """The grid the reader builds for one variable of an object.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The regridded data.
    name : str
        The variable to read.

    Returns
    -------
    Grid or None
        The grid of that variable, of the kind :func:`create_grid_object` makes; None
        when the reader found no geographical grid for it at all.
    """
    ds = out if isinstance(out, xr.Dataset) else out.to_dataset()

    for variable in get_variables(ds):
        if variable.name == name:
            return variable.ek_grid

    raise AssertionError(f"{name} is no geographical variable of {list(ds.variables)}")


def _same_points(grid, wanted) -> bool:
    """Whether two grids hold the same number of points, and the same ones.

    Parameters
    ----------
    grid : Grid or dict or None
        The grid to check, or the gridspec of one; None matches nothing.
    wanted : Grid or dict
        The grid it must be.

    Returns
    -------
    bool
        True when the two hold the same points, to within a tenth of a kilometre on the
        ground, in the order the grids themselves give them.
    """
    grid = grid if grid is not None and hasattr(grid, "to_latlons") else create_grid_object(grid)
    wanted = wanted if hasattr(wanted, "to_latlons") else create_grid_object(wanted)
    if grid.shape != wanted.shape:
        return False

    lat, lon = grid.to_latlons()
    w_lat, w_lon = wanted.to_latlons()
    lat_diff = np.asarray(lat) - np.asarray(w_lat)
    lon_diff = (np.asarray(lon) - np.asarray(w_lon) + 180.0) % 360.0 - 180.0

    return bool(np.allclose(lat_diff, 0, atol=1e-4) and np.allclose(lon_diff, 0, atol=1e-4))


def _assert_points(out, name: str, spec: dict) -> None:
    """Assert that a variable of an object sits on the points of a grid.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The regridded data.
    name : str
        The variable of it to check.
    spec : dict
        The gridspec the variable must sit on.

    Returns
    -------
    None
    """
    assert _same_points(_grid_of(out, name), spec), (name, _gridded(out).get(name))


def _references(out) -> list:
    """Every ``grid_mapping`` an object holds, with the variable holding it.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The object to read; a DataArray is read as the one-variable dataset it is.

    Returns
    -------
    List[Tuple[Hashable, str, str]]
        One entry per variable which names a grid mapping: its name, whether the
        reference sits in its ``attrs`` or in its ``encoding``, and the reference.
    """
    ds = out if isinstance(out, xr.Dataset) else out.to_dataset()

    return [
        (name, where, reference)
        for name, var in ds.variables.items()
        for where, holder in (("attrs", var.attrs), ("encoding", var.encoding))
        if (reference := holder.get("grid_mapping")) is not None
    ]


def _assert_no_trace(out):
    """Assert that an object holds no reference to the mapping the input named.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The regridded data.

    Returns
    -------
    None
    """
    ds = out if isinstance(out, xr.Dataset) else out.to_dataset()

    assert MAPPING not in ds.variables, list(ds.variables)
    left = [entry for entry in _references(ds) if MAPPING in str(entry[2]).split()]
    assert not left, left


def _entries_hold(spec: dict, wanted: dict) -> bool:
    """Whether a gridspec holds every entry of another one.

    Parameters
    ----------
    spec : dict
        The gridspec read out of an object.
    wanted : dict
        The entries it must hold; numbers and lists of numbers are compared as such.

    Returns
    -------
    bool
        True when every entry of ``wanted`` is in ``spec``, and says what ``wanted`` says.
    """
    for key, value in wanted.items():
        if key not in spec:
            return False

        try:
            mine, theirs = np.asarray(spec[key], dtype="float64"), np.asarray(value, dtype="float64")
        except (TypeError, ValueError):
            mine, theirs = None, None
        if mine is not None and theirs is not None and mine.shape == theirs.shape:
            if not np.allclose(mine, theirs):
                return False
        elif spec[key] != value:
            return False

    return True


def _assert_target(out, target: Target, names):
    """Assert that a regridded object is read back as the target grid it was written for.

    Parameters
    ----------
    out : xr.Dataset or xr.DataArray
        The regridded data, or one variable of it.
    target : Target
        The grid it was regridded onto.
    names : Iterable
        The variables of ``out`` which must be read back as that grid.
    """
    found = _gridded(out)
    assert sorted(found) == sorted(names), found

    for name, (grid_type, spec) in found.items():
        assert grid_type == target.grid_type, (name, grid_type, spec)
        assert spec is not None, name
        assert _entries_hold(spec, target.items), (name, spec)
        if target.projection is not None:
            assert target.projection in str(spec["projection"]), (name, spec)
        _assert_points(out, name, target.spec)


@requires_mir
class TestTargetMapping:
    """Every regridded variable of a target CF describes carries that target's mapping."""

    @pytest.mark.parametrize("target", MAPPED_TARGETS)
    def test_dataset_output(self, request, target):
        """Each variable of a regridded Dataset refers to the mapping of the target."""
        out = expect_upstream_bug(request, regrid, _ll_input(), out_grid=target.spec, interpolation="linear")

        assert out["f"].attrs["grid_mapping"] == target.mapping
        assert out["g"].attrs["grid_mapping"] == target.mapping
        _assert_target(out, target, ["f", "g"])

        # one of its variables, on its own, is the same grid
        _assert_target(out[["f"]], target, ["f"])

    @pytest.mark.parametrize("target", MAPPED_TARGETS)
    def test_dataarray_output(self, request, target):
        """A regridded DataArray carries the mapping too, and reads back without its Dataset."""
        out = expect_upstream_bug(
            request, regrid, _ll_input("coordinate")["f"], out_grid=target.spec, interpolation="linear"
        )

        assert out.attrs["grid_mapping"] == target.mapping
        _assert_target(out, target, ["f"])

    @pytest.mark.parametrize("target", MAPPED_TARGETS)
    def test_mapping_and_axes_are_coordinates(self, request, target):
        """The mapping is a scalar coordinate, and the axes it needs are coordinates of the field."""
        out = expect_upstream_bug(request, regrid, _ll_input(), out_grid=target.spec, interpolation="linear")

        mapping = out[target.mapping]
        assert mapping.dims == (), mapping.dims
        assert mapping.attrs["grid_mapping_name"] == target.grid_mapping_name
        assert tuple(out["f"].dims[-len(target.dims) :]) == target.dims

        for axis in target.axes:
            coord = out[axis]
            assert coord.ndim == 1, (axis, coord.dims)
            assert coord.dims[0] in out["f"].dims, (axis, coord.dims, out["f"].dims)
            assert coord.attrs["standard_name"], axis
            assert coord.size == out.sizes[coord.dims[0]], (axis, coord.size)

    @pytest.mark.parametrize("target", MAPPED_TARGETS)
    def test_frame_axes_number_the_field(self, request, target):
        """The axes of a frame are the dimension coordinates which number the field."""
        out = expect_upstream_bug(request, regrid, _ll_input(), out_grid=target.spec, interpolation="linear")

        for axis in target.axes:
            if axis == "healpix_index":
                # the index of a HEALPix grid numbers its cells from zero
                dim = out[axis].dims[0]
                assert out[axis].values.tolist() == list(range(out.sizes[dim])), (axis, dim)
                continue

            assert axis in out.dims, (axis, list(out.dims))
            assert out[axis].dims == (axis,), axis
            values = out[axis].values
            assert np.all(np.diff(values) != 0), (axis, values)
            # the axis is regular: one step along it is one step of the grid it numbers
            assert np.allclose(np.diff(values), values[1] - values[0]), (axis, values)

    @pytest.mark.parametrize("target", MAPPED_TARGETS)
    def test_netcdf_round_trip(self, request, target, tmp_path):
        """The written file holds the mapping as a variable its fields refer to, and reads back."""
        out = expect_upstream_bug(request, regrid, _ll_input(), out_grid=target.spec, interpolation="linear")
        path = tmp_path / "regridded.nc"
        out.to_netcdf(path)

        back = xr.open_dataset(path)
        try:
            assert back["f"].attrs["grid_mapping"] == target.mapping
            assert target.mapping in back.variables  # the mapping came back as a variable
            assert MAPPING not in back.variables
            _assert_target(back, target, ["f", "g"])
        finally:
            back.close()


@requires_mir
class TestInputMappingIsGone:
    """Nothing of the mapping the input carried is left in the regridded data."""

    @pytest.mark.parametrize("form", ["dataset", "coordinate", "expanded"], ids=lambda value: str(value))
    @MIR_NO_REGULAR_XY  # L-I: the swiss target of the round trip
    def test_forms_of_the_input(self, request, form):
        """The attribute, its expanded form and the decoded coordinate all go."""
        ds = _ll_input(form)

        out = expect_upstream_bug(request, regrid, ds, out_grid=SWISS, interpolation="linear")

        # a variable which names a mapping that the dataset it is selected out of does not
        # hold is reported by the reader while it looks for the grid the values come from
        holder = nullcontext() if form == "coordinate" else pytest.warns(UserWarning, match="names no variable")
        with holder:
            dataarray = expect_upstream_bug(request, regrid, ds["f"], out_grid=SWISS, interpolation="linear")

        for obj in (out, out[["f"]], dataarray, dataarray.to_dataset()):
            _assert_no_trace(obj)

    @MIR_NO_REGULAR_XY  # L-I: the swiss and laea targets of the test
    def test_decoded_coordinate_and_promoted_input(self, request, tmp_path):
        """An input opened with ``decode_coords="all"``, and one promoted, leave nothing behind."""
        ds = _ll_input("dataset")
        path = tmp_path / "input.nc"
        ds.to_netcdf(path)

        opened = xr.open_dataset(path, decode_coords="all")
        try:
            assert opened["f"].encoding["grid_mapping"] == MAPPING  # xarray moved the reference
            assert MAPPING in opened["f"].coords

            promoted = promote_grid_mappings(ds)
            assert MAPPING in promoted["f"].coords

            for item in (opened, opened["f"], promoted, promoted["f"]):
                out = expect_upstream_bug(request, regrid, item, out_grid=LAEA, interpolation="linear")
                _assert_no_trace(out)
                # the target mapping is the only reference left, and it names the target
                assert set(reference for _, _, reference in _references(out)) == {"lambert_azimuthal_equal_area"}
        finally:
            opened.close()

    def test_a_target_named_like_the_input_mapping(self):
        """A HEALPix input onto a HEALPix target: the index of the input goes, its scheme with it.

        The mapping of the input and the mapping of the target have one and the same name,
        so the cleanup has to remove the reference, the mapping variable and the index
        coordinate it carried before the target writes its own under that name.
        """
        ds = _healpix_input(HEALPIX_NESTED)
        assert ds["f"].attrs["grid_mapping"] == "healpix"

        out = regrid(ds, out_grid=HEALPIX, interpolation="linear")

        assert out["f"].attrs["grid_mapping"] == "healpix"
        assert out["healpix"].attrs["indexing_scheme"] == "ring"
        assert out["healpix_index"].values.tolist() == list(range(out.sizes["values"]))
        _assert_target(out, T_HEALPIX, ["f"])

    @MIR_NO_REGULAR_XY  # L-I: the swiss target
    def test_a_reference_held_by_the_dataset_as_a_whole(self, request):
        """A ``grid_mapping`` of the dataset names nothing of its grid, and deletes no field.

        CF holds the grid mapping of a *variable*: a reference written on the dataset as a
        whole describes no grid the values sit on, and may well name one of the fields
        which are regridded with it. The cleanup reads references of variables only, and
        drops coordinates only, so such a name takes nothing out of the result.
        """
        ds = _ll_input("coordinate")
        ds.attrs["grid_mapping"] = "g"  # not a mapping of the grid: a field of the dataset

        out = expect_upstream_bug(request, regrid, ds, out_grid=SWISS, interpolation="linear")

        assert sorted(out.data_vars) == ["f", "g"], list(out.data_vars)
        assert "grid_mapping" not in out.attrs
        _assert_target(out, T_SWISS, ["f", "g"])

    @MIR_NO_REGULAR_XY  # L-I: the swiss target
    def test_a_variable_named_as_a_mapping_by_another(self, request):
        """A field another field points at as its mapping is metadata to the reader."""
        ds = _ll_input("coordinate")
        ds["f"].attrs["grid_mapping"] = "g"

        # the reader takes a variable a reference names for auxiliary, so only f is
        # regridded here; what the cleanup must not do is take anything else with it
        out = expect_upstream_bug(request, regrid, ds, out_grid=SWISS, interpolation="linear")

        assert sorted(out.data_vars) == ["f"], list(out.data_vars)
        assert out["f"].attrs["grid_mapping"] == "oblique_mercator"
        _assert_target(out, T_SWISS, ["f"])

    def test_the_cleanup_of_a_variable_named_as_a_mapping(self):
        """Only a coordinate goes when a reference names it: a data variable never does."""
        from earthkit.geo.grids._regrid.data.xarray.handler import XarrayDataHandler

        ds = _ll_input("coordinate")
        assert MAPPING in ds.coords  # the mapping the fields refer to, as a coordinate

        out = XarrayDataHandler.drop_grid_mapping(ds, [MAPPING, "g"])

        assert sorted(out.data_vars) == ["f", "g"], list(out.data_vars)
        assert MAPPING not in out.variables, list(out.variables)
        assert "grid_mapping" not in out["f"].attrs and "grid_mapping" not in out["g"].attrs


@requires_mir
class TestNoMappingTargets:
    """A target CF does not write a mapping for keeps the coordinates it always had."""

    @pytest.mark.parametrize("target", NO_MAPPING)
    def test_no_mapping_is_written(self, request, target):
        """Neither a Dataset nor a DataArray output refers to a mapping."""
        ds = _ll_input("coordinate")
        out = expect_upstream_bug(request, regrid, ds, out_grid=target.spec, interpolation="linear")
        dataarray = expect_upstream_bug(request, regrid, ds["f"], out_grid=target.spec, interpolation="linear")

        _assert_no_trace(out)
        _assert_no_trace(dataarray)
        assert MAPPING not in out.variables
        assert _references(out) == [], _references(out)
        assert out["f"].dims == target.dims, (target.spec, out["f"].dims)

        found = _gridded(out)
        assert found["f"][0] == found["g"][0] == target.grid_type, found
        _assert_points(out, "f", target.spec)
        _assert_points(out, "g", target.spec)
        _assert_points(dataarray, "f", target.spec)


@requires_mir
class TestReducedGaussianTarget:
    """The reduced Gaussian target keeps its own CF encoding, and only a Dataset holds it."""

    def test_dataset_keeps_the_cf_encoding(self):
        """The tables and the mapping of the target are written, and the grid reads back."""
        out = regrid(_ll_input("coordinate"), out_grid={"grid": "O16"}, interpolation="linear")

        assert sorted(out.data_vars) == ["f", "g", "pl", "reduced_gaussian"]
        assert out["f"].attrs == {"grid_mapping": "reduced_gaussian"}
        assert out["g"].attrs == {"grid_mapping": "reduced_gaussian"}
        assert "reduced_gaussian_index" in out.coords and "lat" in out.coords
        assert MAPPING not in out.variables

        found = _gridded(out)
        assert found["f"][0] == found["g"][0] == "reduced_gg", found
        assert found["f"][1] == {"grid": "O16"}

    def test_dataarray_holds_no_mapping(self):
        """A DataArray can name no variable to point at: it keeps its per-point coordinates.

        Those coordinates say enough on their own: the reader makes the same reduced
        Gaussian grid of them, which is why no mapping is needed here (decision A10).
        """
        out = regrid(_ll_input("coordinate")["f"], out_grid={"grid": "O16"}, interpolation="linear")

        assert out.dims == ("reduced_gaussian_index",)
        assert list(out.coords) == ["reduced_gaussian_index", "latitude", "longitude"]
        assert _references(out) == []
        found = _gridded(out)
        assert found["f"][0] == "reduced_gg", found
        assert found["f"][1] == {"grid": "O16"}, found
        _assert_points(out, "f", {"grid": "O16"})


@requires_mir
class TestNamedOutDims:
    """The geography of the target, and its mapping, on the dimensions the caller named.

    An ``out_dims`` argument is never renamed: the coordinates of the grid and the axes of
    the mapping of the target are written onto the dimensions it was given, in the order of
    the shape of the grid. A coordinate which sits on a dimension the values do not run
    along locates nothing, while a frame whose axes are the dimension coordinates of the
    field is the frame :func:`~earthkit.geo.grids.xarray.variables` reads back — whichever
    names the caller gave those dimensions.
    """

    @staticmethod
    def _assert_on_the_named_dimensions(out, target: Target, dims):
        """Assert that an object holds the geography and the mapping of its target on ``dims``.

        Parameters
        ----------
        out : xr.Dataset or xr.DataArray
            The regridded data.
        target : Target
            The grid it was regridded onto.
        dims : List
            The names the caller gave the geography dimensions of that grid.

        Returns
        -------
        None
        """
        field = out if isinstance(out, xr.DataArray) else out["f"]
        names = ["f"] if isinstance(out, xr.DataArray) else ["f", "g"]

        assert tuple(field.dims) == tuple(dims), field.dims
        # nothing of the grid is left behind on a dimension of the grid's own naming
        assert set(out.sizes) == set(dims), dict(out.sizes)
        for name in ("latitude", "longitude"):
            assert set(out[name].dims) == set(dims), (name, out[name].dims)

        assert field.attrs["grid_mapping"] == target.mapping
        assert out[target.mapping].dims == ()
        for dim, role in zip(dims, target.roles):
            assert out[dim].dims == (dim,), (dim, out[dim].dims)
            assert out[dim].attrs["standard_name"] == role, (dim, out[dim].attrs)

        _assert_target(out, target, names)

    @pytest.mark.parametrize("target,dims", NAMED_FRAMES)
    def test_dataset_on_named_dimensions(self, request, target, dims):
        """Every variable of a named Dataset refers to the mapping, on the names it gave."""
        out = expect_upstream_bug(
            request, regrid, _ll_input(), out_grid=target.spec, out_dims=dims, interpolation="linear"
        )

        self._assert_on_the_named_dimensions(out, target, dims)

    @pytest.mark.parametrize("target,dims", NAMED_FRAMES)
    def test_dataarray_on_named_dimensions(self, request, target, dims):
        """The same for a DataArray, which carries the mapping itself."""
        out = expect_upstream_bug(
            request, regrid, _ll_input("coordinate")["f"], out_grid=target.spec, out_dims=dims, interpolation="linear"
        )

        self._assert_on_the_named_dimensions(out, target, dims)

    @MIR_NO_ROTATION_SPEC  # G4: the rotated target
    def test_named_dimensions_hold_the_values_of_the_derived_ones(self, request):
        """Naming the dimensions changes their names, and nothing of the values or the grid."""
        derived = expect_upstream_bug(request, regrid, _ll_input(), out_grid=ROTATED, interpolation="linear")
        named = expect_upstream_bug(
            request, regrid, _ll_input(), out_grid=ROTATED, out_dims=["a", "b"], interpolation="linear"
        )

        xr.testing.assert_allclose(named.rename({"a": "rlat", "b": "rlon"}), derived)

    @MIR_NO_ROTATION_SPEC  # G4: the rotated target
    def test_named_dimensions_of_a_field_with_another_dimension(self, request):
        """Only the geography of the result is renamed: a level of the field keeps its name."""
        ds = _ll_input()
        ds["f"] = ds["f"].expand_dims("level")
        ds["g"] = ds["g"].expand_dims("level")

        out = expect_upstream_bug(request, regrid, ds, out_grid=ROTATED, out_dims=["a", "b"], interpolation="linear")

        assert out["f"].dims == ("level", "a", "b"), out["f"].dims
        assert dict(out.sizes) == {"level": 1, "a": 31, "b": 21}, dict(out.sizes)
        assert out["latitude"].dims == ("a", "b")
        assert out["f"].attrs["grid_mapping"] == "rotated_latitude_longitude"
        _assert_target(out, T_ROTATED, ["f", "g"])

    def test_plain_grid_on_named_dimensions(self):
        """A target with no mapping of its own is located by coordinates on the named dimensions."""
        out = regrid(_ll_input(), out_grid={"grid": [10, 10]}, out_dims=["a", "b"], interpolation="linear")
        dataarray = regrid(
            _ll_input("coordinate")["f"], out_grid={"grid": [10, 10]}, out_dims=["a", "b"], interpolation="linear"
        )

        assert out["f"].dims == ("a", "b")
        assert set(out.sizes) == {"a", "b"}, dict(out.sizes)
        assert out["latitude"].dims == ("a",) and out["longitude"].dims == ("b",)
        assert _references(out) == []

        found = _gridded(out)
        assert found["f"][0] == found["g"][0] == "regular_ll", found
        _assert_points(out, "f", {"grid": [10, 10]})
        _assert_points(out, "g", {"grid": [10, 10]})
        _assert_points(dataarray, "f", {"grid": [10, 10]})

    def test_point_index_under_a_named_dimension(self):
        """A single axis of a point grid is the dimension coordinate of the name it is given."""
        out = regrid(_ll_input(), out_grid=HEALPIX, out_dims=["points"], interpolation="linear")

        assert out["f"].dims == ("points",)
        assert out["f"].attrs["grid_mapping"] == "healpix"
        assert out["points"].dims == ("points",)
        assert out["points"].attrs["standard_name"] == "healpix_index"
        assert out["points"].values.tolist() == list(range(out.sizes["points"]))
        assert set(out.sizes) == {"points"}, dict(out.sizes)
        assert out["latitude"].dims == ("points",) and out["longitude"].dims == ("points",)
        _assert_target(out, T_HEALPIX, ["f", "g"])


@requires_mir
@MIR_NO_ROTATION_SPEC  # G4: the clash is probed on the rotated target
def test_regrid_xarray_output_mapping_name_clash(request):
    """A target mapping whose name the regridded data has taken is refused, clearly (A9)."""
    ds = _ll_input()
    # a third field which takes the name of a rotated frame axis it would be written on
    ds["rlat"] = ds["f"] * 3.0

    with pytest.raises(ValueError, match="rlat"):
        expect_upstream_bug(request, regrid, ds, out_grid=ROTATED, interpolation="linear")
