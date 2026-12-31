# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Tests that the public search entry points are marked experimental.

``nearest`` and ``nearest_values`` carry ``@experimental`` from
``earthkit.utils.decorators``: the decorator prepends a Sphinx ``.. warning::``
block to the docstring and emits one ``ExperimentalWarning`` naming the function
on every call. These tests pin both halves of that, and check the results of the
two calls as well, so they also show the decoration did not change behaviour.

Only the grid spec and the plain NumPy array forms of the data are used, so
nothing here needs earthkit-data or xarray. The warnings are recorded with
``simplefilter("always")``, which switches off Python's de-duplication of
repeated warnings: the count asserted is the true number the call raised, so a
nested decorated call (``nearest_values`` behind a decorated ``nearest``, say)
would show up as two warnings instead of one.
"""

import warnings

import numpy as np
from earthkit.utils.decorators import ExperimentalWarning

from earthkit.geo.search import nearest, nearest_values

# The 10-degree regular lat/lon grid: 19 latitudes (poles included) x 36 longitudes.
GRID_SPEC = {"grid": [10, 10]}
N = 684

# Two targets and the indices of the nearest points of the 10-degree grid,
# computed with nearest_point_haversine: (50, 10) gives 145, (-35, 140) gives 446.
TARGET_LATS = [50.0, -35.0]
TARGET_LONS = [10.0, 140.0]
EXPECTED_INDICES = np.array([145, 446])

# Both public functions, as (name, function) pairs.
PUBLIC_FUNCTIONS = [("nearest", nearest), ("nearest_values", nearest_values)]


def call(func, *args, **kwargs):
    """Call ``func`` and return its result with the ``ExperimentalWarning``s it raised.

    ``simplefilter("always")`` inside ``catch_warnings(record=True)`` turns off
    Python's de-duplication, so every warning the call raised is recorded.
    """
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = func(*args, **kwargs)

    return result, [w for w in caught if issubclass(w.category, ExperimentalWarning)]


def nearest_call():
    """One ``nearest`` call on the grid spec, with the two targets."""
    return call(nearest, GRID_SPEC, (TARGET_LATS, TARGET_LONS))


def nearest_values_call():
    """One ``nearest_values`` call on a plain array whose grid is given with ``in_grid``."""
    return call(nearest_values, np.arange(N, dtype=float), (TARGET_LATS, TARGET_LONS), in_grid=GRID_SPEC)


# --- one ExperimentalWarning per public call ----------------------------------------------------------------


def test_nearest_emits_one_experimental_warning():
    """A single ``nearest`` call: exactly one ExperimentalWarning, naming it."""
    _, recorded = nearest_call()

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "nearest" in message


def test_nearest_values_emits_one_experimental_warning():
    """A single ``nearest_values`` call: exactly one ExperimentalWarning, naming it."""
    _, recorded = nearest_values_call()

    assert len(recorded) == 1
    message = str(recorded[0].message)
    assert message.startswith("earthkit experimental:")
    assert "nearest_values" in message


# --- the docstring block the decorator prepends -------------------------------------------------------------


def test_public_docstrings_carry_the_experimental_warning_block():
    """Both docstrings start with the decorator's ``.. warning::`` block, naming the API experimental."""
    for name, func in PUBLIC_FUNCTIONS:
        doc = (func.__doc__ or "").strip()
        assert doc.startswith(".. warning::"), name
        assert "Experimental API" in doc, name


# --- the results are the undecorated ones -------------------------------------------------------------------


def test_nearest_result_is_unchanged():
    """``nearest`` still gives the array of one integer index per target."""
    result, _ = nearest_call()

    assert isinstance(result, np.ndarray)
    assert result.shape == (2,)
    np.testing.assert_array_equal(result, EXPECTED_INDICES)


def test_nearest_values_result_is_unchanged():
    """``nearest_values`` still gives the values of the array at those same indices."""
    result, _ = nearest_values_call()

    assert isinstance(result, np.ndarray)
    assert result.shape == (2,)
    np.testing.assert_array_equal(result, EXPECTED_INDICES.astype(float))
