#!/usr/bin/env python3

# (C) Copyright 2024 ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation
# nor does it submit to any jurisdiction.
#

"""Guard against import-time cycles with earthkit-data.

earthkit-data depends on earthkit-geo, so importing earthkit-geo must never
load ``earthkit.data`` at import time.
"""

import subprocess
import sys

import pytest

CORE_MODULES = [
    "earthkit.geo",
    "earthkit.geo.grids",
    "earthkit.geo.grids.array",
    "earthkit.geo.gisco",
    "earthkit.geo.distance",
    "earthkit.geo.rotate",
    "earthkit.geo.coord",
    "earthkit.geo.figure",
    "earthkit.geo.cartography",
]

XARRAY_MODULES = [
    "earthkit.geo.grids.xarray",
]


def _assert_no_earthkit_data(modules):
    """Import ``modules`` in a fresh interpreter and check ``earthkit.data`` is not loaded.

    A fresh process is required because the pytest session itself imports
    ``earthkit.data`` (see ``conftest.py``).

    Parameters
    ----------
    modules : list of str
        Names of the modules to import.
    """
    code = "\n".join([
        "import importlib, sys",
        f"for name in {modules!r}:",
        "    importlib.import_module(name)",
        "bad = sorted(m for m in sys.modules if m == 'earthkit.data' or m.startswith('earthkit.data.'))",
        "if bad:",
        "    print('\\n'.join(bad))",
        "    sys.exit(1)",
    ])
    result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert result.returncode == 0, (
        f"importing {modules} loaded earthkit.data (import-time cycle risk).\n"
        f"Offending modules:\n{result.stdout}\nstderr:\n{result.stderr}"
    )


def test_import_does_not_load_earthkit_data():
    _assert_no_earthkit_data(CORE_MODULES)


def test_import_xarray_grids_does_not_load_earthkit_data():
    pytest.importorskip("xarray")
    _assert_no_earthkit_data(XARRAY_MODULES)
