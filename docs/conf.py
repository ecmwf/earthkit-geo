# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Import and path setup ---------------------------------------------------

import datetime
import os
import sys

on_rtd = os.environ.get("READTHEDOCS") == "True"

if on_rtd:
    version = os.environ.get("READTHEDOCS_VERSION", "latest")
    release = version
else:
    version = "dev"
    release = "dev"

rtd_version = version if version != "latest" else "develop"
rtd_version_type = os.environ.get("READTHEDOCS_VERSION_TYPE", "branch")

if rtd_version_type in ("branch", "tag"):
    source_branch = rtd_version
else:
    source_branch = "main"

# Branch for upstream earthkit repo (used for fetching earthkit-packages.yml)
# Tags will use main
if rtd_version_type in ("tag"):
    ek_branch = "main"
# Pull requests and unknmown versions will use develop
# Not sure how you get unknown, but its a valid value of rtd_version_type
elif rtd_version_type in ("external", "unknown"):
    ek_branch = "develop"
else:
    ek_branch = rtd_version

sys.path.insert(0, os.path.abspath("../src"))
sys.path.insert(0, os.path.abspath("./"))
sys.path.insert(0, os.path.abspath("../"))

# -- Project information -----------------------------------------------------

project = "earthkit-geo"
author = "European Centre for Medium Range Weather Forecasts"

year = datetime.datetime.now().year
years = "2024-%s" % (year,)
copyright = "%s, European Centre for Medium-Range Weather Forecasts (ECMWF)" % (years,)

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    "nbsphinx",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "autoapi.extension",
    "sphinx_issues",
    "sphinx_copybutton",
    "earthkit.geo.sphinxext.xref",
    "earthkit.geo.sphinxext.module_output",
    "sphinx_design",
]

# autodoc configuration
autodoc_typehints = "none"

# autoapi configuration
autoapi_dirs = ["../src/earthkit"]
autoapi_ignore = ["*/version.py", "*/sphinxext/*"]
autoapi_options = [
    "members",
    "undoc-members",
    "show-inheritance",
    "show-module-summary",
    "inherited-members",
]
autoapi_root = "autoapi"
autoapi_member_order = "alphabetical"
autoapi_add_toctree_entry = False
autoapi_own_page_level = "function"
autoapi_python_use_implicit_namespaces = True

# autoapi only reads ``../src/earthkit``, so it cannot resolve imports from other
# earthkit packages (e.g. ``earthkit.utils.decorators``, which is installed separately).
# Those imports are correct; autoapi's documented remedy is to suppress this category.
suppress_warnings = ["autoapi.python_import_resolution"]

# ``handler`` is the name of both a submodule and the module level object that the
# data handler plugin convention exposes (see earthkit/geo/grids/_data/__init__.py)
# in these packages. sphinx-autoapi would document the object twice ("duplicate object
# description"), so the attribute entries are left out here; the handler classes
# themselves are documented by the submodules.
_AUTOAPI_SKIP_MEMBERS = {
    "data": {
        "earthkit.geo.grids._data.fieldlist.handler",
        "earthkit.geo.grids._data.xarray.handler",
    },
}

# napoleon configuration
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_preprocess_types = True

# Path to GitHub repo {group}/{project}  (note that `group` is the GitHub user or organization)
issues_github_path = "ecmwf/earthkit-geo"

# Add any paths that contain templates here, relative to this directory.
templates_path = ["_templates"]

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store"]

# The suffix of source filenames.
source_suffix = ".rst"

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "furo"

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]
html_css_files = ["custom.css"]


# html_logo = "https://github.com/ecmwf/logos/raw/refs/heads/main/logos/earthkit/earthkit-geo-dark.svg"


html_js_files = [
    "earthkit-packages.js",  # generated from earthkit-packages.yml at build time
    "custom.js",
]


html_favicon = "./_static/earthkit-geo-notext.svg"


d_value = (
    "M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59.4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53"
    "-.49-2.69-.94-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82.72 1.21 1.87.87 "
    "2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 "
    "0 0 .67-.21 2.2.82.64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82.44 1.1.16 1.92.08 "
    "2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95.29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 "
    ".21.15.46.55.38A8.013 8.013 0 0 0 16 8c0-4.42-3.58-8-8-8z"
)

html_theme_options = {
    "light_css_variables": {
        "color-sidebar-background": "#131320",
        # "color-background-primary": "", # leave as default to avoid overriding the light theme background
        "color-sidebar-link-text": "#ffffff",
        "color-sidebar-brand-text": "#ffffff",
        "color-sidebar-caption-text": "#ffffff",
        "color-brand-primary": "#FCE54B",
        "color-brand-content": "#5f8dd3",
        "color-sidebar-item-background--hover": "#001F3F",
        "color-sidebar-item-expander-background--hover": "#001F3F",
    },
    "dark_css_variables": {
        "color-sidebar-background": "#131320",
        "color-background-primary": "#131320",
        "color-sidebar-link-text": "#ffffff",
        "color-sidebar-brand-text": "#ffffff",
        "color-sidebar-caption-text": "#ffffff",
        "color-brand-primary": "#FCE54B",
        "color-brand-content": "#5f8dd3",
        "color-sidebar-item-background--hover": "#001F3F",
        "color-sidebar-item-expander-background--hover": "#001F3F",
    },
    "light_logo": "earthkit-geo-dark.svg",
    "dark_logo": "earthkit-geo-dark.svg",
    "source_repository": "https://github.com/ecmwf/earthkit-geo/",
    "source_branch": source_branch,
    "source_directory": "docs",
    "footer_icons": [
        {
            "name": "GitHub",
            "url": "https://github.com/ecmwf/earthkit-geo",
            "html": f"""
                <svg stroke="currentColor" fill="currentColor" stroke-width="0" viewBox="0 0 16 16">
                    <path fill-rule="evenodd" d="{d_value}"></path>
                </svg>
            """,
            "class": "",
        },
    ],
}

xref_links = {
    "earthkit": ("earthkit", "https://earthkit.ecmwf.int/"),
    "earthkit-data": (
        "earthkit-data",
        "https://earthkit-data.readthedocs.io/en/latest/",
    ),
    "earthkit-plots": (
        "earthkit-plots",
        "https://earthkit-plots.readthedocs.io/en/latest/",
    ),
    "fieldlist": (
        "fieldlist",
        "https://earthkit-data.readthedocs.io/en/latest/guide/data_format/grib.html",
    ),
    "field": (
        "field",
        "https://earthkit-data.readthedocs.io/en/latest/guide/data_format/grib.html",
    ),
}

intersphinx_mapping = {
    "pandas": ("https://pandas.pydata.org/docs/", None),
    "xarray": ("https://docs.xarray.dev/en/latest/", None),
    "geopandas": ("https://geopandas.org", None),
    "earthkit-data": ("https://earthkit-data.readthedocs.io/en/latest/", None),
    "earthkit-plots": ("https://earthkit-plots.readthedocs.io/en/latest/", None),
}


def _skip_autoapi_member(app, what, name, obj, skip, options):
    """Leave out the autoapi members listed in ``_AUTOAPI_SKIP_MEMBERS``."""
    if name in _AUTOAPI_SKIP_MEMBERS.get(what, ()):
        return True
    if what in ("package", "module") and name == "earthkit.geo.grids._data":
        # ``_data`` is a private regular package (it has an ``__init__.py``), so
        # sphinx-autoapi leaves it out, with all its submodules, unless we keep it. Its
        # index page is listed in api-reference.rst and the handlers are documented there.
        return False
    # no opinion, let sphinx-autoapi decide
    return None


def setup(app):
    from earthkit_packages import _write_earthkit_packages_js

    app.connect("builder-inited", lambda app: _write_earthkit_packages_js(app, ek_branch))
    app.connect("autoapi-skip-member", _skip_autoapi_member)
