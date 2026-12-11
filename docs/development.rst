Development
===========

Contributions
-------------

The code repository is hosted on `Github`_, testing, bug reports and contributions are highly welcomed and appreciated. Feel free to fork it and submit your PRs against the **develop** branch.

Development setup
-----------------------

First, clone the repository locally. You can use the following command:

.. code-block:: shell

   git clone --branch develop git@github.com:ecmwf/earthkit-geo.git

(optional) If using conda, create a new environment and activate it:

.. code-block:: shell

    conda create -n earthkit-geo python=3.12
    conda activate earthkit-geo

Lastly, enter your git repository and run the following commands:

.. code-block:: shell

    pip install -e .[dev]
    pre-commit install

This setup enables the `pre-commit`_ hooks, performing a series of quality control checks on every commit. If any of these checks fails the commit will be rejected.

Run unit tests
---------------

To run the test suite, you can use the following command:

.. code-block:: shell

    pytest

The ``earthkit-data`` package is not installed by the extras, because it depends on earthkit-geo itself. Tests that need it are skipped when it is missing. To enable them, install it by hand:

.. code-block:: shell

    pip install earthkit-data


Build documentation
-------------------

To build the documentation locally, please install the Python dependencies first:

.. code-block:: shell

    cd docs
    pip install -r requirements.txt
    make html

To see the generated HTML documentation open the ``docs/_build/html/index.html`` file in your browser.


.. _`Github`: https://github.com/ecmwf/earthkit-geo
.. _`pre-commit`: https://pre-commit.com/
