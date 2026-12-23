Installation
============

.. _installation_pypi:

Installation from pypi
----------------------
To install ITU-Rpy from pypi, please use the following command on the command
line:

.. code-block:: bash

    pip install itur
    
.. _manual_installation:

Manual Installation
-------------------
To install the development version of ITU-Rpy, please type the following commands on the command line:

.. code-block:: bash

    git clone https://github.com/inigodelportillo/ITU-Rpy
    cd ITU-Rpy
    pip install .

.. _dataset_management:

Dataset management
------------------

Small coefficient tables and datasets (ITU-R P.530, P.676, P.678, and P.839;
~1.2 MB combined) are bundled directly inside the installed wheel, so
``import itur`` works immediately without network access.

Larger ITU-R digital map datasets (ITU-R P.453, P.836, P.837, P.840, P.1510,
and P.1511) are hosted as GitHub Release assets, downloaded automatically on
first use via ``pooch`` with SHA-256 verification, and cached locally.

To pre-download datasets ahead of time (for example in Docker builds, CI jobs,
or offline/air-gapped environments), use the command-line interface:

.. code-block:: bash

    python -m itur download all          # download all external datasets
    python -m itur download 840 837      # download specific datasets
    python -m itur cache-dir             # print the active cache directory
    python -m itur clear-cache           # remove cached datasets

Or from Python:

.. code-block:: python

    import itur

    itur.download_data("all")            # or e.g. itur.download_data(["840", "837"])
    print(itur.get_data_dir())           # inspect the local cache location
    itur.clear_data_cache()              # clear cached datasets

The following environment variables control caching and network behavior:

* ``ITUR_DATA_DIR``: Override the local cache directory (defaults to the
  OS-standard cache location from ``pooch.os_cache("itur")``).
* ``ITUR_OFFLINE=1``: Disable network downloads and fail fast with manual
  download instructions if a required dataset is not already cached.
* ``ITUR_DATA_BASE_URL``: Override the base URL used to fetch dataset archives
  (useful for internal mirrors).

Installing Cartopy
------------------

`Cartopy <https://scitools.org.uk/cartopy/docs/latest/installing.html#installing>`_ can be used to plot results in maps. Installation of Cartopy is optional, and ITU-Rpy will still work without it. However, some plotting capabilities will be deactivated. A quick overview of `Cartopy <https://scitools.org.uk/cartopy/docs/latest/>`_ if provided below:

`Cartopy <https://scitools.org.uk/cartopy/docs/latest/installing.html#installing>`_ is a Python package designed for geospatial data processing in order to produce maps and other geospatial data analyses. Cartopy has the ability to transform points, lines, vectors, polygons and images between different projections, and it can be combined with  Matplotlib to plot contours, images, vectors, lines or points in the transformed coordinates. 

To install Cartopy from pypi, please use the following command on the command line:

.. code-block:: bash

    pip install cartopy

	
If that does not work, you can try to download it using conda:

.. code-block:: bash

    conda -c conda-forge install cartopy

If you are using Windows, you can also install cartopy using the appropriate pre-compiled wheels file from `this webpage <https://www.lfd.uci.edu/~gohlke/pythonlibs/#cartopy>`_. 
After downloading the .whl file, cartopy can be installed running:


.. code-block:: bash

	pip install name_of_whl_file.whl