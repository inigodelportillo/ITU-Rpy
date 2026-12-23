F.A.Q.
======

I cannot install Cartopy
^^^^^^^^^^^^^^^^^^^^^^^^

If ``pip install cartopy`` fails (for example due to missing GEOS/PROJ system libraries), try installing it from conda-forge via ``conda install -c conda-forge cartopy``, or see the official `Cartopy installation guide <https://cartopy.readthedocs.io/stable/installing.html>`_ for platform-specific instructions. Note that Cartopy is optional and only required for map plotting.

The first time I run *ITU-Rpy* is considerably slower
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

On first use, *ITU-Rpy* downloads any required external ITU-R digital map datasets to your local cache (if not already present) and loads them into memory. Once the datasets are cached and loaded into memory, subsequent calls are significantly faster. See :ref:`Dataset management <dataset_management>` for details on pre-downloading datasets.

I cannot operate with the values returned by *ITU-Rpy*
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

*ITU-Rpy* returns ``Quantity`` objects, which consist of a value and a unit. Only quantities with compatible dimensions can be added or subtracted.

.. code-block:: python

    import itur
    d1 = 300 * itur.u.m
    d2 = 0.2 * itur.u.km

    print(d1 + d2)     # prints 500.0 m

    p1 = 1013 * itur.u.hPa
    print(d1 + p1)     # Generates an error.

You can convert between compatible units using the ``.to()`` method:

.. code-block:: python

    print(d1.to(itur.u.km))    # prints 0.3 km

You can access the raw numerical values and units using the ``.value`` and ``.unit`` attributes, respectively. Some Matplotlib functions accept ``Quantity`` objects as inputs (e.g., ``plt.plot``, ``plt.scatter``), whereas others require plain numerical values (e.g., ``plt.bar``).


I discovered a bug or have feedback/ideas for *ITU-Rpy*. Where should I report them?
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

*ITU-Rpy* uses the `GitHub issue tracker <https://github.com/inigodelportillo/ITU-Rpy/issues>`_ to track bugs and questions. If you experience problems with *ITU-Rpy*, please provide a full error report with relevant details (OS, Python and *ITU-Rpy* versions, console output, and a minimal working example). This makes it much easier to reproduce the issue and locate the problem.
