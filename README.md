# ITU-Rpy
[![GitHub license](https://img.shields.io/badge/license-MIT-lightgrey.svg)](https://github.com/inigodelportillo/ITU-Rpy/blob/master/LICENSE.txt) [![Build Status](https://github.com/inigodelportillo/ITU-Rpy/actions/workflows/build.yml/badge.svg?branch=master)](https://github.com/inigodelportillo/ITU-Rpy/actions/workflows/build.yml) [![PyPI version](https://badge.fury.io/py/itur.svg)](https://badge.fury.io/py/itur) [![codecov](https://codecov.io/gh/inigodelportillo/ITU-Rpy/branch/master/graph/badge.svg?token=0FZBWMH271)](https://codecov.io/gh/inigodelportillo/ITU-Rpy) [![PyPI pyversions](https://img.shields.io/pypi/pyversions/itur.svg)](https://pypi.org/project/itur/) [![Documentation Status](https://readthedocs.org/projects/itu-rpy/badge/?version=latest)](https://itu-rpy.readthedocs.io/en/latest/?badge=latest)

A Python implementation of the ITU-R P. Recommendations to compute atmospheric attenuation on slant and horizontal paths.

The propagation loss on an Earth-space path or a horizontal path, relative to the free-space loss, is the sum of different contributions, namely: attenuation by atmospheric gases; attenuation by rain, other precipitation and clouds; scintillation and multipath effects; and attenuation by sand and dust storms. Each of these contributions has its own characteristics as a function of frequency, geographic location, and elevation angle. ITU-Rpy allows for fast, vectorial computation of the different contributions to atmospheric attenuation.

## Documentation
The documentation can be found at [ITU-Rpy documentation](https://itu-rpy.readthedocs.io/en/latest/index.html) on Read the Docs.

Examples of use cases can be found in the [examples folder](https://github.com/inigodelportillo/ITU-Rpy/tree/master/examples).

## Installation
ITU-Rpy has the following dependencies: `numpy`, `scipy`, `pyproj`, `astropy`, and `pooch`. Installation of `cartopy` and `matplotlib` is recommended to display results on a map.

Using pip, you can install ITU-Rpy and its required dependencies by running:
```console
pip install itur
```

More information about the installation process can be found in the [documentation](https://github.com/inigodelportillo/ITU-Rpy/blob/master/docs/installation.rst).

### Dataset management
Large ITU-R digital map datasets are downloaded automatically on first use from GitHub Releases and cached locally (SHA-256 verified via `pooch`). To pre-download datasets (e.g. for Docker builds or offline environments):
```console
python -m itur download all
```
or from Python:
```python
import itur

itur.download_data("all")  # or e.g. itur.download_data(["840", "837"])
```
Set `ITUR_DATA_DIR` to customize the cache location, or `ITUR_OFFLINE=1` to disable network downloads.

## ITU-R Recommendations implemented
The following ITU-R Recommendations are implemented in ITU-Rpy (default version shown; earlier versions are also available via `change_version()`):
*   **ITU-R P.453-14:** The radio refractive index: its formula and refractivity data
*   **ITU-R P.525-5:** Calculation of free-space attenuation
*   **ITU-R P.530-19:** Propagation data and prediction methods required for the design of terrestrial line-of-sight systems
*   **ITU-R P.618-14:** Propagation data and prediction methods required for the design of Earth-space telecommunication systems
*   **ITU-R P.676-13:** Attenuation by atmospheric gases and related effects
*   **ITU-R P.678-3:** Characterization of the variability of propagation phenomena and estimation of the risk associated with propagation margin
*   **ITU-R P.833-10:** Attenuation in vegetation
*   **ITU-R P.835-7:** Reference atmospheres (Annexes 1-3)
*   **ITU-R P.836-6:** Water vapour: surface density and total columnar content
*   **ITU-R P.837-8:** Characteristics of precipitation for propagation modelling
*   **ITU-R P.838-3:** Specific attenuation model for rain for use in prediction methods
*   **ITU-R P.839-4:** Rain height model for prediction methods
*   **ITU-R P.840-9:** Attenuation due to clouds and fog
*   **ITU-R P.841-7:** Conversion of annual statistics to worst-month statistics
*   **ITU-R P.1144-13:** Guidelines for the application of numerical methods used in propagation methods of Radiocommunication Study Group 3
*   **ITU-R P.1510-1:** Mean surface temperature
*   **ITU-R P.1511-3:** Topography for Earth-space propagation modelling
*   **ITU-R P.1623-1:** Prediction method of fade dynamics on Earth-space paths
*   **ITU-R P.1815-1:** Differential rain attenuation
*   **ITU-R P.1853-2:** Time series synthesis of tropospheric impairments
*   **ITU-R P.2108-2:** Prediction of clutter loss
*   **ITU-R P.2109-2:** Prediction of building entry loss
*   **ITU-R P.2145-0:** Digital maps related to the calculation of gaseous attenuation and related effects

The individual models can be accessed using the `itur.models` package.

## Usage
The following code example shows the usage of ITU-Rpy. More examples can be found in the [examples folder](https://github.com/inigodelportillo/ITU-Rpy/tree/master/examples).
```python
import itur

f = 22.5 * itur.u.GHz  # Link frequency
D = 1 * itur.u.m  # Size of the receiver antenna
el = 60  # Elevation angle constant of 60 degrees
p = 3  # Percentage of time that attenuation values are exceeded

# Generate a regular grid of latitude and longitude points with 1-degree resolution
lat, lon = itur.utils.regular_lat_lon_grid()

# Compute the atmospheric attenuation
Att = itur.atmospheric_attenuation_slant_path(lat, lon, f, el, p, D)
itur.plotting.plot_in_map(Att.value, lat, lon, cbar_text="Atmospheric attenuation [dB]")
```
which produces:
![Attenuation world map](https://raw.githubusercontent.com/inigodelportillo/ITU-Rpy/master/docs/images/att_world.png)

## Validation

ITU-Rpy has been validated using the [ITU-R Study Group 3 validation examples](https://www.itu.int/en/ITU-R/study-groups/rsg3/rwp3m/Pages/digprod.aspx) (rev 5.1 and updated ITU-R SG3 validation datasets rev 8.3.1), which provide test cases for parts of Recommendations ITU-R P.453-14, P.530-14/19, P.618-13/14, P.676-12/13, P.836-6, P.837-7/8, P.838-3, P.839-4, P.840-8/9, P.1144-13, P.1510-1, P.1511-1/2/3, P.1623-1, P.1815-1, P.1853-2, P.2108-1/2, P.2109-2, and P.2145-0.

The results of this validation exercise are available on the [validation page](https://itu-rpy.readthedocs.io/en/latest/validation.html) in the documentation.

## Citation
If you use ITU-Rpy in one of your research projects, please cite it as:

```bibtex
@misc{iturpy-2017,
      title={ITU-Rpy: A Python implementation of the ITU-R P. Recommendations to compute atmospheric
             attenuation in slant and horizontal paths},
      author={Inigo del Portillo},
      year={2017},
      publisher={GitHub},
      howpublished={\url{https://github.com/inigodelportillo/ITU-Rpy/}}
}
```
