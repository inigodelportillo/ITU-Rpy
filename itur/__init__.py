"""
ITU-Rpy is a Python implementation of the ITU-R P. Recommendations.

ITU-Rpy can be used to compute atmospheric attenuation for Earth-to-space
and horizontal paths, for frequencies in the GHz range.

The propagation loss on an Earth-space path or a horizontal path, relative to
the free-space loss, is the sum of different contributions, namely:

* attenuation by atmospheric gases;
* attenuation by rain, other precipitation and clouds;
* scintillation and multipath effects;
* attenuation by sand and dust storms.

Each of these contributions has its own characteristics as a function of
frequency, geographic location, and elevation angle. ITU-Rpy allows for fast,
vectorial computation of the different contributions to atmospheric
attenuation.
"""

from __future__ import annotations

import importlib
import warnings
from typing import TYPE_CHECKING, Any, Literal, overload

from .__version__ import __version__
from .data_manager import (
    DataUnavailableError,
    clear_data_cache,
    download_data,
    get_data_dir,
)

if TYPE_CHECKING:
    import astropy.units as u

    from . import models, plotting, utils
    from ._typing import ApproximationMode, NumberLike
    from .models.itu618 import rain_attenuation, scintillation_attenuation
    from .models.itu676 import (
        gaseous_attenuation_inclined_path,
        gaseous_attenuation_slant_path,
        gaseous_attenuation_terrestrial_path,
    )
    from .models.itu678 import inter_annual_variability, risk_of_exceedance
    from .models.itu835 import standard_pressure
    from .models.itu836 import surface_water_vapour_density, total_water_vapour_content
    from .models.itu840 import cloud_attenuation
    from .models.itu1510 import surface_mean_temperature
    from .models.itu1511 import topographic_altitude
    from .versioning import VersionContext

AUTHORS = "Inigo del Portillo"

__all__ = [
    "DataUnavailableError",
    "VersionContext",
    "__version__",
    "atmospheric_attenuation_slant_path",
    "clear_data_cache",
    "cloud_attenuation",
    "download_data",
    "gaseous_attenuation_inclined_path",
    "gaseous_attenuation_slant_path",
    "gaseous_attenuation_terrestrial_path",
    "get_data_dir",
    "inter_annual_variability",
    "models",
    "plotting",
    "rain_attenuation",
    "risk_of_exceedance",
    "scintillation_attenuation",
    "standard_pressure",
    "surface_mean_temperature",
    "surface_water_vapour_density",
    "topographic_altitude",
    "total_water_vapour_content",
    "utils",
]

_LAZY_SUBMODULES: frozenset[str] = frozenset({"models", "plotting", "utils"})

_LAZY_MODULE_ALIASES: dict[str, str] = {
    "u": "astropy.units",
}

_LAZY_MODEL_EXPORTS: dict[str, tuple[str, str]] = {
    "VersionContext": ("itur.versioning", "VersionContext"),
    "cloud_attenuation": ("itur.models.itu840", "cloud_attenuation"),
    "gaseous_attenuation_inclined_path": ("itur.models.itu676", "gaseous_attenuation_inclined_path"),
    "gaseous_attenuation_slant_path": ("itur.models.itu676", "gaseous_attenuation_slant_path"),
    "gaseous_attenuation_terrestrial_path": ("itur.models.itu676", "gaseous_attenuation_terrestrial_path"),
    "inter_annual_variability": ("itur.models.itu678", "inter_annual_variability"),
    "rain_attenuation": ("itur.models.itu618", "rain_attenuation"),
    "risk_of_exceedance": ("itur.models.itu678", "risk_of_exceedance"),
    "scintillation_attenuation": ("itur.models.itu618", "scintillation_attenuation"),
    "standard_pressure": ("itur.models.itu835", "standard_pressure"),
    "surface_mean_temperature": ("itur.models.itu1510", "surface_mean_temperature"),
    "surface_water_vapour_density": ("itur.models.itu836", "surface_water_vapour_density"),
    "topographic_altitude": ("itur.models.itu1511", "topographic_altitude"),
    "total_water_vapour_content": ("itur.models.itu836", "total_water_vapour_content"),
}


def __getattr__(name: str) -> Any:
    if name in _LAZY_SUBMODULES:
        module = importlib.import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    if name in _LAZY_MODULE_ALIASES:
        module = importlib.import_module(_LAZY_MODULE_ALIASES[name])
        globals()[name] = module
        return module
    if name in _LAZY_MODEL_EXPORTS:
        module_name, attr_name = _LAZY_MODEL_EXPORTS[name]
        module = importlib.import_module(module_name)
        value = getattr(module, attr_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | _LAZY_SUBMODULES | _LAZY_MODULE_ALIASES.keys() | _LAZY_MODEL_EXPORTS.keys())


def _total_to_dry_pressure(P_total: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Convert total barometric pressure (hPa) to dry air pressure (hPa)."""
    import astropy.units as u
    import numpy as np

    from . import utils
    from .constants import dry_air_pressure

    p_tot = utils.prepare_quantity(P_total, u.hPa, "Average surface pressure")
    rho_val = utils.prepare_quantity(rho, u.g / u.m**3, "Water vapor density")
    t_k = utils.prepare_quantity(T, u.K, "Average surface temperature")
    return np.maximum(dry_air_pressure(p_tot, rho_val, t_k), 0.0) * u.hPa


def _compute_gaseous_attenuation_v14(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p_c_g: NumberLike,
    hs: NumberLike,
    mode: ApproximationMode,
    rho: NumberLike | None,
    P: NumberLike | None,
    T: u.Quantity | None,
    V_t: NumberLike | None,
) -> tuple[u.Quantity, u.Quantity, u.Quantity]:
    """Compute slant-path gaseous attenuation for ITU-R P.618-14 / P.676-13.

    Uses Recommendation ITU-R P.2145-0 digital maps for missing surface
    temperature, barometric pressure, water vapour density, and integrated
    water vapour content, converting total barometric pressure to dry air
    pressure (P_dry = Ps - e) for ITU-R P.676-13.
    """
    import astropy.units as u

    from . import utils
    from .models import itu2145
    from .models.itu676 import gaseous_attenuation_slant_path

    if T is None:
        T_p = itu2145.surface_temperature(lat, lon, p_c_g, hs)
        T_mean = itu2145.surface_temperature(lat, lon, "mean", hs)
    else:
        T_p = T_mean = T.to(u.K, equivalencies=u.temperature())

    if rho is None:
        rho_p = itu2145.surface_water_vapour_density(lat, lon, p_c_g, hs)
        rho_mean = itu2145.surface_water_vapour_density(lat, lon, "mean", hs)
    else:
        rho_p = rho_mean = utils.prepare_quantity(rho, u.g / u.m**3, "Water vapor density") * u.g / u.m**3

    if P is None:
        P_tot_p = itu2145.barometric_surface_pressure(lat, lon, p_c_g, hs)
        P_tot_mean = itu2145.barometric_surface_pressure(lat, lon, "mean", hs)
    else:
        P_tot_p = P_tot_mean = utils.prepare_quantity(P, u.hPa, "Average surface pressure") * u.hPa

    P_p = _total_to_dry_pressure(P_tot_p, rho_p, T_p)
    P_mean = _total_to_dry_pressure(P_tot_mean, rho_mean, T_mean)

    if V_t is None:
        V_t = itu2145.total_water_vapour_content(lat, lon, p_c_g, hs)

    Ag = gaseous_attenuation_slant_path(
        f,
        el,
        rho_p,
        P_p,
        T_p,
        V_t,
        hs,
        mode,
        rho_mean=rho_mean,
        P_mean=P_mean,
        T_mean=T_mean,
    )
    return Ag, T_mean, P_tot_mean


@overload
def atmospheric_attenuation_slant_path(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    hs: NumberLike | None = None,
    rho: NumberLike | None = None,
    R001: NumberLike | None = None,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1e3,
    Ls: NumberLike | None = None,
    tau: NumberLike = 45,
    V_t: NumberLike | None = None,
    mode: ApproximationMode = "approx",
    rain_rate_mode: ApproximationMode = "approx",
    return_contributions: Literal[False] = False,
    include_rain: bool = True,
    include_gas: bool = True,
    include_scintillation: bool = True,
    include_clouds: bool = True,
) -> u.Quantity: ...


@overload
def atmospheric_attenuation_slant_path(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    hs: NumberLike | None = None,
    rho: NumberLike | None = None,
    R001: NumberLike | None = None,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1e3,
    Ls: NumberLike | None = None,
    tau: NumberLike = 45,
    V_t: NumberLike | None = None,
    mode: ApproximationMode = "approx",
    rain_rate_mode: ApproximationMode = "approx",
    *,
    return_contributions: Literal[True],
    include_rain: bool = True,
    include_gas: bool = True,
    include_scintillation: bool = True,
    include_clouds: bool = True,
) -> tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


@overload
def atmospheric_attenuation_slant_path(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    hs: NumberLike | None,
    rho: NumberLike | None,
    R001: NumberLike | None,
    eta: NumberLike,
    T: NumberLike | None,
    H: NumberLike | None,
    P: NumberLike | None,
    hL: NumberLike,
    Ls: NumberLike | None,
    tau: NumberLike,
    V_t: NumberLike | None,
    mode: ApproximationMode,
    rain_rate_mode: ApproximationMode,
    return_contributions: Literal[True],
    include_rain: bool = True,
    include_gas: bool = True,
    include_scintillation: bool = True,
    include_clouds: bool = True,
) -> tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


@overload
def atmospheric_attenuation_slant_path(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    hs: NumberLike | None = None,
    rho: NumberLike | None = None,
    R001: NumberLike | None = None,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1e3,
    Ls: NumberLike | None = None,
    tau: NumberLike = 45,
    V_t: NumberLike | None = None,
    mode: ApproximationMode = "approx",
    rain_rate_mode: ApproximationMode = "approx",
    return_contributions: bool = False,
    include_rain: bool = True,
    include_gas: bool = True,
    include_scintillation: bool = True,
    include_clouds: bool = True,
) -> u.Quantity | tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]: ...


def atmospheric_attenuation_slant_path(
    lat: NumberLike,
    lon: NumberLike,
    f: NumberLike,
    el: NumberLike,
    p: NumberLike,
    D: NumberLike,
    hs: NumberLike | None = None,
    rho: NumberLike | None = None,
    R001: NumberLike | None = None,
    eta: NumberLike = 0.5,
    T: NumberLike | None = None,
    H: NumberLike | None = None,
    P: NumberLike | None = None,
    hL: NumberLike = 1e3,
    Ls: NumberLike | None = None,
    tau: NumberLike = 45,
    V_t: NumberLike | None = None,
    mode: ApproximationMode = "approx",
    rain_rate_mode: ApproximationMode = "approx",
    return_contributions: bool = False,
    include_rain: bool = True,
    include_gas: bool = True,
    include_scintillation: bool = True,
    include_clouds: bool = True,
) -> u.Quantity | tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity, u.Quantity]:
    """
    Calculate long-term atmospheric attenuation statistics for slant paths.

    This function provides estimates of the long-term statistics of
    the slant-path atmospheric attenuation at a given location, for
    frequencies up to 55 GHz and percentages of time 0.001% < ``p`` < 50%.

    The model used is based on the guidelines provided in Section 2 of
    ITU-R P.618. If optional values are not provided, they are
    automatically computed using the procedures described in other ITU-R P.
    recommendations.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg)
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg)
    f : number or Quantity
        Frequency (GHz)
    el : sequence, number or Quantity
        Elevation angle (degrees)
    p : number
        Percentage of the time the attenuation value is exceeded (%)
    D : number or Quantity
        Physical diameter of the earth-station antenna (m)
    hs : number, sequence, or numpy.ndarray, optional
        Height above mean sea level of the earth station (km). If local data for
        the earth station height above mean sea level are not available, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    rho : number or Quantity, optional
        Water vapour density (g/m3). If not provided, an estimate is obtained
        from Recommendation ITU-R P.2145 (for P.618-14) or Recommendation
        ITU-R P.836 (for earlier versions).
    R001 : number or Quantity, optional
        Point rainfall rate for the location for 0.01% of an average year
        (mm/h). If not provided, an estimate is obtained from Recommendation
        ITU-R P.837. Some useful values:

        * 0.25 mm/h : Drizzle
        * 2.5 mm/h : Light rain
        * 12.5 mm/h : Medium rain
        * 25.0 mm/h : Heavy rain
        * 50.0 mm/h : Downpour
        * 100 mm/h : Tropical
        * 150 mm/h : Monsoon
    eta : number, optional
        Antenna efficiency. Default value is 0.5 (conservative estimate).
    T : number, sequence, or numpy.ndarray, optional
        Average surface ambient temperature (°C) at the site. If None, uses
        Recommendation ITU-R P.2145 (for P.618-14) or Recommendation
        ITU-R P.1510 (for earlier versions).
    H : number, sequence, or numpy.ndarray, optional
        Average surface relative humidity (%) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    P : number, sequence, or numpy.ndarray, optional
        Average surface total (barometric) pressure (hPa) at the site. If None,
        uses Recommendation ITU-R P.2145 (for P.618-14) or Recommendation
        ITU-R P.835 (for earlier versions).
    hL : number, optional
        Height of the turbulent layer (m). Default value is 1000 m.
    Ls : number, optional
        Slant path length (km). If not provided, it is computed using the
        rain height and the elevation angle. The ITU model does not require
        this parameter as an input.
    tau : number, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    V_t : number or Quantity, optional
        Integrated water vapour content along the path (kg/m2 or mm).
        If not provided, this value is estimated using Recommendation
        ITU-R P.2145 (for P.618-14) or Recommendation ITU-R P.836
        (for earlier versions). Default value is None.
    mode : string, optional
        Mode for the calculation of gaseous attenuation. Valid values are
        ``'approx'`` and ``'exact'``. If ``'approx'``, uses the method in
        Annex 2 of Recommendation ITU-R P.676; otherwise uses the line-by-line
        method described in Annex 1. Default is ``'approx'``.
    rain_rate_mode : string, optional
        Mode for calculating the rainfall rate R001 if not provided. Valid
        values are ``'approx'`` (precomputed R001 table from ITU-R P.837
        Annex 1 Note 1) or ``'exact'`` (iterative procedure from ITU-R P.837
        Annex 1). Default is ``'approx'``.
    return_contributions : bool, optional
        Determines whether individual contributions from gases, clouds, rain,
        and scintillation are returned in addition to the total attenuation
        (True), or just the total atmospheric attenuation (False).
        Default is False.
    include_rain : bool, optional
        Determines whether to include the rain contribution in the total
        atmospheric attenuation calculation. Default is True.
    include_gas : bool, optional
        Determines whether to include the gaseous contribution in the total
        atmospheric attenuation calculation. Default is True.
    include_scintillation : bool, optional
        Determines whether to include the scintillation contribution in the
        total atmospheric attenuation calculation. Default is True.
    include_clouds : bool, optional
        Determines whether to include the cloud contribution in the total
        atmospheric attenuation calculation. Default is True.

    Returns
    -------
    A : Quantity
        Total atmospheric attenuation (dB) (when ``return_contributions=False``)
    Ag, Ac, Ar, As, A : tuple of Quantity
        Gaseous, cloud, rain, and scintillation contributions to total
        attenuation, and total attenuation (dB) (when
        ``return_contributions=True``)

    References
    ----------
    [1] Propagation data and prediction methods required for the design of
    Earth-space telecommunication systems:
    https://www.itu.int/rec/R-REC-P.618/en
    """
    import astropy.units as u
    import numpy as np

    from . import utils
    from .models.itu618 import get_version as get_version_618

    p_val = utils.prepare_quantity(p, u.percent, "Unavailability (p)")
    p_arr = np.asarray(p_val, dtype=float)
    if np.logical_or(p_arr < 0.001, p_arr > 50).any():
        warnings.warn(
            "The method to compute the total "
            "atmospheric attenuation in recommendation ITU-R P.618 "
            "is only recommended for unavailabilities (p) between "
            "0.001% and 50 %",
            RuntimeWarning,
            stacklevel=2,
        )

    lat = utils.prepare_quantity(lat, u.deg, "Latitude")
    lon = utils.prepare_quantity(lon, u.deg, "Longitude")

    # This takes account of the fact that a large part of the cloud attenuation
    # and gaseous attenuation is already included in the rain attenuation
    # prediction for low time percentages.
    # In Recommendation ITU-R P.618-14 Section 2.5 (Eqs. 67 and 68), cloud and
    # gaseous attenuation are capped at p = 5% for time percentages below 5%.
    # Earlier versions (P.618-12/13, Eqs. 64 and 65) capped at 1%.
    use_v14 = get_version_618() >= 14
    p_c_g = np.maximum(5, p_arr) if use_v14 else np.maximum(1, p_arr)

    # Estimate the ground station altitude
    if hs is None:
        from .models.itu1511 import topographic_altitude

        hs = topographic_altitude(lat, lon)

    # Normalize explicit T input (bare numeric input is in deg C per docstring)
    T_user = None if T is None else utils.prepare_quantity(T, u.deg_C, "Average surface temperature") * u.deg_C

    # Compute the attenuation components
    # Per ITU-R P.618-14 Section 2.5:
    #   Eq. (65) for 0.001% <= p <= 5%: A_G + sqrt((A_R + A_C)^2 + A_S^2)
    #   Eq. (66) for 5% < p <= 50%:     A_G + sqrt(A_C^2 + A_S^2)
    if include_rain:
        from .models.itu618 import rain_attenuation

        if use_v14 and np.all(p_arr > 5):
            Ar = 0 * u.dB
        elif use_v14 and np.any(p_arr > 5):
            p_rain = np.where(p_arr > 5, 5.0, p_arr)
            Ar = rain_attenuation(lat, lon, f, el, hs, p_rain, R001, tau, Ls, rain_rate_mode=rain_rate_mode)
            # rain_attenuation places p on the leading axes of its output (outer
            # broadcast against spatial/frequency dimensions), so align the mask
            # with the leading axes rather than NumPy's default trailing axes.
            p_mask = np.squeeze(p_arr > 5)
            if p_mask.ndim > 0 and Ar.value.ndim > p_mask.ndim:
                p_mask = p_mask.reshape(p_mask.shape + (1,) * (Ar.value.ndim - p_mask.ndim))
            Ar = np.where(p_mask, 0.0, Ar.value) * u.dB
        else:
            Ar = rain_attenuation(lat, lon, f, el, hs, p_val, R001, tau, Ls, rain_rate_mode=rain_rate_mode)
    else:
        Ar = 0 * u.dB

    T_scin = T_user
    P_scin = P
    if include_gas:
        if use_v14:
            Ag, T_mean_2145, P_mean_2145 = _compute_gaseous_attenuation_v14(
                lat, lon, f, el, p_c_g, hs, mode, rho, P, T_user, V_t
            )
            if T_scin is None:
                T_scin = T_mean_2145
            if P_scin is None:
                P_scin = P_mean_2145
        else:
            from .models.itu676 import gaseous_attenuation_slant_path
            from .models.itu835 import standard_pressure
            from .models.itu836 import surface_water_vapour_density, total_water_vapour_content
            from .models.itu1510 import surface_mean_temperature

            T_gas = surface_mean_temperature(lat, lon) if T_user is None else T_user
            V_t_gas = total_water_vapour_content(lat, lon, p_c_g, hs) if V_t is None else V_t
            rho_gas = surface_water_vapour_density(lat, lon, p_c_g, hs) if rho is None else rho
            if P is None:
                P_gas = standard_pressure(hs)
                P_scin = P_gas
            else:
                P_scin = P
                P_gas = _total_to_dry_pressure(P, rho_gas, T_gas)
            T_scin = T_gas
            Ag = gaseous_attenuation_slant_path(f, el, rho_gas, P_gas, T_gas, V_t_gas, hs, mode)
    else:
        Ag = 0 * u.dB

    if include_clouds:
        from .models.itu840 import cloud_attenuation

        Ac = cloud_attenuation(lat, lon, el, f, p_c_g)
    else:
        Ac = 0 * u.dB

    if include_scintillation:
        from .models.itu618 import scintillation_attenuation

        if H is not None:
            if T_scin is None:
                if use_v14:
                    from .models import itu2145

                    T_scin = itu2145.surface_temperature(lat, lon, "mean", hs)
                else:
                    from .models.itu1510 import surface_mean_temperature

                    T_scin = surface_mean_temperature(lat, lon)
            if P_scin is None:
                if use_v14:
                    from .models import itu2145

                    P_scin = itu2145.barometric_surface_pressure(lat, lon, "mean", hs)
                else:
                    from .models.itu835 import standard_pressure

                    P_scin = standard_pressure(hs)
        As = scintillation_attenuation(lat, lon, f, el, p_val, D, eta, T_scin, H, P_scin, hL)
    else:
        As = 0 * u.dB

    # Compute the total attenuation according to P.618 Section 2.5
    A = Ag + np.sqrt((Ar + Ac) ** 2 + As**2)

    # Ensure scalar 0 dB contributions match the output array shape
    target_shape = np.shape(A.value)
    if not target_shape:
        spatial_shape = np.broadcast_shapes(np.shape(lat), np.shape(lon), np.shape(el))
        f_shape = np.shape(utils.prepare_quantity(f, u.GHz, "Frequency"))
        p_shape = np.shape(p_arr)
        try:
            base_shape = np.broadcast_shapes(p_shape, f_shape, spatial_shape)
        except ValueError:
            base_shape = tuple(d for d in (*p_shape, *f_shape, *spatial_shape) if d != 1)
        if base_shape:
            target_shape = base_shape
            A = np.zeros(target_shape) * u.dB

    if target_shape:
        if np.ndim(Ag.value) == 0:
            Ag = np.broadcast_to(Ag.value, target_shape).copy() * u.dB
        if np.ndim(Ac.value) == 0:
            Ac = np.broadcast_to(Ac.value, target_shape).copy() * u.dB
        if np.ndim(Ar.value) == 0:
            Ar = np.broadcast_to(Ar.value, target_shape).copy() * u.dB
        if np.ndim(As.value) == 0:
            As = np.broadcast_to(As.value, target_shape).copy() * u.dB

    if return_contributions:
        return Ag, Ac, Ar, As, A
    return A
