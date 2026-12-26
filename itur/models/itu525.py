from __future__ import annotations

import numpy as np
from astropy import units as u

from itur._typing import NumberLike
from itur.utils import get_input_type, prepare_output_array, prepare_quantity

# Exact SI speed of light in vacuum (m/s)
_SPEED_OF_LIGHT = 299792458.0
_LOG10_4PI = np.log10(4.0 * np.pi)
_LOG10_C = np.log10(_SPEED_OF_LIGHT)
_LOG10_FSPL_FACTOR = _LOG10_4PI + 12.0 - _LOG10_C
_SQRT_30_PER_KM = np.sqrt(30.0) * 1e-3
_PFD_FACTOR = 1.0 / (4.0 * np.pi * 1e6)
_PR_FACTOR = (_SPEED_OF_LIGHT / (4.0 * np.pi * 1e12)) ** 2


def _as_real_float_array(value, name: str) -> np.ndarray:
    """Convert ``value`` to a real float64 array, rejecting ``None`` and complex inputs."""
    if value is None:
        raise TypeError(f"{name} must be a real number, sequence, array, or Quantity, not None.")
    arr = np.asarray(value)
    if arr.dtype == object:
        if any(item is None for item in arr.flat):
            raise TypeError(f"{name} must not contain None values.")
        if any(isinstance(item, (complex, np.complexfloating)) for item in arr.flat):
            raise TypeError(f"{name} must be real-valued, not complex.")
        try:
            arr = np.asarray(arr, dtype=float)
        except (TypeError, ValueError) as exc:
            raise TypeError(f"{name} must be a real number, sequence, array, or Quantity.") from exc
    if np.iscomplexobj(arr):
        raise TypeError(f"{name} must be real-valued, not complex.")
    return np.asarray(arr, dtype=float)


class __ITU525__:
    """Class to model the ITU-R P.525 recommendation.

    Calculation of free-space attenuation.

    Available versions:

       * P.525-5 (2024-11) (Current version)
       * P.525-4 (2019-08) (Superseded)
       * P.525-3 (2016-11) (Superseded)
       * P.525-2 (1994-08) (Superseded)
       * P.525-1 (1982-07) (Superseded)
       * P.525-0 (1978-07) (Superseded)
    """

    def __init__(self, version=5):
        if version == 5:
            self.instance = _ITU525_5()
        elif version == 4:
            self.instance = _ITU525_4()
        elif version == 3:
            self.instance = _ITU525_3()
        elif version == 2:
            self.instance = _ITU525_2()
        elif version == 1:
            self.instance = _ITU525_1()
        elif version == 0:
            self.instance = _ITU525_0()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.525 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def free_space_basic_transmission_loss(self, f, d):
        return self.instance.free_space_basic_transmission_loss(f, d)

    def free_space_radar_loss(self, f, d, sigma):
        return self.instance.free_space_radar_loss(f, d, sigma)

    def free_space_field_strength(self, eirp, d):
        return self.instance.free_space_field_strength(eirp, d)

    def free_space_power_flux_density(self, eirp, d):
        return self.instance.free_space_power_flux_density(eirp, d)

    def free_space_received_power(self, eirp, f, d):
        return self.instance.free_space_received_power(eirp, f, d)


class _ITU525_5:
    """Implementation of Recommendation ITU-R P.525-5 (2024-11)."""

    def __init__(self):
        self.__version__ = 5
        self.year = 2024
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.525-5-202411-I/en"

    @staticmethod
    def free_space_basic_transmission_loss(f, d):
        """Annex §2.3 free-space basic transmission loss L_bf (dB) (Eq. 5).

        Parameters ``f`` in GHz and ``d`` in km.
        """
        f = _as_real_float_array(f, "Frequency 'f'")
        d = _as_real_float_array(d, "Distance 'd'")
        if np.any(f <= 0.0):
            raise ValueError("Frequency 'f' must be strictly positive.")
        if np.any(d <= 0.0):
            raise ValueError("Distance 'd' must be strictly positive.")
        return 20.0 * (np.log10(f) + np.log10(d) + _LOG10_FSPL_FACTOR)

    @staticmethod
    def free_space_radar_loss(f, d, sigma):
        """Annex §3 radar free-space basic transmission loss L_br (dB) (Eq. 7).

        Parameters ``f`` in GHz, ``d`` in km, ``sigma`` in m^2.
        """
        f = _as_real_float_array(f, "Frequency 'f'")
        d = _as_real_float_array(d, "Distance 'd'")
        sigma = _as_real_float_array(sigma, "Radar cross-section 'sigma'")
        if np.any(f <= 0.0):
            raise ValueError("Frequency 'f' must be strictly positive.")
        if np.any(d <= 0.0):
            raise ValueError("Distance 'd' must be strictly positive.")
        if np.any(sigma <= 0.0):
            raise ValueError("Radar cross-section 'sigma' must be strictly positive.")
        return 30.0 * _LOG10_4PI + 40.0 * (np.log10(d) + 3.0) + 20.0 * (np.log10(f) + 9.0 - _LOG10_C) - 10.0 * np.log10(sigma)

    @staticmethod
    def free_space_field_strength(eirp, d):
        """Annex §2.1 r.m.s. electric field strength e (V/m) (Eq. 1).

        Parameters ``eirp`` in W and ``d`` in km.
        """
        eirp = _as_real_float_array(eirp, "Transmitted e.i.r.p.")
        d = _as_real_float_array(d, "Distance 'd'")
        if np.any(eirp < 0.0):
            raise ValueError("Transmitted e.i.r.p. must be non-negative.")
        if np.any(d <= 0.0):
            raise ValueError("Distance 'd' must be strictly positive.")
        return (_SQRT_30_PER_KM * np.sqrt(eirp)) / d

    @staticmethod
    def free_space_power_flux_density(eirp, d):
        """Annex §2.2 power flux-density s (W/m^2) (Eq. 3).

        Parameters ``eirp`` in W and ``d`` in km.
        """
        eirp = _as_real_float_array(eirp, "Transmitted e.i.r.p.")
        d = _as_real_float_array(d, "Distance 'd'")
        if np.any(eirp < 0.0):
            raise ValueError("Transmitted e.i.r.p. must be non-negative.")
        if np.any(d <= 0.0):
            raise ValueError("Distance 'd' must be strictly positive.")
        m_p, e_p = np.frexp(eirp)
        m_d, e_d = np.frexp(d)
        return np.ldexp((m_p * _PFD_FACTOR) / (m_d * m_d), e_p - 2 * e_d)

    @staticmethod
    def free_space_received_power(eirp, f, d):
        """Annex §2.3 isotropic received power p_r (W) (Eq. 4).

        Parameters ``eirp`` in W, ``f`` in GHz, ``d`` in km.
        """
        eirp = _as_real_float_array(eirp, "Transmitted e.i.r.p.")
        f = _as_real_float_array(f, "Frequency 'f'")
        d = _as_real_float_array(d, "Distance 'd'")
        if np.any(eirp < 0.0):
            raise ValueError("Transmitted e.i.r.p. must be non-negative.")
        if np.any(f <= 0.0):
            raise ValueError("Frequency 'f' must be strictly positive.")
        if np.any(d <= 0.0):
            raise ValueError("Distance 'd' must be strictly positive.")
        m_p, e_p = np.frexp(eirp)
        m_f, e_f = np.frexp(f)
        m_d, e_d = np.frexp(d)
        denom = m_f * m_d
        return np.ldexp((m_p * _PR_FACTOR) / (denom * denom), e_p - 2 * (e_f + e_d))


class _ITU525_4(_ITU525_5):
    """Implementation of Recommendation ITU-R P.525-4 (2019-08).

    Mathematically identical to P.525-5; differs only in editorial section
    ordering (§2.2 point-to-point Eqs. 3–4, §2.3 plane-wave Eq. 5, §3 radar
    Eq. 6, and §4 conversion Eqs. 7–10). Uses the exact primary wavelength
    form Eq. (3) (whose practical frequency-form Eq. 4 prints constant 32.4).
    """

    def __init__(self):
        self.__version__ = 4
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.525-4-201908-S/en"


class _ITU525_3(_ITU525_4):
    """Implementation of Recommendation ITU-R P.525-3 (2016-11).

    Mathematically identical to P.525-4 (editorial differences only: omits the
    §1 vacuum definition/footnote, uses symbols ``A_0``/``A_0r``, and cites
    ITU-R P.341 Annex 2 in §2.1 Note 2). Uses the exact primary wavelength
    form Eq. (3) (whose practical frequency-form Eq. 4 prints constant 32.4).
    """

    def __init__(self):
        self.__version__ = 3
        self.year = 2016
        self.month = 11
        self.link = "https://www.itu.int/rec/R-REC-P.525-3-201611-S/en"


class _ITU525_2(_ITU525_3):
    """Implementation of Recommendation ITU-R P.525-2 (1994-08).

    Mathematically identical to P.525-3 (editorial differences only: omits
    Scope/Keywords, uses shorter Note 2 citing ITU-R PN.368, removed earlier
    nomograms, and added §4 conversion Eqs. 7–10). Uses the exact primary
    wavelength form Eq. (3) (whose practical frequency-form Eq. 4 prints
    constant 32.4).
    """

    def __init__(self):
        self.__version__ = 2
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.525-2-199408-S/en"


class _ITU525_1(_ITU525_2):
    """Implementation of CCIR Recommendation 525-1 (1982-07).

    Published in CCIR XVth Plenary Assembly (Geneva, 1982), Volume V, pp. 3–8
    (reprinted unchanged in 1986 and 1990). Introduces §3 radar free-space
    basic transmission loss ``L_br`` (Eq. 6, practical constant 103.4) and
    includes Figs. 1–3 nomograms instead of §4 conversion formulae. Primary
    equations Eqs. (1), (3), (5), and (6) are mathematically identical to
    P.525-2 through P.525-5; uses the exact primary wavelength form Eq. (3)
    (whose practical frequency-form Eq. 4 prints rounded constant 32.5).
    """

    def __init__(self):
        self.__version__ = 1
        self.year = 1982
        self.month = 7
        self.link = "https://search.itu.int/history/HistoryDigitalCollectionDocLibrary/4.281.43.en.1006.pdf"


class _ITU525_0(_ITU525_1):
    """Implementation of CCIR Recommendation 525 (1978-07).

    Published in CCIR XIVth Plenary Assembly (Kyoto, 1978), Volume V, pp. 4–8.
    Defines free-space electric field strength (Eq. 1), point-to-point basic
    transmission loss ``L_b`` (exact primary wavelength form Eq. 3; practical
    frequency-form Eq. 4 prints constant 32.45), and plane-wave relations
    (Eq. 5) alongside Boithias nomograms (Figs. 1–3). Does not include §3
    radar free-space basic transmission loss (introduced in P.525-1) or §4
    conversion formulae (introduced in P.525-2).
    """

    def __init__(self):
        self.__version__ = 0
        self.year = 1978
        self.month = 7
        self.link = "https://search.itu.int/history/HistoryDigitalCollectionDocLibrary/4.280.43.en.1005.pdf"

    @staticmethod
    def free_space_radar_loss(f, d, sigma):
        raise NotImplementedError("Radar free-space basic transmission loss is only available in ITU-R P.525-1 and later.")


__model = __ITU525__()


def change_version(new_version: int) -> None:
    """Change the version of the ITU-R P.525 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 5: Activates Recommendation ITU-R P.525-5 (2024-11) (Current version)
          * 4: Activates Recommendation ITU-R P.525-4 (2019-08) (Superseded)
          * 3: Activates Recommendation ITU-R P.525-3 (2016-11) (Superseded)
          * 2: Activates Recommendation ITU-R P.525-2 (1994-08) (Superseded)
          * 1: Activates Recommendation ITU-R P.525-1 (1982-07) (Superseded)
          * 0: Activates Recommendation ITU-R P.525-0 (1978-07) (Superseded)
    """
    global __model
    __model = __ITU525__(new_version)


def get_version() -> int:
    """Obtain the version of the ITU-R P.525 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.525 recommendation being used.
    """
    return __model.__version__


def free_space_basic_transmission_loss(f: NumberLike, d: NumberLike) -> u.Quantity:
    """Compute free-space basic transmission loss ``L_bf`` (ITU-R P.525).

    Implements ``L_bf = 20 * log10(4 * pi * d / lambda)`` (Equation (5) in
    ITU-R P.525-5 §2.3; Equation (3) in ITU-R P.525-0 to P.525-4 §2.2).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    d : number, sequence, numpy.ndarray, or Quantity
        Path distance (km).

    Returns
    -------
    L_bf : Quantity
        Free-space basic transmission loss (dB).

    References
    ----------
    [1] Calculation of free-space attenuation:
    https://www.itu.int/rec/R-REC-P.525/en
    """
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(d)

    f = prepare_quantity(f, u.GHz, "Frequency")
    d = prepare_quantity(d, u.km, "Distance")
    val = __model.free_space_basic_transmission_loss(f, d)
    return prepare_output_array(val, type_output) * u.dB


def free_space_radar_loss(f: NumberLike, d: NumberLike, sigma: NumberLike) -> u.Quantity:
    """Compute radar free-space basic transmission loss ``L_br`` (ITU-R P.525 §3).

    Implements the monostatic radar equation (common transmit/receive antenna)
    with target radar cross-section ``sigma`` (Equation (7) in ITU-R P.525-5;
    Equation (6) in ITU-R P.525-1 to P.525-4). Not defined in ITU-R P.525-0
    (raises ``NotImplementedError``).

    Parameters
    ----------
    f : number, sequence, numpy.ndarray, or Quantity
        Radar frequency (GHz).
    d : number, sequence, numpy.ndarray, or Quantity
        Distance from the radar to the target (km).
    sigma : number, sequence, numpy.ndarray, or Quantity
        Radar target cross-section (m^2).

    Returns
    -------
    L_br : Quantity
        Radar free-space basic transmission loss (dB).

    References
    ----------
    [1] Calculation of free-space attenuation:
    https://www.itu.int/rec/R-REC-P.525/en
    """
    type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(d)
    if type_output in (float, int):
        type_output = get_input_type(sigma)

    f = prepare_quantity(f, u.GHz, "Frequency")
    d = prepare_quantity(d, u.km, "Distance")
    sigma = prepare_quantity(sigma, u.m**2, "Radar cross-section")
    val = __model.free_space_radar_loss(f, d, sigma)
    return prepare_output_array(val, type_output) * u.dB


def free_space_field_strength(eirp: NumberLike, d: NumberLike) -> u.Quantity:
    """Compute r.m.s. electric field strength in free space (ITU-R P.525 §2.1).

    Implements Equation (1) of Recommendation ITU-R P.525:
    ``e = sqrt(30 * p) / d``.

    Parameters
    ----------
    eirp : number, sequence, numpy.ndarray, or Quantity
        Equivalent isotropically radiated power (W).
    d : number, sequence, numpy.ndarray, or Quantity
        Distance from the transmitter (km).

    Returns
    -------
    e : Quantity
        R.m.s. electric field strength (V/m).

    References
    ----------
    [1] Calculation of free-space attenuation:
    https://www.itu.int/rec/R-REC-P.525/en
    """
    type_output = get_input_type(eirp)
    if type_output in (float, int):
        type_output = get_input_type(d)

    eirp = prepare_quantity(eirp, u.W, "e.i.r.p.")
    d = prepare_quantity(d, u.km, "Distance")
    val = __model.free_space_field_strength(eirp, d)
    return prepare_output_array(val, type_output) * u.V / u.m


def free_space_power_flux_density(eirp: NumberLike, d: NumberLike) -> u.Quantity:
    """Compute free-space power flux-density ``s`` (ITU-R P.525).

    Implements ``s = p / (4 * pi * d^2) = e^2 / (120 * pi)`` (Equation (3) in
    ITU-R P.525-5 §2.2; Equation (5) in ITU-R P.525-0 to P.525-4 §2.3).

    Parameters
    ----------
    eirp : number, sequence, numpy.ndarray, or Quantity
        Equivalent isotropically radiated power (W).
    d : number, sequence, numpy.ndarray, or Quantity
        Distance from the transmitter (km).

    Returns
    -------
    s : Quantity
        Power flux-density (W/m^2).

    References
    ----------
    [1] Calculation of free-space attenuation:
    https://www.itu.int/rec/R-REC-P.525/en
    """
    type_output = get_input_type(eirp)
    if type_output in (float, int):
        type_output = get_input_type(d)

    eirp = prepare_quantity(eirp, u.W, "e.i.r.p.")
    d = prepare_quantity(d, u.km, "Distance")
    val = __model.free_space_power_flux_density(eirp, d)
    return prepare_output_array(val, type_output) * u.W / u.m**2


def free_space_received_power(eirp: NumberLike, f: NumberLike, d: NumberLike) -> u.Quantity:
    """Compute power received by an isotropic antenna in free space (ITU-R P.525).

    Implements ``p_r = (p / (4 * pi * d^2)) * (lambda^2 / (4 * pi))``
    (Equation (4) in ITU-R P.525-5 §2.3; Equation (5) in ITU-R P.525-0 to P.525-4 §2.3).

    Parameters
    ----------
    eirp : number, sequence, numpy.ndarray, or Quantity
        Equivalent isotropically radiated power (W).
    f : number, sequence, numpy.ndarray, or Quantity
        Frequency (GHz).
    d : number, sequence, numpy.ndarray, or Quantity
        Path distance (km).

    Returns
    -------
    p_r : Quantity
        Power at the output of a receiving isotropic antenna (W).

    References
    ----------
    [1] Calculation of free-space attenuation:
    https://www.itu.int/rec/R-REC-P.525/en
    """
    type_output = get_input_type(eirp)
    if type_output in (float, int):
        type_output = get_input_type(f)
    if type_output in (float, int):
        type_output = get_input_type(d)

    eirp = prepare_quantity(eirp, u.W, "e.i.r.p.")
    f = prepare_quantity(f, u.GHz, "Frequency")
    d = prepare_quantity(d, u.km, "Distance")
    val = __model.free_space_received_power(eirp, f, d)
    return prepare_output_array(val, type_output) * u.W
