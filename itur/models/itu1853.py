# -*- coding: utf-8 -*-
from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import numpy as np
import scipy.stats as stats
from scipy.signal import lfilter

from itur.models.itu618 import rain_attenuation, scintillation_attenuation_sigma
from itur.models.itu676 import gamma0_exact, slant_inclined_path_equivalent_height
from itur.models.itu840 import (
    cloud_attenuation,
    lognormal_approximation_coefficient,
)
from itur.models.itu835 import standard_pressure, standard_water_vapour_density
from itur.models.itu836 import total_water_vapour_content
from itur.models.itu837 import rainfall_probability
from itur.models.itu676 import zenit_water_vapour_attenuation
from itur.models.itu1510 import surface_mean_temperature
from itur.models.itu1511 import topographic_altitude
from itur.utils import prepare_quantity

from astropy import units as u


def _prepare_sample_count(value, name_val, units=None):
    """Coerce a sample count or sampling interval to a Python ``int``.

    ``Ns`` and ``Ts`` end up as array sizes and slice steps, so they have to be
    integral. Every other argument in this module accepts plain numbers and
    astropy Quantities alike, and a Quantity always stores its value as a
    float, so ``Ts=1 * u.s`` would otherwise reach numpy as ``1.0`` and fail
    with an opaque ``TypeError: slice indices must be integers``.
    """
    if units is not None:
        value = prepare_quantity(value, units, name_val)
    value = getattr(value, 'value', value)

    if np.ndim(value) != 0:
        raise ValueError('{} must be a scalar, got shape {}'.format(
            name_val, np.shape(value)))
    if value <= 0 or value != int(value):
        raise ValueError('{} must be a positive whole number, got {}'.format(
            name_val, value))
    return int(value)


class __ITU1853:
    """Tropospheric attenuation time series synthesis.

    Available versions include:

       * P.1853-0 (10/09) (Superseded)
       * P.1853-1 (02/12) (Superseded)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.1853 recommendation.

    def __init__(self, version=1):
        if version == 1:
            self.instance = _ITU1853_1()
        elif version == 0:
            self.instance = _ITU1853_0()
        else:
            raise ValueError(
                f"Version {version} is not implemented for the "
                f"ITU-R P.1853 model."
            )

    @staticmethod
    def set_seed(seed):
        np.random.seed(seed)

    @property
    def __version__(self):
        return self.instance.__version__

    def rain_attenuation_synthesis(
        self, lat, lon, f, el, hs, Ns, Ts=1, tau=45, n=None
    ):
        return self.instance.rain_attenuation_synthesis(
            lat, lon, f, el, hs, Ns, Ts=Ts, tau=tau, n=n
        )

    def total_attenuation_synthesis(
        self,
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=1,
        tau=45,
        hs=None,
        eta=0.65,
        rho=None,
        H=None,
        P=None,
        hL=1000,
        return_contributions=False,
    ):
        return self.instance.total_attenuation_synthesis(
            lat,
            lon,
            f,
            el,
            p,
            D,
            Ns,
            Ts=Ts,
            tau=tau,
            hs=hs,
            eta=eta,
            rho=rho,
            H=H,
            P=P,
            hL=hL,
            return_contributions=return_contributions,
        )

    def scintillation_attenuation_synthesis(self, Ns, f_c=0.1, Ts=1):
        return self.instance.scintillation_attenuation_synthesis(
            Ns, f_c=f_c, Ts=Ts
        )

    def cloud_liquid_water_synthesis(self, lat, lon, Ns, Ts=1, n=None):
        return self.instance.cloud_liquid_water_synthesis(
            lat, lon, Ns, Ts=Ts, n=n
        )

    def integrated_water_vapour_synthesis(self, lat, lon, Ns, Ts=1, n=None):
        return self.instance.integrated_water_vapour_synthesis(
            lat, lon, Ns, Ts=Ts, n=n
        )


class _ITU1853_1:
    def __init__(self):
        self.__version__ = 1
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.1853-1-201202-S/en"

    @staticmethod
    def rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, tau=45, Ts=1, n=None):
        """
        For Earth-space paths, the time series synthesis method is valid for
        frequencies between 4 GHz and 55 GHz and elevation angles between
        5 deg and 90 deg.
        """

        # Step A1: Determine Prain (% of time), the probability of rain on the
        # path. Prain can be well approximated as P0(lat, lon)
        P_rain = rainfall_probability(lat, lon).to(u.dimensionless_unscaled).value
        if P_rain <= 0:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step A2: Construct the set of pairs [Pi, Ai] where Pi (% of time) is
        # the probability the attenuation Ai (dB) is exceeded where Pi < P_rain
        # (capped at 5%, the valid upper bound of ITU-R P.618).
        p_i = np.array([0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5])
        Pi = p_i[p_i < P_rain * 100]
        if len(Pi) < 2:
            p_low = np.array([0.001, 0.002, 0.003, 0.005, 0.01])
            Pi = p_low[p_low < P_rain * 100]
        Ai = np.zeros(len(Pi), dtype=float)

        for i, p in enumerate(Pi):
            Ai[i] = rain_attenuation(lat, lon, f, el, hs, p, tau=tau).value

        valid = Ai > 0
        Pi = Pi[valid]
        Ai = Ai[valid]
        if len(Pi) < 2:
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step A3: Transform the set of pairs [Pi, Ai] to [Q^{-1}(Pi/100),
        # ln(Ai)]. Q^{-1}(p) = -Phi^{-1}(p) = -stats.norm.ppf(p)
        Q = -stats.norm.ppf((Pi / 100))
        lnA = np.log(Ai)

        # Step A4: Determine the variables sigma_lna, m_lna by performing a
        # least-squares fit to lnAi = sigma_lna Q^{-1}(Pi/100) + m_lna
        m, sigma = np.linalg.lstsq(np.vstack([np.ones(len(Q)), Q]).T, lnA, rcond=None)[
            0
        ]

        # Step B: Set the low-pass filter parameter
        beta = 2e-4
        # Step C: compute the attenuation offset
        A_offset = np.exp(m + sigma * (-stats.norm.ppf(P_rain)))
        # Step D: Time series synthesis
        # D1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(200000 / Ts))
            n = np.random.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # D2, D3 : Filter the noise time series with a recursive low-pass
        # filter
        rho = np.exp(-beta * Ts)
        X = lfilter([np.sqrt(1 - rho**2)], [1, -rho], n, 0)
        # D4: Compute Y_rain
        Y_rain = np.exp(m + sigma * X)
        # D5: Compute Arain
        A_rain = np.maximum(Y_rain - A_offset, 0)

        # D6: Discard the first 200 000 s of samples from the synthesized series
        if discard_samples:
            A_rain = A_rain[n_disc:]

        return A_rain.flatten()

    @staticmethod
    def scintillation_attenuation_synthesis(Ns, f_c=0.1, Ts=1):
        """
        Synthesize a zero-mean, unit-variance normalized scintillation time
        series per Recommendation ITU-R P.1853-1 Section 2.2.
        """
        if not np.isfinite(f_c) or f_c <= 0:
            raise ValueError(
                f"Cut-off frequency must be finite and positive, got {f_c}"
            )
        n_discard = 200000
        n_total = int(Ns) + n_discard
        noise = np.random.normal(0, 1, n_total)
        freqs = np.fft.rfftfreq(n_total, d=Ts)

        # ITU-R P.1853-1 §2.2: flat PSD for 0 < f <= f_c, rolling off as
        # f^(-8/3) for f > f_c -> amplitude response |H(f)| ~ (f / f_c)^(-4/3)
        H_f = np.ones_like(freqs)
        H_f[0] = 0.0
        above = freqs > f_c
        H_f[above] = (freqs[above] / f_c) ** (-4.0 / 3.0)

        # Normalize filter energy via Parseval's theorem so output has unit
        # variance (zero mean, std = 1)
        weights = np.full(len(H_f), 2.0)
        weights[0] = 1.0
        if n_total % 2 == 0:
            weights[-1] = 1.0
        rms_gain = np.sqrt(np.sum(weights * H_f**2) / n_total)
        H_f = H_f / rms_gain

        sci = np.fft.irfft(np.fft.rfft(noise) * H_f, n=n_total)
        return sci[n_discard:].flatten()

    @staticmethod
    def cloud_liquid_water_synthesis(lat, lon, Ns, Ts=1, n=None):
        """ """

        # Step A: Estimation of m, sigma and Pcwl
        m, sigma, Pcwl = lognormal_approximation_coefficient(lat, lon)
        m = m.value
        sigma = sigma.value
        Pcwl = Pcwl.value / 100

        if Pcwl <= 0 or np.isnan(m) or np.isnan(sigma):
            return np.zeros(Ns if n is None else len(n), dtype=float)

        # Step B: Low pass filter parameters
        beta_1 = 7.17e-4
        beta_2 = 2.01e-5
        gamma_1 = 0.349
        gamma_2 = 0.830

        # Step C: Truncation threshold
        alpha = stats.norm.ppf(1 - Pcwl)

        # Step D: Time series synthesis
        # Step D1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(500000 / Ts))
            n = np.random.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # Step D3: Filter the noise time series, with two recursive low-pass
        # filters
        rho_1 = np.exp(-beta_1 * Ts)
        X_1 = lfilter([np.sqrt(1 - rho_1**2)], [1, -rho_1], n, 0)
        rho_2 = np.exp(-beta_2 * Ts)
        X_2 = lfilter([np.sqrt(1 - rho_2**2)], [1, -rho_2], n, 0)
        # Step D4: Compute Gc(kTs),
        G_c = gamma_1 * X_1 + gamma_2 * X_2
        # Step D5: Compute L(kTs) (kg/m^2) using tail-safe isf(Q(Gc)/Pcwl)
        above = G_c > alpha
        tail_prob = np.where(above, stats.norm.sf(G_c) / Pcwl, 0.5)
        L = np.where(above, np.exp(m + sigma * stats.norm.isf(tail_prob)), 0.0)

        # D6: Discard the first 500 000 s of samples from the synthesized series
        if discard_samples:
            L = L[n_disc:]

        return L.flatten()

    @staticmethod
    def integrated_water_vapour_coefficients(lat, lon, hs=None):
        # A Estimation of κ and λ
        ps = np.array([0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50])
        Vi = np.array(
            [total_water_vapour_content(lat, lon, p_i, alt=hs).value for p_i in ps]
        )

        ln_lnPi = np.log(-np.log(ps / 100))
        ln_Vi = np.log(Vi)

        a, b = np.linalg.lstsq(
            np.vstack([ln_Vi, np.ones(len(ln_Vi))]).T, ln_lnPi, rcond=None
        )[0]
        kappa = a
        lambd = np.exp(-b / a)
        return kappa, lambd

    def integrated_water_vapour_synthesis(
        self, lat, lon, Ns, Ts=1, n=None, hs=None, coeffs=None
    ):
        # A Estimation of κ and λ
        if coeffs is None:
            kappa, lambd = self.integrated_water_vapour_coefficients(lat, lon, hs=hs)
        else:
            kappa, lambd = coeffs

        # B Low-pass filter parameter
        beta_V = 3.24e-6

        # Step C: Time series synthesis
        # Step C1: Synthesize a white Gaussian noise time series
        if n is None:
            n_disc = int(np.ceil(5000000 / Ts))
            n = np.random.normal(0, 1, int(Ns) + n_disc)
            discard_samples = True
        else:
            discard_samples = False

        # Step C3: Filter the noise time series with a recursive low-pass filter
        rho = np.exp(-beta_V * Ts)
        G_v = lfilter([np.sqrt(1 - rho**2)], [1, -rho], n, 0)
        # Step C4: Compute V(kTs) = lambda * (-ln(Q(G_v)))^(1 / kappa)
        V = lambd * (-stats.norm.logsf(G_v)) ** (1.0 / kappa)
        # Step C5: Discard the first 5 000 000 s of samples from the series
        if discard_samples:
            V = V[n_disc:]

        return V.flatten()

    def total_attenuation_synthesis(
        self,
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=1,
        hs=None,
        tau=45,
        eta=0.65,
        rho=None,
        H=None,
        P=None,
        hL=1000,
        return_contributions=False,
    ):
        t_disc = int(5e6)
        # Step A Correlation coefficients:
        C_RC = 1
        C_CV = 0.8

        # Step B Scintillation polynomials
        def a_Fade(p):
            return (
                -0.061 * np.log10(p) ** 3
                + 0.072 * np.log10(p) ** 2
                - 1.71 * np.log10(p)
                + 3
            )

        def a_Enhanc(p):
            return (
                -0.0597 * np.log10(p) ** 3
                - 0.0835 * np.log10(p) ** 2
                - 1.258 * np.log10(p)
                + 2.672
            )

        # Step C1-C5:
        n_total = int(Ns * Ts + t_disc)
        n_R = np.random.normal(0, 1, n_total)
        n_V0 = np.random.normal(0, 1, n_total)
        if C_RC == 1:
            n_L = n_R
        else:
            n_L0 = np.random.normal(0, 1, n_total)
            n_L = C_RC * n_R + np.sqrt(1 - C_RC**2) * n_L0
        n_V = C_CV * n_L + np.sqrt(1 - C_CV**2) * n_V0

        # Step C6: Compute the rain attenuation time series
        if hs is None:
            hs = topographic_altitude(lat, lon).to(u.km).value
        Ar = self.rain_attenuation_synthesis(
            lat, lon, f, el, hs, Ns, Ts=1, tau=tau, n=n_R
        )
        Ar = Ar[t_disc:]

        # Step C7: Compute the cloud integrated liquid water content time
        # series and convert to slant-path cloud attenuation
        L = self.cloud_liquid_water_synthesis(lat, lon, Ns, Ts=1, n=n_L)
        L = L[t_disc:]
        Ac = np.ravel(cloud_attenuation(lat, lon, el, f, p, Lred=L).value)

        # Step C9: Identify time stamps where A_R > 0 and L > 1
        idx = np.where(np.logical_and(Ar > 0, L > 1))[0]
        idx_no = np.where(np.logical_not(np.logical_and(Ar > 0, L > 1)))[0]

        # Step C10: Discard the previous values of Ac and re-compute them by
        # linear interpolation vs. time starting from the non-discarded cloud
        # attenuations values
        if len(idx) > 0 and len(idx_no) > 0:
            Ac[idx] = np.interp(idx, idx_no, Ac[idx_no])

        # Step C11: Compute the integrated water vapour content time series
        kappa, lambd = self.integrated_water_vapour_coefficients(lat, lon, hs=hs)
        V = self.integrated_water_vapour_synthesis(
            lat, lon, Ns, Ts=1, n=n_V, hs=hs, coeffs=(kappa, lambd)
        )
        V = V[t_disc:]

        # Step C13: Compute the mean annual temperature Tm for the location of
        # interest using experimental values if available.
        Tm = surface_mean_temperature(lat, lon).value

        if P is None:
            P = standard_pressure(hs).value

        if rho is None:
            rho = standard_water_vapour_density(hs).value

        e = Tm * rho / 216.7
        Pd = P - e

        # Step C12: Convert the integrated water vapour content time series
        # V into slant-path water vapour attenuation time series AV(kTs)
        sin_el = np.sin(np.deg2rad(el))
        Av = (
            zenit_water_vapour_attenuation(
                lat, lon, p, f, V_t=V, h=hs, P=Pd, rho=rho, T=Tm
            ).value
            / sin_el
        )

        # Step C14: Convert the mean annual temperature Tm into mean annual
        # oxygen attenuation AO following the method recommended in
        # Recommendation ITU-R P.676.
        go = gamma0_exact(f, Pd, rho, Tm).value
        ho, _ = slant_inclined_path_equivalent_height(f, Pd, rho, Tm).value
        Ao = (ho * go / sin_el) * np.ones_like(Ar, dtype=float)

        # Step C15: Synthesize unit variance scintillation time series
        sci_0 = self.scintillation_attenuation_synthesis(Ns * Ts, Ts=1)

        # Step C16: Compute the correction coefficient time series Cx(kTs) in
        # order to distinguish between scintillation fades and enhancements:
        Q_sci = 100 * stats.norm.sf(sci_0)
        Q_pos = np.where(sci_0 > 0, np.maximum(Q_sci, 1e-12), 1.0)
        C_x = np.where(sci_0 > 0, a_Fade(Q_pos) / a_Enhanc(Q_pos), 1.0)

        # Step C17: Transform the integrated water vapour content time series
        # V(kTs) into the Gamma distributed time series Z(kTs) (alpha=10, beta=0.1)
        Z = stats.gamma.isf(
            np.exp(-((V / lambd) ** kappa)), 10, scale=0.1
        )

        # Step C18: Compute the scintillation standard deviation σ following
        # the method recommended in Recommendation ITU-R P.618 (T in °C).
        sigma = scintillation_attenuation_sigma(
            lat, lon, f, el, p, D, eta, Tm - 273.15, H, P, hL
        ).value

        # Step C19: Compute the scintillation time series sci:
        As = np.where(
            Ar > 1, sigma * sci_0 * C_x * Z * Ar ** (5 / 12), sigma * sci_0 * C_x * Z
        )

        # Step C20: Compute total tropospheric attenuation time series A(kTs)
        # as follows:
        A = Ar + Ac + Av + Ao + As

        if return_contributions:
            return (Ao + Av)[::Ts], Ac[::Ts], Ar[::Ts], As[::Ts], A[::Ts]
        else:
            return A[::Ts]


class _ITU1853_0:
    def __init__(self):
        self.__version__ = 0
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.1853-0-200910-S/en"

    @staticmethod
    def rain_attenuation_synthesis(*args, **kwargs):
        return _ITU1853_1.rain_attenuation_synthesis(*args, **kwargs)

    @staticmethod
    def scintillation_attenuation_synthesis(*args, **kwargs):
        return _ITU1853_1.scintillation_attenuation_synthesis(*args, **kwargs)

    @staticmethod
    def cloud_liquid_water_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to "
            "compute time series for the cloud liquid water content."
        )

    @staticmethod
    def integrated_water_vapour_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to "
            "compute time series for the water vapour content."
        )

    @staticmethod
    def total_attenuation_synthesis(*args, **kwargs):
        raise NotImplementedError(
            "Recommendation ITU-R P.1853-0 does not specify a method to "
            "compute time series for the total atmospheric attenuation."
        )


__model = __ITU1853()


def change_version(new_version):
    """
    Change the version of the ITU-R P.1853 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 1: Activates Recommendation ITU-R P.1853-1 (02/12) (Superseded)
          * 0: Activates Recommendation ITU-R P.1853-0 (10/09) (Superseded)
    """
    global __model  # noqa: F824
    __model = __ITU1853(new_version)


def get_version():
    """
    Obtain the version of the ITU-R P.1853 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    global __model  # noqa: F824
    return __model.__version__


def set_seed(seed):
    """
    Set the seed used to generate random numbers.

    Parameters
    ----------
    seed : int
        Seed used to generate random numbers.
    """
    __model.set_seed(seed)


def rain_attenuation_synthesis(lat, lon, f, el, hs, Ns, Ts=1, tau=45, n=None):
    """
    A method to generate a synthetic time series of rain attenuation values.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    el : sequence or number
        Elevation angle (degrees).
    hs : number, sequence, numpy.ndarray, or None
        Height above mean sea level of the earth station (km). If None, an
        estimate is obtained from the maps of topographic altitude
        given in Recommendation ITU-R P.1511.
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    tau : number, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    rain_att : Quantity
        Synthesized rain attenuation time series (dB).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    global __model  # noqa: F824

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.rain_attenuation_synthesis(
        lat, lon, f, el, hs, Ns, Ts=Ts, tau=tau, n=n
    )
    return val * u.dB


def scintillation_attenuation_synthesis(Ns, f_c=0.1, Ts=1):
    """
    A method to generate a synthetic zero-mean, unit-variance normalized
    scintillation time series.

    Parameters
    ----------
    Ns : int
        Number of samples. Must be a whole number.
    f_c : float or Quantity, optional
        Cut-off frequency for the low-pass filter (Hz). Default is 0.1 Hz.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.

    Returns
    -------
    sci_att : Quantity
        Synthesized zero-mean, unit-variance normalized scintillation time
        series (dimensionless).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    global __model  # noqa: F824

    f_c = prepare_quantity(f_c, u.Hz, "Cut-off frequency")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.scintillation_attenuation_synthesis(Ns, f_c, Ts)
    return val * u.dimensionless_unscaled


def integrated_water_vapour_synthesis(lat, lon, Ns, Ts=1, n=None):
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics and the distribution of water
    vapour content.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    V : Quantity
        Synthesized water vapour content time series (kg/m^2).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    global __model  # noqa: F824

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.integrated_water_vapour_synthesis(lat, lon, Ns, Ts, n)
    return val * u.kg / u.m**2


def cloud_liquid_water_synthesis(lat, lon, Ns, Ts=1, n=None):
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics, rate of change and duration
    statistics of cloud liquid content events.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    n : list or numpy.ndarray, optional
        Additive white Gaussian noise sequence used as input for the
        time series synthesis. If None, a sequence is generated internally.

    Returns
    -------
    L : Quantity
        Synthesized cloud liquid water time series (kg/m^2).

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    global __model  # noqa: F824

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)
    val = __model.cloud_liquid_water_synthesis(lat, lon, Ns, Ts, n)
    return val * u.kg / u.m**2


def total_attenuation_synthesis(
    lat,
    lon,
    f,
    el,
    p,
    D,
    Ns,
    Ts=1,
    hs=None,
    tau=45,
    eta=0.65,
    rho=None,
    H=None,
    P=None,
    hL=1000,
    return_contributions=False,
):
    """The time series synthesis method generates a time series that
    reproduces the spectral characteristics, rate of change and duration
    statistics of the total atmospheric attenuation events.

    The time series is obtained considering the contributions of gaseous,
    cloud, rain, and scintillation attenuation.

    Parameters
    ----------
    lat : number
        Latitude of the receiver point (deg).
    lon : number
        Longitude of the receiver point (deg).
    f : number or Quantity
        Frequency (GHz).
    el : number or Quantity
        Elevation angle (degrees).
    p : number or Quantity
        Percentage of time the rain attenuation value is exceeded (%).
    D : number or Quantity
        Physical diameter of the earth-station antenna (m).
    Ns : int
        Number of samples. Must be a whole number.
    Ts : int or Quantity, optional
        Time step between consecutive samples (seconds). Must be a
        whole number of seconds. Default is 1 s.
    hs : number or Quantity, optional
        Height above mean sea level of the earth station (km). If local data
        for the earth station height above mean sea level are not available,
        an estimate is obtained from the maps of topographic altitude given
        in Recommendation ITU-R P.1511.
    tau : number or Quantity, optional
        Polarization tilt angle relative to the horizontal (degrees)
        (tau = 45 deg for circular polarization). Default value is 45.
    eta : number, optional
        Antenna efficiency. Default value is 0.65.
    rho : number or Quantity, optional
        Water vapour density (g/m^3). If not provided, an estimate is obtained
        from the reference standard atmosphere in Recommendation ITU-R P.835.
    H : number or Quantity, optional
        Average surface relative humidity (%) at the site. If None, uses
        Recommendation ITU-R P.453 to estimate the wet term of the radio
        refractivity.
    P : number or Quantity, optional
        Average surface pressure (hPa) at the site. If None, uses the
        reference standard atmosphere in Recommendation ITU-R P.835.
    hL : number or Quantity, optional
        Height of the turbulent layer (m). Default value is 1000 m.
    return_contributions : bool, optional
        Determines whether individual contributions from gases, clouds, rain,
        and scintillation are returned in addition to the total attenuation
        (True), or just the total atmospheric attenuation (False).
        Default is False.

    Returns
    -------
    A : Quantity
        Synthesized total atmospheric attenuation time series (dB), returned
        when ``return_contributions`` is False.
    Ag, Ac, Ar, As, A : tuple of Quantity
        Synthesized gaseous, cloud, rain, and scintillation contributions to
        total attenuation time series, and synthesized total attenuation time
        series (dB), returned when ``return_contributions`` is True.

    References
    ----------
    [1] Time series synthesis of tropospheric impairments:
    https://www.itu.int/rec/R-REC-P.1853/en
    """
    global __model  # noqa: F824

    lat = prepare_quantity(lat, u.deg, "Latitude")
    lon = prepare_quantity(lon, u.deg, "Longitude")
    lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    p = prepare_quantity(p, u.percent, "Exceedance probability")
    D = prepare_quantity(D, u.m, "Antenna diameter")
    hs = prepare_quantity(hs, u.km, "Height above mean sea level of the earth station")
    tau = prepare_quantity(tau, u.deg, "Polarization tilt angle")
    eta = prepare_quantity(eta, u.one, "Antenna efficiency")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapor density")
    H = prepare_quantity(H, u.percent, "Average surface relative humidity")
    P = prepare_quantity(P, u.hPa, "Average surface pressure")
    hL = prepare_quantity(hL, u.m, "Height of the turbulent layer")
    Ns = _prepare_sample_count(Ns, "Number of samples")
    Ts = _prepare_sample_count(Ts, "Time step between samples", u.second)

    val = __model.total_attenuation_synthesis(
        lat,
        lon,
        f,
        el,
        p,
        D,
        Ns,
        Ts=Ts,
        tau=tau,
        hs=hs,
        eta=eta,
        rho=rho,
        H=H,
        P=P,
        hL=hL,
        return_contributions=return_contributions,
    )
    if return_contributions:
        return tuple([v * u.dB for v in val])
    else:
        return val * u.dB
