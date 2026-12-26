from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from astropy import units as u
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfc

from itur._typing import NumberLike
from itur.utils import get_input_type, prepare_input_array, prepare_output_array, prepare_quantity


def Qfunc(z: NumberLike) -> Any:
    r"""Tail distribution function of the standard normal distribution.

    Q(z) is the probability that a standard normal (Gaussian) random variable
    will obtain a value larger than z standard deviations above the mean.

    The Q-function can be expressed in terms of the complementary error
    function as

    .. math::

        Q(z) = \frac{1}{2} \operatorname{erfc}\left(\frac{z}{\sqrt{2}}\right)

    Parameters
    ----------
    z : float
        Value to evaluate Q at.

    Returns
    -------
    q : float
        Value of the Q-function evaluated at z.
    """
    return 0.5 * erfc(np.asarray(z, dtype=float) / np.sqrt(2))


class __ITU1623__:
    """Prediction method of fade dynamics on Earth-space paths.

    Available versions:

       * P.1623-0 (2003-04) (Superseded)
       * P.1623-1 (2005-03) (Current version)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.1623 recommendation.

    def __init__(self, version=1):
        if version == 1:
            self.instance = _ITU1623_1_()
        elif version == 0:
            self.instance = _ITU1623_0_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.1623 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def fade_duration(self, D_arr, A, el, f, T_tot):
        # Abstract method to compute the fade duration
        return self.instance.fade_duration(D_arr, A, el, f, T_tot)

    def fade_slope(self, z, A, f_B, delta_t):
        # Abstract method to compute the fade slope
        return self.instance.fade_slope(z, A, f_B, delta_t)

    def fade_depth(self, N_target, D_target, A, PofA, el, f):
        # Abstract method to compute the fade depth
        return self.instance.fade_depth(N_target, D_target, A, PofA, el, f)


class _ITU1623_1_:
    def __init__(self):
        self.__version__ = 1
        self.year = 2005
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.1623-1-200503-I/en"

    @classmethod
    def fade_duration(cls, D_arr, A, el, f, T_tot):
        D_arr = np.asarray(D_arr, dtype=float)
        A = np.asarray(A, dtype=float)
        el = np.asarray(el, dtype=float)
        f = np.asarray(f, dtype=float)
        T_tot = np.asarray(T_tot, dtype=float)

        if np.any(f < 10) or np.any(f > 50):
            warnings.warn(
                "The method to compute fade duration parameters "
                "in Recommendation ITU-R P.1623-1 is only "
                "recommended for frequencies in the 10-50GHz range",
                RuntimeWarning,
                stacklevel=2,
            )

        if np.any(el < 5) or np.any(el > 60):
            warnings.warn(
                "The method to compute fade duration parameters "
                "in Recommendation ITU-R P.1623-1 is only "
                "recommended for elevation angles in the 5-60deg range",
                RuntimeWarning,
                stacklevel=2,
            )

        if np.any(D_arr < 1):
            warnings.warn(
                "The method to compute fade duration parameters "
                "in Recommendation ITU-R P.1623-1 is only "
                "recommended for durations D >= 1 s",
                RuntimeWarning,
                stacklevel=2,
            )

        invalid_D = ~np.isfinite(D_arr) | (D_arr <= 0)
        invalid_A = ~np.isfinite(A) | (A <= 0)
        invalid_el = ~np.isfinite(el) | (el <= 0)
        invalid_f = ~np.isfinite(f) | (f <= 0)
        invalid = invalid_D | invalid_A | invalid_el | invalid_f

        D_safe = np.where(invalid_D, 1.0, D_arr)
        A_safe = np.where(invalid_A, 1.0, A)
        el_safe = np.where(invalid_el, 1.0, el)
        f_safe = np.where(invalid_f, 1.0, f)

        # Step 1: Calculate the mean duration D0 of the log-normal
        # distribution of the fraction of fading time due to fades of long
        # duration, given that the attenuation is greater than A:
        D_0 = 80 * (el_safe ** (-0.4)) * (f_safe ** (1.4)) * (A_safe ** (-0.39))  # seconds

        # Step 2: Calculate the standard deviation σ of the lognormal
        # distribution of the fraction of fading time due to fades of long
        # duration:
        sigma = 1.85 * (f_safe ** (-0.05)) * (A_safe ** (-0.027))

        # Step 3: Calculate the exponent γ of the power-law distribution of
        # the fraction of fading time due to fades of short duration:
        gamma = 0.055 * (f_safe**0.65) * (A_safe ** (-0.003))

        # Step 4: Calculate the boundary between short and long fade
        # durations, Dt:
        p_1 = (0.885 * gamma) - 0.814
        p_2 = (-1.05 * (gamma**2)) + (2.23 * gamma) - 1.61
        D_t = D_0 * np.exp(p_1 * sigma**2 + p_2 * sigma - 0.39)

        # Step 5: Calculate the mean duration D2 of the log-normal distribution
        # of the probability of occurrence of fading events of long duration:
        D_2 = D_0 * np.exp(-(sigma**2))

        # Step 6: Calculate the fraction of time k due to fades of duration
        # less than Dt:
        Q_1 = Qfunc((np.log(D_t) - np.log(D_0)) / sigma)
        Q_2 = Qfunc((np.log(D_t) - np.log(D_2)) / sigma)
        k = 1.0 / (1 + ((np.sqrt(D_0 * D_2) * (1 - gamma) * Q_1) / (D_t * gamma * Q_2)))

        # Step 7: Calculate the probability of occurrence of fade events
        # duration d longer than D given that attenuation a is greater than A:
        Q_ratio_p = Qfunc(np.log(D_safe / D_2) / sigma) / Qfunc(np.log(D_t / D_2) / sigma)

        p = np.where(
            D_safe <= D_t,
            D_safe**-gamma,
            (D_t**-gamma) * Q_ratio_p,
        )

        # Step 8: Calculate the cumulative probability of exceedance, i.e. the
        # total fraction of fade time due to fades of duration d longer than D:
        Q_ratio_F = Qfunc(np.log(D_safe / D_0) / sigma) / Qfunc(np.log(D_t / D_0) / sigma)

        F = np.where(
            D_safe <= D_t,
            (1 - (k * (D_safe / D_t) ** (1 - gamma))),
            ((1 - k) * Q_ratio_F),
        )

        p = np.where(invalid, np.nan, p)
        F = np.where(invalid, np.nan, F)

        # Step 9: Compute N(D,A), The total number of fades of duration d
        # longer than D for a given threshold A.

        # Step 9a. Compute Ntot, using the Ttot(A) parameter
        N_tot = T_tot * (k / gamma) * ((1 - gamma) / (D_t ** (1 - gamma)))

        # Compute number of fades N(D,A)
        N = np.where(invalid, np.nan, N_tot * p)

        # Compute T(d > D|a > A), total fading time due to fades of duration d
        # longer than D for the threshold A:
        T = np.where(invalid, np.nan, T_tot * F)

        return np.array(np.broadcast_arrays(p, F, N, T))

    @classmethod
    def fade_slope(cls, z, A, f_B, delta_t):
        z = np.asarray(z, dtype=float)
        A = np.asarray(A, dtype=float)
        f_B = np.asarray(f_B, dtype=float)
        delta_t = np.asarray(delta_t, dtype=float)

        invalid_A = A < 0
        invalid_f_B = f_B <= 0
        invalid_delta_t = delta_t < 0
        invalid_sigma = invalid_A | invalid_f_B | invalid_delta_t

        A_safe = np.where(invalid_A, 1.0, A)
        f_B_safe = np.where(invalid_f_B, 1.0, f_B)
        delta_t_safe = np.where(invalid_delta_t, 1.0, delta_t)

        # Step 1: Calculate F (Eq. 18: sqrt(2*pi^2 / (1/f_B^b + (2*delta_t)^b)^(1/b)))
        b = 2.3
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            F = np.sqrt((2 * np.pi**2) / ((1 / f_B_safe**b) + (2 * delta_t_safe) ** b) ** (1 / b))  # eq. 18

        # Step 2: Calculate STD of the conditional fade slope
        # s is a parameter which depends on climate and elevation angle; an
        # overall average value in Europe and the United States of America,
        # at elevations between 10° and 50°, is s = 0.01
        s = 0.01
        sigma_z = np.where(invalid_sigma, np.nan, s * F * A_safe)

        z_b, sigma_z_b = np.broadcast_arrays(z, sigma_z)
        is_zero = sigma_z_b == 0
        sigma_safe = np.where(is_zero, 1.0, sigma_z_b)

        # Dirac delta limit when sigma_z == 0 (e.g., A == 0), preserving NaN in z
        z_nan = np.isnan(z_b)
        p_zero = np.where(z_nan, np.nan, np.where(z_b == 0, np.inf, 0.0))
        P_zero = np.where(z_nan, np.nan, np.where(z_b < 0, 1.0, np.where(z_b > 0, 0.0, 0.5)))
        P2_zero = np.where(z_nan, np.nan, np.where(z_b == 0, 1.0, 0.0))

        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            # Step 3a: Calculate the conditional probability density function (Eq. 20)
            z_over_sigmaz = z_b / sigma_safe
            abs_z_over_sigmaz = np.abs(z_b) / sigma_safe
            u_sq = z_over_sigmaz**2
            p_pos = 2.0 / (np.pi * sigma_safe * (1.0 + u_sq) ** 2)  # eq. 20

            # Step 3b: Calculate P(ζ | A), the conditional complementary cumulative
            # distribution function that fade slope ζ is exceeded for attenuation A:
            term = np.where(np.isinf(z_over_sigmaz), 0.0, z_over_sigmaz / (np.pi * (1.0 + u_sq)))
            P_pos = 0.5 - term - (np.arctan(z_over_sigmaz) / np.pi)

            # Step 3b2: Calculate P(|ζ| | A), the conditional probability that the
            # absolute value of fade slope ζ is exceeded for attenuation A:
            abs_term = np.where(np.isinf(abs_z_over_sigmaz), 0.0, abs_z_over_sigmaz / (np.pi * (1.0 + u_sq)))
            P2_pos = 1.0 - 2.0 * abs_term - (2.0 * np.arctan(abs_z_over_sigmaz) / np.pi)

        p = np.where(is_zero, p_zero, p_pos)
        P = np.where(is_zero, P_zero, P_pos)
        P2 = np.where(is_zero, P2_zero, P2_pos)

        if z.ndim == 0 and sigma_z.ndim == 0:
            return float(p), float(P), float(P2), float(sigma_z)
        if sigma_z.ndim == 0:
            return p, P, P2, float(sigma_z)
        return p, P, P2, sigma_z

    @classmethod
    def fade_depth(cls, N_target, D_target, A, PofA, el, f):
        A_arr = np.asarray(A, dtype=float)
        PofA_arr = np.asarray(PofA, dtype=float)
        if A_arr.ndim != 1 or PofA_arr.ndim != 1:
            raise ValueError("A and PofA must be 1-D arrays.")
        if A_arr.size == 0 or PofA_arr.size == 0:
            raise ValueError("A and PofA must be non-empty 1-D arrays.")
        if A_arr.shape != PofA_arr.shape:
            raise ValueError(f"A and PofA must have the same shape, got {A_arr.shape} and {PofA_arr.shape}.")

        el_arr = np.asarray(el, dtype=float)
        f_arr = np.asarray(f, dtype=float)
        if el_arr.size != 1 or f_arr.size != 1:
            raise ValueError("el and f must be scalar values in fade_depth.")
        el_scalar = float(el_arr.item())
        f_scalar = float(f_arr.item())

        # Each (N_target, D_target) pair is an independent bounded 1-D root
        # problem on [a_lo, a_hi]. Broadcast the targets and solve each pair.
        n_target, d_target = np.broadcast_arrays(np.atleast_1d(N_target), np.atleast_1d(D_target))

        def _nan_result():
            if np.ndim(N_target) == 0 and np.ndim(D_target) == 0:
                return float(np.nan)
            return np.full(n_target.shape, np.nan, dtype=float)

        if not (np.all(np.isfinite(A_arr)) and np.all(np.isfinite(PofA_arr))) or np.any(PofA_arr < 0):
            warnings.warn(
                "A and PofA must contain finite values with non-negative probabilities.",
                RuntimeWarning,
                stacklevel=2,
            )
            return _nan_result()

        # Sort (A, PofA) by ascending attenuation so np.interp is always valid,
        # and restrict to strictly positive probabilities to avoid log10(0) = -inf jumps.
        order = np.argsort(A_arr)
        A_sorted = A_arr[order]
        PofA_sorted = PofA_arr[order]
        pos = PofA_sorted > 0
        if not np.any(pos):
            warnings.warn(
                "PofA contains no positive probability values; cannot solve fade depth.",
                RuntimeWarning,
                stacklevel=2,
            )
            return _nan_result()

        A_pos = A_sorted[pos]
        log10_PofA = np.log10(PofA_sorted[pos])

        a_lo = max(float(A_pos[0]), 1e-12)
        a_hi = float(A_pos[-1])
        if a_hi <= 0 or a_lo > a_hi:
            warnings.warn(
                "Attenuation table contains no valid positive values; cannot solve fade depth.",
                RuntimeWarning,
                stacklevel=2,
            )
            return _nan_result()

        def solve(n_t, d_t):
            def delta_N_events(x):
                P_it = 10 ** np.interp(x, A_pos, log10_PofA)
                T_tot_it = (P_it / 100.0) * 365.25 * 86400.0
                _, _, N_it, _ = cls.fade_duration(np.atleast_1d(d_t), x, el_scalar, f_scalar, T_tot_it)
                return float(n_t - N_it.item())

            def delta_N_events_vec(x_arr):
                P_it = 10 ** np.interp(x_arr, A_pos, log10_PofA)
                T_tot_it = (P_it / 100.0) * 365.25 * 86400.0
                _, _, N_it, _ = cls.fade_duration(d_t, x_arr, el_scalar, f_scalar, T_tot_it)
                return n_t - N_it

            f_lo = delta_N_events(a_lo)
            f_hi = delta_N_events(a_hi)
            if f_lo == 0.0:
                return a_lo
            if f_hi == 0.0:
                return a_hi
            if not (np.isfinite(f_lo) and np.isfinite(f_hi)):
                warnings.warn(
                    f"Target N={n_t} at D={d_t} s is outside the reachable fade depth range [{a_lo}, {a_hi}] dB.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                return np.nan
            if f_lo * f_hi > 0:
                if a_lo < a_hi:
                    knots = A_pos[(A_pos > a_lo) & (A_pos < a_hi)]
                    x_grid = np.unique(
                        np.concatenate(
                            [
                                np.geomspace(a_lo, a_hi, 256),
                                np.linspace(a_lo, a_hi, 128),
                                knots,
                            ]
                        )
                    )
                    vals = delta_N_events_vec(x_grid)
                    zero_idx = np.flatnonzero(vals == 0.0)
                    if zero_idx.size > 0:
                        return float(x_grid[zero_idx[-1]])
                    sign_changes = np.flatnonzero((vals[:-1] * vals[1:]) < 0)
                    if sign_changes.size > 0:
                        # Prefer the rightmost bracket (falling limb of N(A), i.e. the
                        # minimum margin above which N(A) stays below N_target).
                        idx = int(sign_changes[-1])
                        return float(brentq(delta_N_events, x_grid[idx], x_grid[idx + 1], xtol=1e-12, rtol=1e-12))
                    finite_idx = np.flatnonzero(np.isfinite(vals))
                    if finite_idx.size > 0:
                        if f_lo > 0:
                            best = int(finite_idx[np.argmin(vals[finite_idx])])
                            lo_b = float(x_grid[max(best - 1, 0)])
                            hi_b = float(x_grid[min(best + 1, x_grid.size - 1)])
                            opt = minimize_scalar(delta_N_events, bounds=(lo_b, hi_b), method="bounded")
                            if opt.success and np.isfinite(opt.fun) and opt.fun <= 0.0:
                                if opt.fun == 0.0:
                                    return float(opt.x)
                                if np.isfinite(vals[min(best + 1, x_grid.size - 1)]):
                                    return float(brentq(delta_N_events, float(opt.x), hi_b, xtol=1e-12, rtol=1e-12))
                                if np.isfinite(vals[max(best - 1, 0)]):
                                    return float(brentq(delta_N_events, lo_b, float(opt.x), xtol=1e-12, rtol=1e-12))
                        else:
                            best = int(finite_idx[np.argmax(vals[finite_idx])])
                            lo_b = float(x_grid[max(best - 1, 0)])
                            hi_b = float(x_grid[min(best + 1, x_grid.size - 1)])
                            opt = minimize_scalar(lambda x: -delta_N_events(x), bounds=(lo_b, hi_b), method="bounded")
                            if opt.success and np.isfinite(opt.fun) and -opt.fun >= 0.0:
                                if opt.fun == 0.0:
                                    return float(opt.x)
                                if np.isfinite(vals[min(best + 1, x_grid.size - 1)]):
                                    return float(brentq(delta_N_events, float(opt.x), hi_b, xtol=1e-12, rtol=1e-12))
                                if np.isfinite(vals[max(best - 1, 0)]):
                                    return float(brentq(delta_N_events, lo_b, float(opt.x), xtol=1e-12, rtol=1e-12))
                warnings.warn(
                    f"Target N={n_t} at D={d_t} s is outside the reachable fade depth range [{a_lo}, {a_hi}] dB.",
                    RuntimeWarning,
                    stacklevel=2,
                )
                return np.nan
            return float(brentq(delta_N_events, a_lo, a_hi, xtol=1e-12, rtol=1e-12))

        a_min = np.array([solve(n_t, d_t) for n_t, d_t in zip(n_target.ravel(), d_target.ravel(), strict=True)])

        if np.ndim(N_target) == 0 and np.ndim(D_target) == 0:
            return a_min.item()
        return a_min.reshape(n_target.shape)


class _ITU1623_0_:
    def __init__(self):
        self.__version__ = 0
        self.year = 2003
        self.month = 4
        self.link = "https://www.itu.int/rec/R-REC-P.1623-0-200304-S/en"

    @staticmethod
    def fade_duration(*args, **kwargs):
        return _ITU1623_1_.fade_duration(*args, **kwargs)

    @staticmethod
    def fade_slope(*args, **kwargs):
        return _ITU1623_1_.fade_slope(*args, **kwargs)

    @staticmethod
    def fade_depth(*args, **kwargs):
        return _ITU1623_1_.fade_depth(*args, **kwargs)


__model = __ITU1623__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.1623 recommendation currently being used.

    This function changes the model used for the ITU-R P.1623 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 1: Activates Recommendation ITU-R P.1623-1 (2005-03) (Current version)
          * 0: Activates Recommendation ITU-R P.1623-0 (2003-04) (Superseded)
    """
    global __model
    __model = __ITU1623__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.1623 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def fade_duration_probability(D: NumberLike, A: NumberLike, el: NumberLike, f: NumberLike) -> u.Quantity:
    """Compute the probability of occurrence of fades of duration longer than D.

    Compute the probability of occurrence of fades of duration d longer than
    D (s), given that the attenuation a is greater than A (dB).

    This probability can be estimated from the ratio of the number of fades
    of duration longer than D to the total number of fades observed,
    given that the threshold A is exceeded.

    Parameters
    ----------
    D : number, sequence, or numpy.ndarray
        Event durations (s).
    A : number or Quantity
        Attenuation threshold, scalar (dB).
    el : number or Quantity
        Elevation angle towards the satellite, deg (5 to 60).
    f : number or Quantity
        Frequency, GHz (between 10 and 50 GHz).

    Returns
    -------
    p : Quantity
        Probability of occurrence of fade events of duration d longer than D
        given a > A, P(d > D | a > A).

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    type_output = get_input_type(D)

    D = prepare_quantity(D, u.s, "Event duration")
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")

    val = __model.fade_duration(D, A, el, f, 1)[0]
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def fade_duration_cummulative_probability(D: NumberLike, A: NumberLike, el: NumberLike, f: NumberLike) -> u.Quantity:
    """Compute the cumulative probability of exceedance of fades of duration
    longer than D.

    Compute the cumulative exceedance probability F(d > D | a > A),
    the total fraction (between 0 and 1) of fade time due to fades of duration
    d longer than D (s), given that the attenuation a is greater than A (dB).

    Parameters
    ----------
    D : number, sequence, or numpy.ndarray
        Event durations (s).
    A : number or Quantity
        Attenuation threshold, scalar (dB).
    el : number or Quantity
        Elevation angle towards the satellite, deg (5 to 60).
    f : number or Quantity
        Frequency, GHz (between 10 and 50 GHz).

    Returns
    -------
    F : Quantity
        Cumulative probability of exceedance, total fraction of fade time
        due to fades of duration d > D.

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    type_output = get_input_type(D)

    D = prepare_quantity(D, u.s, "Event duration")
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")

    val = __model.fade_duration(D, A, el, f, 1)[1]
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def fade_duration_number_fades(D: NumberLike, A: NumberLike, el: NumberLike, f: NumberLike, T_tot: NumberLike) -> u.Quantity:
    """Compute the number of fades of duration longer than D.

    For a given reference period, the number of fades of duration longer than
    D is estimated by multiplying the probability of occurrence P(d > D | a > A)
    by the total number of fades exceeding the threshold, Ntot(A).

    Parameters
    ----------
    D : number, sequence, or numpy.ndarray
        Event durations (s).
    A : number or Quantity
        Attenuation threshold, scalar (dB).
    el : number or Quantity
        Elevation angle towards the satellite, deg (5 to 60).
    f : number or Quantity
        Frequency, GHz (between 10 and 50 GHz).
    T_tot : number or Quantity
        Total fade time from cumulative distribution ``(P(A) / 100) *``
        reference time period (s). ``T_tot`` should be obtained from local
        data. If this long-term statistic is not available, an estimate can be
        calculated from Recommendation ITU-R P.618. In this case the procedure
        consists of calculating the CDF of total attenuation, deriving the
        percentage of time the considered attenuation threshold A is exceeded,
        and then the associated total exceedance time ``T_tot`` for the
        reference period considered.

        For a reference period of a year,
        ``T_tot = ((100 - availability_in_pctg) / 100) * 365.25 * 24 * 3600``
        (s).

    Returns
    -------
    N : Quantity
        Total number of fades of duration d longer than D for a given
        threshold A.

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    type_output = get_input_type(D)
    D = prepare_input_array(prepare_quantity(D, u.s, "Event duration"))
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")
    T_tot = prepare_quantity(T_tot, u.s, "Total exceedance time")

    val = __model.fade_duration(D, A, el, f, T_tot)[2]
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def fade_duration_total_exceedance_time(
    D: NumberLike, A: NumberLike, el: NumberLike, f: NumberLike, T_tot: NumberLike
) -> u.Quantity:
    """Compute the total exceedance time of fades of duration longer than D.

    The total exceedance time due to fade events of duration longer than D is
    obtained by multiplying the fraction of time F(d > D | a > A) by the total
    time that the threshold is exceeded, Ttot(A).

    Parameters
    ----------
    D : number, sequence, or numpy.ndarray
        Event durations (s).
    A : number or Quantity
        Attenuation threshold, scalar (dB).
    el : number or Quantity
        Elevation angle towards the satellite, deg (5 to 60).
    f : number or Quantity
        Frequency, GHz (between 10 and 50 GHz).
    T_tot : number or Quantity
        Total fade time from cumulative distribution ``(P(A) / 100) *``
        reference time period (s). ``T_tot`` should be obtained from local
        data. If this long-term statistic is not available, an estimate can be
        calculated from Recommendation ITU-R P.618. In this case the procedure
        consists of calculating the CDF of total attenuation, deriving the
        percentage of time the considered attenuation threshold A is exceeded,
        and then the associated total exceedance time ``T_tot`` for the
        reference period considered.

        For a reference period of a year,
        ``T_tot = ((100 - availability_in_pctg) / 100) * 365.25 * 24 * 3600``
        (s).

    Returns
    -------
    T : Quantity
        Total fading time (s) due to fades of duration d > D for threshold A.

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    type_output = get_input_type(D)

    D = prepare_quantity(D, u.s, "Event duration")
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")
    T_tot = prepare_quantity(T_tot, u.s, "Total exceedance time")

    val = __model.fade_duration(D, A, el, f, T_tot)[3]
    return prepare_output_array(val, type_output) * u.s


def fade_duration(
    D: NumberLike, A: NumberLike, el: NumberLike, f: NumberLike, T_tot: NumberLike
) -> tuple[np.ndarray[Any, Any], np.ndarray[Any, Any], np.ndarray[Any, Any], np.ndarray[Any, Any]]:
    """Compute fade duration statistics for fades of duration longer than D.

    Compute the probability of occurrence of fades of duration d longer than
    D (s), given that the attenuation a is greater than A (dB), and
    F(d > D | a > A), the cumulative exceedance probability, or, equivalently,
    the total fraction (between 0 and 1) of fade time due to fades of duration
    d longer than D (s), given that the attenuation a is greater than A (dB).

    The function also returns other parameters associated with the fade
    duration prediction method. See ITU-R P.1623 Annex 1 Section 2.2.

    Parameters
    ----------
    D : number, sequence, or numpy.ndarray
        Event durations (s).
    A : number or Quantity
        Attenuation threshold, scalar (dB).
    el : number or Quantity
        Elevation angle towards the satellite, deg (5 to 60).
    f : number or Quantity
        Frequency, GHz (between 10 and 50 GHz).
    T_tot : number or Quantity
        Total fade time from cumulative distribution ``(P(A) / 100) *``
        reference time period (s). ``T_tot`` should be obtained from local
        data. If this long-term statistic is not available, an estimate can be
        calculated from Recommendation ITU-R P.618. In this case the procedure
        consists of calculating the CDF of total attenuation, deriving the
        percentage of time the considered attenuation threshold A is exceeded,
        and then the associated total exceedance time ``T_tot`` for the
        reference period considered.

        For a reference period of a year,
        ``T_tot = ((100 - availability_in_pctg) / 100) * 365.25 * 24 * 3600``
        (s).

    Returns
    -------
    p : numpy.ndarray
        Probability of occurrence of fade events of duration d longer than D
        given a > A, P(d > D | a > A).
    F : numpy.ndarray
        Cumulative probability of exceedance, total fraction of fade time due
        to fades of duration d > D.
    N : numpy.ndarray
        Total number of fades of duration d longer than D for a given
        threshold A.
    T : numpy.ndarray
        Total fading time (s) due to fades of duration d > D for threshold A.

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    get_input_type(D)

    D = prepare_quantity(D, u.s, "Event duration")
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")
    T_tot = prepare_quantity(T_tot, u.s, "Total exceedance time")

    val = __model.fade_duration(D, A, el, f, T_tot)
    return val


def fade_slope(z: NumberLike, A: NumberLike, f_B: NumberLike, delta_t: NumberLike) -> tuple[Any, Any, Any, Any]:
    """Compute the probability of exceeding a value of fade slope.

    Fade slope is defined as the rate of change of attenuation with time.
    Information about the expected fade slope is essential to assess the
    required minimum tracking rate of a fade mitigation system.
    The model is valid for the following ranges of parameters:

        * frequencies from 10 to 30 GHz
        * elevation angles from 10° to 50°.

    See ITU-R P.1623 Annex 1 Section 3.2.

    Parameters
    ----------
    z : number, sequence, or numpy.ndarray
        Fade slope values (dB/s).
    A : number or Quantity
        Attenuation threshold, scalar, dB (range 0 to 20 dB).
    f_B : number or Quantity
        3 dB cut-off frequency of the low-pass filter (Hz, range 0.001 to 1)
        used to remove tropospheric scintillation and rapid variations of rain
        attenuation from the signal. Experimental results show that a 3 dB
        cut-off frequency of 0.02 Hz allows scintillation and rapid variations
        of rain attenuation to be filtered out adequately.
    delta_t : number or Quantity
        Time interval length over which fade slope is calculated (s), 2 to
        200 s.

    Returns
    -------
    p : float or numpy.ndarray
        Conditional probability (probability density function) of fade slope z
        for a given attenuation value A.
    P : float or numpy.ndarray
        Conditional probability (complementary cumulative distribution
        function) that the fade slope z is exceeded for a given attenuation
        value A.
    P2 : float or numpy.ndarray
        Conditional probability that the absolute value of the fade slope
        ``|z|`` is exceeded for a given attenuation value A.
    sigma_z : float or numpy.ndarray
        Standard deviation of the conditional fade slope (dB/s).

    Notes
    -----
    The output is a tuple of 4 elements.

    Examples
    --------

    .. code-block:: python

        import numpy as np
        import itur.models.itu1623 as itu1623

        z = np.linspace(-2, 2, 100)
        A = 10
        f_B = 0.02
        delta_t = 2
        p, P, P2, sigma_z = itu1623.fade_slope(z, A, f_B, delta_t)

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    get_input_type(z)
    z = prepare_quantity(z, u.dB / u.s, "Fade slope values")
    A = prepare_quantity(A, u.dB, "Attenuation threshold")
    delta_t = prepare_quantity(delta_t, u.s, "Time interval")
    f_B = prepare_quantity(f_B, u.Hz, "Cut-off Frequency")

    val = __model.fade_slope(z, A, f_B, delta_t)
    return val


def fade_depth(
    N_target: NumberLike, D_target: NumberLike, A: NumberLike, PofA: NumberLike, el: NumberLike, f: NumberLike
) -> Any:
    """Compute the minimum attenuation a link must tolerate given a target
    outage intensity (number of events) and a target event duration.

    The fade depth is computed by numerical solution of the fade duration
    problem.

    See ITU-R P.1623 Annex 1 Section 2.2.

    Parameters
    ----------
    N_target : number, sequence, or numpy.ndarray
        Target outage intensity (OI) (number of events).
    D_target : number, sequence, or numpy.ndarray
        Event duration (seconds). Broadcast against ``N_target``; each
        resulting pair is solved independently.
    A : number, sequence, or numpy.ndarray
        Attenuation distribution (CDF, A) for the link under analysis (dB).
    PofA : number, sequence, or numpy.ndarray
        Probability that A is exceeded (CDF, probability, %).
    el : number or Quantity
        Elevation angle (deg).
    f : number or Quantity
        Frequency (GHz).

    Returns
    -------
    a_min : float or numpy.ndarray
        Minimum attenuation (dB) the link must tolerate to meet the outage
        intensity target. A scalar if both ``N_target`` and ``D_target`` are
        scalars, otherwise an array with their broadcast shape.

    Notes
    -----
    This function uses ``scipy.optimize.brentq`` root finder.

    Examples
    --------

    .. code-block:: python

        import numpy as np
        import itur.models.itu1623 as itu1623

        N_target = 25
        D_target = 60
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, .5, .3, .2, .1, .05, .03,
                         .02, .01, .005, .003, .002, .001])
        A = np.array([0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60,
                      14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8])
        el = 38.5
        f = 28
        itu1623.fade_depth(N_target, D_target, A, PofA, el, f)  # 21.6922280

    References
    ----------
    [1] Prediction method of fade dynamics on Earth-space paths:
    https://www.itu.int/rec/R-REC-P.1623/en
    """
    D_target = prepare_quantity(D_target, u.s, "Event duration")
    A = prepare_quantity(A, u.dB, "Attenuation distribution")
    PofA = prepare_quantity(PofA, u.percent, "Probability that A is exceeded")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")

    val = __model.fade_depth(N_target, D_target, A, PofA, el, f)
    return val
