from __future__ import annotations

import warnings

import numpy as np
from astropy import units as u
from scipy.special import erfc

from itur._typing import NumberLike
from itur.utils import dataset_dir, get_input_type, load_data, prepare_input_array, prepare_output_array, prepare_quantity


class __ITU678__:
    """Characterization of the variability of propagation phenomena and
    estimation of the risk associated with propagation margin.

    Not available versions:

    * P.678-1 (1992-03) (Superseded — graphical Figure 1 only; no Annex 2/3
      equations or digital maps)

    Available versions include:

    * P.678-2 (2013-09) (Superseded)
    * P.678-3 (2015-07) (Current version)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.678 recommendation.

    def __init__(self, version=3):
        if version == 3:
            self.instance = _ITU678_3_()
        elif version == 2:
            self.instance = _ITU678_2_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.678 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def inter_annual_variability(self, p, lat, lon):
        return self.instance.inter_annual_variability(p, lat, lon)

    def risk_of_exceedance(self, p, pr, lat, lon):
        return self.instance.risk_of_exceedance(p, pr, lat, lon)


class _ITU678_3_:
    def __init__(self):
        self.__version__ = 3
        self.year = 2015
        self.month = 7
        self.link = "https://www.itu.int/rec/R-REC-P.678-3-201507-I/en"
        self._climatic_ratio_file = "678/v3_climatic_ratio.npz"

        self._climatic_ratio_data = None
        self._variance_of_estimation_cache = {}

    def climatic_ratio(self, lat, lon):
        """Return the climatic ratio r_c(lat, lon) from the gridded map."""
        if self._climatic_ratio_data is None:
            lats = load_data(dataset_dir / "678/v3_lat.npz")
            lons = load_data(dataset_dir / "678/v3_lon.npz")
            vals = load_data(dataset_dir / self._climatic_ratio_file)
            if lats[0, 0] > lats[-1, 0]:
                lats_1d = np.flipud(lats[:, 0])
                vals_asc = np.flipud(vals)
            else:
                lats_1d = lats[:, 0]
                vals_asc = vals

            # Pad polar guard rows at -90 and +90 deg using the zonal mean of
            # unique longitude cells (excluding the wrapped guard columns) so
            # polar lookups |lat| in (89.75, 90] are finite and continuous.
            south_pole = np.full((1, vals_asc.shape[1]), np.mean(vals_asc[0, 1:-1]))
            north_pole = np.full((1, vals_asc.shape[1]), np.mean(vals_asc[-1, 1:-1]))
            lats_pad = np.ascontiguousarray(np.concatenate(([-90.0], lats_1d, [90.0])))
            lons_1d = np.ascontiguousarray(lons[0, :])
            vals_pad = np.ascontiguousarray(np.vstack((south_pole, vals_asc, north_pole)))
            self._climatic_ratio_data = (lats_pad, lons_1d, vals_pad)

        lats_pad, lons_1d, vals_pad = self._climatic_ratio_data
        lat_arr = np.asarray(lat, dtype=float)
        lon_arr = np.mod(np.asarray(lon, dtype=float), 360.0)
        lat_b, lon_b = np.broadcast_arrays(lat_arr, lon_arr)
        lat_f = lat_b.ravel()
        lon_f = lon_b.ravel()
        out_flat = np.full(lat_f.shape, np.nan, dtype=float)
        valid = (
            np.isfinite(lat_f)
            & np.isfinite(lon_f)
            & (lat_f >= lats_pad[0])
            & (lat_f <= lats_pad[-1])
            & (lon_f >= lons_1d[0])
            & (lon_f <= lons_1d[-1])
        )
        if not np.any(valid):
            return out_flat.reshape(lat_b.shape)

        lat_v = lat_f[valid]
        lon_v = lon_f[valid]
        iy = np.clip(np.searchsorted(lats_pad, lat_v, side="right") - 1, 0, len(lats_pad) - 2)
        ix = np.clip(np.searchsorted(lons_1d, lon_v, side="right") - 1, 0, len(lons_1d) - 2)
        wy = (lat_v - lats_pad[iy]) / (lats_pad[iy + 1] - lats_pad[iy])
        wx = (lon_v - lons_1d[ix]) / (lons_1d[ix + 1] - lons_1d[ix])
        w00 = (1.0 - wy) * (1.0 - wx)
        w01 = (1.0 - wy) * wx
        w10 = wy * (1.0 - wx)
        w11 = wy * wx
        # Mask zero-weight corners so IEEE-754 0.0 * NaN does not poison exact
        # finite nodes or edges adjacent to NaN ocean/polar cells (e.g. P.678-2).
        with np.errstate(invalid="ignore"):
            out_flat[valid] = (
                np.where(w00 == 0.0, 0.0, w00 * vals_pad[iy, ix])
                + np.where(w01 == 0.0, 0.0, w01 * vals_pad[iy, ix + 1])
                + np.where(w10 == 0.0, 0.0, w10 * vals_pad[iy + 1, ix])
                + np.where(w11 == 0.0, 0.0, w11 * vals_pad[iy + 1, ix + 1])
            )
        return out_flat.reshape(lat_b.shape)

    def _variance_of_estimation_scalar(self, p_val):
        if np.isnan(p_val):
            return np.nan
        if not np.isfinite(p_val) or p_val <= 0.0 or p_val >= 1.0:
            raise ValueError(
                f"Probability p={p_val} is outside the valid domain (0, 1). "
                "ITU-R P.678 expects a fraction in (0, 1), not a percentage."
            )
        if p_val < 1e-4 or p_val > 0.02:
            warnings.warn(
                f"Recommendation ITU-R P.678-{self.__version__} estimation variance is validated for probabilities "
                "0.0001 <= p <= 0.02.",
                RuntimeWarning,
                stacklevel=2,
            )

        if p_val in self._variance_of_estimation_cache:
            return self._variance_of_estimation_cache[p_val]

        # Eq. (4): shape parameter of the autocorrelation function
        b1 = -0.0396
        b2 = 0.286
        b = b1 * np.log(p_val) + b2

        a = 0.0265  # amplitude parameter [s^{-1}]
        N = 525960  # total minutes per year (= 365.25 × 24 × 60)
        dt = 60  # Δt = 60 s  (Annex 2, equation parameters)

        # Eq. (3): C = Σ_{i=-(N-1)}^{N-1} c_U(i·Δt, p)
        # By symmetry: C = c_U(0) + 2·Σ_{i=1}^{max_i} c_U(i·Δt, p)
        # Truncate where exp(-a·(i·dt)^b) < 1e-13, i.e. a·(i·dt)^b > 30.
        max_i = min(int(np.ceil((30.0 / a) ** (1.0 / b) / dt)) + 1, N - 1)
        i_pos = np.arange(0, max_i + 1, dtype=float)
        cu = np.exp(-a * np.abs(i_pos * dt) ** b)  # Eq. (3) terms ≥ 0
        C = 2.0 * np.sum(cu) - cu[0]  # Eq. (2): subtract i=0 counted twice

        # Eq. (5): σ²_E(p) = p(1-p)·C / N
        result = float(p_val * (1.0 - p_val) * C / N)
        self._variance_of_estimation_cache[p_val] = result
        return result

    def variance_of_estimation(self, p):
        """Compute the estimation variance σ²_E(p) via Eqs. (2)–(5).

        The autocorrelation sum C is truncated once contributions drop below
        machine precision, rather than summing all N = 525 960 terms, giving
        a ~200× speed-up for typical probability values.

        Parameters
        ----------
        p : float or ndarray
            Probability of exceedance as a fraction (0, 1).
            Valid range: 0.0001 ≤ p ≤ 0.02.

        Returns
        -------
        float or ndarray
            Estimation variance σ²_E(p) (dimensionless fraction²).
        """
        p_arr = np.asarray(p, dtype=float)
        if p_arr.ndim == 0:
            return self._variance_of_estimation_scalar(float(p_arr))
        out = np.empty(p_arr.shape, dtype=float)
        for idx, val in np.ndenumerate(p_arr):
            out[idx] = self._variance_of_estimation_scalar(float(val))
        return out

    def inter_annual_climatic_variance(self, p, lat, lon):
        """Compute the climatic variance σ²_C(p) via Eq. (6).

        Parameters
        ----------
        p : float or ndarray
            Probability of exceedance as a fraction in (0, 1).
        lat : float or ndarray
            Latitudes of the receiver points (degrees N).
        lon : float or ndarray
            Longitudes of the receiver points (degrees E).

        Returns
        -------
        ndarray
            Climatic variance σ²_C(p) = (r_c · p)² (dimensionless fraction²).
        """
        p_arr = np.asarray(p, dtype=float)
        rc = self.climatic_ratio(lat, lon)
        # Eq. (6): σ²_C(p) = (r_c(Lat, Lon) · p)²
        return (rc * p_arr) ** 2

    def inter_annual_variability(self, p, lat, lon):
        """Compute the total inter-annual variance σ²(p) via Eq. (1).

        Parameters
        ----------
        p : float or ndarray
            Probability of exceedance as a fraction in (0, 1).
        lat : float or ndarray
            Latitudes of the receiver points (degrees N).
        lon : float or ndarray
            Longitudes of the receiver points (degrees E).

        Returns
        -------
        ndarray
            Total variance σ²(p) = σ²_C(p) + σ²_E(p) (dimensionless fraction²).
        """
        p_arr = np.asarray(p, dtype=float)
        sigma2_e = self.variance_of_estimation(p_arr)
        sigma2_c = self.inter_annual_climatic_variance(p_arr, lat, lon)
        # Eq. (1): σ²(p) = σ²_C(p) + σ²_E(p)
        return sigma2_c + sigma2_e

    def risk_of_exceedance(self, p, pr, lat, lon):
        """Compute the exceedance risk ℜ via Eq. (8).

        Parameters
        ----------
        p : float or ndarray
            Long-term probability of exceedance as a fraction in (0, 1).
        pr : float or ndarray
            Annual probability of exceedance as a fraction in [0, 1].
        lat : float or ndarray
            Latitudes of the receiver points (degrees N).
        lon : float or ndarray
            Longitudes of the receiver points (degrees E).

        Returns
        -------
        ndarray
            Risk ℜ ∈ [0, 1] (dimensionless).
            ℜ = 0.5 when pr = p (identity stated in the recommendation).
        """
        p_arr = np.asarray(p, dtype=float)
        pr_arr = np.asarray(pr, dtype=float)
        invalid_pr = ~np.isnan(pr_arr) & (~np.isfinite(pr_arr) | (pr_arr < 0.0) | (pr_arr > 1.0))
        if np.any(invalid_pr):
            bad_val = float(pr_arr[invalid_pr].flat[0])
            raise ValueError(
                f"Annual probability of exceedance pr={bad_val} is outside the valid domain [0, 1]. "
                "ITU-R P.678 expects a fraction in [0, 1], not a percentage."
            )
        # Eq. (8): ℜ = Q((p_ℜ − p) / σ(p)) = 0.5 · erfc((p_ℜ − p) / (√2 · σ(p)))
        # NOTE: σ(p) is the *standard deviation* — the square root of the variance
        #       returned by inter_annual_variability().
        sigma = np.sqrt(self.inter_annual_variability(p_arr, lat, lon))
        p_b, pr_b, sigma_b = np.broadcast_arrays(p_arr, pr_arr, sigma)
        diff = pr_b - p_b
        denom = sigma_b * np.sqrt(2.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            # When finite sigma underflows to 0.0 (e.g., subnormal p), take the
            # analytical limit as sigma -> 0+: pr == p yields 0.5 (50%).
            z = np.where(
                denom > 0.0,
                diff / denom,
                np.where(
                    np.isnan(diff) | np.isnan(denom),
                    np.nan,
                    np.where(diff == 0.0, 0.0, np.where(diff > 0.0, np.inf, -np.inf)),
                ),
            )
        return 0.5 * erfc(z)


class _ITU678_2_(_ITU678_3_):
    def __init__(self):
        super().__init__()
        self.__version__ = 2
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.678-2-201309-S/en"
        self._climatic_ratio_file = "678/v2_climatic_ratio.npz"


__model = __ITU678__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.678 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use. Valid values are:

        * 3: Activates recommendation ITU-R P.678-3 (2015-07) (Current version)
        * 2: Activates recommendation ITU-R P.678-2 (2013-09) (Superseded)
    """
    global __model
    __model = __ITU678__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.678 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def inter_annual_variability(p: NumberLike, lat: NumberLike, lon: NumberLike) -> u.Quantity:
    """
    Estimate the total inter-annual variance σ²(p) at a given location.

    Computes the total inter-annual variance of rain-rate or rain-attenuation
    statistics using Eqs. (1)–(6) from Annex 2 of Recommendation ITU-R P.678
    (P.678-2 and P.678-3).

    The total variance combines two independent components:

    * **Climatic variance** σ²_C(p) = (r_c · p)²  [Eq. 6] — captures
      location-dependent year-to-year climate variability. Under P.678-2, the
      climatic ratio map is land-only (50-year GPCC data) and returns ``NaN``
      over oceans, polar caps, and Antarctica; P.678-3 adds 34-year GPCP ocean
      data for global coverage.
    * **Estimation variance** σ²_E(p) = p(1−p)·C/N  [Eq. 5] — captures
      the finite-sample uncertainty from observing one year of statistics.

    The square root σ(p) = √σ²(p) is the standard deviation used as input
    to ``risk_of_exceedance``.

    Parameters
    ----------
    p : number, sequence, or numpy.ndarray
        Probability of exceedance as a fraction (0, 1).
        Valid range: 0.0001 ≤ p ≤ 0.02  (i.e. 0.01 % to 2 % of time).
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (degrees N).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (degrees E, −180 to 360).

    Returns
    -------
    sigma_sq : astropy.units.Quantity
        Total inter-annual variance σ²(p) (dimensionless fraction²).

    References
    ----------
    [1] Characterization of the variability of propagation phenomena and
    estimation of the risk associated with propagation margin:
    https://www.itu.int/rec/R-REC-P.678/en
    """
    p_val = prepare_quantity(p, u.dimensionless_unscaled, "Probability of exceedance")
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) > 0:
        type_output = get_input_type(lat)
    elif np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(p_val) > 0:
        type_output = get_input_type(p)
    else:
        type_output = get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.inter_annual_variability(p_val, lat_arr, lon_arr)
    return prepare_output_array(val, type_output) * u.dimensionless_unscaled


def risk_of_exceedance(p: NumberLike, pr: NumberLike, lat: NumberLike, lon: NumberLike) -> u.Quantity:
    r"""
    Estimate the annual exceedance risk ℜ for a given threshold ``pr``.

    Estimates the risk ℜ that the annual exceedance fraction exceeds ``pr``
    in a randomly chosen year, given that the long-term (multi-year average)
    exceedance fraction is ``p``.

    Implements Eq. (8) from Annex 3 of Recommendation ITU-R P.678
    (P.678-2 and P.678-3):

    .. math::

        \Re = Q\left(\frac{p_\Re - p}{\sigma(p)}\right)
             = 0.5 \cdot \operatorname{erfc}\left(
               \frac{p_\Re - p}{\sqrt{2}\,\sigma(p)}\right)

    where :math:`\sigma(p) = \sqrt{\text{inter\_annual\_variability}(p, \text{lat}, \text{lon})}`.

    **Identity check (Annex 3):** setting ``pr = p`` always yields ℜ = 50 %,
    regardless of location (where climatic ratio data are finite).

    Parameters
    ----------
    p : number, sequence, or numpy.ndarray
        Long-term probability of exceedance as a fraction (0, 1).
        Valid range: 0.0001 ≤ p ≤ 0.02.
    pr : number, sequence, or numpy.ndarray
        Annual probability of exceedance threshold as a fraction [0, 1].
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (degrees N).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (degrees E, −180 to 360).

    Returns
    -------
    risk : astropy.units.Quantity
        Risk ℜ expressed as a percentage (%).
        ℜ = 50 % when pr = p.

    References
    ----------
    [1] Characterization of the variability of propagation phenomena and
    estimation of the risk associated with propagation margin:
    https://www.itu.int/rec/R-REC-P.678/en
    """
    p_val = prepare_quantity(p, u.dimensionless_unscaled, "Probability of exceedance")
    pr_val = prepare_quantity(pr, u.dimensionless_unscaled, "Annual probability of exceedance")
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    if np.ndim(lat_val) > 0:
        type_output = get_input_type(lat)
    elif np.ndim(lon_val) > 0:
        type_output = get_input_type(lon)
    elif np.ndim(p_val) > 0:
        type_output = get_input_type(p)
    elif np.ndim(pr_val) > 0:
        type_output = get_input_type(pr)
    else:
        type_output = get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.risk_of_exceedance(p_val, pr_val, lat_arr, lon_arr)
    return prepare_output_array(val * 100, type_output) * u.pct
