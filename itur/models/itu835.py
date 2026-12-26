from __future__ import annotations

from pathlib import Path

import numpy as np
from astropy import units as u

from itur._typing import InterpolationMethod, NumberLike, PathLike, ScalarLike, Season
from itur.data_manager import DataUnavailableError, get_data_dir
from itur.utils import get_input_type, prepare_input_array, prepare_output_array, prepare_quantity

# Recommendation ITU-R P.835-7 Annex 3 Table 1 binary map characteristics
ERA5_N_LEVELS = 138
ERA5_N_LAT = 721
ERA5_N_LON = 1441
ERA5_STEP_DEG = 0.25
ERA5_FILE_BYTES = ERA5_N_LEVELS * ERA5_N_LAT * ERA5_N_LON * 4  # 573,506,472 bytes
ERA5_FILENAMES = ("P.bin", "T.bin", "WV.bin", "Z.bin")

_ERA5_MONTH_MAP = {
    "jan": 1,
    "january": 1,
    "feb": 2,
    "february": 2,
    "mar": 3,
    "march": 3,
    "apr": 4,
    "april": 4,
    "may": 5,
    "jun": 6,
    "june": 6,
    "jul": 7,
    "july": 7,
    "aug": 8,
    "august": 8,
    "sep": 9,
    "sept": 9,
    "september": 9,
    "oct": 10,
    "october": 10,
    "nov": 11,
    "november": 11,
    "dec": 12,
    "december": 12,
    "annual": 13,
    "year": 13,
}


def _resolve_era5_period(period):
    """Resolve an Annex 3 period specifier to ITU Part number (1..12 monthly, 13 annual) and label."""
    if isinstance(period, (int, np.integer)):
        part = int(period)
        if 1 <= part <= 12:
            return part, f"month_{part:02d}"
        if part == 13:
            return 13, "annual"
        raise ValueError(f"Invalid Annex 3 period {period!r}; expected 1..12 (month), 13, or 'annual'.")
    if isinstance(period, str):
        key = period.strip().lower()
        if key in _ERA5_MONTH_MAP:
            part = _ERA5_MONTH_MAP[key]
            return part, "annual" if part == 13 else f"month_{part:02d}"
        if key.startswith("part"):
            suffix = key[4:].lstrip("_- ")
            if suffix.isdigit():
                return _resolve_era5_period(int(suffix))
        if key.isdigit():
            return _resolve_era5_period(int(key))
    raise ValueError(f"Invalid Annex 3 period {period!r}; expected 1..12, month name, 13, or 'annual'.")


def _resolve_era5_dir(period, data_dir=None):
    """Locate the directory holding P.bin, T.bin, WV.bin, Z.bin for an Annex 3 period."""
    part, label = _resolve_era5_period(period)
    base = Path(data_dir) if data_dir is not None else get_data_dir() / "835" / "v7_annex3"
    candidates = [
        base,
        base / label,
        base / f"part{part:02d}",
        base / f"part{part}",
        base / f"Part{part:02d}",
        base / f"Part{part}",
        base / f"Part_{part:02d}",
        base / f"Part_{part}",
    ]
    for cand in candidates:
        if all((cand / fname).is_file() for fname in ERA5_FILENAMES):
            return cand

    expected_dir = base if data_dir is not None else base / label
    raise DataUnavailableError(
        f"ITU-R P.835-7 Annex 3 ERA5 binary maps ({', '.join(ERA5_FILENAMES)}) for Part {part} ({label}) "
        f"were not found in '{expected_dir}'. Each Annex 3 part is ~2.3 GB uncompressed (~30 GB for all 13 parts) "
        "and is not bundled with ITU-Rpy. Download the required Part zip file from "
        "https://www.itu.int/rec/R-REC-P.835-7-202408-I/en, extract P.bin, T.bin, WV.bin, and Z.bin into "
        f"'{expected_dir}' (or pass data_dir=...), and retry."
    )


def _open_era5_memmaps(period, data_dir=None):
    """Open P.bin, T.bin, WV.bin, Z.bin as read-only little-endian Fortran-ordered float32 memmaps."""
    folder = _resolve_era5_dir(period, data_dir=data_dir)
    maps = {}
    for key, fname in (("P", "P.bin"), ("T", "T.bin"), ("WV", "WV.bin"), ("Z", "Z.bin")):
        fpath = folder / fname
        size = fpath.stat().st_size
        if size != ERA5_FILE_BYTES:
            raise ValueError(
                f"Invalid ITU-R P.835-7 Annex 3 map file '{fpath}': expected {ERA5_FILE_BYTES} bytes "
                f"(Table 1: 138 x 721 x 1441 IEEE 754 float32), got {size} bytes."
            )
        maps[key] = np.memmap(
            fpath,
            dtype="<f4",
            mode="r",
            shape=(ERA5_N_LEVELS, ERA5_N_LAT, ERA5_N_LON),
            order="F",
        )
    return maps


def _normalize_era5_lat_lon(lat, lon):
    """Validate latitude in [-90, 90] and normalize finite longitude to [-180, 180]."""
    lat_f = float(lat)
    lon_f = float(lon)
    if not (-90.0 <= lat_f <= 90.0):
        raise ValueError(f"Latitude must be in [-90, 90] deg, got {lat_f}.")
    if not np.isfinite(lon_f):
        raise ValueError(f"Longitude must be finite, got {lon_f}.")
    lon_norm = 180.0 if lon_f == 180.0 else (lon_f + 180.0) % 360.0 - 180.0
    return lat_f, lon_norm


def _select_latitude_band(lat, low_val, mid_val, high_val):
    """Select low (<22 deg), mid (22..45 deg), or high (45..90 deg) band; NaN for invalid lat."""
    abs_lat = np.abs(np.asarray(lat, dtype=float))
    out = np.where(
        abs_lat < 22,
        low_val,
        np.where(abs_lat < 45, mid_val, high_val),
    )
    return np.where(np.isnan(abs_lat) | (abs_lat > 90.0), np.nan, out)


def _interp_vertical_column(h_km, z_col, t_col, p_col, wv_col):
    """Interpolate (T, P, WV) at target geometric height(s) h_km along a single 138-level column.

    Levels in Annex 3 are ordered top-down (ilevel=1 highest altitude, ilevel=138 surface),
    so columns are reversed to ascending altitude before interpolation:
    - T is interpolated linearly in geometric altitude Z.
    - P is interpolated log-linearly (hydrostatic exponential) in Z.
    - WV is interpolated log-linearly where both bounding levels are positive, and linearly otherwise.
    Values outside [Z_surface, Z_top] return NaN.
    """
    z_asc = np.asarray(z_col[::-1], dtype=np.float64)
    t_asc = np.asarray(t_col[::-1], dtype=np.float64)
    p_asc = np.asarray(p_col[::-1], dtype=np.float64)
    wv_asc = np.asarray(wv_col[::-1], dtype=np.float64)

    h_arr = np.asarray(h_km, dtype=np.float64)
    in_bounds = (h_arr >= z_asc[0]) & (h_arr <= z_asc[-1])

    idx_hi = np.clip(np.searchsorted(z_asc, h_arr, side="right"), 1, len(z_asc) - 1)
    idx_lo = idx_hi - 1

    z0 = z_asc[idx_lo]
    z1 = z_asc[idx_hi]
    dz = np.where(z1 > z0, z1 - z0, 1.0)
    w = np.clip((h_arr - z0) / dz, 0.0, 1.0)

    t_val = (1.0 - w) * t_asc[idx_lo] + w * t_asc[idx_hi]

    p0 = p_asc[idx_lo]
    p1 = p_asc[idx_hi]
    pos_p = (p0 > 0.0) & (p1 > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        p_log = np.exp((1.0 - w) * np.log(np.where(pos_p, p0, 1.0)) + w * np.log(np.where(pos_p, p1, 1.0)))
    p_lin = (1.0 - w) * p0 + w * p1
    p_val = np.where(pos_p, p_log, p_lin)

    wv0 = wv_asc[idx_lo]
    wv1 = wv_asc[idx_hi]
    pos_wv = (wv0 > 0.0) & (wv1 > 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        wv_log = np.exp((1.0 - w) * np.log(np.where(pos_wv, wv0, 1.0)) + w * np.log(np.where(pos_wv, wv1, 1.0)))
    wv_lin = (1.0 - w) * wv0 + w * wv1
    wv_val = np.where(pos_wv, wv_log, wv_lin)

    t_out = np.where(in_bounds, t_val, np.nan)
    p_out = np.where(in_bounds, p_val, np.nan)
    wv_out = np.where(in_bounds, wv_val, np.nan)
    return t_out, p_out, wv_out


class __ITU835__:
    """Class to model the ITU-R P.835 recommendation.

    Reference atmospheres for radio wave propagation calculations.

    Available versions:

       * P.835-7 (2024-08) (Current version, Annexes 1-3)
       * P.835-6 (2017-12) (Superseded)
       * P.835-5 (2012-02) (Superseded)
       * P.835-4 (2005-03) (Superseded)
       * P.835-3 (1999-10) (Superseded)
       * P.835-2 (1997-08) (Superseded)
       * P.835-1 (1994-08) (Superseded, global reference atmosphere only)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.835 recommendation.

    def __init__(self, version=7):
        if version == 7:
            self.instance = _ITU835_7()
        elif version == 6:
            self.instance = _ITU835_6()
        elif version == 5:
            self.instance = _ITU835_5()
        elif version == 4:
            self.instance = _ITU835_4()
        elif version == 3:
            self.instance = _ITU835_3()
        elif version == 2:
            self.instance = _ITU835_2()
        elif version == 1:
            self.instance = _ITU835_1()
        else:
            raise ValueError("Version " + str(version) + " is not implemented" + " for the ITU-R P.835 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def temperature(self, lat, h, season="summer"):
        return self.instance.temperature(lat, h, season)

    def pressure(self, lat, h, season="summer"):
        return self.instance.pressure(lat, h, season)

    def water_vapour_density(self, lat, h, season="summer"):
        return self.instance.water_vapour_density(lat, h, season)

    def standard_temperature(self, h, T_0):
        return self.instance.standard_temperature(h, T_0)

    def standard_pressure(self, h, T_0, P_0):
        return self.instance.standard_pressure(h, T_0, P_0)

    def standard_water_vapour_density(self, h, h_0, rho_0):
        return self.instance.standard_water_vapour_density(h, h_0, rho_0)

    def standard_water_vapour_pressure(self, h, h_0=2, rho_0=7.5):
        return self.instance.standard_water_vapour_pressure(h, h_0, rho_0)

    def era5_vertical_profile(self, lat, lon, period="annual", data_dir=None, interpolation="bilinear"):
        return self.instance.era5_vertical_profile(lat, lon, period=period, data_dir=data_dir, interpolation=interpolation)

    def era5_atmosphere(self, lat, lon, h, period="annual", data_dir=None, interpolation="bilinear"):
        return self.instance.era5_atmosphere(lat, lon, h, period=period, data_dir=data_dir, interpolation=interpolation)


class _ITU835_6:
    def __init__(self):
        self.__version__ = 6
        self.year = 2017
        self.month = 12
        self.link = "https://www.itu.int/rec/R-REC-P.835-6-201712-S/en"

    @staticmethod
    def standard_temperature(h, T_0=288.15):
        h = np.asarray(h, dtype=float)
        dT = 0.0 if T_0 is None else (np.asarray(T_0, dtype=float) - 288.15)
        with np.errstate(divide="ignore", invalid="ignore"):
            h_p = 6356.766 * h / (6356.766 + h)
            T = np.where(
                h_p <= 11,
                288.15 - 6.5 * h_p,
                np.where(
                    np.logical_and(11 < h_p, h_p <= 20),
                    216.65,
                    np.where(
                        np.logical_and(20 < h_p, h_p <= 32),
                        216.65 + (h_p - 20),
                        np.where(
                            np.logical_and(32 < h_p, h_p <= 47),
                            228.65 + 2.8 * (h_p - 32),
                            np.where(
                                np.logical_and(47 < h_p, h_p <= 51),
                                270.65,
                                np.where(
                                    np.logical_and(51 < h_p, h_p <= 71),
                                    270.65 - 2.8 * (h_p - 51),
                                    np.where(
                                        np.logical_and(71 < h_p, h < 86),
                                        214.65 - 2.0 * (h_p - 71),
                                        np.where(
                                            np.logical_and(86 <= h, h <= 91),
                                            186.8673,
                                            np.where(
                                                np.logical_and(91 < h, h <= 100),
                                                263.1905 - 76.3232 * np.sqrt(1 - ((h - 91) / 19.9429) ** 2),
                                                np.nan,
                                            ),
                                        ),
                                    ),
                                ),
                            ),
                        ),
                    ),
                ),
            )

            T = np.where(h <= -6356.766, np.nan, T)

        return T + dT

    @staticmethod
    def standard_pressure(h, T_0=288.15, P_0=1013.25):
        h = np.asarray(h, dtype=float)
        t0_is_default = T_0 is None or np.all(np.asarray(T_0, dtype=float) == 288.15)
        p0_is_default = P_0 is None or np.all(np.asarray(P_0, dtype=float) == 1013.25)
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            h_p = 6356.766 * h / (6356.766 + h)
            if t0_is_default and p0_is_default:
                P0_v, P11, P20, P32 = 1013.25, 226.3226, 54.74980, 8.680422
                P47, P51, P71 = 1.109106, 0.6694167, 0.03956649
                T0_v, T11, T20, T32 = 288.15, 216.65, 216.65, 228.65
                T47, T51, T71 = 270.65, 270.65, 214.65
                scale_86 = 1.0
            else:
                T0_v = 288.15 if T_0 is None else np.asarray(T_0, dtype=float)
                P0_v = 1013.25 if P_0 is None else np.asarray(P_0, dtype=float)
                dT = T0_v - 288.15
                T11 = 216.65 + dT
                T20 = 216.65 + dT
                T32 = 228.65 + dT
                T47 = 270.65 + dT
                T51 = 270.65 + dT
                T71 = 214.65 + dT
                P11 = P0_v * (T0_v / T11) ** (-34.1632 / 6.5)
                P20 = P11 * np.exp(-34.1632 * (20.0 - 11.0) / T11)
                P32 = P20 * (T20 / T32) ** 34.1632
                P47 = P32 * (T32 / T47) ** (34.1632 / 2.8)
                P51 = P47 * np.exp(-34.1632 * (51.0 - 47.0) / T47)
                P71 = P51 * (T51 / T71) ** (-34.1632 / 2.8)
                h_p86 = 6356.766 * 86.0 / (6356.766 + 86.0)
                P86 = P71 * (T71 / (T71 - 2.0 * (h_p86 - 71.0))) ** (-34.1632 / 2.0)
                P86_std = np.exp(
                    95.571899 - 4.011801 * 86.0 + 6.424731e-2 * 86.0**2 - 4.789660e-4 * 86.0**3 + 1.340543e-6 * 86.0**4
                )
                scale_86 = P86 / P86_std

            P = np.where(
                h_p <= 11,
                P0_v * (T0_v / (T0_v - 6.5 * h_p)) ** (-34.1632 / 6.5),
                np.where(
                    np.logical_and(11 < h_p, h_p <= 20),
                    P11 * np.exp(-34.1632 * (h_p - 11) / T11),
                    np.where(
                        np.logical_and(20 < h_p, h_p <= 32),
                        P20 * (T20 / (T20 + (h_p - 20))) ** 34.1632,
                        np.where(
                            np.logical_and(32 < h_p, h_p <= 47),
                            P32 * (T32 / (T32 + 2.8 * (h_p - 32))) ** (34.1632 / 2.8),
                            np.where(
                                np.logical_and(47 < h_p, h_p <= 51),
                                P47 * np.exp(-34.1632 * (h_p - 47) / T47),
                                np.where(
                                    np.logical_and(51 < h_p, h_p <= 71),
                                    P51 * (T51 / (T51 - 2.8 * (h_p - 51))) ** (-34.1632 / 2.8),
                                    np.where(
                                        np.logical_and(71 < h_p, h < 86),
                                        P71 * (T71 / (T71 - 2.0 * (h_p - 71))) ** (-34.1632 / 2.0),
                                        np.where(
                                            np.logical_and(86 <= h, h <= 100),
                                            scale_86
                                            * np.exp(
                                                95.571899
                                                - 4.011801 * h
                                                + 6.424731e-2 * h**2
                                                - 4.789660e-4 * h**3
                                                + 1.340543e-6 * h**4
                                            ),
                                            np.nan,
                                        ),
                                    ),
                                ),
                            ),
                        ),
                    ),
                ),
            )

            P = np.where(h <= -6356.766, np.nan, P)

        return P

    def standard_water_vapour_density(self, h, h_0=2, rho_0=7.5):
        rho = rho_0 * np.exp(-h / h_0)
        # ITU-R P.835-6 §1.2: above the level where the mixing ratio
        # e(h)/P(h) = 2e-6, the mixing ratio is assumed constant at 2e-6.
        P = self.standard_pressure(h)
        T = self.standard_temperature(h)
        rho_min = 2e-6 * P * 216.7 / T
        return np.maximum(rho, rho_min)

    def standard_water_vapour_pressure(self, h, h_0=2, rho_0=7.5):
        rho_h = self.standard_water_vapour_density(h, h_0, rho_0)
        T_h = self.standard_temperature(h)
        return rho_h * T_h / 216.7

    #  Low latitude standard atmosphere functions  (Section ITU-R P.835-6 2)  #
    @staticmethod
    def low_latitude_temperature(h):
        """Section 2 of Recommendation ITU-R P.835-6."""
        return np.where(
            np.logical_and((0 <= h), (h < 17)),
            300.4222 - 6.3533 * h + 0.005886 * h**2,
            np.where(
                np.logical_and((17 <= h), (h < 47)),
                194 + (h - 17) * 2.533,
                np.where(
                    np.logical_and((47 <= h), (h < 52)),
                    270,
                    np.where(
                        np.logical_and((52 <= h), (h < 80)),
                        270 - (h - 52) * 3.0714,
                        np.where(np.logical_and((80 <= h), (h <= 100)), 184, np.nan),
                    ),
                ),
            ),
        )

    def low_latitude_pressure(self, h):
        """Section 2 of Recommendation ITU-R P.835-6."""
        P10 = 284.8526  # Pressure at 10 km using the equation below
        P72 = 0.03136608  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1012.0306 - 109.0338 * h + 3.6316 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def low_latitude_water_vapour(h):
        """Section 2 of Recommendation ITU-R P.835-6."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            19.6542 * np.exp(-0.2313 * h_s - 0.1122 * h_s**2 + 0.01351 * h_s**3 - 0.0005923 * h_s**4),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    # Mid latitude standard atmosphere functions  (Section ITU-R P.835-6 3)
    @staticmethod
    def mid_latitude_temperature_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-6."""
        return np.where(
            np.logical_and((0 <= h), (h < 13)),
            294.9838 - 5.2159 * h - 0.07109 * h**2,
            np.where(
                np.logical_and((13 <= h), (h < 17)),
                215.15,
                np.where(
                    np.logical_and((17 <= h), (h < 47)),
                    215.15 * np.exp((h - 17) * 0.008128),
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        275,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            275 + 20 * (1 - np.exp((h - 53) * 0.06)),
                            np.where(np.logical_and((80 <= h), (h <= 100)), 175, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def mid_latitude_pressure_summer(self, h):
        """Section 3.1 of Recommendation ITU-R P.835-6."""
        P10 = 283.7096  # Pressure at 10 km using the equation below
        P72 = 0.03124022  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1012.8186 - 111.5569 * h + 3.8646 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def mid_latitude_water_vapour_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-6."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            14.3542 * np.exp(-0.4174 * h_s - 0.02290 * h_s**2 + 0.001007 * h_s**3),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    @staticmethod
    def mid_latitude_temperature_winter(h):
        """Section 3.2 of Recommendation ITU-R P.835-6."""
        return np.where(
            np.logical_and((0 <= h), (h < 10)),
            272.7241 - 3.6217 * h - 0.1759 * h**2,
            np.where(
                np.logical_and((10 <= h), (h < 33)),
                218,
                np.where(
                    np.logical_and((33 <= h), (h < 47)),
                    218 + (h - 33) * 3.3571,
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        265,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            265 - (h - 53) * 2.0370,
                            np.where(np.logical_and((80 <= h), (h <= 100)), 210, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def mid_latitude_pressure_winter(self, h):
        """Section 3.2 of Recommendation ITU-R P.835-6."""
        P10 = 258.9787  # Pressure at 10 km using the equation below
        P72 = 0.02851702  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1018.8627 - 124.2954 * h + 4.8307 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.155 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def mid_latitude_water_vapour_winter(h):
        """Section 3.2 of Recommendation ITU-R P.835-6."""
        h_s = np.clip(h, 0.0, 10.0)
        return np.where(
            np.logical_and(0 <= h, h <= 10),
            3.4742 * np.exp(-0.2697 * h_s - 0.03604 * h_s**2 + 0.0004489 * h_s**3),
            np.where(np.logical_and(10 < h, h <= 100), 0.0, np.nan),
        )

    #  High latitude standard atmosphere functions  (Section ITU-R P.835-6 4)  #
    @staticmethod
    def high_latitude_temperature_summer(h):
        """Section 4.1 of Recommendation ITU-R P.835-6."""
        return np.where(
            np.logical_and((0 <= h), (h < 10)),
            286.8374 - 4.7805 * h - 0.1402 * h**2,
            np.where(
                np.logical_and((10 <= h), (h < 23)),
                225,
                np.where(
                    np.logical_and((23 <= h), (h < 48)),
                    225 * np.exp((h - 23) * 0.008317),
                    np.where(
                        np.logical_and((48 <= h), (h < 53)),
                        277,
                        np.where(
                            np.logical_and((53 <= h), (h < 79)),
                            277 - (h - 53) * 4.0769,
                            np.where(np.logical_and((79 <= h), (h <= 100)), 171, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def high_latitude_pressure_summer(self, h):
        """Section 4.1 of Recommendation ITU-R P.835-6."""
        P10 = 269.6138  # Pressure at 10 km using the equation below
        P72 = 0.04582115  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1008.0278 - 113.2494 * h + 3.9408 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.140 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def high_latitude_water_vapour_summer(h):
        """Section 4.1 of Recommendation ITU-R P.835-6."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            8.988 * np.exp(-0.3614 * h_s - 0.005402 * h_s**2 - 0.001955 * h_s**3),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    @staticmethod
    def high_latitude_temperature_winter(h):
        """Section 4.2 of Recommendation ITU-R P.835-6."""
        return np.where(
            np.logical_and((0 <= h), (h < 8.5)),
            257.4345 + 2.3474 * h - 1.5479 * h**2 + 0.08473 * h**3,
            np.where(
                np.logical_and((8.5 <= h), (h < 30)),
                217.5,
                np.where(
                    np.logical_and((30 <= h), (h < 50)),
                    217.5 + (h - 30) * 2.125,
                    np.where(
                        np.logical_and((50 <= h), (h < 54)),
                        260,
                        np.where(np.logical_and((54 <= h), (h <= 100)), 260 - (h - 54) * 1.667, np.nan),
                    ),
                ),
            ),
        )

    def high_latitude_pressure_winter(self, h):
        """Section 4.2 of Recommendation ITU-R P.835-6."""
        P10 = 243.8718  # Pressure at 10 km using the equation below
        P72 = 0.02685355  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1010.8828 - 122.2411 * h + 4.554 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.150 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def high_latitude_water_vapour_winter(h):
        """Section 4.2 of Recommendation ITU-R P.835-6."""
        h_s = np.clip(h, 0.0, 10.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1.2319 * np.exp(0.07481 * h_s - 0.0981 * h_s**2 + 0.00281 * h_s**3),
            np.where(np.logical_and(10 < h, h <= 100), 0.0, np.nan),
        )

    def temperature(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-6."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_summer(h),
                self.high_latitude_temperature_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_winter(h),
                self.high_latitude_temperature_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def pressure(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-6."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_summer(h),
                self.high_latitude_pressure_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_winter(h),
                self.high_latitude_pressure_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def water_vapour_density(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-6."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_summer(h),
                self.high_latitude_water_vapour_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_winter(h),
                self.high_latitude_water_vapour_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    @staticmethod
    def era5_vertical_profile(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.835-6 does not include Annex 3 ERA5 global vertical profiles.")

    @staticmethod
    def era5_atmosphere(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.835-6 does not include Annex 3 ERA5 global vertical profiles.")


class _ITU835_7(_ITU835_6):
    """Implementation of Recommendation ITU-R P.835-7 (2024-08), Annexes 1, 2, and 3."""

    def __init__(self):
        super().__init__()
        self.__version__ = 7
        self.year = 2024
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.835-7-202408-I/en"

    @staticmethod
    def mid_latitude_temperature_summer(h):
        """Annex 2 §1.2.1 of Recommendation ITU-R P.835-7 (Eqs. 12a-12f)."""
        return np.where(
            np.logical_and((0 <= h), (h < 13)),
            294.9838 - 5.2159 * h - 0.07109 * h**2,
            np.where(
                np.logical_and((13 <= h), (h < 17)),
                215.15,
                np.where(
                    np.logical_and((17 <= h), (h < 47)),
                    215.15 * np.exp((h - 17) * 0.008128),
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        275,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            275 + 111.57755 * (1 - np.exp(0.0237 * (h - 53))),
                            np.where(np.logical_and((80 <= h), (h <= 100)), 175, np.nan),
                        ),
                    ),
                ),
            ),
        )

    @staticmethod
    def _interpolate_latitude(lat, low_val, mid_val, high_val):
        """Linearly interpolate seasonal reference profiles by latitude per P.835-7 Annex 2 §1."""
        abs_lat = np.abs(np.asarray(lat, dtype=float))
        w_low_mid = np.clip((abs_lat - 15.0) / 30.0, 0.0, 1.0)
        w_mid_high = np.clip((abs_lat - 45.0) / 15.0, 0.0, 1.0)
        out = np.where(
            abs_lat <= 15.0,
            low_val,
            np.where(
                abs_lat < 45.0,
                (1.0 - w_low_mid) * low_val + w_low_mid * mid_val,
                np.where(
                    abs_lat < 60.0,
                    (1.0 - w_mid_high) * mid_val + w_mid_high * high_val,
                    high_val,
                ),
            ),
        )
        return np.where(np.isnan(abs_lat) | (abs_lat > 90.0), np.nan, out)

    def temperature(self, lat, h, season="summer"):
        """Annex 2 of Recommendation ITU-R P.835-7."""
        if season == "summer":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_summer(h),
                self.high_latitude_temperature_summer(h),
            )
        if season == "winter":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_winter(h),
                self.high_latitude_temperature_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def pressure(self, lat, h, season="summer"):
        """Annex 2 of Recommendation ITU-R P.835-7."""
        if season == "summer":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_summer(h),
                self.high_latitude_pressure_summer(h),
            )
        if season == "winter":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_winter(h),
                self.high_latitude_pressure_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def water_vapour_density(self, lat, h, season="summer"):
        """Annex 2 of Recommendation ITU-R P.835-7."""
        if season == "summer":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_summer(h),
                self.high_latitude_water_vapour_summer(h),
            )
        if season == "winter":
            return self._interpolate_latitude(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_winter(h),
                self.high_latitude_water_vapour_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    @staticmethod
    def _era5_grid_corners(lat, lon, interpolation):
        """Return list of (ilat0_based, ilon0_based, weight) tuples for an Annex 3 query."""
        lat_norm, lon_norm = _normalize_era5_lat_lon(lat, lon)
        lat_f = (lat_norm + 90.0) / ERA5_STEP_DEG
        lon_f = (lon_norm + 180.0) / ERA5_STEP_DEG

        interp = interpolation.strip().lower()
        if interp == "nearest":
            ilat = int(np.clip(np.rint(lat_f), 0, ERA5_N_LAT - 1))
            ilon = int(np.clip(np.rint(lon_f), 0, ERA5_N_LON - 1))
            return [(ilat, ilon, 1.0)]
        if interp != "bilinear":
            raise ValueError(f"Unsupported interpolation mode {interpolation!r}; expected 'bilinear' or 'nearest'.")

        ilat0 = min(int(np.floor(lat_f)), ERA5_N_LAT - 2)
        ilon0 = min(int(np.floor(lon_f)), ERA5_N_LON - 2)
        fy = lat_f - ilat0
        fx = lon_f - ilon0

        corners = [
            (ilat0, ilon0, (1.0 - fy) * (1.0 - fx)),
            (ilat0 + 1, ilon0, fy * (1.0 - fx)),
            (ilat0, ilon0 + 1, (1.0 - fy) * fx),
            (ilat0 + 1, ilon0 + 1, fy * fx),
        ]
        return [(i, j, w) for i, j, w in corners if w > 0.0]

    @classmethod
    def era5_vertical_profile(cls, lat, lon, period="annual", data_dir=None, interpolation="bilinear"):
        """Return 138-level ERA5 (Z, P, T, WV) vertical profile per ITU-R P.835-7 Annex 3."""
        corners = cls._era5_grid_corners(lat, lon, interpolation)
        maps = _open_era5_memmaps(period, data_dir=data_dir)
        z = np.zeros(ERA5_N_LEVELS, dtype=np.float64)
        p = np.zeros(ERA5_N_LEVELS, dtype=np.float64)
        t = np.zeros(ERA5_N_LEVELS, dtype=np.float64)
        wv = np.zeros(ERA5_N_LEVELS, dtype=np.float64)
        for ilat, ilon, w in corners:
            z += w * np.asarray(maps["Z"][:, ilat, ilon], dtype=np.float64)
            p += w * np.asarray(maps["P"][:, ilat, ilon], dtype=np.float64)
            t += w * np.asarray(maps["T"][:, ilat, ilon], dtype=np.float64)
            wv += w * np.asarray(maps["WV"][:, ilat, ilon], dtype=np.float64)
        return z, p, t, wv

    @classmethod
    def era5_atmosphere(cls, lat, lon, h, period="annual", data_dir=None, interpolation="bilinear"):
        """Evaluate (T, P, WV) at target geometric altitude(s) h from Annex 3 ERA5 profiles."""
        corners = cls._era5_grid_corners(lat, lon, interpolation)
        maps = _open_era5_memmaps(period, data_dir=data_dir)
        h_arr = np.asarray(h, dtype=np.float64)
        t_out = np.zeros_like(h_arr, dtype=np.float64)
        p_out = np.zeros_like(h_arr, dtype=np.float64)
        wv_out = np.zeros_like(h_arr, dtype=np.float64)
        for ilat, ilon, w in corners:
            t_c, p_c, wv_c = _interp_vertical_column(
                h_arr,
                maps["Z"][:, ilat, ilon],
                maps["T"][:, ilat, ilon],
                maps["P"][:, ilat, ilon],
                maps["WV"][:, ilat, ilon],
            )
            t_out = t_out + w * t_c
            p_out = p_out + w * p_c
            wv_out = wv_out + w * wv_c
        return t_out, p_out, wv_out


class _ITU835_5:
    def __init__(self):
        self.__version__ = 5
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.835-5-201202-S/en"

    @staticmethod
    def standard_temperature(h, T_0=288.15):
        """ """
        H = np.array([0, 11, 20, 32, 47, 51, 71, 85])
        dT_layers = np.array([0, -71.5, -71.5, -59.5, -17.5, -17.5, -73.5, -101.5])
        h_arr = np.asarray(h, dtype=float)
        T_0_arr = np.asarray(T_0, dtype=float)

        return np.interp(h_arr, H, dT_layers) + T_0_arr

    @staticmethod
    def standard_pressure(h, T_0=288.15, P_0=1013.25):
        """ """
        H = [0, 11, 20, 32, 47, 51, 71, 85]
        L = [-6.5, 0, 1, 2.8, 0, -2.8, -2]
        dT_layers = [0.0, -71.5, -71.5, -59.5, -17.5, -17.5, -73.5, -101.5]

        h_arr = np.asarray(h, dtype=float)
        T_0_arr = np.asarray(T_0, dtype=float)
        P_0_arr = np.asarray(P_0, dtype=float)
        h_b, t0_b, p0_b = np.broadcast_arrays(h_arr, T_0_arr, P_0_arr)

        is_scalar = h_arr.ndim == 0 and T_0_arr.ndim == 0 and P_0_arr.ndim == 0
        if h_b.size == 0:
            return np.empty(h_b.shape, dtype=float)

        T = [t0_b + dT for dT in dT_layers]
        P = [p0_b]
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            for i in range(7):
                if L[i] != 0:
                    P.append(P[i] * (T[i] / (T[i] + L[i] * (H[i + 1] - H[i]))) ** (34.163 / L[i]))
                else:
                    P.append(P[i] * np.exp(-34.163 * (H[i + 1] - H[i]) / T[i]))

            ret = p0_b.astype(float, copy=True)
            for i in range(7):
                in_layer = (h_b > H[i]) & (h_b <= H[i + 1])
                if L[i] != 0:
                    layer_p = P[i] * (T[i] / (T[i] + L[i] * (h_b - H[i]))) ** (34.163 / L[i])
                else:
                    layer_p = P[i] * np.exp(-34.163 * (h_b - H[i]) / T[i])
                ret = np.where(in_layer, layer_p, ret)

        ret = np.where(~np.isfinite(h_b) | (h_b > 85.0), np.nan, ret)
        if is_scalar:
            return float(ret)
        return ret

    def standard_water_vapour_density(self, h, h_0=2, rho_0=7.5):
        """ """
        rho = rho_0 * np.exp(-h / h_0)
        # ITU-R P.835-5 §1.2: above the level where the mixing ratio
        # e(h)/P(h) = 2e-6, the mixing ratio is assumed constant at 2e-6.
        P = self.standard_pressure(h)
        T = self.standard_temperature(h)
        rho_min = 2e-6 * P * 216.7 / T
        return np.maximum(rho, rho_min)

    def standard_water_vapour_pressure(self, h, h_0=2, rho_0=7.5):
        """ """
        rho_h = self.standard_water_vapour_density(h, h_0, rho_0)
        T_h = self.standard_temperature(h)
        return rho_h * T_h / 216.7

    #  Low latitude standard atmosphere functions  (Section ITU-R P.835 5-2)  #
    @staticmethod
    def low_latitude_temperature(h):
        """Section 2 of Recommendation ITU-R P.835-5."""
        return np.where(
            np.logical_and((0 <= h), (h < 17)),
            300.4222 - 6.3533 * h + 0.005886 * h**2,
            np.where(
                np.logical_and((17 <= h), (h < 47)),
                194 + (h - 17) * 2.533,
                np.where(
                    np.logical_and((47 <= h), (h < 52)),
                    270,
                    np.where(
                        np.logical_and((52 <= h), (h < 80)),
                        270 - (h - 52) * 3.0714,
                        np.where(np.logical_and((80 <= h), (h <= 100)), 184, np.nan),
                    ),
                ),
            ),
        )

    def low_latitude_pressure(self, h):
        """Section 2 of Recommendation ITU-R P.835-5."""
        P10 = 284.8526  # Pressure at 10 km using the equation below
        P72 = 0.03136608  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1012.0306 - 109.0338 * h + 3.6316 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def low_latitude_water_vapour(h):
        """Section 2 of Recommendation ITU-R P.835-5."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            19.6542 * np.exp(-0.2313 * h_s - 0.1122 * h_s**2 + 0.01351 * h_s**3 - 0.0005923 * h_s**4),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    # Mid latitude standard atmosphere functions  (Section ITU-R P.835-5 3)
    @staticmethod
    def mid_latitude_temperature_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-5."""
        return np.where(
            np.logical_and((0 <= h), (h < 13)),
            294.9838 - 5.2159 * h - 0.07109 * h**2,
            np.where(
                np.logical_and((13 <= h), (h < 17)),
                215.15,
                np.where(
                    np.logical_and((17 <= h), (h < 47)),
                    215.15 * np.exp((h - 17) * 0.008128),
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        275,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            275 + 20 * (1 - np.exp((h - 53) * 0.06)),
                            np.where(np.logical_and((80 <= h), (h <= 100)), 175, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def mid_latitude_pressure_summer(self, h):
        """Section 3.1 of Recommendation ITU-R P.835-5."""
        P10 = 283.7096  # Pressure at 10 km using the equation below
        P72 = 0.031240222  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1012.8186 - 111.5569 * h + 3.8646 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def mid_latitude_water_vapour_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-5."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            14.3542 * np.exp(-0.4174 * h_s - 0.02290 * h_s**2 + 0.001007 * h_s**3),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    @staticmethod
    def mid_latitude_temperature_winter(h):
        """Section 3.2 of Recommendation ITU-R P.835-5."""
        return np.where(
            np.logical_and((0 <= h), (h < 10)),
            272.7241 - 3.6217 * h - 0.1759 * h**2,
            np.where(
                np.logical_and((10 <= h), (h < 33)),
                218,
                np.where(
                    np.logical_and((33 <= h), (h < 47)),
                    218 + (h - 33) * 3.3571,
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        265,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            265 - (h - 53) * 2.0370,
                            np.where(np.logical_and((80 <= h), (h <= 100)), 210, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def mid_latitude_pressure_winter(self, h):
        """Section 3.2 of Recommendation ITU-R P.835-5."""
        P10 = 258.9787  # Pressure at 10 km using the equation below
        P72 = 0.02851702  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1018.8627 - 124.2954 * h + 4.8307 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.155 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def mid_latitude_water_vapour_winter(h):
        """Section 3.2 of Recommendation ITU-R P.835-5."""
        h_s = np.clip(h, 0.0, 10.0)
        return np.where(
            np.logical_and(0 <= h, h <= 10),
            3.4742 * np.exp(-0.2697 * h_s - 0.03604 * h_s**2 + 0.0004489 * h_s**3),
            np.where(np.logical_and(10 < h, h <= 100), 0.0, np.nan),
        )

    #  High latitude standard atmosphere functions  (Section ITU-R P.835-5 4)  #
    @staticmethod
    def high_latitude_temperature_summer(h):
        """Section 4.1 of Recommendation ITU-R P.835-5."""
        return np.where(
            np.logical_and((0 <= h), (h < 10)),
            286.8374 - 4.7805 * h - 0.1402 * h**2,
            np.where(
                np.logical_and((10 <= h), (h < 23)),
                225,
                np.where(
                    np.logical_and((23 <= h), (h < 48)),
                    225 * np.exp((h - 23) * 0.008317),
                    np.where(
                        np.logical_and((48 <= h), (h < 53)),
                        277,
                        np.where(
                            np.logical_and((53 <= h), (h < 79)),
                            277 - (h - 53) * 4.0769,
                            np.where(np.logical_and((79 <= h), (h <= 100)), 171, np.nan),
                        ),
                    ),
                ),
            ),
        )

    def high_latitude_pressure_summer(self, h):
        """Section 4.1 of Recommendation ITU-R P.835-5."""
        P10 = 269.6138  # Pressure at 10 km using the equation below
        P72 = 0.04582115  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1008.0278 - 113.2494 * h + 3.9408 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.140 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.165 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def high_latitude_water_vapour_summer(h):
        """Section 4.1 of Recommendation ITU-R P.835-5."""
        h_s = np.clip(h, 0.0, 15.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 15)),
            8.988 * np.exp(-0.3614 * h_s - 0.005402 * h_s**2 - 0.001955 * h_s**3),
            np.where(np.logical_and(15 < h, h <= 100), 0.0, np.nan),
        )

    @staticmethod
    def high_latitude_temperature_winter(h):
        """Section 4.2 of Recommendation ITU-R P.835-5."""
        return np.where(
            np.logical_and((0 <= h), (h < 8.5)),
            257.4345 + 2.3474 * h - 1.5479 * h**2 + 0.08473 * h**3,
            np.where(
                np.logical_and((8.5 <= h), (h < 30)),
                217.5,
                np.where(
                    np.logical_and((30 <= h), (h < 50)),
                    217.5 + (h - 30) * 2.125,
                    np.where(
                        np.logical_and((50 <= h), (h < 54)),
                        260,
                        np.where(np.logical_and((54 <= h), (h <= 100)), 260 - (h - 54) * 1.667, np.nan),
                    ),
                ),
            ),
        )

    def high_latitude_pressure_winter(self, h):
        """Section 4.2 of Recommendation ITU-R P.835-5."""
        P10 = 243.8718  # Pressure at 10 km using the equation below
        P72 = 0.02685355  # Pressure at 72 km using the equation below
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1010.8828 - 122.2411 * h + 4.554 * h**2,
            np.where(
                np.logical_and((10 < h), (h <= 72)),
                P10 * np.exp(-0.147 * (h - 10)),
                np.where(np.logical_and((72 < h), (h <= 100)), P72 * np.exp(-0.150 * (h - 72)), np.nan),
            ),
        )

    @staticmethod
    def high_latitude_water_vapour_winter(h):
        """Section 4.2 of Recommendation ITU-R P.835-5."""
        h_s = np.clip(h, 0.0, 10.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            1.2319 * np.exp(0.07481 * h_s - 0.0981 * h_s**2 + 0.00281 * h_s**3),
            np.where(np.logical_and(10 < h, h <= 100), 0.0, np.nan),
        )

    def temperature(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-5."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_summer(h),
                self.high_latitude_temperature_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_temperature(h),
                self.mid_latitude_temperature_winter(h),
                self.high_latitude_temperature_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def pressure(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-5."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_summer(h),
                self.high_latitude_pressure_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_pressure(h),
                self.mid_latitude_pressure_winter(h),
                self.high_latitude_pressure_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def water_vapour_density(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-5."""
        if season == "summer":
            return _select_latitude_band(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_summer(h),
                self.high_latitude_water_vapour_summer(h),
            )
        if season == "winter":
            return _select_latitude_band(
                lat,
                self.low_latitude_water_vapour(h),
                self.mid_latitude_water_vapour_winter(h),
                self.high_latitude_water_vapour_winter(h),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    @staticmethod
    def era5_vertical_profile(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.835-5 does not include Annex 3 ERA5 global vertical profiles.")

    @staticmethod
    def era5_atmosphere(*args, **kwargs):
        raise NotImplementedError("Recommendation ITU-R P.835-5 does not include Annex 3 ERA5 global vertical profiles.")


class _ITU835_4(_ITU835_5):
    """Implementation of Recommendation ITU-R P.835-4 (2005-03), Annex 1."""

    def __init__(self):
        super().__init__()
        self.__version__ = 4
        self.year = 2005
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.835-4-200503-S/en"

    @staticmethod
    def mid_latitude_temperature_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-4."""
        return np.where(
            np.logical_and((0 <= h), (h < 13)),
            294.9838 - 5.2159 * h - 0.07109 * h**2,
            np.where(
                np.logical_and((13 <= h), (h < 17)),
                215.5,
                np.where(
                    np.logical_and((17 <= h), (h < 47)),
                    215.5 * np.exp((h - 17) * 0.008128),
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        275,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            275 + 20 * (1 - np.exp((h - 53) * 0.06)),
                            np.where(np.logical_and((80 <= h), (h <= 100)), 175, np.nan),
                        ),
                    ),
                ),
            ),
        )

    @staticmethod
    def mid_latitude_water_vapour_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-4."""
        h_s = np.clip(h, 0.0, 10.0)
        return np.where(
            np.logical_and((0 <= h), (h <= 10)),
            14.3542 * np.exp(-0.4174 * h_s - 0.02290 * h_s**2 + 0.001007 * h_s**3),
            np.where(np.logical_and(10 < h, h <= 100), 0.0, np.nan),
        )


class _ITU835_3(_ITU835_4):
    """Implementation of Recommendation ITU-R P.835-3 (1999-10), Annex 1."""

    def __init__(self):
        super().__init__()
        self.__version__ = 3
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.835-3-199910-S/en"


class _ITU835_2(_ITU835_3):
    """Implementation of Recommendation ITU-R P.835-2 (1997-08), Annex 1."""

    def __init__(self):
        super().__init__()
        self.__version__ = 2
        self.year = 1997
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.835-2-199708-S/en"

    @staticmethod
    def mid_latitude_temperature_summer(h):
        """Section 3.1 of Recommendation ITU-R P.835-2."""
        # Note: P.835-2 (both EN and FR PDFs) published `+ 0.07109 * h**2` for 0 <= h <= 13 km,
        # which was corrected to `- 0.07109 * h**2` in P.835-3.
        return np.where(
            np.logical_and((0 <= h), (h < 13)),
            294.9838 - 5.2159 * h + 0.07109 * h**2,
            np.where(
                np.logical_and((13 <= h), (h < 17)),
                215.5,
                np.where(
                    np.logical_and((17 <= h), (h < 47)),
                    215.5 * np.exp((h - 17) * 0.008128),
                    np.where(
                        np.logical_and((47 <= h), (h < 53)),
                        275,
                        np.where(
                            np.logical_and((53 <= h), (h < 80)),
                            275 + 20 * (1 - np.exp((h - 53) * 0.06)),
                            np.where(np.logical_and((80 <= h), (h <= 100)), 175, np.nan),
                        ),
                    ),
                ),
            ),
        )

    @staticmethod
    def high_latitude_temperature_summer(h):
        """Section 4.1 of Recommendation ITU-R P.835-2."""
        # Note: P.835-2 (both EN and FR PDFs) published `225 + exp[(h - 23) * 0.008317]` for
        # 23 <= h <= 48 km, which was corrected to `225 * exp[...]` in P.835-3.
        return np.where(
            np.logical_and((0 <= h), (h < 10)),
            286.8374 - 4.7805 * h - 0.1402 * h**2,
            np.where(
                np.logical_and((10 <= h), (h < 23)),
                225,
                np.where(
                    np.logical_and((23 <= h), (h < 48)),
                    225 + np.exp((h - 23) * 0.008317),
                    np.where(
                        np.logical_and((48 <= h), (h < 53)),
                        277,
                        np.where(
                            np.logical_and((53 <= h), (h < 79)),
                            277 - (h - 53) * 4.0769,
                            np.where(np.logical_and((79 <= h), (h <= 100)), 171, np.nan),
                        ),
                    ),
                ),
            ),
        )


class _ITU835_1(_ITU835_5):
    """Implementation of Recommendation ITU-R P.835-1 (1994-08), Annex 1.

    ITU-R PN.835-1 defines only the mean annual global reference atmosphere
    (Annex 1 §§1-3). Latitude-dependent seasonal reference atmospheres were
    introduced in ITU-R P.835-2.
    """

    def __init__(self):
        super().__init__()
        self.__version__ = 1
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.835-1-199408-S/en"

    def temperature(self, lat, h, season="summer"):
        raise NotImplementedError(
            "Latitude-dependent seasonal reference atmospheres are only available in ITU-R P.835-2 and later."
        )

    def pressure(self, lat, h, season="summer"):
        raise NotImplementedError(
            "Latitude-dependent seasonal reference atmospheres are only available in ITU-R P.835-2 and later."
        )

    def water_vapour_density(self, lat, h, season="summer"):
        raise NotImplementedError(
            "Latitude-dependent seasonal reference atmospheres are only available in ITU-R P.835-2 and later."
        )


__model = __ITU835__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.835 recommendation currently being used.

    This function changes the model used for the ITU-R P.835 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 7: Activates Recommendation ITU-R P.835-7 (2024-08) (Current version, Annexes 1-3)
          * 6: Activates Recommendation ITU-R P.835-6 (2017-12) (Superseded)
          * 5: Activates Recommendation ITU-R P.835-5 (2012-02) (Superseded)
          * 4: Activates Recommendation ITU-R P.835-4 (2005-03) (Superseded)
          * 3: Activates Recommendation ITU-R P.835-3 (1999-10) (Superseded)
          * 2: Activates Recommendation ITU-R P.835-2 (1997-08) (Superseded)
          * 1: Activates Recommendation ITU-R P.835-1 (1994-08) (Superseded, global reference atmosphere only)
    """
    global __model
    __model = __ITU835__(new_version)


def get_version() -> int:
    """The version of the model currently in use for the ITU-R P.835 recommendation.

    Obtain the version of the ITU-R P.835 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.835 recommendation being used.
    """
    return __model.__version__


def temperature(lat: NumberLike, h: NumberLike, season: Season = "summer") -> u.Quantity:
    """Determine the temperature at a given latitude and height.

    Method to determine the temperature as a function of altitude and latitude,
    for calculating gaseous attenuation along an Earth-space path. This method
    is recommended when more reliable local data are not available. Available
    in ITU-R P.835-2 and later (raises ``NotImplementedError`` for P.835-1).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    h : number or Quantity
        Height (km).
    season : string, optional
        Season of the year (available values: ``'summer'`` and ``'winter'``).
        Default is ``'summer'``.

    Returns
    -------
    T : Quantity
        Temperature (K).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    h = prepare_quantity(h, u.km, "Height")
    val = __model.temperature(lat, h, season)
    return prepare_output_array(val, type_output) * u.Kelvin


def pressure(lat: NumberLike, h: NumberLike, season: Season = "summer") -> u.Quantity:
    """Determine the atmospheric pressure at a given latitude and height.

    Method to determine the pressure as a function of altitude and latitude,
    for calculating gaseous attenuation along an Earth-space path.
    This method is recommended when more reliable local data are not available.
    Available in ITU-R P.835-2 and later (raises ``NotImplementedError`` for P.835-1).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    h : number or Quantity
        Height (km).
    season : string, optional
        Season of the year (available values: ``'summer'`` and ``'winter'``).
        Default is ``'summer'``.

    Returns
    -------
    P : Quantity
        Pressure (hPa).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    h = prepare_quantity(h, u.km, "Height")
    val = __model.pressure(lat, h, season)
    return prepare_output_array(val, type_output) * u.hPa


def water_vapour_density(lat: NumberLike, h: NumberLike, season: Season = "summer") -> u.Quantity:
    """Determine the water vapour density at a given latitude and height.

    Method to determine the water-vapour density as a
    function of altitude and latitude, for calculating gaseous attenuation
    along an Earth-space path. This method is recommended when more reliable
    local data are not available. Available in ITU-R P.835-2 and later
    (raises ``NotImplementedError`` for P.835-1).

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    h : number or Quantity
        Height (km).
    season : string, optional
        Season of the year (available values: ``'summer'`` and ``'winter'``).
        Default is ``'summer'``.

    Returns
    -------
    rho : Quantity
        Water vapour density (g/m^3).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(prepare_quantity(lat, u.deg, "Latitude"))
    h = prepare_quantity(h, u.km, "Height")
    val = __model.water_vapour_density(lat, h, season)
    return prepare_output_array(val, type_output) * u.g / u.m**3


def standard_temperature(h: NumberLike, T_0: NumberLike = 288.15) -> u.Quantity:
    """Determine the standard temperature at a given height.

    Method to compute the temperature of a standard atmosphere at
    a given height. The reference standard atmosphere is based on the United
    States Standard Atmosphere, 1976, in which the atmosphere is divided into
    seven successive layers showing linear variation of temperature with
    height.

    Parameters
    ----------
    h : number or Quantity
        Height (km).
    T_0 : number or Quantity, optional
        Surface temperature (K). Default is 288.15 K.

    Returns
    -------
    T : Quantity
        Temperature (K).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """

    type_output = get_input_type(h)
    h = prepare_quantity(h, u.km, "Height")
    T_0 = prepare_quantity(T_0, u.Kelvin, "Surface temperature")
    val = __model.standard_temperature(h, T_0)
    return prepare_output_array(val, type_output) * u.Kelvin


def standard_pressure(h: NumberLike, T_0: NumberLike = 288.15, P_0: NumberLike = 1013.25) -> u.Quantity:
    """Determine the standard pressure at a given height.

    Method to compute the total atmospheric pressure of a standard atmosphere
    at a given height.

    The reference standard atmosphere is based on the United States Standard
    Atmosphere, 1976, in which the atmosphere is divided into seven successive
    layers showing linear variation of temperature with height.

    Parameters
    ----------
    h : number or Quantity
        Height (km).
    T_0 : number or Quantity, optional
        Surface temperature (K). Default is 288.15 K.
    P_0 : number or Quantity, optional
        Surface pressure (hPa). Default is 1013.25 hPa.

    Returns
    -------
    P : Quantity
        Pressure (hPa).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """

    type_output = get_input_type(h)
    h = prepare_quantity(h, u.km, "Height")
    T_0 = prepare_quantity(T_0, u.Kelvin, "Surface temperature")
    P_0 = prepare_quantity(P_0, u.hPa, "Surface pressure")
    val = __model.standard_pressure(h, T_0, P_0)
    return prepare_output_array(val, type_output) * u.hPa


def standard_water_vapour_density(h: NumberLike, h_0: NumberLike = 2, rho_0: NumberLike = 7.5) -> u.Quantity:
    """Determine the standard water vapour density at a given height.

    The reference standard atmosphere is based on the United States Standard
    Atmosphere, 1976, in which the atmosphere is divided into seven successive
    layers showing linear variation of temperature with height.

    Parameters
    ----------
    h : number or Quantity
        Height (km).
    h_0 : number or Quantity, optional
        Scale height (km). Default is 2 km.
    rho_0 : number or Quantity, optional
        Surface water vapour density (g/m^3). Default is 7.5 g/m^3.

    Returns
    -------
    rho : Quantity
        Water vapour density (g/m^3).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """

    type_output = get_input_type(h)
    h = prepare_quantity(h, u.km, "Height")
    h_0 = prepare_quantity(h_0, u.km, "Scale height")
    rho_0 = prepare_quantity(rho_0, u.g / u.m**3, "Surface water vapour density")
    val = __model.standard_water_vapour_density(h, h_0, rho_0)
    return prepare_output_array(val, type_output) * u.g / u.m**3


def standard_water_vapour_pressure(h: NumberLike, h_0: NumberLike = 2, rho_0: NumberLike = 7.5) -> u.Quantity:
    """Determine the standard water vapour pressure at a given height.

    The reference standard atmosphere is based on the United States Standard
    Atmosphere, 1976, in which the atmosphere is divided into seven successive
    layers showing linear variation of temperature with height.

    Parameters
    ----------
    h : number or Quantity
        Height (km).
    h_0 : number or Quantity, optional
        Scale height (km). Default is 2 km.
    rho_0 : number or Quantity, optional
        Surface water vapour density (g/m^3). Default is 7.5 g/m^3.

    Returns
    -------
    e : Quantity
        Water vapour pressure (hPa).

    References
    ----------
    [1] Reference Standard Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """

    type_output = get_input_type(h)
    h = prepare_quantity(h, u.km, "Height")
    h_0 = prepare_quantity(h_0, u.km, "Scale height")
    rho_0 = prepare_quantity(rho_0, u.g / u.m**3, "Surface water vapour density")
    val = __model.standard_water_vapour_pressure(h, h_0, rho_0)
    return prepare_output_array(val, type_output) * u.hPa


def geometric_to_geopotential_height(h: NumberLike) -> u.Quantity:
    """Convert geometric height above mean sea level to geopotential height.

    Implements Equation (1a) of Recommendation ITU-R P.835-7 Annex 1:
    ``H = 6356.766 * Z / (6356.766 + Z)``.

    Parameters
    ----------
    h : number, sequence, numpy.ndarray, or Quantity
        Geometric height above mean sea level (km).

    Returns
    -------
    h_p : Quantity
        Geopotential height above mean sea level (km).

    References
    ----------
    [1] Reference Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """
    type_output = get_input_type(h)
    z = np.asarray(prepare_quantity(h, u.km, "Geometric height"), dtype=float)
    val = 6356.766 * z / (6356.766 + z)
    return prepare_output_array(val, type_output) * u.km


def geopotential_to_geometric_height(h_p: NumberLike) -> u.Quantity:
    """Convert geopotential height above mean sea level to geometric height.

    Implements Equation (1b) of Recommendation ITU-R P.835-7 Annex 1:
    ``Z = 6356.766 * H / (6356.766 - H)``.

    Parameters
    ----------
    h_p : number, sequence, numpy.ndarray, or Quantity
        Geopotential height above mean sea level (km).

    Returns
    -------
    h : Quantity
        Geometric height above mean sea level (km).

    References
    ----------
    [1] Reference Atmospheres:
    https://www.itu.int/rec/R-REC-P.835/en
    """
    type_output = get_input_type(h_p)
    h_arr = np.asarray(prepare_quantity(h_p, u.km, "Geopotential height"), dtype=float)
    val = 6356.766 * h_arr / (6356.766 - h_arr)
    return prepare_output_array(val, type_output) * u.km


def era5_byte_offset(ilevel: int, lat: ScalarLike, lon: ScalarLike) -> int:
    """Compute the 1-based byte offset ``ipos`` in an Annex 3 ERA5 binary file.

    Implements Equations (24) to (27) of Recommendation ITU-R P.835-7 Annex 3
    for IEEE 754 little-endian single-precision binary maps (``P.bin``,
    ``T.bin``, ``WV.bin``, ``Z.bin``).

    Parameters
    ----------
    ilevel : int
        Altitude level index in ``1..138`` (``1`` = top altitude,
        ``138`` = ERA5 surface altitude).
    lat : number or Quantity
        Latitude grid point in ``[-90, 90]`` deg on the 0.25 deg grid.
    lon : number or Quantity
        Longitude grid point in ``[-180, 180]`` deg on the 0.25 deg grid.

    Returns
    -------
    ipos : int
        1-based starting byte position in ``1..573506469``.

    References
    ----------
    [1] Reference Atmospheres (Recommendation ITU-R P.835-7, Annex 3):
    https://www.itu.int/rec/R-REC-P.835-7-202408-I/en
    """
    lvl = int(ilevel)
    if not (1 <= lvl <= ERA5_N_LEVELS):
        raise ValueError(f"ilevel must be in 1..{ERA5_N_LEVELS}, got {ilevel}.")
    lat_v = float(prepare_quantity(lat, u.deg, "Latitude"))
    lon_v = float(prepare_quantity(lon, u.deg, "Longitude"))
    if not (-90.0 <= lat_v <= 90.0):
        raise ValueError(f"Latitude must be in [-90, 90] deg, got {lat_v}.")
    if not (-180.0 <= lon_v <= 180.0):
        raise ValueError(f"Longitude must be in [-180, 180] deg, got {lon_v}.")

    ilat_f = (lat_v + 90.0) / ERA5_STEP_DEG + 1.0
    ilon_f = (lon_v + 180.0) / ERA5_STEP_DEG + 1.0
    ilat = int(np.rint(ilat_f))
    ilon = int(np.rint(ilon_f))
    if not (np.isclose(ilat_f, ilat, atol=1e-9) and np.isclose(ilon_f, ilon, atol=1e-9)):
        raise ValueError(f"Coordinates ({lat_v}, {lon_v}) must lie on the 0.25 deg grid.")
    return ((lvl - 1) + (ilat - 1) * ERA5_N_LEVELS + (ilon - 1) * ERA5_N_LEVELS * ERA5_N_LAT) * 4 + 1


def era5_vertical_profile(
    lat: ScalarLike,
    lon: ScalarLike,
    period: int | str = "annual",
    data_dir: PathLike | None = None,
    interpolation: InterpolationMethod = "bilinear",
) -> tuple[u.Quantity, u.Quantity, u.Quantity, u.Quantity]:
    """Read the 138-level ERA5 vertical atmospheric profile from ITU-R P.835-7 Annex 3.

    Queries the global 0.25 deg x 0.25 deg x 138-level binary maps
    (``P.bin``, ``T.bin``, ``WV.bin``, ``Z.bin``) defined in Recommendation
    ITU-R P.835-7 Annex 3 (Parts 1-12 for monthly means, Part 13 for annual
    mean). Because all 13 parts total ~30 GB uncompressed (~2.3 GB per part),
    the binary files must be downloaded separately from the ITU-R P.835-7 page
    and staged locally.

    Parameters
    ----------
    lat : number or Quantity
        Latitude in ``[-90, 90]`` (deg).
    lon : number or Quantity
        Longitude in ``[-180, 180]`` or ``[0, 360)`` (deg).
    period : int or str, optional
        Period selector: ``'annual'`` (or ``13``, Part 13), month number
        ``1..12``, or month name (e.g. ``'jan'``, ``'july'``). Default is
        ``'annual'``.
    data_dir : str or pathlib.Path, optional
        Directory containing ``P.bin``, ``T.bin``, ``WV.bin``, and ``Z.bin``
        (or per-period subdirectories such as ``annual/``, ``month_01/``,
        ``Part13/``). If None, searches ``<ITUR_DATA_DIR>/835/v7_annex3/``.
    interpolation : {'bilinear', 'nearest'}, optional
        Horizontal spatial interpolation across the 0.25 deg grid. Default is
        ``'bilinear'``.

    Returns
    -------
    Z : Quantity
        Geometric altitude above mean sea level at 138 levels (km), ordered
        from top altitude (``Z[0]``) to ERA5 surface altitude (``Z[137]``).
    P : Quantity
        Total barometric pressure at 138 levels (hPa).
    T : Quantity
        Temperature at 138 levels (K).
    rho : Quantity
        Water vapour density at 138 levels (g/m^3).

    References
    ----------
    [1] Reference Atmospheres (Recommendation ITU-R P.835-7, Annex 3):
    https://www.itu.int/rec/R-REC-P.835-7-202408-I/en
    """
    lat_v = prepare_quantity(lat, u.deg, "Latitude")
    lon_v = prepare_quantity(lon, u.deg, "Longitude")
    z, p, t, wv = __model.era5_vertical_profile(lat_v, lon_v, period=period, data_dir=data_dir, interpolation=interpolation)
    return z * u.km, p * u.hPa, t * u.Kelvin, wv * u.g / u.m**3


def era5_atmosphere(
    lat: ScalarLike,
    lon: ScalarLike,
    h: NumberLike,
    period: int | str = "annual",
    data_dir: PathLike | None = None,
    interpolation: InterpolationMethod = "bilinear",
) -> tuple[u.Quantity, u.Quantity, u.Quantity]:
    """Evaluate temperature, pressure, and water vapour density from ITU-R P.835-7 Annex 3.

    Performs vertical interpolation (linear in temperature, exponential
    hydrostatic in pressure, log-linear in positive water vapour density) at
    each surrounding 0.25 deg ERA5 grid point before horizontal spatial
    interpolation to ``(lat, lon)``. Altitudes outside the local ERA5
    ``[Z_surface, Z_top]`` range return ``NaN``.

    Parameters
    ----------
    lat : number or Quantity
        Latitude in ``[-90, 90]`` (deg).
    lon : number or Quantity
        Longitude in ``[-180, 180]`` or ``[0, 360)`` (deg).
    h : number, sequence, numpy.ndarray, or Quantity
        Target geometric altitude(s) above mean sea level (km).
    period : int or str, optional
        Period selector: ``'annual'`` (or ``13``, Part 13), month number
        ``1..12``, or month name. Default is ``'annual'``.
    data_dir : str or pathlib.Path, optional
        Directory containing ``P.bin``, ``T.bin``, ``WV.bin``, and ``Z.bin``
        (or per-period subdirectories). If None, searches
        ``<ITUR_DATA_DIR>/835/v7_annex3/``.
    interpolation : {'bilinear', 'nearest'}, optional
        Horizontal spatial interpolation across the 0.25 deg grid. Default is
        ``'bilinear'``.

    Returns
    -------
    T : Quantity
        Temperature at altitude(s) ``h`` (K).
    P : Quantity
        Total barometric pressure at altitude(s) ``h`` (hPa).
    rho : Quantity
        Water vapour density at altitude(s) ``h`` (g/m^3).

    References
    ----------
    [1] Reference Atmospheres (Recommendation ITU-R P.835-7, Annex 3):
    https://www.itu.int/rec/R-REC-P.835-7-202408-I/en
    """
    type_output = get_input_type(h)
    lat_v = prepare_quantity(lat, u.deg, "Latitude")
    lon_v = prepare_quantity(lon, u.deg, "Longitude")
    h_v = prepare_quantity(h, u.km, "Height")
    t, p, wv = __model.era5_atmosphere(lat_v, lon_v, h_v, period=period, data_dir=data_dir, interpolation=interpolation)
    return (
        prepare_output_array(t, type_output) * u.Kelvin,
        prepare_output_array(p, type_output) * u.hPa,
        prepare_output_array(wv, type_output) * u.g / u.m**3,
    )
