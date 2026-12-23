import numpy as np
from astropy import units as u

from itur.utils import get_input_type, prepare_input_array, prepare_output_array, prepare_quantity


class __ITU835__:
    """Class to model the ITU-R P.835 recommendation.

    Reference standard atmospheres for radio wave propagation calculations.

    Available versions:

       * P.835-7 (08/24) (Current version, Annexes 1-2)
       * P.835-6 (12/17) (Superseded)
       * P.835-5 (02/12) (Superseded)

    Not available versions:

       * P.835-1 (08/94) (Superseded)
       * P.835-2 (08/97) (Superseded)
       * P.835-3 (10/99) (Superseded)
       * P.835-4 (03/05) (Superseded)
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
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_temperature(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_temperature_summer(h), self.high_latitude_temperature_summer(h)),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_temperature(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_temperature_winter(h), self.high_latitude_temperature_winter(h)),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def pressure(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-6."""
        if season == "summer":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_pressure(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_pressure_summer(h), self.high_latitude_pressure_summer(h)),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_pressure(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_pressure_winter(h), self.high_latitude_pressure_winter(h)),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def water_vapour_density(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-6."""
        if season == "summer":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_water_vapour(h),
                np.where(
                    np.abs(lat) < 45, self.mid_latitude_water_vapour_summer(h), self.high_latitude_water_vapour_summer(h)
                ),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_water_vapour(h),
                np.where(
                    np.abs(lat) < 45, self.mid_latitude_water_vapour_winter(h), self.high_latitude_water_vapour_winter(h)
                ),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")


class _ITU835_7(_ITU835_6):
    """Implementation of Recommendation ITU-R P.835-7 (08/2024), Annexes 1 and 2.

    Note: Annex 3 global 0.25-deg ERA5 vertical profile datasets (~30 GB raw)
    are not included.
    """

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
        T = np.array([0, -71.5, -71.5, -59.5, -17.5, -17.5, -73.5, -101.5]) + T_0

        return np.interp(h, H, T)

    @staticmethod
    def standard_pressure(h, T_0=288.15, P_0=1013.25):
        """ """
        H = [0, 11, 20, 32, 47, 51, 71, 85]
        L = [-6.5, 0, 1, 2.8, 0, -2.8, -2]
        T = np.array([0, -71.5, -71.5, -59.5, -17.5, -17.5, -73.5, -101.5]) + T_0

        h_arr = np.asarray(h, dtype=float)
        orig_shape = h_arr.shape
        h_flat = h_arr.ravel()
        num_splits = np.minimum(np.searchsorted(H, h_flat), 7)

        ret = np.full(h_flat.shape, float(P_0), dtype=float)
        for ret_i, n_split in enumerate(num_splits):
            n = int(n_split)
            P = np.zeros(n + 1)
            P[0] = P_0
            for i in range(n):
                h_p = h_flat[ret_i] if i == (n - 1) else H[i + 1]
                if L[i] != 0:
                    P[i + 1] = P[i] * (T[i] / (T[i] + L[i] * (h_p - H[i]))) ** (34.163 / L[i])
                else:
                    P[i + 1] = P[i] * np.exp(-34.163 * (h_p - H[i]) / T[i])

            ret[ret_i] = P[-1]

        if orig_shape == ():
            return float(ret[0])
        return ret.reshape(orig_shape)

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
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_temperature(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_temperature_summer(h), self.high_latitude_temperature_summer(h)),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_temperature(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_temperature_winter(h), self.high_latitude_temperature_winter(h)),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def pressure(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-5."""
        if season == "summer":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_pressure(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_pressure_summer(h), self.high_latitude_pressure_summer(h)),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_pressure(h),
                np.where(np.abs(lat) < 45, self.mid_latitude_pressure_winter(h), self.high_latitude_pressure_winter(h)),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")

    def water_vapour_density(self, lat, h, season="summer"):
        """Sections 2, 3, and 4 of Recommendation ITU-R P.835-5."""
        if season == "summer":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_water_vapour(h),
                np.where(
                    np.abs(lat) < 45, self.mid_latitude_water_vapour_summer(h), self.high_latitude_water_vapour_summer(h)
                ),
            )
        if season == "winter":
            return np.where(
                np.abs(lat) < 22,
                self.low_latitude_water_vapour(h),
                np.where(
                    np.abs(lat) < 45, self.mid_latitude_water_vapour_winter(h), self.high_latitude_water_vapour_winter(h)
                ),
            )
        raise ValueError("The value for argument 'season' is not correct. Valid values are 'summer' and 'winter'.")


__model = __ITU835__()


def change_version(new_version):
    """
    Change the version of the ITU-R P.835 recommendation currently being used.

    This function changes the model used for the ITU-R P.835 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 7: Activates Recommendation ITU-R P.835-7 (08/24) (Current version, Annexes 1-2)
          * 6: Activates Recommendation ITU-R P.835-6 (12/17) (Superseded)
          * 5: Activates Recommendation ITU-R P.835-5 (02/12) (Superseded)
    """
    global __model
    __model = __ITU835__(new_version)


def get_version():
    """The version of the model currently in use for the ITU-R P.835 recommendation.

    Obtain the version of the ITU-R P.835 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.835 recommendation being used.
    """
    return __model.__version__


def temperature(lat, h, season="summer"):
    """Determine the temperature at a given latitude and height.

    Method to determine the temperature as a function of altitude and latitude,
    for calculating gaseous attenuation along an Earth-space path. This method
    is recommended when more reliable local data are not available.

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


def pressure(lat, h, season="summer"):
    """Determine the atmospheric pressure at a given latitude and height.

    Method to determine the pressure as a function of altitude and latitude,
    for calculating gaseous attenuation along an Earth-space path.
    This method is recommended when more reliable local data are not available.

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


def water_vapour_density(lat, h, season="summer"):
    """Determine the water vapour density at a given latitude and height.

    Method to determine the water-vapour density as a
    function of altitude and latitude, for calculating gaseous attenuation
    along an Earth-space path. This method is recommended when more reliable
    local data are not available.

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


def standard_temperature(h, T_0=288.15):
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


def standard_pressure(h, T_0=288.15, P_0=1013.25):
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


def standard_water_vapour_density(h, h_0=2, rho_0=7.5):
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


def standard_water_vapour_pressure(h, h_0=2, rho_0=7.5):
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


def geometric_to_geopotential_height(h):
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


def geopotential_to_geometric_height(h_p):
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
