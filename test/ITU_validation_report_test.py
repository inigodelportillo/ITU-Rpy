import sys
import unittest as test
from collections import OrderedDict, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

from itur import (
    atmospheric_attenuation_slant_path,  # noqa: F401 (used via eval)
    models,
)

try:
    from test.hermetic import SLANT_PATH_VERSIONS, HermeticTestCase
except ImportError:
    from hermetic import SLANT_PATH_VERSIONS, HermeticTestCase

pd.set_option("display.max_colwidth", None)

basepath = Path(__file__).resolve().parent
test_data = basepath / "test_data"
html_path = basepath.parent / "docs" / "validation"


desc_validation = """This page contains the validation examples for Recommendation {0}: {1}.

All test cases were extracted from the
`ITU-R Study Group 3 validation examples <https://www.itu.int/en/ITU-R/study-groups/rsg3/rwp3m/Pages/digprod.aspx>`__.

.. contents:: Functions tested
    :depth: 2

"""

desc_test_case = """The table below contains the results of testing function ``{0}``.
The test cases were extracted from spreadsheet ``{1}`` from the
`ITU-R Study Group 3 validation examples <https://www.itu.int/en/ITU-R/study-groups/rsg3/rwp3m/Pages/digprod.aspx>`__.
In addition to the input arguments, expected result (``ITU Validation``), and
ITU-Rpy computed result (``ITUR-py Result``), the absolute and relative errors
are shown. Each test case is color-coded depending on the magnitude of the
errors (green = pass, errors are negligible; red = fail, relative error is
above 0.01%).

In addition, the code snippet below shows an example of how to generate the
first row of the results in the table:

.. code-block:: python

{2}

"""

html_header = """
       <html>
         <head>
             <title>Validation results {0}</title>
             <style>
                   table {{
                       border-collapse: collapse;
                       font-size: 10px;
                       width: 100%;
                       padding: 2px;
                     }}

                     th {{
                         background-color: black;
                         color: white;
                     }}

                     th, td {{
                       text-align: center;
                       padding: 2px;
                       width: 1%;
                       font-family: Arial, Helvetica, sans-serif;
                       white-space: nowrap;
                     }}

                     tr:nth-child(even) {{background-color: #f2f2f2;}}
                     tr:hover {{background-color: khaki;}}

               </style>
         </head>
         <body>
   """

html_footer = """
            <br><br>
          </body>
        </html>
        """


def create_ITU_suite():
    """A test suite for the ITU-R P. Recommendations. Recommendations tested:

    * ITU-R P.676-12 / P.676-13
    * ITU-R P.618-13 / P.618-14
    * ITU-R P.453-14
    * ITU-R P.530-19
    * ITU-R P.836-6
    * ITU-R P.837-7 / P.837-8
    * ITU-R P.838-3
    * ITU-R P.839-4
    * ITU-R P.840-8 / P.840-9
    * ITU-R P.1144-13
    * ITU-R P.1510-1
    * ITU-R P.1511-1 / P.1511-2 / P.1511-3
    * ITU-R P.1623-1
    """
    suite = ITU_Suite()

    # ITU-R P.453 tests (Gaseous attenuation)
    suite.add_test(ITUR453_14TestCase("test_wet_term_radio_refractivity"))

    # ITU-R P.530-14 (Terrestrial line-of-sight)
    suite.add_test(ITUR530_14TestCase("test_rain_attenuation"))
    suite.add_test(ITUR530_14TestCase("test_xpd_outage_precipitation"))

    # ITU-R P.530-19 (Terrestrial line-of-sight)
    suite.add_test(ITUR530_19TestCase("test_rain_attenuation"))
    suite.add_test(ITUR530_19TestCase("test_xpd_outage_precipitation"))
    suite.add_test(ITUR530_19TestCase("test_multipath_small_percentages"))
    suite.add_test(ITUR530_19TestCase("test_multipath_all_percentages"))

    # ITU-R P.618
    suite.add_test(ITUR618_13TestCase("test_rain_attenuation"))
    suite.add_test(ITUR618_13TestCase("test_rain_probability"))
    suite.add_test(ITUR618_13TestCase("test_scintillation_attenuation"))
    suite.add_test(ITUR618_13TestCase("test_total_attenuation"))
    suite.add_test(ITUR618_13TestCase("test_cross_polarization_discrimination"))

    # ITU-R P.618-14
    suite.add_test(ITUR618_14TestCase("test_rain_attenuation"))
    suite.add_test(ITUR618_14TestCase("test_rain_probability"))
    suite.add_test(ITUR618_14TestCase("test_scintillation_attenuation"))
    suite.add_test(ITUR618_14TestCase("test_total_attenuation"))
    suite.add_test(ITUR618_14TestCase("test_cross_polarization_discrimination"))

    # ITU-R P.676
    suite.add_test(ITUR676_12TestCase("test_gamma0"))
    suite.add_test(ITUR676_12TestCase("test_gammaw"))
    suite.add_test(ITUR676_12TestCase("test_gamma"))
    suite.add_test(ITUR676_12TestCase("test_zenith_attenuation"))
    suite.add_test(ITUR676_12TestCase("test_attenuation_gas"))
    suite.add_test(ITUR676_13TestCase("test_gamma0"))
    suite.add_test(ITUR676_13TestCase("test_gammaw"))
    suite.add_test(ITUR676_13TestCase("test_gamma"))
    suite.add_test(ITUR676_13TestCase("test_attenuation_gas"))

    # ITU-R P.836
    suite.add_test(ITUR836_6TestCase("test_surface_water_vapour_density_annual"))
    suite.add_test(ITUR836_6TestCase("test_total_water_vapour_content_annual"))

    # ITU-R P.837
    suite.add_test(ITUR837_7TestCase("test_rainfall_rate"))
    suite.add_test(ITUR837_7TestCase("test_rainfall_rate_probability"))
    suite.add_test(ITUR837_7TestCase("test_rainfall_rate_R001"))
    suite.add_test(ITUR837_8TestCase("test_rainfall_rate"))
    suite.add_test(ITUR837_8TestCase("test_rainfall_rate_probability"))
    suite.add_test(ITUR837_8TestCase("test_rainfall_rate_R001"))

    # ITU-R P.838
    suite.add_test(ITUR838_3TestCase("test_rain_specific_attenuation"))

    # ITU-R P.839
    suite.add_test(ITUR839_4TestCase("test_isoterm_0_deg"))
    suite.add_test(ITUR839_4TestCase("test_rain_height"))

    # ITU-R P.840
    suite.add_test(ITUR840_8TestCase("test_columnar_content_reduced_liquid"))
    suite.add_test(ITUR840_8TestCase("test_cloud_attenuation"))
    suite.add_test(ITUR840_9TestCase("test_columnar_content_reduced_liquid"))
    suite.add_test(ITUR840_9TestCase("test_cloud_attenuation"))
    suite.add_test(ITUR840_9TestCase("test_cloud_attenuation_lognormal"))

    # ITU-R P.1144-13
    suite.add_test(ITUR1144_13TestCase("test_gaussian_quadrature_nodes"))
    suite.add_test(ITUR1144_13TestCase("test_gaussian_quadrature_weights"))

    # ITU-R P.1510
    suite.add_test(ITUR1510_1TestCase("test_surface_mean_temperature"))

    # ITU-R P.1511
    suite.add_test(ITUR1511_1TestCase("test_topographic_altitude"))
    suite.add_test(ITUR1511_2TestCase("test_topographic_altitude"))
    suite.add_test(ITUR1511_3TestCase("test_topographic_altitude"))
    suite.add_test(ITUR1511_3TestCase("test_wgs84_geoid_undulation"))

    # ITU-R P.1623
    suite.add_test(ITUR1623_1TestCase("test_fade_duration_cummulative_probability"))
    suite.add_test(ITUR1623_1TestCase("test_fade_duration_number_fades"))
    suite.add_test(ITUR1623_1TestCase("test_fade_duration_probability"))
    suite.add_test(ITUR1623_1TestCase("test_fade_duration_total_exceedance_time"))

    # ITU-R P.1815-1
    suite.add_test(ITUR1815_1TestCase("test_rain_correlation"))
    suite.add_test(ITUR1815_1TestCase("test_attenuation_correlation"))
    suite.add_test(ITUR1815_1TestCase("test_joint_rain_attenuation_probability"))
    suite.add_test(ITUR1815_1TestCase("test_differential_rain_attenuation_fixed"))
    suite.add_test(ITUR1815_1TestCase("test_differential_rain_attenuation_margin"))

    # ITU-R P.1853-2
    suite.add_test(ITUR1853_2TestCase("test_annual_mean_surface_pressure"))
    suite.add_test(ITUR1853_2TestCase("test_annual_mean_water_vapour_density"))

    # ITU-R P.2108-1 / P.2108-2
    suite.add_test(ITUR2108_1TestCase("test_clutter_loss_height_gain"))
    suite.add_test(ITUR2108_1TestCase("test_clutter_loss_terrestrial"))
    suite.add_test(ITUR2108_1TestCase("test_clutter_loss_earth_space"))
    suite.add_test(ITUR2108_2TestCase("test_clutter_loss_height_gain"))
    suite.add_test(ITUR2108_2TestCase("test_clutter_loss_terrestrial"))
    suite.add_test(ITUR2108_2TestCase("test_clutter_loss_earth_space"))

    # ITU-R P.2109-2
    suite.add_test(ITUR2109_2TestCase("test_building_entry_loss_traditional"))
    suite.add_test(ITUR2109_2TestCase("test_building_entry_loss_thermally_efficient"))

    # ITU-R P.2145-0
    suite.add_test(ITUR2145_0TestCase("test_barometric_surface_pressure"))
    suite.add_test(ITUR2145_0TestCase("test_surface_temperature"))
    suite.add_test(ITUR2145_0TestCase("test_surface_water_vapour_density"))
    suite.add_test(ITUR2145_0TestCase("test_total_water_vapour_content"))
    suite.add_test(ITUR2145_0TestCase("test_barometric_surface_pressure_mean"))
    suite.add_test(ITUR2145_0TestCase("test_surface_temperature_mean"))
    suite.add_test(ITUR2145_0TestCase("test_surface_water_vapour_density_mean"))
    suite.add_test(ITUR2145_0TestCase("test_total_water_vapour_content_mean"))

    # End-to-end slant-path attenuation component validation (ITU-R P.618-14)
    suite.add_test(End2EndTestCase("test_total_gaseous_attenuation"))
    suite.add_test(End2EndTestCase("test_total_rain_attenuation"))
    suite.add_test(End2EndTestCase("test_total_scintillation_attenuation"))
    suite.add_test(End2EndTestCase("test_total_cloud_attenuation"))
    suite.add_test(End2EndTestCase("test_total_attenuation"))

    return suite


# Format HTML code
def formatter_fcn(s):
    return '\t\t\t<td style="text-align:left">' + str(s)


def formatter_rel_error_cell(s):
    if np.isnan(float(s)) or np.isinf(float(s)):
        return f'\t\t\t<td bgcolor="cornflowerblue">{s:.3f}'
    if abs(float(s)) < 0.01:
        return f'\t\t\t<td bgcolor="lightgreen">{s:.3f}'
    return f'\t\t\t<td bgcolor="salmon">{s:.3f}'


def formatter_error(s):
    if np.isnan(float(s)):
        return f'\t\t\t<td bgcolor="cornflowerblue">{s:.2e}'
    if abs(float(s)) < 0.1:
        return f'\t\t\t<td bgcolor="lightgreen">{s:.2e}'
    return f'\t\t\t<td bgcolor="salmon">{s:.3e}'


def format_table(table):
    # Fix cells with a cell within
    table = table.replace("<td><td", "<td")

    # Format headers
    table = table.replace("res_val", "ITU Validation")
    table = table.replace("res_fcn", "ITU-Rpy Result")
    table = table.replace("error_rel", "Relative Error")
    table = table.replace("error", "Absolute Error")
    table = table.replace("fcn", "ITU-Rpy Function")

    return table


def formatter_digits(fcn, val):
    ret = []
    COL_STR = '<span style="color: {1}">{0}</span>'
    for f, v in zip(fcn, val, strict=True):
        i_equal = 0

        # Convert numbers to strings
        s_f = f"{f:.6f}"
        s_v = f"{v:.6f}"

        # Determine how many numbers are equal
        for c_f, c_v in zip(s_f, s_v, strict=False):
            if c_f == c_v:
                i_equal += 1
            else:
                break

        # Format the digits by coloring equal and different sections
        if i_equal > 0:
            s = COL_STR.format(s_f[:i_equal], "darkgreen")
            if i_equal < len(s_f):
                s += COL_STR.format(s_f[i_equal:], "darkred")
        else:
            s = COL_STR.format(s_f, "darkred")

        ret.append(s)

    return ret


class ITU_Suite(test.TestSuite):
    def __init__(self):
        test.TestSuite.__init__(self)
        self.test_cases = OrderedDict({})

    def add_test(self, test_case):
        self.test_cases[test_case.__class__.__name__] = test_case
        self.addTest(test_case)

    def rst_reports(self, path_report=None):
        for test_name, test_case in self.test_cases.items():
            ret = test_case.produce_rst_report(path_report)
            if path_report:
                fpath = Path(path_report) / (test_name.lower().replace("testcase", "") + ".rst")
                with fpath.open("w", encoding="utf-8") as fd:
                    fd.write(ret)


class ITU_TestCase(HermeticTestCase):
    report = defaultdict(dict)

    def read_csv(self, path_name, columns):
        self.path_name = path_name
        try:
            df = pd.read_csv(path_name, sep=",", skiprows=range(1, 2), encoding="utf-8")
            units = pd.read_csv(path_name, sep=",", nrows=2, encoding="utf-8")
        except UnicodeDecodeError:
            df = pd.read_csv(path_name, sep=",", skiprows=range(1, 2), encoding="cp1252")
            units = pd.read_csv(path_name, sep=",", nrows=2, encoding="cp1252")
        self.units = dict(units[columns].iloc[0])
        return df[columns]

    def setUp(self):
        super().setUp()
        self.tests = []

    def __run__(
        self,
        test_name,
        test_fcn,
        df,
        attributes,
        result_value,
        n_places=5,
        extra_kwargs=None,
        delta=None,
    ):

        test_fcn_name = test_fcn
        test_fcn = eval(test_fcn)
        extra_kwargs = extra_kwargs or {}

        # Add units for the result value and function
        self.units["res_val"] = self.units[result_value]
        self.units["res_fcn"] = self.units[result_value]
        # self.units['error'] = self.units[result_value]
        # self.units['error_rel'] = '(%)'

        # Evaluate all the functions
        res = []
        for _i, row in df.iterrows():
            args = {a: row[a] for a in attributes}
            # Evaluate function
            res_fcn = test_fcn(**args, **extra_kwargs)
            res_val = row[result_value]

            # Format dictionary to be added to report
            line = dict(args)
            line["fcn"] = test_fcn_name
            line["res_fcn"] = res_fcn.value
            line["res_val"] = res_val
            line["error"] = res_val - res_fcn.value
            if res_val == 0 and abs(line["error"]) < 1e-6:
                line["error_rel"] = 0
            else:
                line["error_rel"] = round((res_val - res_fcn.value) / res_val * 100, 3)

            res.append(line)

        # Create data frame with the report
        order = ["fcn", *attributes, "res_val", "res_fcn", "error", "error_rel"]
        df = pd.DataFrame(res)
        self.report[self.__class__.__name__][test_name] = {
            "df": df,
            "class_name": self.__class__.__name__,
            "test_name": test_name,
            "units": self.units,
            "path_csv": self.path_name,
            "test_fcn": test_fcn_name,
            "attributes": attributes,
            "n_places": n_places,
            "report_html": df[order],
        }

        # Assert all rows match the reference ITU validation values
        failures = []
        for idx, ret in enumerate(res):
            res_val = ret["res_val"]
            res_fcn = ret["res_fcn"]
            try:
                if delta is not None:
                    self.assertAlmostEqual(res_val, res_fcn, delta=delta)
                else:
                    self.assertAlmostEqual(res_val, res_fcn, places=n_places)
            except AssertionError as e:
                failures.append(f"row {idx}: {e}")

        if failures:
            summary = "\n".join(failures[:10])
            if len(failures) > 10:
                summary += f"\n... and {len(failures) - 10} more failures"
            self.fail(f"{test_name} failed {len(failures)}/{len(res)} rows:\n{summary}")

    def generate_code_example(self, report):
        """Generate a code example of the call used for this function

        Parameters
        ----------
        report : dict
          The dictionary containing the parameters used in a test case.

        Returns
        -------
        str
          A string with an example of code used to call this test.
        """
        ret = ["    import itur", "", "    # Define input attributes"]
        attributes = report["attributes"]
        test_fcn = report["test_fcn"]
        test_fcn_name = report["test_fcn"].split(".")[-1]

        row_1 = report["df"].iloc[0]
        units = report["units"]

        # Write the attributes
        for attr_name, attr_val in zip(attributes, row_1[attributes], strict=True):
            formatted_val = repr(attr_val) if isinstance(attr_val, str) else attr_val
            ret.append(f"    {attr_name} = {formatted_val}  # {units[attr_name]}")

        # Add call to test-function
        ret.extend(
            [
                "",
                f"    # Make call to test-function {test_fcn_name}",
                f"    itur_val = itur.{test_fcn}({', '.join([att + '=' + att for att in attributes])})",
            ]
        )

        # Compute errors
        ret.extend(
            [
                "",
                "    # Compute error with respect to value in ITU example file",
                f"    ITU_example_val = {row_1['res_val']}  # {units['res_val']}",
                "    error = ITU_example_val - itur_val.value",
                "    error_rel = error / ITU_example_val * 100  # (%)",
            ]
        )

        return "\n".join(ret)

    def produce_rst_report(self, path_report=None):

        out_dir = path_report or html_path
        ret = []
        title = f"Validation results {self.itu_name}"
        ret.append(title)
        ret.append("=" * len(title))
        ret.append("")
        ret.append(desc_validation.format(self.itu_name, self.itu_description))

        for test_name in self.report[self.__class__.__name__]:
            # Create HTML table for this test
            report = self.report[self.__class__.__name__][test_name]
            table = self.create_html_table(report, include_header=True)
            html_file = Path(out_dir) / (test_name + "_table.html")
            with html_file.open("w", encoding="utf-8") as fd:
                fd.write(table)

            # Create HTML table for this test
            test_fcn_name = report["test_fcn"].split(".")[-1]
            test_case_name = report.get("section_title", f"Function {test_fcn_name}")
            ret.append(test_case_name)
            ret.append("-" * len(test_case_name))
            ret.append("")
            ret.append(
                desc_test_case.format(
                    test_fcn_name,
                    Path(report["path_csv"]).name,
                    self.generate_code_example(report),
                )
            )

            ret.extend(
                [
                    ".. raw:: html",
                    f"    :file: {test_name + '_table.html'}",
                    "",
                    "",
                ]
            )

        return "\n".join(ret)

    def create_html_table(self, report, include_header=False):
        fmtrs = {
            "error_rel": formatter_rel_error_cell,
            "error": formatter_error,
            "fcn": formatter_fcn,
        }

        if include_header:
            table = html_header.format(report["test_fcn"])

        df = report["report_html"].copy()
        df["res_fcn"] = formatter_digits(df["res_fcn"], df["res_val"])

        # Add units to header attributes
        col_dict = {}
        for col in df.columns:
            if col in report["units"]:
                col_dict[col] = f"{col} {report['units'][col]}"
            else:
                col_dict[col] = col

        df = df.rename(columns=col_dict)
        table += df.to_html(
            bold_rows=True,
            index=False,
            justify="center",
            table_id=report["test_name"].lower(),
            escape=False,
            formatters=fmtrs,
        )

        table = format_table(table)
        if include_header:
            table += html_footer
        return table


class ITUR453_14TestCase(ITU_TestCase):
    itu_name = "ITU-R P.453-14"
    itu_description = "The radio refractive index: its formula and refractivity data"
    MODEL_VERSIONS = {"itu453": 14}

    def test_wet_term_radio_refractivity(self):
        # Set the version to P.453-14
        models.itu453.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "453/ITURP453-14_Nwet.csv",
            columns=["lat", "lon", "p", "Nwet"],
        )

        # Run test and generate the report
        self.__run__(
            "test_wet_term_radio_refractivity",
            test_fcn="models.itu453.map_wet_term_radio_refractivity",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Nwet",
            n_places=5,
        )


class ITUR530_14TestCase(ITU_TestCase):
    itu_name = "ITU-R P.530-14"
    itu_description = "Propagation data and prediction methods required for the design of terrestrial line-of-sight systems"
    MODEL_VERSIONS = {"itu530": 14, "itu838": 3}

    def test_rain_attenuation(self):
        models.itu530.change_version(14)
        df = self.read_csv(
            test_data / "530/ITURP530-14_rain_attenuation.csv",
            columns=["lat", "lon", "d", "f", "el", "p", "tau", "R001", "A_rain"],
        )
        self.__run__(
            "itur530_14_rain_attenuation",
            test_fcn="models.itu530.rain_attenuation",
            df=df,
            attributes=["lat", "lon", "d", "f", "el", "p", "tau", "R001"],
            result_value="A_rain",
            n_places=3,
        )

    def test_xpd_outage_precipitation(self):
        models.itu530.change_version(14)
        df = self.read_csv(
            test_data / "530/ITURP530-14_xpd_outage_precipitation.csv",
            columns=["lat", "lon", "d", "f", "el", "C0_I", "tau", "U0", "XPIF", "R001", "P_XPR"],
        )
        self.__run__(
            "itur530_14_xpd_outage_precipitation",
            test_fcn="models.itu530.XPD_outage_precipitation",
            df=df,
            attributes=["lat", "lon", "d", "f", "el", "C0_I", "tau", "U0", "XPIF", "R001"],
            result_value="P_XPR",
            n_places=5,
        )


class ITUR530_19TestCase(ITU_TestCase):
    itu_name = "ITU-R P.530-19"
    itu_description = "Propagation data and prediction methods required for the design of terrestrial line-of-sight systems"
    MODEL_VERSIONS = {"itu530": 19, "itu838": 3}

    def test_rain_attenuation(self):
        models.itu530.change_version(19)
        df = self.read_csv(
            test_data / "530/ITURP530-19_rain_attenuation.csv",
            columns=["lat", "lon", "d", "f", "el", "p", "tau", "R001", "A_rain"],
        )
        self.__run__(
            "itur530_19_rain_attenuation",
            test_fcn="models.itu530.rain_attenuation",
            df=df,
            attributes=["lat", "lon", "d", "f", "el", "p", "tau", "R001"],
            result_value="A_rain",
            n_places=3,
        )

    def test_xpd_outage_precipitation(self):
        models.itu530.change_version(19)
        df = self.read_csv(
            test_data / "530/ITURP530-19_xpd_outage_precipitation.csv",
            columns=["lat", "lon", "d", "f", "el", "C0_I", "tau", "U0", "XPIF", "R001", "P_XPR"],
        )
        self.__run__(
            "itur530_19_xpd_outage_precipitation",
            test_fcn="models.itu530.XPD_outage_precipitation",
            df=df,
            attributes=["lat", "lon", "d", "f", "el", "C0_I", "tau", "U0", "XPIF", "R001"],
            result_value="P_XPR",
            n_places=5,
        )

    def test_multipath_small_percentages(self):
        models.itu530.change_version(19)
        df = self.read_csv(
            test_data / "530/ITURP530-19_multipath_small_percentages.csv",
            columns=["lat", "lon", "h_e", "h_r", "d", "f", "A", "h_t", "p_w"],
        )
        self.__run__(
            "itur530_19_multipath_small_percentages",
            test_fcn="models.itu530.multipath_loss_for_A",
            df=df,
            attributes=["lat", "lon", "h_e", "h_r", "d", "f", "A", "h_t"],
            result_value="p_w",
            n_places=5,
        )

    def test_multipath_all_percentages(self):
        models.itu530.change_version(19)
        df = self.read_csv(
            test_data / "530/ITURP530-19_multipath_all_percentages.csv",
            columns=["lat", "lon", "h_e", "h_r", "d", "f", "A", "h_t", "p_w"],
        )
        self.__run__(
            "itur530_19_multipath_all_percentages",
            test_fcn="models.itu530.multipath_loss",
            df=df,
            attributes=["lat", "lon", "h_e", "h_r", "d", "f", "A", "h_t"],
            result_value="p_w",
            n_places=5,
        )


class ITUR618_13TestCase(ITU_TestCase):
    itu_name = "ITU-R P.618-13"
    itu_description = (
        "Propagation data and prediction methods required for the design of Earth-space telecommunication systems"
    )
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu618": 13,
        "itu676": 12,
        "itu835": 6,
        "itu836": 6,
        "itu837": 7,
        "itu838": 3,
        "itu839": 4,
        "itu840": 8,
        "itu1510": 1,
        "itu1511": 2,
    }

    def test_rain_attenuation(self):
        # Set the version to the
        models.itu618.change_version(13)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-13_A_rain.csv",
            columns=["lat", "lon", "hs", "el", "f", "tau", "p", "R001", "A_rain"],
        )

        # Run test and generate the report
        self.__run__(
            "test_rain_attenuation",
            test_fcn="models.itu618.rain_attenuation",
            df=df,
            attributes=["lat", "lon", "hs", "el", "f", "tau", "p", "R001"],
            result_value="A_rain",
            n_places=5,
        )

    def test_rain_probability(self):
        # Set the version to the
        models.itu618.change_version(13)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-13_A_rain.csv",
            columns=["lat", "lon", "hs", "el", "Ls", "P0", "P_rain"],
        )

        # Run test and generate the report
        self.__run__(
            "test_rain_probability",
            test_fcn="models.itu618.rain_attenuation_probability",
            df=df,
            attributes=["lat", "lon", "hs", "el", "Ls", "P0"],
            result_value="P_rain",
            n_places=5,
        )

    def test_scintillation_attenuation(self):
        # Set the version to the
        models.itu618.change_version(13)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-13_A_sci.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "A_scin"],
        )

        # Run test and generate the report
        self.__run__(
            "test_scintillation_attenuation",
            test_fcn="models.itu618.scintillation_attenuation",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta"],
            result_value="A_scin",
            n_places=5,
        )

    def test_cross_polarization_discrimination(self):
        # Set the version to the
        models.itu618.change_version(13)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-13_A_xpd.csv",
            columns=["f", "el", "p", "tau", "Ap", "XPD"],
        )

        # Run test and generate the report
        self.__run__(
            "test_cross_polarization_discrimination",
            test_fcn="models.itu618.rain_cross_polarization_discrimination",
            df=df,
            attributes=["f", "el", "p", "tau", "Ap"],
            result_value="XPD",
            n_places=5,
        )

    def test_total_attenuation(self):
        # Set the version to the
        models.itu618.change_version(13)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-13_A_total.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )

        # Run test and generate the report
        self.__run__(
            "test_total_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={"rain_rate_mode": "exact"},
        )


class ITUR618_14TestCase(ITU_TestCase):
    itu_name = "ITU-R P.618-14"
    itu_description = (
        "Propagation data and prediction methods required for the design of Earth-space telecommunication systems"
    )
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu618": 14,
        "itu676": 13,
        "itu835": 6,
        "itu836": 6,
        "itu837": 7,
        "itu838": 3,
        "itu839": 4,
        "itu840": 9,
        "itu1510": 1,
        "itu1511": 3,
        "itu2145": 0,
    }

    def test_rain_attenuation(self):
        # Set the version to the
        models.itu618.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-14_A_rain.csv",
            columns=["lat", "lon", "hs", "el", "f", "tau", "p", "R001", "A_rain"],
        )

        # Run test and generate the report
        self.__run__(
            "itur618_14_rain_attenuation",
            test_fcn="models.itu618.rain_attenuation",
            df=df,
            attributes=["lat", "lon", "hs", "el", "f", "tau", "p", "R001"],
            result_value="A_rain",
            n_places=5,
        )

    def test_rain_probability(self):
        # Set the version to the
        models.itu618.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-14_A_rain.csv",
            columns=["lat", "lon", "hs", "el", "Ls", "P0", "P_rain"],
        )

        # Run test and generate the report
        self.__run__(
            "itur618_14_rain_probability",
            test_fcn="models.itu618.rain_attenuation_probability",
            df=df,
            attributes=["lat", "lon", "hs", "el", "Ls", "P0"],
            result_value="P_rain",
            n_places=5,
        )

    def test_scintillation_attenuation(self):
        # Set the version to the
        models.itu618.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-14_A_sci.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "A_scin"],
        )

        # Run test and generate the report
        self.__run__(
            "itur618_14_scintillation_attenuation",
            test_fcn="models.itu618.scintillation_attenuation",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta"],
            result_value="A_scin",
            n_places=5,
        )

    def test_cross_polarization_discrimination(self):
        # Set the version to the
        models.itu618.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-14_A_xpd.csv",
            columns=["f", "el", "p", "tau", "Ap", "XPD"],
        )

        # Run test and generate the report
        self.__run__(
            "itur618_14_cross_polarization_discrimination",
            test_fcn="models.itu618.rain_cross_polarization_discrimination",
            df=df,
            attributes=["f", "el", "p", "tau", "Ap"],
            result_value="XPD",
            n_places=5,
        )

    def test_total_attenuation(self):
        # Set the version to the
        models.itu618.change_version(14)

        # Read the test data
        df = self.read_csv(
            test_data / "618/ITURP618-14_A_total.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )

        # Run test and generate the report
        self.__run__(
            "itur618_14_total_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={"rain_rate_mode": "exact"},
        )


class ITUR676_12TestCase(ITU_TestCase):
    itu_name = "ITU-R P.676-12"
    itu_description = "Attenuation by atmospheric gases and related effects"
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu676": 12,
        "itu835": 6,
        "itu836": 6,
        "itu1510": 1,
        "itu1511": 2,
    }

    def test_gamma0(self):
        # Set the version to the
        models.itu676.change_version(12)

        path_file = "676/ITURP676-12_gamma.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gamma0"])

        # Run test and generate the report
        self.__run__(
            "test_gamma0",
            test_fcn="models.itu676.gamma0_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gamma0",
            n_places=5,
        )

    def test_gammaw(self):
        # Set the version to the
        models.itu676.change_version(12)

        path_file = "676/ITURP676-12_gamma.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gammaw"])

        # Run test and generate the report
        self.__run__(
            "test_gammaw",
            test_fcn="models.itu676.gammaw_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gammaw",
            n_places=5,
        )

    def test_gamma(self):
        # Set the version to the
        models.itu676.change_version(12)

        path_file = "676/ITURP676-12_gamma.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gamma"])

        # Run test and generate the report
        self.__run__(
            "test_gamma",
            test_fcn="models.itu676.gamma_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gamma",
            n_places=5,
        )

    def test_attenuation_gas(self):
        # Set the version to the
        models.itu676.change_version(12)

        path_file = "676/ITURP676-12_A_gas.csv"
        # Read the test data
        df = self.read_csv(
            test_data / path_file,
            columns=["f", "el", "P", "rho", "T", "h", "V_t", "A_gas"],
        )

        # Run test and generate the report
        self.__run__(
            "test_attenuation_gas",
            test_fcn="models.itu676.gaseous_attenuation_slant_path",
            df=df,
            attributes=["f", "el", "rho", "P", "T", "h", "V_t"],
            result_value="A_gas",
            n_places=5,
        )

    def test_zenith_attenuation(self):
        # Set the version to the
        models.itu676.change_version(12)

        path_file = "676/ITURP676-12_zenith_attenuation.csv"
        # Read the test data
        df = self.read_csv(
            test_data / path_file,
            columns=["lat", "lon", "p", "f", "h", "V_t", "Aw"],
        )

        # Run test and generate the report
        self.__run__(
            "test_zenith_attenuation",
            test_fcn="models.itu676.zenit_water_vapour_attenuation",
            df=df,
            attributes=["lat", "lon", "p", "f", "h", "V_t"],
            result_value="Aw",
            n_places=5,
        )


class ITUR676_13TestCase(ITU_TestCase):
    itu_name = "ITU-R P.676-13"
    itu_description = "Attenuation by atmospheric gases and related effects"
    MODEL_VERSIONS = {
        "itu453": 13,
        "itu676": 13,
        "itu835": 6,
        "itu836": 6,
        "itu1510": 1,
        "itu1511": 3,
        "itu2145": 0,
    }

    def test_gamma0(self):
        models.itu676.change_version(13)

        path_file = "676/ITURP676-13_gamma.csv"
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gamma0"])

        self.__run__(
            "itur676_13_gamma0",
            test_fcn="models.itu676.gamma0_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gamma0",
            n_places=5,
        )

    def test_gammaw(self):
        models.itu676.change_version(13)

        path_file = "676/ITURP676-13_gamma.csv"
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gammaw"])

        self.__run__(
            "itur676_13_gammaw",
            test_fcn="models.itu676.gammaw_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gammaw",
            n_places=5,
        )

    def test_gamma(self):
        models.itu676.change_version(13)

        path_file = "676/ITURP676-13_gamma.csv"
        df = self.read_csv(test_data / path_file, columns=["f", "P", "rho", "T", "gamma"])

        self.__run__(
            "itur676_13_gamma",
            test_fcn="models.itu676.gamma_exact",
            df=df,
            attributes=["f", "P", "rho", "T"],
            result_value="gamma",
            n_places=5,
        )

    def test_attenuation_gas(self):
        models.itu676.change_version(13)

        path_file = "676/ITURP676-13_A_gas.csv"
        df = self.read_csv(
            test_data / path_file,
            columns=["f", "el", "rho", "P", "T", "A_gas"],
        )

        self.__run__(
            "itur676_13_attenuation_gas",
            test_fcn="models.itu676.gaseous_attenuation_slant_path",
            df=df,
            attributes=["f", "el", "rho", "P", "T"],
            result_value="A_gas",
            n_places=5,
        )


class ITUR836_6TestCase(ITU_TestCase):
    itu_name = "ITU-R P.836-6"
    itu_description = "Water vapour: surface density and total columnar content"
    MODEL_VERSIONS = {"itu836": 6, "itu1511": 3}

    def test_surface_water_vapour_density_annual(self):
        # Set the version to the
        models.itu836.change_version(6)

        path_file = "836/ITURP836-6_surface_water_vapour_density_annual.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "alt", "p", "rho"])

        # Run test and generate the report
        self.__run__(
            "test_surface_water_vapour_density_annual",
            test_fcn="models.itu836.surface_water_vapour_density",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="rho",
            n_places=5,
        )

    def test_total_water_vapour_content_annual(self):
        # Set the version to the
        models.itu836.change_version(6)

        path_file = "836/ITURP836-6_total_water_vapour_content_annual.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "alt", "p", "V"])

        # Run test and generate the report
        self.__run__(
            "test_total_water_vapour_content_annual",
            test_fcn="models.itu836.total_water_vapour_content",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="V",
            n_places=5,
        )


class ITUR837_7TestCase(ITU_TestCase):
    itu_name = "ITU-R P.837-7"
    itu_description = "Characteristics of precipitation for propagation " + "modelling"
    MODEL_VERSIONS = {"itu837": 7, "itu1510": 1}

    def test_rainfall_rate(self):
        # Set the version to the
        models.itu837.change_version(7)

        path_file = "837/ITURP837-7_rainfall_rate.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "p", "Rp"])

        # Run test and generate the report
        self.__run__(
            "test_rainfall_rate",
            test_fcn="models.itu837.rainfall_rate",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Rp",
            n_places=3,
            extra_kwargs={"mode": "exact"},
        )

    def test_rainfall_rate_R001(self):
        # Set the version to the
        models.itu837.change_version(7)

        path_file = "837/ITURP837-7_rainfall_rate_R001.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "p", "Rp"])

        # Run test and generate the report
        self.__run__(
            "test_rainfall_rate_R001",
            test_fcn="models.itu837.rainfall_rate",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Rp",
            n_places=5,
        )

    def test_rainfall_rate_probability(self):
        # Set the version to the
        models.itu837.change_version(7)

        path_file = "837/ITURP837-7_rainfall_rate_probability.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "p"])

        # Run test and generate the report
        self.__run__(
            "test_rainfall_rate_probability",
            test_fcn="models.itu837.rainfall_probability",
            df=df,
            attributes=["lat", "lon"],
            result_value="p",
            n_places=5,
        )


class ITUR837_8TestCase(ITU_TestCase):
    itu_name = "ITU-R P.837-8"
    itu_description = "Characteristics of precipitation for propagation modelling"
    MODEL_VERSIONS = {"itu837": 8, "itu1510": 1}

    def test_rainfall_rate(self):
        models.itu837.change_version(8)
        df = self.read_csv(test_data / "837/ITURP837-7_rainfall_rate.csv", columns=["lat", "lon", "p", "Rp"])
        self.__run__(
            "itur837_8_rainfall_rate",
            test_fcn="models.itu837.rainfall_rate",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Rp",
            n_places=3,
            extra_kwargs={"mode": "exact"},
        )

    def test_rainfall_rate_R001(self):
        models.itu837.change_version(8)
        df = self.read_csv(test_data / "837/ITURP837-7_rainfall_rate_R001.csv", columns=["lat", "lon", "p", "Rp"])
        self.__run__(
            "itur837_8_rainfall_rate_R001",
            test_fcn="models.itu837.rainfall_rate",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Rp",
            n_places=5,
        )
        self.report[self.__class__.__name__]["itur837_8_rainfall_rate_R001"]["section_title"] = (
            "Function rainfall_rate (R0.01)"
        )

    def test_rainfall_rate_probability(self):
        models.itu837.change_version(8)
        df = self.read_csv(test_data / "837/ITURP837-7_rainfall_rate_probability.csv", columns=["lat", "lon", "p"])
        self.__run__(
            "itur837_8_rainfall_rate_probability",
            test_fcn="models.itu837.rainfall_probability",
            df=df,
            attributes=["lat", "lon"],
            result_value="p",
            n_places=5,
        )


class ITUR838_3TestCase(ITU_TestCase):
    itu_name = "ITU-R P.838-3"
    itu_description = "Specific attenuation model for rain for use in " + "prediction methods"
    MODEL_VERSIONS = {"itu838": 3}

    def test_rain_specific_attenuation(self):
        # Set the version to the
        models.itu838.change_version(3)

        path_file = "838/ITURP838-3_rain_specific_attenuation.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["el", "f", "R", "tau", "gamma_r"])

        # Run test and generate the report
        self.__run__(
            "test_rain_specific_attenuation",
            test_fcn="models.itu838.rain_specific_attenuation",
            df=df,
            attributes=["el", "f", "R", "tau"],
            result_value="gamma_r",
            n_places=5,
        )


class ITUR839_4TestCase(ITU_TestCase):
    itu_name = "ITU-R P.839-4"
    itu_description = "Rain height model for prediction methods"
    MODEL_VERSIONS = {"itu839": 4}

    def test_isoterm_0_deg(self):
        # Set the version to the
        models.itu839.change_version(4)

        path_file = "839/ITURP839-4_rain_height.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "h0"])

        # Run test and generate the report
        self.__run__(
            "test_isoterm_0_deg",
            test_fcn="models.itu839.isoterm_0",
            df=df,
            attributes=["lat", "lon"],
            result_value="h0",
            n_places=5,
        )

    def test_rain_height(self):
        # Set the version to the
        models.itu839.change_version(4)

        path_file = "839/ITURP839-4_rain_height.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "hr"])

        # Run test and generate the report
        self.__run__(
            "test_rain_height",
            test_fcn="models.itu839.rain_height",
            df=df,
            attributes=["lat", "lon"],
            result_value="hr",
            n_places=5,
        )


class ITUR840_8TestCase(ITU_TestCase):
    itu_name = "ITU-R P.840-8"
    itu_description = "Attenuation due to clouds and fog"
    MODEL_VERSIONS = {"itu840": 8}

    def test_columnar_content_reduced_liquid(self):
        # Set the version to the
        models.itu840.change_version(8)

        path_file = "840/ITURP840-8_columnar_content_reduced_liquid.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "p", "Lred"])

        # Run test and generate the report
        self.__run__(
            "test_columnar_content_reduced_liquid",
            test_fcn="models.itu840.columnar_content_reduced_liquid",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Lred",
            n_places=5,
        )

    def test_cloud_attenuation(self):
        # Set the version to the
        models.itu840.change_version(8)

        path_file = "840/ITURP840-8_cloud_attenuation.csv"
        # Read the test data
        df = self.read_csv(
            test_data / path_file,
            columns=["lat", "lon", "f", "el", "p", "Ac"],
        )

        # Run test and generate the report
        self.__run__(
            "test_cloud_attenuation",
            test_fcn="models.itu840.cloud_attenuation",
            df=df,
            attributes=["lat", "lon", "f", "el", "p"],
            result_value="Ac",
            n_places=5,
        )


class ITUR840_9TestCase(ITU_TestCase):
    itu_name = "ITU-R P.840-9"
    itu_description = "Attenuation due to clouds and fog"
    MODEL_VERSIONS = {"itu840": 9}

    def test_columnar_content_reduced_liquid(self):
        models.itu840.change_version(9)

        path_file = "840/ITURP840-9_columnar_content_reduced_liquid.csv"
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "p", "Lred"])

        self.__run__(
            "itur840_9_columnar_content_reduced_liquid",
            test_fcn="models.itu840.columnar_content_reduced_liquid",
            df=df,
            attributes=["lat", "lon", "p"],
            result_value="Lred",
            n_places=5,
        )

    def test_cloud_attenuation(self):
        models.itu840.change_version(9)

        path_file = "840/ITURP840-9_cloud_attenuation.csv"
        df = self.read_csv(
            test_data / path_file,
            columns=["lat", "lon", "f", "el", "p", "Ac"],
        )

        self.__run__(
            "itur840_9_cloud_attenuation",
            test_fcn="models.itu840.cloud_attenuation",
            df=df,
            attributes=["lat", "lon", "f", "el", "p"],
            result_value="Ac",
            n_places=5,
        )

    def test_cloud_attenuation_lognormal(self):
        models.itu840.change_version(9)

        path_file = "840/ITURP840-9_cloud_attenuation_lognormal.csv"
        df = self.read_csv(
            test_data / path_file,
            columns=["lat", "lon", "f", "el", "p", "Ac"],
        )

        self.__run__(
            "itur840_9_cloud_attenuation_lognormal",
            test_fcn="models.itu840.cloud_attenuation_lognormal",
            df=df,
            attributes=["lat", "lon", "f", "el", "p"],
            result_value="Ac",
            n_places=5,
        )


class ITUR1510_1TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1510-1"
    itu_description = "Mean surface temperature"
    MODEL_VERSIONS = {"itu1510": 1}

    def test_surface_mean_temperature(self):
        # Set the version to the
        models.itu1510.change_version(1)

        path_file = "1510/ITURP1510-1_temperature.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "T"])

        # Run test and generate the report
        self.__run__(
            "test_surface_mean_temperature",
            test_fcn="models.itu1510.surface_mean_temperature",
            df=df,
            attributes=["lat", "lon"],
            result_value="T",
            n_places=5,
        )


class ITUR1511_1TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1511-1"
    itu_description = "Topography for Earth-to-space propagation modelling"
    MODEL_VERSIONS = {"itu1511": 1}

    def test_topographic_altitude(self):
        # Set the version to the
        models.itu1511.change_version(1)

        path_file = "1511/ITURP1511-1_topographic_altitude.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "hs"])

        # Run test and generate the report
        self.__run__(
            "test_topographic_altitude",
            test_fcn="models.itu1511.topographic_altitude",
            df=df,
            attributes=["lat", "lon"],
            result_value="hs",
            n_places=5,
        )


class ITUR1511_2TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1511-2"
    itu_description = "Topography for Earth-to-space propagation modelling"
    MODEL_VERSIONS = {"itu1511": 2}

    def test_topographic_altitude(self):
        # Set the version to the
        models.itu1511.change_version(2)

        path_file = "1511/ITURP1511-2_topographic_altitude.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["lat", "lon", "hs"])

        # Run test and generate the report
        self.__run__(
            "itur1511_2_topographic_altitude",
            test_fcn="models.itu1511.topographic_altitude",
            df=df,
            attributes=["lat", "lon"],
            result_value="hs",
            n_places=5,
        )


class ITUR1511_3TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1511-3"
    itu_description = "Topography for Earth-space propagation modelling"
    MODEL_VERSIONS = {"itu1511": 3}

    def test_topographic_altitude(self):
        models.itu1511.change_version(3)
        df = self.read_csv(test_data / "1511/ITURP1511-3_topographic_altitude.csv", columns=["lat", "lon", "hs"])
        self.__run__(
            "itur1511_3_topographic_altitude",
            test_fcn="models.itu1511.topographic_altitude",
            df=df,
            attributes=["lat", "lon"],
            result_value="hs",
            n_places=8,
        )

    def test_wgs84_geoid_undulation(self):
        models.itu1511.change_version(3)
        df = self.read_csv(
            test_data / "1511/ITURP1511-3_wgs84_geoid_undulation.csv",
            columns=["lat", "lon", "hEGM2008"],
        )
        self.__run__(
            "itur1511_3_wgs84_geoid_undulation",
            test_fcn="models.itu1511.wgs84_geoid_undulation",
            df=df,
            attributes=["lat", "lon"],
            result_value="hEGM2008",
            n_places=8,
        )


class ITUR1623_1TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1623-1"
    itu_description = "Prediction method of fade dynamics on Earth-space paths"
    MODEL_VERSIONS = {"itu1623": 1}

    def test_fade_duration_probability(self):
        # Set the version to the
        models.itu1623.change_version(1)

        path_file = "1623/ITURP1623-1_fade_duration_params.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["D", "A", "el", "f", "P"])

        # Run test and generate the report
        self.__run__(
            "test_fade_duration_probability",
            test_fcn="models.itu1623.fade_duration_probability",
            df=df,
            attributes=["D", "A", "el", "f"],
            result_value="P",
            n_places=5,
        )

    def test_fade_duration_cummulative_probability(self):
        # Set the version to the
        models.itu1623.change_version(1)

        path_file = "1623/ITURP1623-1_fade_duration_params.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["D", "A", "el", "f", "F"])

        # Run test and generate the report
        self.__run__(
            "test_fade_duration_cummulative_probability",
            test_fcn="models.itu1623.fade_duration_cummulative_probability",
            df=df,
            attributes=["D", "A", "el", "f"],
            result_value="F",
            n_places=5,
        )

    def test_fade_duration_total_exceedance_time(self):
        # Set the version to the
        models.itu1623.change_version(1)

        path_file = "1623/ITURP1623-1_fade_duration_params.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["D", "A", "el", "f", "T_tot", "T"])

        # Run test and generate the report
        self.__run__(
            "test_fade_duration_total_exceedance_time",
            test_fcn="models.itu1623.fade_duration_total_exceedance_time",
            df=df,
            attributes=["D", "A", "el", "f", "T_tot"],
            result_value="T",
            n_places=5,
        )

    def test_fade_duration_number_fades(self):
        # Set the version to the
        models.itu1623.change_version(1)

        path_file = "1623/ITURP1623-1_number_of_fades.csv"
        # Read the test data
        df = self.read_csv(test_data / path_file, columns=["D", "A", "el", "f", "T_tot", "N"])

        # Run test and generate the report
        self.__run__(
            "test_fade_duration_number_fades",
            test_fcn="models.itu1623.fade_duration_number_fades",
            df=df,
            attributes=["D", "A", "el", "f", "T_tot"],
            result_value="N",
            n_places=5,
        )


class ITUR2145_0TestCase(ITU_TestCase):
    itu_name = "ITU-R P.2145-0"
    itu_description = "Digital maps related to the calculation of gaseous attenuation and related effects"
    MODEL_VERSIONS = {"itu2145": 0, "itu1511": 3}

    def test_barometric_surface_pressure(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_barometric_surface_pressure.csv",
            columns=["lat", "lon", "alt", "p", "P"],
        )
        self.__run__(
            "itur2145_0_barometric_surface_pressure",
            test_fcn="models.itu2145.barometric_surface_pressure",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="P",
            n_places=5,
        )

    def test_surface_temperature(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_surface_temperature.csv",
            columns=["lat", "lon", "alt", "p", "T"],
        )
        self.__run__(
            "itur2145_0_surface_temperature",
            test_fcn="models.itu2145.surface_temperature",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="T",
            n_places=5,
        )

    def test_surface_water_vapour_density(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_surface_water_vapour_density_annual.csv",
            columns=["lat", "lon", "alt", "p", "rho"],
        )
        self.__run__(
            "itur2145_0_surface_water_vapour_density",
            test_fcn="models.itu2145.surface_water_vapour_density",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="rho",
            n_places=5,
        )

    def test_total_water_vapour_content(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_total_water_vapour_content_annual.csv",
            columns=["lat", "lon", "alt", "p", "V"],
        )
        self.__run__(
            "itur2145_0_total_water_vapour_content",
            test_fcn="models.itu2145.total_water_vapour_content",
            df=df,
            attributes=["lat", "lon", "alt", "p"],
            result_value="V",
            n_places=5,
        )

    def test_barometric_surface_pressure_mean(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_barometric_surface_pressure_mean.csv",
            columns=["lat", "lon", "alt", "P"],
        )
        self.__run__(
            "itur2145_0_barometric_surface_pressure_mean",
            test_fcn="models.itu2145.barometric_surface_pressure",
            df=df,
            attributes=["lat", "lon", "alt"],
            result_value="P",
            n_places=5,
        )

    def test_surface_temperature_mean(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_surface_temperature_mean.csv",
            columns=["lat", "lon", "alt", "T"],
        )
        self.__run__(
            "itur2145_0_surface_temperature_mean",
            test_fcn="models.itu2145.surface_temperature",
            df=df,
            attributes=["lat", "lon", "alt"],
            result_value="T",
            n_places=5,
        )

    def test_surface_water_vapour_density_mean(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_surface_water_vapour_density_annual_mean.csv",
            columns=["lat", "lon", "alt", "rho"],
        )
        self.__run__(
            "itur2145_0_surface_water_vapour_density_mean",
            test_fcn="models.itu2145.surface_water_vapour_density",
            df=df,
            attributes=["lat", "lon", "alt"],
            result_value="rho",
            n_places=5,
        )

    def test_total_water_vapour_content_mean(self):
        models.itu2145.change_version(0)
        df = self.read_csv(
            test_data / "2145/ITURP2145-0_total_water_vapour_content_annual_mean.csv",
            columns=["lat", "lon", "alt", "V"],
        )
        self.__run__(
            "itur2145_0_total_water_vapour_content_mean",
            test_fcn="models.itu2145.total_water_vapour_content",
            df=df,
            attributes=["lat", "lon", "alt"],
            result_value="V",
            n_places=5,
        )


class ITUR1144_13TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1144-13"
    itu_description = (
        "Guidelines for the application of numerical methods used in propagation methods of "
        "Radiocommunication Study Group 3 (Gaussian quadrature nodes and weights)"
    )
    MODEL_VERSIONS = {"itu1144": 13}
    _NODE_COUNTS = (16, 32, 64, 128, 256)

    def _run_quadrature_report(self, test_name, quantity_label, ref_col, out_idx):
        res = []
        for n in self._NODE_COUNTS:
            ref_path = test_data / "1144" / f"GaussQuadrature_{n}.txt"
            ref = np.loadtxt(ref_path, skiprows=1)
            X, W = models.itu1144.gaussian_quadrature_nodes_weights(n)
            computed = X if out_idx == 0 else W
            for idx_row in range(n):
                i_node = int(ref[idx_row, 0])
                res_val = float(ref[idx_row, ref_col])
                res_fcn = float(computed[idx_row])
                err = res_val - res_fcn
                err_rel = 0.0 if res_val == 0 and abs(err) < 1e-12 else round(err / res_val * 100.0, 3)
                res.append(
                    {
                        "fcn": f"models.itu1144.gaussian_quadrature_nodes_weights ({quantity_label})",
                        "n": n,
                        "i": i_node,
                        "res_val": res_val,
                        "res_fcn": res_fcn,
                        "error": err,
                        "error_rel": err_rel,
                    }
                )

        df = pd.DataFrame(res)
        order = ["fcn", "n", "i", "res_val", "res_fcn", "error", "error_rel"]
        units = {
            "n": "(nodes)",
            "i": "(index)",
            "res_val": f"({quantity_label})",
            "res_fcn": f"({quantity_label})",
        }
        self.report[self.__class__.__name__][test_name] = {
            "df": df,
            "class_name": self.__class__.__name__,
            "test_name": test_name,
            "units": units,
            "path_csv": "GaussQuadrature_{16,32,64,128,256}.txt",
            "test_fcn": "models.itu1144.gaussian_quadrature_nodes_weights",
            "section_title": f"Function gaussian_quadrature_nodes_weights ({quantity_label})",
            "quantity_label": quantity_label,
            "out_idx": out_idx,
            "attributes": ["n", "i"],
            "n_places": 14,
            "report_html": df[order],
        }

        failures = []
        for idx, ret in enumerate(res):
            try:
                self.assertAlmostEqual(ret["res_val"], ret["res_fcn"], delta=1e-14)
            except AssertionError as e:
                failures.append(f"row {idx} (n={ret['n']}, i={ret['i']}): {e}")

        if failures:
            summary = "\n".join(failures[:10])
            if len(failures) > 10:
                summary += f"\n... and {len(failures) - 10} more failures"
            self.fail(f"{test_name} failed {len(failures)}/{len(res)} rows:\n{summary}")

    def generate_code_example(self, report):
        row_1 = report["df"].iloc[0]
        n = int(row_1["n"])
        i_node = int(row_1["i"])
        var_name = "X" if report["out_idx"] == 0 else "W"
        return "\n".join(
            [
                "    import itur",
                "",
                "    # Compute Gaussian quadrature nodes and weights (ITU-R P.1144-13 §3.3)",
                f"    n = {n}  # number of quadrature nodes",
                "    X, W = itur.models.itu1144.gaussian_quadrature_nodes_weights(n=n)",
                f"    itur_val = {var_name}[{i_node - 1}]  # 1-based index i = {i_node}",
                "",
                "    # Compute error with respect to value in ITU supplemental file",
                f"    ITU_example_val = {float(row_1['res_val'])!r}",
                "    error = ITU_example_val - itur_val",
                "    error_rel = error / ITU_example_val * 100  # (%)",
            ]
        )

    def produce_rst_report(self, path_report=None):
        out_dir = path_report or html_path
        ret = []
        title = f"Validation results {self.itu_name}"
        ret.append(title)
        ret.append("=" * len(title))
        ret.append("")
        ret.append(desc_validation.format(self.itu_name, self.itu_description))

        for test_name, report in self.report[self.__class__.__name__].items():
            table = self.create_html_table(report, include_header=True)
            html_file = Path(out_dir) / (test_name + "_table.html")
            with html_file.open("w", encoding="utf-8") as fd:
                fd.write(table)

            test_case_name = report["section_title"]
            ret.append(test_case_name)
            ret.append("-" * len(test_case_name))
            ret.append("")
            ret.append(
                desc_test_case.format(
                    f"gaussian_quadrature_nodes_weights ({report['quantity_label']})",
                    report["path_csv"],
                    self.generate_code_example(report),
                )
            )
            ret.extend(
                [
                    ".. raw:: html",
                    f"    :file: {test_name + '_table.html'}",
                    "",
                    "",
                ]
            )

        return "\n".join(ret)

    def test_gaussian_quadrature_nodes(self):
        self._run_quadrature_report(
            "itur1144_13_gaussian_quadrature_nodes",
            quantity_label="X_i",
            ref_col=1,
            out_idx=0,
        )

    def test_gaussian_quadrature_weights(self):
        self._run_quadrature_report(
            "itur1144_13_gaussian_quadrature_weights",
            quantity_label="W_i",
            ref_col=2,
            out_idx=1,
        )


class ITUR1815_1TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1815-1"
    itu_description = "Differential rain attenuation"
    MODEL_VERSIONS = {"itu1815": 1}

    # Official SG3 ValEx P.1815-1 DIFF-ATT site distributions
    _P_GRID = np.array([5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
    _A1_GRID = np.array(
        [
            1.74713409666971,
            2.52634649999471,
            3.3442580637972,
            5.26764372987366,
            8.92924627793825,
            12.2231298071711,
            15.2263617453059,
            21.2127436404787,
            28.2951690569083,
            34.1693172781348,
            39.1655222024612,
            48.1804262969282,
            57.3882855495233,
            63.9627630222241,
            68.8619439744163,
            76.1821692561692,
        ]
    )
    _A2_GRID = np.array(
        [
            1.79314007006043,
            2.59166056276219,
            3.42944654787248,
            5.39840552587587,
            9.16098855989742,
            12.5392297577638,
            15.6145580843497,
            21.7335329208538,
            28.9575156543922,
            34.9384827185333,
            40.0185970355149,
            49.1690402173951,
            58.4929456432785,
            65.1340287875149,
            70.0717065803952,
            77.4237517111765,
        ]
    )
    _P0_1 = 3.75447856475501
    _P0_2 = 4.00992699332644

    @classmethod
    def _valex_params(cls):
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=cls._P0_1,
            P_dist=cls._P_GRID,
            A_dist=cls._A1_GRID,
        )
        p2 = models.itu1815.lognormal_rain_parameters(
            P_rain=cls._P0_2,
            P_dist=cls._P_GRID,
            A_dist=cls._A2_GRID,
        )
        return p1, p2

    def test_rain_correlation(self):
        models.itu1815.change_version(1)
        df = self.read_csv(
            test_data / "1815/ITURP1815-1_rain_correlation.csv",
            columns=["d", "rho_r"],
        )
        self.__run__(
            "itur1815_1_rain_correlation",
            test_fcn="models.itu1815.rain_correlation",
            df=df,
            attributes=["d"],
            result_value="rho_r",
            n_places=12,
        )

    def test_attenuation_correlation(self):
        models.itu1815.change_version(1)
        df = self.read_csv(
            test_data / "1815/ITURP1815-1_attenuation_correlation.csv",
            columns=["d", "rho_a"],
        )
        self.__run__(
            "itur1815_1_attenuation_correlation",
            test_fcn="models.itu1815.attenuation_correlation",
            df=df,
            attributes=["d"],
            result_value="rho_a",
            n_places=12,
        )

    def test_joint_rain_attenuation_probability(self):
        models.itu1815.change_version(1)
        p1, p2 = self._valex_params()
        df = self.read_csv(
            test_data / "1815/ITURP1815-1_joint_rain_attenuation_probability.csv",
            columns=["a1", "a2", "d", "Pr"],
        )
        self.__run__(
            "itur1815_1_joint_rain_attenuation_probability",
            test_fcn="models.itu1815.joint_rain_attenuation_probability",
            df=df,
            attributes=["a1", "a2", "d"],
            result_value="Pr",
            n_places=10,
            extra_kwargs={"params1": p1, "params2": p2},
        )

    def test_differential_rain_attenuation_fixed(self):
        models.itu1815.change_version(1)
        p1, p2 = self._valex_params()
        df = self.read_csv(
            test_data / "1815/ITURP1815-1_differential_rain_attenuation_fixed.csv",
            columns=["a", "b", "d_threshold", "d", "Pr"],
        )
        test_name = "itur1815_1_differential_rain_attenuation_fixed"
        self.__run__(
            test_name,
            test_fcn="models.itu1815.differential_rain_attenuation_probability",
            df=df,
            attributes=["a", "b", "d_threshold", "d"],
            result_value="Pr",
            n_places=6,
            extra_kwargs={
                "params1": p1,
                "params2": p2,
                "lat1": -22.9,
                "el1": 55.1341018794314,
                "P_dist1": self._P_GRID,
                "A_dist1": self._A1_GRID,
            },
        )
        self.report[self.__class__.__name__][test_name]["section_title"] = (
            "Function differential_rain_attenuation_probability (fixed threshold)"
        )

    def test_differential_rain_attenuation_margin(self):
        models.itu1815.change_version(1)
        p1, p2 = self._valex_params()
        df = self.read_csv(
            test_data / "1815/ITURP1815-1_differential_rain_attenuation_margin.csv",
            columns=["a", "b", "c", "d", "Pr"],
        )
        test_name = "itur1815_1_differential_rain_attenuation_margin"
        self.__run__(
            test_name,
            test_fcn="models.itu1815.differential_rain_attenuation_probability",
            df=df,
            attributes=["a", "b", "c", "d"],
            result_value="Pr",
            n_places=6,
            extra_kwargs={
                "params1": p1,
                "params2": p2,
                "lat1": -22.9,
                "el1": 55.1341018794314,
                "P_dist1": self._P_GRID,
                "A_dist1": self._A1_GRID,
            },
        )
        self.report[self.__class__.__name__][test_name]["section_title"] = (
            "Function differential_rain_attenuation_probability (differential margin)"
        )


class ITUR1853_2TestCase(ITU_TestCase):
    itu_name = "ITU-R P.1853-2"
    itu_description = "Time series synthesis of tropospheric impairments (integral annual surface digital maps)"
    MODEL_VERSIONS = {"itu1853": 2}

    def test_annual_mean_surface_pressure(self):
        models.itu1853.change_version(2)
        df = self.read_csv(
            test_data / "1853/ITURP1853-2_annual_mean_surface_pressure.csv",
            columns=["lat", "lon", "P_annual"],
        )
        self.__run__(
            "itur1853_2_annual_mean_surface_pressure",
            test_fcn="models.itu1853.annual_mean_surface_pressure",
            df=df,
            attributes=["lat", "lon"],
            result_value="P_annual",
            n_places=3,
        )

    def test_annual_mean_water_vapour_density(self):
        models.itu1853.change_version(2)
        df = self.read_csv(
            test_data / "1853/ITURP1853-2_annual_mean_water_vapour_density.csv",
            columns=["lat", "lon", "WV_annual"],
        )
        self.__run__(
            "itur1853_2_annual_mean_water_vapour_density",
            test_fcn="models.itu1853.annual_mean_water_vapour_density",
            df=df,
            attributes=["lat", "lon"],
            result_value="WV_annual",
            n_places=4,
        )


class ITUR2108_1TestCase(ITU_TestCase):
    itu_name = "ITU-R P.2108-1"
    itu_description = "Prediction of clutter loss"
    MODEL_VERSIONS = {"itu2108": 1}

    def test_clutter_loss_height_gain(self):
        models.itu2108.change_version(1)
        df = self.read_csv(
            test_data / "2108/ITURP2108-1_Sect3_1.csv",
            columns=["f", "h", "clutter_type", "R", "w_s", "A_h"],
        )
        self.__run__(
            "itur2108_1_clutter_loss_height_gain",
            test_fcn="models.itu2108.clutter_loss_height_gain",
            df=df,
            attributes=["f", "h", "clutter_type", "R", "w_s"],
            result_value="A_h",
            n_places=10,
        )

    def test_clutter_loss_terrestrial(self):
        models.itu2108.change_version(1)
        path = test_data / "2108/ITURP2108-1_Sect3_2.csv"
        self.path_name = path
        self.units = {"f": "(GHz)", "d": "(km)", "p": "(%)", "L_ctt": "(dB)"}
        df = pd.read_csv(path).rename(columns={"f_GHz": "f", "d_km": "d", "p_pct": "p", "L_ctt_dB": "L_ctt"})
        self.__run__(
            "itur2108_1_clutter_loss_terrestrial",
            test_fcn="models.itu2108.clutter_loss_terrestrial",
            df=df,
            attributes=["f", "d", "p"],
            result_value="L_ctt",
            n_places=10,
        )

    def test_clutter_loss_earth_space(self):
        models.itu2108.change_version(1)
        path = test_data / "2108/ITURP2108-1_Sect3_3.csv"
        self.path_name = path
        self.units = {"f": "(GHz)", "el": "(deg)", "p": "(%)", "L_ces": "(dB)"}
        df = pd.read_csv(path).rename(columns={"f_GHz": "f", "el_deg": "el", "p_pct": "p", "L_ces_dB": "L_ces"})
        self.__run__(
            "itur2108_1_clutter_loss_earth_space",
            test_fcn="models.itu2108.clutter_loss_earth_space",
            df=df,
            attributes=["f", "el", "p"],
            result_value="L_ces",
            n_places=10,
        )


class ITUR2108_2TestCase(ITU_TestCase):
    itu_name = "ITU-R P.2108-2"
    itu_description = "Prediction of clutter loss"
    MODEL_VERSIONS = {"itu2108": 2}

    def test_clutter_loss_height_gain(self):
        models.itu2108.change_version(2)
        df = self.read_csv(
            test_data / "2108/ITURP2108-1_Sect3_1.csv",
            columns=["f", "h", "clutter_type", "R", "w_s", "A_h"],
        )
        self.__run__(
            "itur2108_2_clutter_loss_height_gain",
            test_fcn="models.itu2108.clutter_loss_height_gain",
            df=df,
            attributes=["f", "h", "clutter_type", "R", "w_s"],
            result_value="A_h",
            n_places=10,
        )

    def test_clutter_loss_terrestrial(self):
        models.itu2108.change_version(2)
        path = test_data / "2108/ITURP2108-1_Sect3_2.csv"
        self.path_name = path
        self.units = {"f": "(GHz)", "d": "(km)", "p": "(%)", "L_ctt": "(dB)"}
        df = pd.read_csv(path).rename(columns={"f_GHz": "f", "d_km": "d", "p_pct": "p", "L_ctt_dB": "L_ctt"})
        self.__run__(
            "itur2108_2_clutter_loss_terrestrial",
            test_fcn="models.itu2108.clutter_loss_terrestrial",
            df=df,
            attributes=["f", "d", "p"],
            result_value="L_ctt",
            n_places=10,
        )

    def test_clutter_loss_earth_space(self):
        models.itu2108.change_version(2)
        path = test_data / "2108/ITURP2108-2_Sect3_3.csv"
        self.path_name = path
        self.units = {"f": "(GHz)", "el": "(deg)", "p": "(%)", "h": "(m)", "h_m": "(m)", "L_ces": "(dB)"}
        df = pd.read_csv(path, skipinitialspace=True).rename(
            columns={
                "f (GHz)": "f",
                "theta (deg)": "el",
                "p (%)": "p",
                "h (m)": "h",
                "hm (m)": "h_m",
                "Lces (dB)": "L_ces",
            }
        )
        self.__run__(
            "itur2108_2_clutter_loss_earth_space",
            test_fcn="models.itu2108.clutter_loss_earth_space",
            df=df,
            attributes=["f", "el", "p", "h", "h_m"],
            result_value="L_ces",
            n_places=6,
        )


class ITUR2109_2TestCase(ITU_TestCase):
    itu_name = "ITU-R P.2109-2"
    itu_description = "Prediction of building entry loss"
    MODEL_VERSIONS = {"itu2109": 2}

    def _run_bel(self, test_name, building_type, col_name):
        models.itu2109.change_version(2)
        path = test_data / "2109/ITURP2109-2_BEL.csv"
        self.path_name = path
        self.units = {
            "f": "(GHz)",
            "el": "(deg)",
            "p": "(%)",
            "building_type": "(type)",
            "L_BEL": "(dB)",
        }
        raw = pd.read_csv(path)
        df = pd.DataFrame(
            {
                "f": raw["f_GHz"],
                "el": raw["el_deg"],
                "p": raw["p_pct"],
                "building_type": building_type,
                "L_BEL": raw[col_name],
            }
        )
        self.__run__(
            test_name,
            test_fcn="models.itu2109.building_entry_loss",
            df=df,
            attributes=["f", "el", "p", "building_type"],
            result_value="L_BEL",
            n_places=9,
        )
        self.report[self.__class__.__name__][test_name]["section_title"] = f"Function building_entry_loss ({building_type})"

    def produce_rst_report(self, path_report=None):
        out_dir = path_report or html_path
        ret = []
        title = f"Validation results {self.itu_name}"
        ret.append(title)
        ret.append("=" * len(title))
        ret.append("")
        ret.append(desc_validation.format(self.itu_name, self.itu_description))

        for test_name, report in self.report[self.__class__.__name__].items():
            table = self.create_html_table(report, include_header=True)
            html_file = Path(out_dir) / (test_name + "_table.html")
            with html_file.open("w", encoding="utf-8") as fd:
                fd.write(table)

            test_case_name = report.get("section_title", f"Function {report['test_fcn'].split('.')[-1]}")
            ret.append(test_case_name)
            ret.append("-" * len(test_case_name))
            ret.append("")
            ret.append(
                desc_test_case.format(
                    report["test_fcn"].split(".")[-1],
                    Path(report["path_csv"]).name,
                    self.generate_code_example(report),
                )
            )
            ret.extend(
                [
                    ".. raw:: html",
                    f"    :file: {test_name + '_table.html'}",
                    "",
                    "",
                ]
            )

        return "\n".join(ret)

    def test_building_entry_loss_traditional(self):
        self._run_bel(
            "itur2109_2_building_entry_loss_traditional",
            building_type="traditional",
            col_name="L_BEL_traditional_dB",
        )

    def test_building_entry_loss_thermally_efficient(self):
        self._run_bel(
            "itur2109_2_building_entry_loss_thermally_efficient",
            building_type="thermally-efficient",
            col_name="L_BEL_thermally_efficient_dB",
        )


class End2EndTestCase(ITU_TestCase):
    itu_name = "End-to-End Attenuation Components (ITU-R P.618-14)"
    itu_description = (
        "End-to-end slant-path attenuation validation broken down by gaseous, cloud, rain, scintillation, and total components"
    )
    MODEL_VERSIONS = SLANT_PATH_VERSIONS

    def test_total_gaseous_attenuation(self):
        df = self.read_csv(
            test_data / "e2e/e2e_A_gaseous.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )
        self.__run__(
            "end2end_gaseous_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={
                "include_rain": False,
                "include_gas": True,
                "include_scintillation": False,
                "include_clouds": False,
            },
        )

    def test_total_rain_attenuation(self):
        df = self.read_csv(
            test_data / "e2e/e2e_A_rain.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )
        self.__run__(
            "end2end_rain_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={
                "rain_rate_mode": "exact",
                "include_rain": True,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": False,
            },
        )

    def test_total_scintillation_attenuation(self):
        df = self.read_csv(
            test_data / "e2e/e2e_A_scintillation.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )
        self.__run__(
            "end2end_scintillation_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={
                "include_rain": False,
                "include_gas": False,
                "include_scintillation": True,
                "include_clouds": False,
            },
        )

    def test_total_cloud_attenuation(self):
        df = self.read_csv(
            test_data / "e2e/e2e_A_cloud.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )
        self.__run__(
            "end2end_cloud_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={
                "include_rain": False,
                "include_gas": False,
                "include_scintillation": False,
                "include_clouds": True,
            },
        )

    def test_total_attenuation(self):
        df = self.read_csv(
            test_data / "e2e/e2e_A_total.csv",
            columns=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs", "A_total"],
        )
        self.__run__(
            "end2end_total_attenuation",
            test_fcn="atmospheric_attenuation_slant_path",
            df=df,
            attributes=["lat", "lon", "f", "el", "p", "D", "eta", "tau", "hs"],
            result_value="A_total",
            n_places=5,
            extra_kwargs={"rain_rate_mode": "exact"},
        )


class TestValidationReports(HermeticTestCase):
    def _assert_recommendation_report(self, test_case_cls, method_names):
        import tempfile

        suite = ITU_Suite()
        for method_name in method_names:
            suite.add_test(test_case_cls(method_name))

        result = test.TextTestRunner(verbosity=0).run(suite)
        self.assertTrue(
            result.wasSuccessful(),
            f"{test_case_cls.__name__} report suite had {len(result.failures)} failure(s) and {len(result.errors)} error(s)",
        )
        with tempfile.TemporaryDirectory() as tmp_dir:
            suite.rst_reports(tmp_dir)

    def test_validation_report_itu453_14(self):
        self._assert_recommendation_report(ITUR453_14TestCase, ["test_wet_term_radio_refractivity"])

    def test_validation_report_itu530_14(self):
        self._assert_recommendation_report(
            ITUR530_14TestCase,
            [
                "test_rain_attenuation",
                "test_xpd_outage_precipitation",
            ],
        )

    def test_validation_report_itu530_19(self):
        self._assert_recommendation_report(
            ITUR530_19TestCase,
            [
                "test_rain_attenuation",
                "test_xpd_outage_precipitation",
                "test_multipath_small_percentages",
                "test_multipath_all_percentages",
            ],
        )

    def test_validation_report_itu618_13(self):
        self._assert_recommendation_report(
            ITUR618_13TestCase,
            [
                "test_rain_attenuation",
                "test_rain_probability",
                "test_scintillation_attenuation",
                "test_total_attenuation",
                "test_cross_polarization_discrimination",
            ],
        )

    def test_validation_report_itu618_14(self):
        self._assert_recommendation_report(
            ITUR618_14TestCase,
            [
                "test_rain_attenuation",
                "test_rain_probability",
                "test_scintillation_attenuation",
                "test_total_attenuation",
                "test_cross_polarization_discrimination",
            ],
        )

    def test_validation_report_itu676_12(self):
        self._assert_recommendation_report(
            ITUR676_12TestCase,
            [
                "test_gamma0",
                "test_gammaw",
                "test_gamma",
                "test_zenith_attenuation",
                "test_attenuation_gas",
            ],
        )

    def test_validation_report_itu676_13(self):
        self._assert_recommendation_report(
            ITUR676_13TestCase,
            ["test_gamma0", "test_gammaw", "test_gamma", "test_attenuation_gas"],
        )

    def test_validation_report_itu836_6(self):
        self._assert_recommendation_report(
            ITUR836_6TestCase,
            [
                "test_surface_water_vapour_density_annual",
                "test_total_water_vapour_content_annual",
            ],
        )

    def test_validation_report_itu837_7(self):
        self._assert_recommendation_report(
            ITUR837_7TestCase,
            [
                "test_rainfall_rate",
                "test_rainfall_rate_probability",
                "test_rainfall_rate_R001",
            ],
        )

    def test_validation_report_itu837_8(self):
        self._assert_recommendation_report(
            ITUR837_8TestCase,
            [
                "test_rainfall_rate",
                "test_rainfall_rate_probability",
                "test_rainfall_rate_R001",
            ],
        )

    def test_validation_report_itu838_3(self):
        self._assert_recommendation_report(ITUR838_3TestCase, ["test_rain_specific_attenuation"])

    def test_validation_report_itu839_4(self):
        self._assert_recommendation_report(ITUR839_4TestCase, ["test_isoterm_0_deg", "test_rain_height"])

    def test_validation_report_itu840_8(self):
        self._assert_recommendation_report(
            ITUR840_8TestCase,
            ["test_columnar_content_reduced_liquid", "test_cloud_attenuation"],
        )

    def test_validation_report_itu840_9(self):
        self._assert_recommendation_report(
            ITUR840_9TestCase,
            [
                "test_columnar_content_reduced_liquid",
                "test_cloud_attenuation",
                "test_cloud_attenuation_lognormal",
            ],
        )

    def test_validation_report_itu1144_13(self):
        self._assert_recommendation_report(
            ITUR1144_13TestCase,
            [
                "test_gaussian_quadrature_nodes",
                "test_gaussian_quadrature_weights",
            ],
        )

    def test_validation_report_itu1510_1(self):
        self._assert_recommendation_report(ITUR1510_1TestCase, ["test_surface_mean_temperature"])

    def test_validation_report_itu1511_1(self):
        self._assert_recommendation_report(ITUR1511_1TestCase, ["test_topographic_altitude"])

    def test_validation_report_itu1511_2(self):
        self._assert_recommendation_report(ITUR1511_2TestCase, ["test_topographic_altitude"])

    def test_validation_report_itu1511_3(self):
        self._assert_recommendation_report(
            ITUR1511_3TestCase,
            ["test_topographic_altitude", "test_wgs84_geoid_undulation"],
        )

    def test_validation_report_itu1623_1(self):
        self._assert_recommendation_report(
            ITUR1623_1TestCase,
            [
                "test_fade_duration_cummulative_probability",
                "test_fade_duration_number_fades",
                "test_fade_duration_probability",
                "test_fade_duration_total_exceedance_time",
            ],
        )

    def test_validation_report_itu1815_1(self):
        self._assert_recommendation_report(
            ITUR1815_1TestCase,
            [
                "test_rain_correlation",
                "test_attenuation_correlation",
                "test_joint_rain_attenuation_probability",
                "test_differential_rain_attenuation_fixed",
                "test_differential_rain_attenuation_margin",
            ],
        )

    def test_validation_report_itu1853_2(self):
        self._assert_recommendation_report(
            ITUR1853_2TestCase,
            [
                "test_annual_mean_surface_pressure",
                "test_annual_mean_water_vapour_density",
            ],
        )

    def test_validation_report_itu2108_1(self):
        self._assert_recommendation_report(
            ITUR2108_1TestCase,
            [
                "test_clutter_loss_height_gain",
                "test_clutter_loss_terrestrial",
                "test_clutter_loss_earth_space",
            ],
        )

    def test_validation_report_itu2108_2(self):
        self._assert_recommendation_report(
            ITUR2108_2TestCase,
            [
                "test_clutter_loss_height_gain",
                "test_clutter_loss_terrestrial",
                "test_clutter_loss_earth_space",
            ],
        )

    def test_validation_report_itu2109_2(self):
        self._assert_recommendation_report(
            ITUR2109_2TestCase,
            [
                "test_building_entry_loss_traditional",
                "test_building_entry_loss_thermally_efficient",
            ],
        )

    def test_run_raises_on_mismatch(self):
        # Regression test: ITU_TestCase.__run__ must raise AssertionError
        # instead of swallowing it and printing to stdout.
        tc = ITUR1510_1TestCase("test_surface_mean_temperature")
        tc.setUp()
        try:
            tc.path_name = "synthetic.csv"
            tc.units = {"lat": "(deg)", "lon": "(deg)", "T": "(K)"}
            df = pd.DataFrame([{"lat": 40.4, "lon": -3.7, "T": -999.0}])
            with self.assertRaises(AssertionError):
                tc.__run__(
                    "test_mismatch",
                    test_fcn="models.itu1510.surface_mean_temperature",
                    df=df,
                    attributes=["lat", "lon"],
                    result_value="T",
                    n_places=5,
                )
        finally:
            tc.report[tc.__class__.__name__].pop("test_mismatch", None)
            tc.tearDown()
            tc.doCleanups()


if __name__ == "__main__":
    suite = create_ITU_suite()
    print("Validation tests for the ITU-R models")
    print("------------------------")
    print(f"A total of {suite.countTestCases()} test-cases are going to be tested")
    sys.stdout.flush()
    result = test.TextTestRunner(verbosity=2).run(suite)
    # suite.html_reports(html_path)
    suite.rst_reports(html_path)
    if not result.wasSuccessful():
        sys.exit(1)
