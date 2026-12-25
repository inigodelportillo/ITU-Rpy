import importlib
import re
from functools import reduce
from pathlib import Path

import requests


def make_rst_table(grid):
    cell_width = 2 + max(reduce(lambda x, y: x + y, [[len(item) for item in row] for row in grid], []))
    num_cols = len(grid[0])
    rst = table_div(num_cols, cell_width, 0)
    header_flag = 1
    for row in grid:
        new_row = "| " + "| ".join([normalize_cell(x, cell_width - 1) for x in row])
        rst = rst + new_row
        rst = rst + " " * ((cell_width + 1) * num_cols - len(new_row)) + "|\n"
        rst = rst + table_div(num_cols, cell_width, header_flag)
        header_flag = 0
    return rst


def table_div(num_cols, col_width, header_flag):
    if header_flag == 1:
        return num_cols * ("+" + (col_width) * "=") + "+\n"
    return num_cols * ("+" + (col_width) * "-") + "+\n"


def normalize_cell(string, length):
    return string + ((length - len(string)) * " ")


def normalize_date(date_str):
    """Normalize ITU-R date strings (e.g. ``(09/2025)``, ``09/25``, ``09.94``, ``2025-09``) to ``YYYY-MM``."""
    cleaned = date_str.strip().replace("(", "").replace(")", "")
    if re.fullmatch(r"\d{4}-\d{2}", cleaned):
        return cleaned
    match = re.fullmatch(r"(\d{2})[/.](\d{2}|\d{4})", cleaned)
    if match:
        month, year = match.groups()
        if len(year) == 2:
            year = f"19{year}" if int(year) >= 70 else f"20{year}"
        return f"{year}-{month}"
    return cleaned


URL = "https://www.itu.int/rec/R-REC-P.{0}/en"
URL_PDF = "https://www.itu.int/dms_pubrec/itu-r/rec/p/R-REC-P.{0}!!PDF-E.pdf"
RECs = [
    453,
    525,
    530,
    618,
    676,
    678,
    833,
    835,
    836,
    837,
    838,
    839,
    840,
    841,
    1144,
    1510,
    1511,
    1623,
    1815,
    1853,
    2108,
    2109,
    2145,
]


def main():
    apidoc_dir = Path(__file__).resolve().parent / "apidoc"
    for rec_num in RECs:
        rec = str(rec_num)
        url = URL.format(rec)
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
        txt = resp.text.replace("\xa0", " ")
        header = re.findall("<strong>(.+)</strong>", txt)[0]
        title = header.split(":", 1)[0].strip().capitalize()
        desc = header.split(":", 1)[-1].strip()
        approved_in = normalize_date(re.findall("Approved in (.+)</p>", txt)[0])

        recs_and_links = re.findall('<a href="(.+)"><strong>(.+)</strong></a>', txt)

        # Latest version
        link_latest, name_latest = recs_and_links[0]
        name_latest, date_latest = name_latest.strip().split(" ")
        date_latest = normalize_date(date_latest)
        code_latest = rec + link_latest.split(rec)[-1]
        link_latest = URL.format(code_latest)
        pdf_latest = URL_PDF.format(code_latest)

        table = [
            ["Title", "PDF", "Latest approved in"],
            [
                f"`Recommendation ITU-R {title} <{url}>`__",
                f"`[PDF] <{pdf_latest}>`__",
                approved_in,
            ],
            [desc],
            ["**Current recommendation version (In force)**", "", "**Date**"],
            [
                f"`Recommendation ITU-R {name_latest} <{link_latest}>`__",
                f"`[PDF] <{pdf_latest}>`__",
                date_latest,
            ],
        ]

        rec_implemented = [["**Recommendations implemented in ITU-Rpy**", "", "**Date**"]]

        rec_not_implemented = [["**Recommendations not implemented in ITU-Rpy**", "", "**Date**"]]

        module = importlib.import_module(f"itur.models.itu{rec}")

        recs_and_links = sorted(recs_and_links, key=lambda x: (len(x[1]), x))[::-1]
        for rec_link, rec_name in recs_and_links:
            name, date = rec_name.split(" ")
            date = normalize_date(date)
            code_rec = rec + rec_link.split(rec)[-1]

            link = URL.format(code_rec)
            pdf_link = URL_PDF.format(code_rec)
            version = int(name.split("-")[-1].strip())

            # Check if version is available in ITU-Rpy
            try:
                module.change_version(version)
                rec_implemented.append(
                    [
                        f"`Recommendation ITU-R {name} <{link}>`__",
                        f"`[PDF] <{pdf_link}>`__",
                        date,
                    ]
                )
            except ValueError:
                rec_not_implemented.append(
                    [
                        f"`Recommendation ITU-R {name} <{link}>`__",
                        f"`[PDF] <{pdf_link}>`__",
                        date,
                    ]
                )

        # Join tables that have rows
        if len(rec_implemented) > 1:
            table += rec_implemented

        if len(rec_not_implemented) > 1:
            table += rec_not_implemented

        # Write table to a file
        table_str = make_rst_table(table)
        output_path = apidoc_dir / f"itu{rec}_table.rst"
        with output_path.open("w") as fd:
            fd.write(table_str)


if __name__ == "__main__":
    main()
