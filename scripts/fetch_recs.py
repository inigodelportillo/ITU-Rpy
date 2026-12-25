#!/usr/bin/env python3
"""Download and archive ITU-R Recommendation PDFs and extracted plain text.

Discovers every implemented recommendation version (``_ITU<num>_<ver>``) in
``itur/models/`` and populates ``recs/<num>/`` with two files per version:

* ``recs/<num>/P.<num>-<ver>.pdf``
* ``recs/<num>/P.<num>-<ver>.txt``

For historical recommendations that ITU-R only distributes as Microsoft Word
documents (``.doc`` / ``.docx``), the document is converted to PDF using
headless LibreOffice before extracting text with ``pdftotext``.

Usage
-----
    python scripts/fetch_recs.py                 # fetch all implemented versions
    python scripts/fetch_recs.py 618 676         # fetch specific recommendations
    python scripts/fetch_recs.py --force         # re-download and re-extract existing files
"""

from __future__ import annotations

import argparse
import ast
import re
import shutil
import subprocess
import tempfile
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
MODELS_DIR = REPO_ROOT / "itur" / "models"
DEFAULT_OUT_DIR = REPO_ROOT / "recs"

ITU_BASE_URL = "https://www.itu.int"
USER_AGENT = "Mozilla/5.0 (ITU-Rpy recommendation archiver)"
HTTP_TIMEOUT = 60
HTTP_RETRIES = 3

# Historical CCIR links point to full scanned Volume V books (100-500 pages).
# Slice those PDFs to the exact 1-based inclusive page range of the recommendation.
HISTORY_PAGE_RANGES: dict[tuple[int, int], tuple[int, int]] = {
    (525, 0): (18, 22),  # CCIR (Kyoto, 1978) Vol. V: Recommendation 525
    (525, 1): (27, 32),  # CCIR (Geneva, 1982) Vol. V: Recommendation 525-1
    (676, 0): (63, 63),  # CCIR (Dusseldorf, 1990) Vol. V: Recommendation 676
}


@dataclass(frozen=True)
class RecSpec:
    """Specification for an implemented ITU-R recommendation version."""

    rec_num: int
    version: int
    link: str | None

    @property
    def label(self) -> str:
        """Short identifier such as ``P.618-14``."""
        return f"P.{self.rec_num}-{self.version}"


def discover_recommendations(models_dir: Path = MODELS_DIR) -> list[RecSpec]:
    """Discover all implemented recommendation versions in ``itur/models/``.

    Parameters
    ----------
    models_dir : pathlib.Path, optional
        Directory containing ``itu*.py`` model modules.

    Returns
    -------
    specs : list of RecSpec
        Sorted list of discovered recommendation versions and their ITU links.
    """
    specs: list[RecSpec] = []
    for path in sorted(models_dir.glob("itu*.py")):
        match_file = re.search(r"itu(\d+)\.py$", path.name)
        if not match_file:
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in tree.body:
            if not isinstance(node, ast.ClassDef):
                continue
            match_cls = re.match(r"^_ITU(\d+)_(\d+)_?$", node.name)
            if not match_cls:
                continue
            rec_num = int(match_cls.group(1))
            version = int(match_cls.group(2))
            link: str | None = None
            for sub in ast.walk(node):
                if isinstance(sub, ast.Assign):
                    for target in sub.targets:
                        if (
                            isinstance(target, ast.Attribute)
                            and isinstance(target.value, ast.Name)
                            and target.value.id == "self"
                            and target.attr == "link"
                            and isinstance(sub.value, ast.Constant)
                            and isinstance(sub.value.value, str)
                        ):
                            link = sub.value.value
            specs.append(RecSpec(rec_num=rec_num, version=version, link=link))
    specs.sort(key=lambda s: (s.rec_num, s.version))
    return specs


def _http_get(url: str) -> bytes:
    """Fetch raw bytes from an HTTP(S) URL with simple retry backoff.

    Parameters
    ----------
    url : str
        URL to retrieve.

    Returns
    -------
    data : bytes
        Response body bytes.
    """
    last_exc: Exception | None = None
    for attempt in range(HTTP_RETRIES):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=HTTP_TIMEOUT) as resp:
                return resp.read()
        except Exception as exc:
            last_exc = exc
            if attempt + 1 < HTTP_RETRIES:
                time.sleep(1.5 * (attempt + 1))
    assert last_exc is not None
    raise last_exc


def _http_exists(url: str) -> bool:
    """Return True if an HTTP HEAD request succeeds with a PDF content type.

    Parameters
    ----------
    url : str
        Candidate URL to probe.

    Returns
    -------
    exists : bool
        Whether the URL responds with HTTP 200 and an ``application/pdf`` content type.
    """
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            ctype = (resp.headers.get("Content-Type") or "").lower()
            return resp.status == 200 and "pdf" in ctype
    except Exception:
        return False


def _resolve_itu_page_url(spec: RecSpec) -> str:
    """Resolve the ITU-R recommendation page URL when ``self.link`` is omitted.

    Parameters
    ----------
    spec : RecSpec
        Recommendation version specification.

    Returns
    -------
    url : str
        Resolved ITU-R recommendation page or direct PDF URL.
    """
    if spec.link:
        return spec.link
    index_url = f"{ITU_BASE_URL}/rec/R-REC-P.{spec.rec_num}/en"
    html = _http_get(index_url).decode("latin-1", errors="replace")
    pattern = rf"R-REC-P\.{spec.rec_num}-{spec.version}-\d{{6}}-[A-Z]"
    matches = sorted(set(re.findall(pattern, html)))
    if not matches:
        raise RuntimeError(f"Could not find ITU-R page for {spec.label} on {index_url}")
    return f"{ITU_BASE_URL}/rec/{matches[-1]}/en"


def _resolve_download_url(spec: RecSpec) -> tuple[str, str]:
    """Resolve the downloadable document URL and format for a recommendation.

    Parameters
    ----------
    spec : RecSpec
        Recommendation version specification.

    Returns
    -------
    url : str
        Direct download URL for the recommendation document.
    kind : str
        Either ``'pdf'`` or ``'doc'`` indicating the source format.
    """
    page_url = _resolve_itu_page_url(spec)
    if page_url.lower().endswith(".pdf"):
        return page_url, "pdf"

    html = _http_get(page_url).decode("latin-1", errors="replace")
    hrefs = sorted(set(re.findall(r'href=["\']([^"\']*dms_pubrec[^"\']*)["\']', html, re.IGNORECASE)))

    en_pdfs = [h for h in hrefs if re.search(r"-E\.pdf$", h, re.IGNORECASE)]
    if en_pdfs:
        url = en_pdfs[0]
        return (url if url.startswith("http") else f"{ITU_BASE_URL}{url}"), "pdf"

    # Some ITU-R pages omit the PDF link in HTML even though the DMS PDF exists.
    match_id = re.search(r"(R-REC-P\.[^/]+)", page_url)
    if match_id:
        candidate = f"{ITU_BASE_URL}/dms_pubrec/itu-r/rec/p/{match_id.group(1)}!!PDF-E.pdf"
        if _http_exists(candidate):
            return candidate, "pdf"

    en_docs = [h for h in hrefs if re.search(r"-E\.(docx?|rtf)$", h, re.IGNORECASE)]
    if en_docs:
        url = en_docs[0]
        return (url if url.startswith("http") else f"{ITU_BASE_URL}{url}"), "doc"

    raise RuntimeError(f"No English PDF or Word document found for {spec.label} at {page_url}")


def _convert_doc_to_pdf(doc_bytes: bytes, suffix: str, dest_pdf: Path) -> None:
    """Convert a Microsoft Word ``.doc``/``.docx`` binary to PDF via LibreOffice.

    Parameters
    ----------
    doc_bytes : bytes
        Raw Word document content.
    suffix : str
        File extension including leading dot (e.g. ``'.doc'`` or ``'.docx'``).
    dest_pdf : pathlib.Path
        Destination path for the converted PDF.
    """
    soffice = shutil.which("libreoffice") or shutil.which("soffice")
    if not soffice:
        raise RuntimeError("libreoffice/soffice is required to convert Word-only ITU-R recommendations to PDF")

    with tempfile.TemporaryDirectory(prefix="itur_lo_") as tmp:
        tmp_path = Path(tmp)
        profile_dir = tmp_path / "profile"
        src_doc = tmp_path / f"input{suffix}"
        src_doc.write_bytes(doc_bytes)
        cmd = [
            soffice,
            f"-env:UserInstallation={profile_dir.as_uri()}",
            "--headless",
            "--norestore",
            "--convert-to",
            "pdf",
            "--outdir",
            str(tmp_path),
            str(src_doc),
        ]
        result = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=120)
        out_pdf = tmp_path / "input.pdf"
        if result.returncode != 0 or not out_pdf.is_file():
            raise RuntimeError(f"LibreOffice conversion failed ({result.returncode}): {result.stderr.strip()}")
        shutil.copyfile(out_pdf, dest_pdf)


def _slice_pdf_pages(src_pdf: Path, dest_pdf: Path, first_page: int, last_page: int) -> None:
    """Extract an inclusive 1-based page range from ``src_pdf`` into ``dest_pdf``.

    Parameters
    ----------
    src_pdf : pathlib.Path
        Source PDF containing multiple documents.
    dest_pdf : pathlib.Path
        Destination path for the sliced PDF.
    first_page : int
        First 1-based page number to include.
    last_page : int
        Last 1-based page number to include.
    """
    pdfseparate = shutil.which("pdfseparate")
    pdfunite = shutil.which("pdfunite")
    if not pdfseparate or not pdfunite:
        raise RuntimeError("pdfseparate and pdfunite (from poppler-utils) are required to slice PDFs")

    with tempfile.TemporaryDirectory(prefix="itur_pdfslice_") as tmp:
        tmp_path = Path(tmp)
        pattern = str(tmp_path / "page-%04d.pdf")
        subprocess.run(
            [pdfseparate, "-f", str(first_page), "-l", str(last_page), str(src_pdf), pattern],
            capture_output=True,
            check=True,
            timeout=120,
        )
        pages = sorted(tmp_path.glob("page-*.pdf"))
        if not pages:
            raise RuntimeError(f"pdfseparate produced no pages for {src_pdf} ({first_page}-{last_page})")
        if len(pages) == 1:
            shutil.copyfile(pages[0], dest_pdf)
        else:
            subprocess.run(
                [pdfunite, *[str(p) for p in pages], str(dest_pdf)],
                capture_output=True,
                check=True,
                timeout=120,
            )


def extract_pdf_text(pdf_path: Path, txt_path: Path) -> int:
    """Extract UTF-8 plain text from ``pdf_path`` into ``txt_path``.

    Parameters
    ----------
    pdf_path : pathlib.Path
        Input PDF file.
    txt_path : pathlib.Path
        Output plain-text file.

    Returns
    -------
    num_chars : int
        Number of non-whitespace characters extracted.
    """
    pdftotext = shutil.which("pdftotext")
    if not pdftotext:
        raise RuntimeError("pdftotext (from poppler-utils) is required to extract text from PDFs")

    result = subprocess.run(
        [pdftotext, "-layout", "-enc", "UTF-8", str(pdf_path), "-"],
        capture_output=True,
        check=True,
        timeout=120,
    )
    raw_text = result.stdout.decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
    cleaned_lines = [line.rstrip(" \t") for line in raw_text.split("\n")]
    cleaned = "\n".join(cleaned_lines).rstrip("\n") + "\n"
    txt_path.write_text(cleaned, encoding="utf-8", newline="\n")
    return len("".join(cleaned.split()))


def fetch_one(spec: RecSpec, out_dir: Path, force: bool = False) -> tuple[RecSpec, str, int, int]:
    """Download one recommendation PDF and extract its plain-text companion.

    Parameters
    ----------
    spec : RecSpec
        Recommendation version specification.
    out_dir : pathlib.Path
        Root archive directory (e.g. ``recs/``).
    force : bool, optional
        If True, overwrite existing PDF and TXT files.

    Returns
    -------
    spec : RecSpec
        Processed specification.
    source_kind : str
        ``'cached'``, ``'pdf'``, or ``'doc->pdf'``.
    pdf_bytes : int
        Size of the resulting PDF file in bytes.
    txt_chars : int
        Number of non-whitespace characters in the extracted text file.
    """
    rec_dir = out_dir / str(spec.rec_num)
    rec_dir.mkdir(parents=True, exist_ok=True)
    pdf_path = rec_dir / f"{spec.label}.pdf"
    txt_path = rec_dir / f"{spec.label}.txt"

    if not force and pdf_path.is_file() and txt_path.is_file() and pdf_path.stat().st_size > 0:
        chars = len("".join(txt_path.read_text(encoding="utf-8", errors="replace").split()))
        return spec, "cached", pdf_path.stat().st_size, chars

    url, kind = _resolve_download_url(spec)
    data = _http_get(url)

    if kind == "pdf":
        if not data.startswith(b"%PDF-"):
            raise RuntimeError(f"Downloaded content for {spec.label} from {url} is not a valid PDF")
        page_range = HISTORY_PAGE_RANGES.get((spec.rec_num, spec.version))
        if page_range is not None:
            with tempfile.TemporaryDirectory(prefix="itur_fullpdf_") as tmp:
                full_pdf = Path(tmp) / "full.pdf"
                full_pdf.write_bytes(data)
                _slice_pdf_pages(full_pdf, pdf_path, page_range[0], page_range[1])
        else:
            pdf_path.write_bytes(data)
        source_kind = "pdf"
    else:
        suffix = Path(url).suffix.lower() or ".doc"
        _convert_doc_to_pdf(data, suffix, pdf_path)
        if not pdf_path.read_bytes().startswith(b"%PDF-"):
            raise RuntimeError(f"Converted PDF for {spec.label} is not a valid PDF")
        source_kind = "doc->pdf"

    txt_chars = extract_pdf_text(pdf_path, txt_path)
    return spec, source_kind, pdf_path.stat().st_size, txt_chars


def main(argv: list[str] | None = None) -> int:
    """CLI entry point for archiving ITU-R Recommendation PDFs and text.

    Parameters
    ----------
    argv : list of str or None, optional
        Command-line arguments (defaults to ``sys.argv[1:]``).

    Returns
    -------
    exit_code : int
        Zero on success, non-zero if any recommendation fails.
    """
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("recs", nargs="*", type=int, help="Specific recommendation numbers to fetch (default: all)")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output root directory (default: recs/)")
    parser.add_argument("--workers", type=int, default=8, help="Number of parallel workers (default: 8)")
    parser.add_argument("--force", action="store_true", help="Re-download and re-extract existing files")
    args = parser.parse_args(argv)

    specs = discover_recommendations()
    if args.recs:
        wanted = set(args.recs)
        specs = [s for s in specs if s.rec_num in wanted]

    print(f"Archiving {len(specs)} ITU-R recommendation versions into {args.out_dir} ...")

    failures: list[tuple[RecSpec, Exception]] = []
    low_text: list[tuple[RecSpec, int]] = []
    total_pdf_bytes = 0
    counts = {"pdf": 0, "doc->pdf": 0, "cached": 0}

    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futures = {pool.submit(fetch_one, spec, args.out_dir, args.force): spec for spec in specs}
        for future in as_completed(futures):
            spec = futures[future]
            try:
                _, kind, pdf_size, txt_chars = future.result()
                counts[kind] += 1
                total_pdf_bytes += pdf_size
                if txt_chars < 200:
                    low_text.append((spec, txt_chars))
                print(f"  [OK] {spec.label:10s} ({kind:8s}) pdf={pdf_size / 1024:7.1f} KB  txt_chars={txt_chars}")
            except Exception as exc:
                failures.append((spec, exc))
                print(f"  [ERR] {spec.label:10s}: {exc}")

    print(
        f"\nDone: {len(specs) - len(failures)}/{len(specs)} succeeded "
        f"(pdf={counts['pdf']}, doc->pdf={counts['doc->pdf']}, cached={counts['cached']}), "
        f"total PDF size={total_pdf_bytes / (1024 * 1024):.1f} MB."
    )
    if low_text:
        print("\nLow-text PDFs (< 200 non-whitespace chars — possibly scanned images):")
        for spec, chars in sorted(low_text, key=lambda x: (x[0].rec_num, x[0].version)):
            print(f"  {spec.label}: {chars} chars")
    if failures:
        print("\nFailures:")
        for spec, exc in sorted(failures, key=lambda x: (x[0].rec_num, x[0].version)):
            print(f"  {spec.label}: {exc}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
