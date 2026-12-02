"""
Download raw data/metadata files for a NASA OSDR study accession, or reuse
a copy already pulled by a sibling project.

Usage:
    python src/common/download_osdr.py 457 data/raw/OSD-457

Reused from ../NASAOrganCordinationProject per PROJECT_PROTOCOL.md's
"reuse metadata parsers, count-table loaders" guidance -- generic,
domain-agnostic, not tied to any prior biological conclusion.
"""

__author__ = "Alexander Rahman"
import shutil
import sys
import zipfile
from pathlib import Path

import requests

FILES_API = "https://osdr.nasa.gov/osdr/data/osd/files/{osd_id}"
DOWNLOAD_BASE = "https://osdr.nasa.gov"

SIBLING_OSD457_CACHE = (
    Path(__file__).resolve().parents[3] / "NASAImmuneProject" / "data" / "raw" / "OSD-457"
)


def list_files(osd_id: int) -> list[dict]:
    """Return the file-listing JSON for an OSD-### study from the OSDR files API."""
    resp = requests.get(FILES_API.format(osd_id=osd_id), timeout=60)
    resp.raise_for_status()
    payload = resp.json()
    study_key = f"OSD-{osd_id}"
    return payload["studies"][study_key]["study_files"]


def download_selected(osd_id: int, dest_dir: str, filenames: set[str], extract_zips: bool = True) -> None:
    """Download only the named files for a study into dest_dir, extracting any zip archives."""
    dest = Path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)

    for f in list_files(osd_id):
        filename = f["file_name"]
        if filename not in filenames:
            continue
        remote_url = f["remote_url"]
        if not remote_url.startswith("http"):
            remote_url = DOWNLOAD_BASE + remote_url
        out_path = dest / filename

        print(f"Downloading {filename} ({f['file_size']:,} bytes)...")
        r = requests.get(remote_url, timeout=300)
        r.raise_for_status()
        out_path.write_bytes(r.content)

        if extract_zips and filename.lower().endswith(".zip"):
            extract_to = dest / (filename[: -len(".zip")] + "_extracted")
            with zipfile.ZipFile(out_path) as zf:
                zf.extractall(extract_to)
            print(f"  extracted -> {extract_to}")


def download_all(osd_id: int, dest_dir: str, extract_zips: bool = True) -> None:
    """Download every listed file for a study into dest_dir, extracting any zip archives."""
    all_names = {f["file_name"] for f in list_files(osd_id)}
    download_selected(osd_id, dest_dir, all_names, extract_zips=extract_zips)


def copy_osd457_from_sibling(dest_dir: str = "data/raw/OSD-457") -> None:
    """Reuse OSD-457 raw data already pulled by ../NASAImmuneProject instead of
    re-downloading ~6.5GB. Falls back to a fresh OSDR download if that
    sibling cache isn't present on this machine."""
    dest = Path(dest_dir)
    dest.mkdir(parents=True, exist_ok=True)

    if not SIBLING_OSD457_CACHE.exists():
        print(f"Sibling cache not found at {SIBLING_OSD457_CACHE}, falling back to a fresh download.")
        download_all(457, dest_dir)
        return

    for item in SIBLING_OSD457_CACHE.iterdir():
        target = dest / item.name
        if item.is_dir():
            shutil.copytree(item, target, dirs_exist_ok=True)
        else:
            shutil.copy2(item, target)
        print(f"Copied {item.name} <- {item}")


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] == "457":
        copy_osd457_from_sibling()
    elif len(sys.argv) != 3:
        print(__doc__)
        sys.exit(1)
    else:
        download_all(int(sys.argv[1]), sys.argv[2])
