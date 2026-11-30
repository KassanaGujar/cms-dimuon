"""Reading the CMS Open Data file in chunks.

Dataset: "DoubleMuParked dataset from 2012 in NanoAOD format reduced on muons"
CERN Open Data Portal, record 12341, DOI 10.7483/OPENDATA.CMS.LVG5.QT81
(verified on opendata.cern.ch: 1 file, 2,244,449,133 bytes, 61,540,413 events).

The file can be read three ways:
  * "https"  - stream it from the portal's web server (works everywhere)
  * "xrootd" - stream it with the XRootD protocol (needs the `xrootd` and
               `fsspec-xrootd` Python packages, which install easily on
               Linux/macOS but not on Windows)
  * "local"  - read a copy downloaded once with `download_file()`

Either way, `iterate_events()` reads the file a chunk at a time, so the whole
2 GB never has to be in memory.
"""

import os
import sys
import time
import zlib
from pathlib import Path

import requests
import uproot

FILE_NAME = "Run2012BC_DoubleMuParked_Muons.root"
TREE_NAME = "Events"
EOS_PATH = "/eos/opendata/cms/derived-data/AOD2NanoAODOutreachTool/" + FILE_NAME

HTTPS_URL = "https://opendata.cern.ch" + EOS_PATH
XROOTD_URL = "root://eospublic.cern.ch/" + EOS_PATH

# Published on the record page; used to check a download is complete and intact.
FILE_SIZE_BYTES = 2_244_449_133
FILE_ADLER32 = "1fa61aca"
TOTAL_EVENTS = 61_540_413

BRANCHES = ["nMuon", "Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass", "Muon_charge"]


def download_file(dest_dir, url=HTTPS_URL, piece_bytes=32 * 1024 * 1024, max_retries=10):
    """Download the ROOT file into `dest_dir` (once) and return its local path.

    The server drops very long connections, so the file is fetched as a series
    of HTTP range requests ("give me bytes a to b"), appended to a `.part`
    file. If the script is stopped or a piece fails, rerunning it picks up
    where the `.part` file ends. The file is only renamed to its final name
    once its size and Adler-32 checksum match the values published on the
    portal, so a broken download is never mistaken for a good one.
    """
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = dest_dir / FILE_NAME
    if dest.exists() and dest.stat().st_size == FILE_SIZE_BYTES:
        print(f"Using cached file {dest}")
        return dest

    part = dest.with_suffix(".root.part")
    done = part.stat().st_size if part.exists() else 0
    print(f"Downloading {url}\n        to {dest} ({FILE_SIZE_BYTES / 1e9:.2f} GB)")
    if done:
        print(f"  resuming at {done / 1e9:.2f} GB")

    with open(part, "ab") as out:
        while done < FILE_SIZE_BYTES:
            last_byte = min(done + piece_bytes, FILE_SIZE_BYTES) - 1
            piece = _get_range(url, done, last_byte, max_retries)
            out.write(piece)
            done += len(piece)
            sys.stdout.write(f"\r  {done / 1e9:6.2f} / {FILE_SIZE_BYTES / 1e9:.2f} GB")
            sys.stdout.flush()
    print()

    checksum = _adler32_of_file(part)
    if checksum != FILE_ADLER32:
        raise IOError(f"Checksum mismatch: got {checksum}, expected {FILE_ADLER32}. "
                      f"Delete {part} and try again.")
    os.replace(part, dest)
    print(f"  checksum OK (adler32 {checksum})")
    return dest


def _get_range(url, first_byte, last_byte, max_retries):
    """Fetch bytes first_byte..last_byte (inclusive), retrying with back-off."""
    expected = last_byte - first_byte + 1
    for attempt in range(max_retries):
        try:
            response = requests.get(url, headers={"Range": f"bytes={first_byte}-{last_byte}"},
                                    timeout=120)
            if response.status_code == 206 and len(response.content) == expected:
                return response.content
            reason = f"HTTP {response.status_code}, {len(response.content)} bytes"
        except requests.RequestException as error:
            reason = str(error)
        wait = min(2**attempt, 60)
        print(f"\n  piece at byte {first_byte} failed ({reason}); retrying in {wait} s")
        time.sleep(wait)
    raise IOError(f"Giving up on bytes {first_byte}-{last_byte} after {max_retries} tries")


def _adler32_of_file(path, block_bytes=16 * 1024 * 1024):
    checksum = 1  # Adler-32 starts at 1
    with open(path, "rb") as f:
        while block := f.read(block_bytes):
            checksum = zlib.adler32(block, checksum)
    return f"{checksum:08x}"


def resolve_source(source, data_dir):
    """Turn a --source choice into a path or URL that uproot can open."""
    if source == "https":
        return HTTPS_URL
    if source == "xrootd":
        return XROOTD_URL
    if source == "local":
        return str(download_file(data_dir))
    raise ValueError(f"Unknown source {source!r}")


def iterate_events(path_or_url, max_events=None, step_size=1_000_000):
    """Yield the muon branches one chunk of events at a time.

    Each chunk is an awkward Array with one record per event; `chunk.Muon_pt`
    is a jagged array (one list of muon pT values per event).

    max_events : stop after this many events (None = the whole file).
    step_size  : events per chunk. One million events of these six branches
                 is roughly 100 MB in memory. (A size string like "100 MB"
                 also works, but over HTTPS uproot then has to fetch every
                 basket header first, which the portal rate-limits.)
    """
    with uproot.open(path_or_url) as root_file:
        tree = root_file[TREE_NAME]
        yield from tree.iterate(
            BRANCHES,
            step_size=step_size,
            entry_stop=max_events,
            library="ak",
        )
