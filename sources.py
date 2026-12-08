"""Prepare and verify the subset of Zenodo record 8405790 used by this study."""

import argparse
import hashlib
import shutil
import tempfile
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile


ARCHIVE_URL = "https://zenodo.org/records/8405790/files/data_PhysRevB.108.104426.zip?download=1"
ARCHIVE_MD5 = "3026df49ad5f13abcd259e30f12186ce"
ARCHIVE_BYTES = 317_305_851
MANIFEST = "checksums.sha256"
MANIFEST_SHA256 = "5874523d01392125987f0b4dd749aeb5f523878422b2aba3513bf46920260e36"


def local_name(member):
    """Select raw acquisitions and documentation by their paths inside the deposit."""
    if member == "data/Samples_list.txt":
        return "Samples_list.txt"
    if member in ("data/fig3/Fig3b.dat", "data/fig6/Fig6b.dat"):
        return "published/" + member.rsplit("/", 1)[1]
    if member.startswith("data/fig3/SQUID_Raw/") and member.endswith((".dat", "/readme.txt")):
        return "squid/" + member.rsplit("/", 1)[1]
    prefix = "data/fig6/XMCD_raw/"
    if member.startswith(prefix) and (member.endswith("/readme.txt") or
                                      ("-XMCD-140K_" in member and member.endswith(".txt"))):
        return "xmcd_vs_T/" + member.removeprefix(prefix)
    return None


def checksum(path, algorithm="sha256"):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def input_paths(data):
    """Verify all selected bytes and return the data directory for offline analysis."""
    root = Path(data).resolve()
    manifest = root / MANIFEST
    if not manifest.is_file():
        raise FileNotFoundError(f"Missing {manifest}. Prepare inputs with: python sources.py --data \"{root}\"")
    if checksum(manifest) != MANIFEST_SHA256:
        raise ValueError(f"Unexpected input manifest: {manifest}")
    expected = set()
    for line in manifest.read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        path = root / name
        if not path.is_file() or checksum(path) != digest:
            raise ValueError(f"Missing or altered source file: {path}")
        expected.add(path)
    # Extra scans would otherwise be included by readers that enumerate a directory.
    for folder in ("squid", "xmcd_vs_T", "published"):
        for path in (root / folder).rglob("*"):
            if path.is_file() and path.suffix.lower() in {".dat", ".txt"} and path not in expected:
                raise ValueError(f"Unrecognized source file: {path}")
    return root


def extract(archive, staging):
    if archive.stat().st_size != ARCHIVE_BYTES or checksum(archive, "md5") != ARCHIVE_MD5:
        raise ValueError("The input ZIP does not match Zenodo record 8405790 (v2).")
    entries = {}
    with ZipFile(archive) as deposit:
        for member in deposit.namelist():
            name = local_name(member)
            if name:
                path = staging / name
                path.parent.mkdir(parents=True, exist_ok=True)
                contents = deposit.read(member)
                path.write_bytes(contents)
                entries[name] = hashlib.sha256(contents).hexdigest()
    manifest = "".join(f"{entries[name]}  {name}\n" for name in sorted(entries))
    (staging / MANIFEST).write_bytes(manifest.encode("ascii"))
    input_paths(staging)
    return list(entries)


def prepare(data, archive=None):
    """Fetch the archive if needed and install only the verified study files."""
    root = Path(data).resolve()
    if (root / MANIFEST).exists() and archive is None:
        return input_paths(root)
    root.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=root.parent) as temporary:
        work = Path(temporary)
        if archive is None:
            archive = work / "deposit.zip"
            print(f"Downloading {ARCHIVE_BYTES:,} bytes from Zenodo...", flush=True)
            with urlopen(ARCHIVE_URL, timeout=90) as response, archive.open("wb") as output:
                shutil.copyfileobj(response, output)
        staging = work / "selected"
        names = extract(Path(archive), staging)
        root.mkdir(parents=True, exist_ok=True)
        for name in [*names, MANIFEST]:
            source, target = staging / name, root / name
            if target.exists():
                if checksum(source) != checksum(target):
                    raise ValueError(f"Existing file differs from the deposit: {target}")
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                source.replace(target)
    return input_paths(root)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"), help="directory for verified inputs")
    parser.add_argument("--archive", type=Path, help="use a previously downloaded Zenodo v2 ZIP offline")
    args = parser.parse_args()
    print(f"Verified study inputs in {prepare(args.data, args.archive)}")
