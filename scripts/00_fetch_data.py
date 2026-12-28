#!/usr/bin/env python
"""Stage 00: fetch and verify every external input.

Nothing else in this pipeline reaches the network. Each archive lands in its
own directory under data/raw/, is checked against the sha256 in env.sh before
anything is extracted, and only the files the benchmark actually reads are
unpacked.

    python scripts/00_fetch_data.py              Tsuboyama data only
    python scripts/00_fetch_data.py --rebuild-msa  also fetch Pfam PF00018

Without --rebuild-msa the alignment comes from reference/sh3_40k.fasta.gz,
which is vendored precisely so that a Pfam release does not silently change
the GREMLIN fit underneath the benchmark.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import sys
import urllib.request
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ALL_DOMAINS, PDB_DIR, RAW_DIR, TABLES_DIR, ensure_dir  # noqa: E402

USER_AGENT = "sh3-coupling-benchmark/1.0 (+https://github.com/RosettaCommons/tmol)"
CHUNK = 1 << 20

# The two tables the benchmark reads out of Data_tables_for_figs.zip.
WANTED_TABLES = (
    "dG_for_double_mutants_Fig4.csv",
    "dG_site_feature_Fig3.csv",
)


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(CHUNK), b""):
            h.update(block)
    return h.hexdigest()


def download(url: str, dest: Path, expect_sha256: str | None) -> Path:
    """Download to dest unless it is already there with the right checksum."""
    if dest.exists():
        got = sha256_of(dest)
        if expect_sha256 and got != expect_sha256:
            raise SystemExit(
                f"{dest} exists but its sha256 is {got}, expected {expect_sha256}.\n"
                f"Delete it and re-run to fetch a fresh copy."
            )
        print(f"  have {dest.name} ({dest.stat().st_size:,} bytes, sha256 ok)")
        return dest

    ensure_dir(dest.parent)
    part = dest.with_suffix(dest.suffix + ".part")
    print(f"  fetching {dest.name} from {url.split('?')[0]}")
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request) as response, open(part, "wb") as out:
        shutil.copyfileobj(response, out, CHUNK)

    got = sha256_of(part)
    if expect_sha256 and got != expect_sha256:
        part.unlink()
        raise SystemExit(
            f"checksum mismatch for {dest.name}:\n"
            f"  expected {expect_sha256}\n"
            f"  got      {got}\n"
            f"The upstream file has changed, or the download was corrupted."
        )
    part.rename(dest)
    print(f"  got {dest.name} ({dest.stat().st_size:,} bytes, sha256 ok)")
    return dest


def extract_members(zip_path: Path, out_dir: Path, wanted_basenames) -> None:
    """Extract only the named files, flattening nothing and skipping __MACOSX."""
    ensure_dir(out_dir)
    wanted = set(wanted_basenames)
    found = set()
    with zipfile.ZipFile(zip_path) as zf:
        for info in zf.infolist():
            if info.is_dir() or info.filename.startswith("__MACOSX/"):
                continue
            base = os.path.basename(info.filename)
            if base not in wanted:
                continue
            target = out_dir / info.filename
            found.add(base)
            if target.exists():
                continue
            ensure_dir(target.parent)
            # Extract by hand rather than with extract(), so a crafted member
            # path cannot escape out_dir.
            resolved = target.resolve()
            if not str(resolved).startswith(str(out_dir.resolve())):
                raise SystemExit(f"refusing unsafe member path: {info.filename}")
            with zf.open(info) as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst, CHUNK)
            print(f"    extracted {info.filename}")
    missing = wanted - found
    if missing:
        raise SystemExit(f"{zip_path.name} does not contain: {sorted(missing)}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rebuild-msa", action="store_true",
                    help="also download the Pfam PF00018 full alignment, so that "
                         "stage 01 can rebuild the MSA from scratch")
    args = ap.parse_args()

    def env(name: str) -> str:
        value = os.environ.get(name)
        if not value:
            raise SystemExit(f"{name} is not set; run this through run.sh, "
                             f"or `source env.sh` first")
        return value

    print("Tsuboyama et al. 2023, Zenodo 10.5281/zenodo.7992926 (CC-BY-4.0)")

    tables_dir = RAW_DIR / "tsuboyama_tables"
    tables_zip = download(
        env("TSUBOYAMA_TABLES_URL"),
        tables_dir / env("TSUBOYAMA_TABLES_FILE"),
        env("TSUBOYAMA_TABLES_SHA256"),
    )
    extract_members(tables_zip, tables_dir, WANTED_TABLES)
    for name in WANTED_TABLES:
        path = TABLES_DIR / name
        if not path.exists():
            raise SystemExit(f"expected {path} after extraction")

    af_dir = RAW_DIR / "tsuboyama_af"
    af_zip = download(
        env("TSUBOYAMA_AF_URL"),
        af_dir / env("TSUBOYAMA_AF_FILE"),
        env("TSUBOYAMA_AF_SHA256"),
    )
    # 1,726 AlphaFold models are in the archive; the benchmark needs seven.
    extract_members(af_zip, PDB_DIR, [f"{pdb}.pdb" for pdb in ALL_DOMAINS])
    for pdb in ALL_DOMAINS:
        path = PDB_DIR / "AlphaFold_model_PDBs" / f"{pdb}.pdb"
        if not path.exists():
            raise SystemExit(f"expected {path} after extraction")

    if args.rebuild_msa:
        print(f"\nPfam {env('PFAM_ACCESSION')} full alignment, via the InterPro API")
        print("  note: InterPro serves the current Pfam release only. If the "
              "checksum below\n        fails, Pfam has moved on -- see the README.")
        download(
            env("PFAM_URL"),
            RAW_DIR / "pfam" / f"{env('PFAM_ACCESSION')}_full.gz",
            env("PFAM_SHA256"),
        )
    else:
        print("\nPfam alignment not fetched; stage 01 will use the vendored "
              "reference/sh3_40k.fasta.gz\n  (pass --rebuild-msa to rebuild it "
              "from Pfam instead)")

    print("\nstage 00 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
