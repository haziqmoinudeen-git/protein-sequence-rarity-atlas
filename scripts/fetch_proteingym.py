# SPDX-License-Identifier: MIT
"""Fetch the four recoverable ProteinGym inputs and verify SHA-256."""
from argparse import ArgumentParser
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://marks.hms.harvard.edu/proteingym"
VERSIONS = {
    "DMS_ProteinGym_substitutions.zip": "v1.1",
    "DMS_ProteinGym_indels.zip": "v1.1",
    "DMS_substitutions.csv": "v1.3",
    "DMS_indels.csv": "v1.3",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    manifest = {name: digest for digest,name in
                (line.split() for line in (ROOT/"data/input_checksums.sha256").read_text().splitlines())}
    for name,version in VERSIONS.items():
        target = args.output/name
        if not target.exists():
            part = target.with_suffix(target.suffix+".part")
            subprocess.run(["curl","--fail","--location","--retry","4","--continue-at","-",
                            "--output",str(part),f"{BASE}/ProteinGym_{version}/{name}"],check=True)
            if sha(part)!=manifest[name]:
                parser.error(f"Checksum mismatch. Inspect {part}.")
            part.rename(target)
        if sha(target)!=manifest[name]:
            parser.error(f"Checksum mismatch for {target}.")
        print(f"Verified {target}",flush=True)


if __name__=="__main__":
    main()
