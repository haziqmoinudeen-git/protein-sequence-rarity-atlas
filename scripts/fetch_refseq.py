# SPDX-License-Identifier: MIT
"""Download explicit release-238 assembly records and verify archived hashes."""
from argparse import ArgumentParser
import csv
from pathlib import Path
import subprocess
from urllib.parse import urlsplit

from fetch_proteingym import sha

ROOT = Path(__file__).resolve().parents[1]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    choose = p.add_mutually_exclusive_group(required=True)
    choose.add_argument('--assembly',action='append',help='Versioned GCF accession. Repeat to select several.')
    choose.add_argument('--all',action='store_true',help='Download every frozen assembly sequentially.')
    a=p.parse_args()
    with (ROOT/'data/manifests/screened_assemblies.csv').open() as f:
        known={row['assembly']:row for row in csv.DictReader(f) if row['compressed_sha256']}
    keys=list(known) if a.all else list(dict.fromkeys(a.assembly))
    if any(key not in known for key in keys):
        p.error('Each assembly must have a frozen accession and SHA-256.')
    a.output.mkdir(exist_ok=True,parents=True)
    for i,key in enumerate(keys,1):
        row=known[key]
        url=urlsplit(row['url'])
        if url.scheme!='https' or url.netloc!='ftp.ncbi.nlm.nih.gov':
            p.error(f'Unexpected upstream endpoint for {key}.')
        dest=a.output/f'{key}.faa.gz'
        if not dest.exists():
            part=dest.with_suffix('.gz.part')
            subprocess.run(['curl','--fail','--location','--retry','4','--continue-at','-',
                            '--output',str(part),row['url']],check=True)
            if sha(part)!=row['compressed_sha256']:
                p.error(f'Archive checksum differs for {key}. Inspect {part}.')
            part.rename(dest)
        if sha(dest)!=row['compressed_sha256']:
            p.error(f'Archive checksum differs for {key}.')
        print(f'{i}/{len(keys)} verified: {dest}',flush=True)


if __name__=='__main__':
    main()
