# SPDX-License-Identifier: MIT
"""Compatibility entry point for processed rendering and the original atlas stages."""
import argparse
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from shutil import copytree, copy2

ROOT = Path(__file__).resolve().parents[1]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--mode',choices=('processed','raw'),required=True)
    p.add_argument('--raw-dir',type=Path)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    if args.mode=='processed':
        subprocess.run([sys.executable,str(ROOT/'scripts/reproduce_figures.py'),'--all','--output',str(args.output)],check=True)
        return
    if args.raw_dir is None or args.output.exists():
        p.error('Raw mode needs --raw-dir and a new output directory.')
    from hashlib import file_digest
    with TemporaryDirectory(prefix='atlas-original-') as temp:
        work=Path(temp)
        inputs=work/'data/downloads'
        inputs.mkdir(parents=True)
        for line in (ROOT/'data/input_checksums.sha256').read_text().splitlines():
            digest,name=line.split()
            path=(args.raw_dir/name).resolve()
            if not path.is_file():
                p.error(f'Missing original input {path}.')
            with path.open('rb') as f:
                if file_digest(f,'sha256').hexdigest()!=digest:
                    p.error(f'Checksum mismatch for {path}.')
            (inputs/name).symlink_to(path)
            if path.suffix=='.csv':
                (work/(path.stem+'.txt')).symlink_to(path)
            else:
                (work/name).symlink_to(path)
        copytree(ROOT/'src',work/'src')
        copytree(ROOT/'tests',work/'tests')
        copytree(ROOT/'scripts',work/'scripts')
        copy2(ROOT/'run_analysis.py',work)
        subprocess.run([sys.executable,'run_analysis.py','--all','--force'],cwd=work,check=True)
        copytree(work/'outputs',args.output)


if __name__=='__main__':
    main()
