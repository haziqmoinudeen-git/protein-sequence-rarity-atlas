# SPDX-License-Identifier: MIT
"""Build local HTML previews and check documentation links."""
import argparse
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

import markdown

ROOT = Path(__file__).resolve().parents[1]


def build(destination):
    files = [ROOT/'README.md', ROOT/'data/README.md', ROOT/'examples/README.md',
             *sorted((ROOT/'docs').glob('*.md'))]
    for source in files:
        text = source.read_text()
        for target in re.findall(r'\]\(([^()\s]+)\)', text):
            url = urlsplit(target)
            if url.path and not url.scheme and not (source.parent/unquote(url.path)).exists():
                raise FileNotFoundError(f'{source.relative_to(ROOT)}: {target}')
        markup = markdown.markdown(text, extensions=['tables', 'fenced_code'])
        output = (destination/source.relative_to(ROOT)).with_suffix('.html')
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text('<!doctype html>\n<html lang="en"><meta charset="utf-8"><title>'
                          +source.stem+'</title><body>'+markup+'</body></html>\n')
    print(f'Built {len(files)} documentation previews and checked their relative link targets.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'site')
    build(parser.parse_args().output)
