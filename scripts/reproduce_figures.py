# SPDX-License-Identifier: MIT
"""Render locked analytical panels from released processed tables."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def early(number: int, output: Path) -> None:
    src = ROOT/'scripts/generate_publication_figures.py'
    raw = src.read_text()
    sections = ['# Figure 1', '# Figure 2', '# Figure 3', '# Figure 4', '# Figure 5']
    setup = raw.split(sections[0]+'\n',1)[0]
    setup = setup.replace('ROOT=Path(__file__).resolve().parents[1]', 'import os\nROOT=Path(os.environ["ATLAS_RENDER_ROOT"])')
    setup = setup.replace("TABLE = ROOT/'outputs/tables'", "TABLE = ROOT/'data/figure_inputs/early'")
    old = {2:2,3:4,4:5}[number]
    source = raw.split(f'# Figure {old}\n',1)[1]
    source = source.split(f'# Figure {old+1}\n',1)[0] if old<5 else source.split('\nif FINAL:\n replacements',1)[0]
    run = setup + '\n' + '''
def foot(fig, text):
    pass

def save(fig, name, caption, supp=False):
    fig.savefig(DEST, dpi=300, bbox_inches='tight', pad_inches=.13)
    plt.close(fig)
''' + source
    import os
    previous = os.environ.get('ATLAS_RENDER_ROOT')
    os.environ['ATLAS_RENDER_ROOT'] = str(ROOT)
    try:
        sys.argv.append('--manuscript')
        # The renderer's output-directory loop is bypassed. All outputs go via save.
        run = run.replace("for d in (['figures', 'audit'] if FINAL else ['main', 'supplementary']):\n (OUT/d).mkdir(parents=True,exist_ok=True)", '')
        exec(compile(run,str(src),'exec'), {'DEST':output,'__file__':str(src)})
    finally:
        sys.argv.pop()
        if previous is None:os.environ.pop('ATLAS_RENDER_ROOT',None)
        else:os.environ['ATLAS_RENDER_ROOT']=previous


def later(number: int, output: Path) -> None:
    if number == 5:
        sys.path.insert(0,str(ROOT/'analyses/figure_05'))
        import plot_direction as r
        import matplotlib.pyplot as plt
        r.apply_style()
        fig, ((a,b),(c,d))=plt.subplots(2,2,figsize=(r.PUBLICATION_WIDTH,6.35))
        fig.subplots_adjust(left=.15,right=.962,bottom=.105,top=.927,wspace=.43,hspace=.64)
        r.overview(a,r.read('S13_Multisubstitution_overall').query("scope == 'All'"))
        r.gfp_panel(b,r.read('S13_Multisubstitution_depth'))
        r.matched(c,r.read('S13_Multisubstitution_matches').query('minimum_records == 100 and depth_from in [2,3,4]'),
                  r.read('S13_Multisubstitution_match_summary').query("scope == 'All' and minimum_records == 100").set_index('depth_from'))
        r.signed(d,r.primary('Direction_depth_summary').query('depth<=10'))
        fig.savefig(output,dpi=350,facecolor='white')
    elif number == 6:
        sys.path.insert(0,str(ROOT/'analyses/figure_06'))
        import render_scaling as r
        r.save=lambda fig,folder,name: fig.savefig(output,dpi=350) if folder=='Recommended' else None
        r.publication_layouts()
    else:
        sys.path.insert(0,str(ROOT/'analyses/comparative'))
        import render as r
        import pandas as pd
        r.save=lambda fig,stem,folder: fig.savefig(output,dpi=350,facecolor='white')
        r.style()
        reuse=pd.read_csv(r.TABLES/'render_reuse_and_rarity.csv',keep_default_na=False)
        if number==7:
            r.figure8(pd.read_csv(r.COMP/'exact_screen.csv.gz'),pd.read_csv(r.TABLES/'render_detailed.csv'),reuse)
        else:
            r.figure9(reuse.query("policy=='Near-null'").reset_index(drop=True),pd.read_csv(r.COMP/'structural_calibration.csv').iloc[0])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group(required=True)
    modes.add_argument('--all',action='store_true')
    modes.add_argument('--figure',type=int,choices=range(1,9))
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    figures=list(range(1,9)) if args.all else [args.figure]
    args.output.mkdir(parents=True,exist_ok=True)
    targets=[args.output/f'Figure_{i:02}.pdf' for i in figures]
    if any(p.exists() for p in targets):
        parser.error('A requested output already exists. Choose a new output directory.')
    for number,dest in zip(figures,targets):
        print(f'Rendering Figure {number}',flush=True)
        if number==1:
            with tempfile.TemporaryDirectory() as temporary:
                subprocess.run([sys.executable,str(ROOT/'analyses/early/render_figure_one.py'),str(ROOT),temporary],check=True)
                dest.write_bytes((Path(temporary)/'Figure_01_Balanced.pdf').read_bytes())
        else:
            (early if number<=4 else later)(number,dest)
        print(dest,flush=True)


if __name__=='__main__':
    main()
