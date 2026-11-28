# SPDX-License-Identifier: MIT
"""Verify atlas estimates, schemas, workbook, figure files and README links."""
import csv
from hashlib import sha256
from pathlib import Path
import re
from xml.etree import ElementTree

import numpy as np
import openpyxl
import pandas as pd
from PIL import Image
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT/'data/atlas'
FINAL = ROOT/'manuscript_final'


def verify():
    proteins = pd.read_csv(ATLAS/'protein_rarity_atlas.csv')
    assays = pd.read_csv(ATLAS/'assay_rarity_atlas.csv')
    np.testing.assert_allclose(proteins.R_full, proteins.primary)
    np.testing.assert_allclose(proteins.R_per_residue, proteins.R_full/proteins.length_full)
    np.testing.assert_array_equal(proteins.R_ge_77, proteins.R_full.ge(77))
    np.testing.assert_allclose(proteins.atlas_percentile,
                               100*proteins.R_full.rank(method='max')/len(proteins))
    assert len(proteins) == 179 and proteins.uniprot_id.is_unique
    assert len(assays) == 207 and assays.assay_id.is_unique and assays.n_variants.sum() == 2_301_718
    assert set(assays.eligibility_tier) == set('ABC')
    ordered = assays.assign(tier_rank=assays.eligibility_tier.map(dict(A=1,B=2,C=3)))
    ordered = ordered.sort_values(['tier_rank','position_coverage_region','substitution_coverage_region',
                                    'n_variants','assay_id'], ascending=[True,False,False,False,True])
    selected = assays.loc[assays.is_selected_representative].set_index('uniprot_id')
    assert set(ordered.drop_duplicates('uniprot_id').assay_id) == set(selected.assay_id)
    assert selected.index.is_unique and set(selected.index) == set(proteins.uniprot_id)
    assert list(selected.loc[proteins.uniprot_id].assay_id) == list(proteins.assay_id)
    for name in ('primary','q10','q25','q50','q75'):
        np.testing.assert_allclose(selected.loc[proteins.uniprot_id, name], proteins[name])
    np.testing.assert_allclose(proteins.R_full.quantile([.25,.5,.75]), [17.78,45.65,149.66], atol=.005, rtol=0)
    assert proteins.R_ge_77.sum() == 79
    group = proteins.groupby('assay_type', sort=True)
    np.testing.assert_allclose(group.R_full.median(), [103.9,113.9,58.7,141.8,17.3], atol=.05, rtol=0)
    assert list(group.size()) == [33,10,11,59,66]
    assert list(group.R_ge_77.sum()) == [22,7,5,43,2]
    assert abs(spearmanr(proteins.length_full, proteins.R_full).statistic-.895855) < 5e-7

    supplement = FINAL/'supplementary'
    sheets = {p.stem.replace('_',' '): p for p in supplement.glob('S[1-8]_*.csv')}
    workbook = openpyxl.load_workbook(supplement/'Supplementary_Tables.xlsx', read_only=True)
    assert len(sheets) == 15 and set(workbook.sheetnames) == set(sheets)
    for sheet in workbook:
        with sheets[sheet.title].open(newline='') as source:
            rows = list(csv.reader(source))
        assert sheet.max_row == len(rows) and list(next(sheet.values)) == rows[0]
    workbook.close()
    files = [p for folder in (ATLAS,ROOT/'data/processed',supplement,FINAL/'statistics',
                              FINAL/'tables',FINAL/'results') for p in folder.glob('*.csv')]
    dictionary = (ROOT/'docs/data_dictionary.md').read_text()
    documented = {field.strip() for line in dictionary.splitlines() if line.startswith('| ')
                  for field in line.split('|')[1].split(',')}
    for file in files:
        with file.open(newline='') as source:
            header = next(csv.reader(source))
        assert len(header) == len(set(header)) and set(header) <= documented, file
    hashes = (ROOT/'figures/checksums.sha256').read_text().splitlines()
    assert len(hashes) == 8
    for line in hashes:
        digest, relative = line.split()
        source = ROOT/'figures'/relative
        assert sha256(source.read_bytes()).hexdigest() == digest, source
        match source.suffix:
            case '.png':
                with Image.open(source) as im:
                    assert min(im.info['dpi']) >= 299.99
                    im.verify()
                with Image.open(ROOT/'figures/previews'/source.name) as preview:
                    preview.verify()
            case '.svg':
                assert ElementTree.parse(source).getroot().tag.endswith('}svg')
            case '.pdf':
                assert source.read_bytes().startswith(b'%PDF-')
    from protein_rarity.projection import stability_projection
    data = ROOT/'data/figure_inputs'
    regional = pd.read_csv(data/'figure_06/S16_Primary_Scaling.csv').iloc[0]
    np.testing.assert_allclose(regional[['beta','lo','hi']].to_numpy(float), [1.014,.917,1.108], atol=.0005)
    comparative = data/'comparative'
    representatives = pd.read_csv(comparative/'render_representatives.csv')
    assert list(zip(representatives.length, representatives.operations, representatives.effective)) == [
        (34350,14812,26569),(8525,3248,6464),(5890,1730,4231),(5973,3266,5412),(9692,5255,9692),
        (28580,11835,26014),(5487,3183,4223),(36880,15128,28528),(4892,397,1767),(20932,9167,18728)]
    detailed = pd.read_csv(comparative/'render_detailed.csv')
    assert len(detailed) == 115
    selections = pd.read_csv(comparative/'render_reuse_and_rarity.csv',keep_default_na=False)
    assert len(selections) == 50
    ttn = selections.loc[selections.label.eq('TTN')].set_index('policy')
    assert list(ttn.effective.astype(int)) == [34350,33084,26923,26923,26569]
    final = ttn.loc['Near-null']
    assert tuple(final[k] for k in ('representative_aa','literal','credited')) == (7553,19016,7781)
    np.testing.assert_allclose(stability_projection(26569)['rarity'], final.proportional, rtol=1e-12)
    np.testing.assert_allclose(stability_projection(26569,'power')['rarity'], final.power, rtol=1e-12)
    grammar = pd.read_csv(ROOT/'data/manifests/principal_grammar_metrics.csv')
    assert grammar.query("accession == 'Q8WZ42'").substring_lower_bound.eq(7285).all()
    alternate = pd.read_csv(ROOT/'data/benchmarks/architecture_scenario.csv').set_index('gene')
    assert tuple(alternate.loc[['TTN','NEB'],'effective'])==(7615,1381)
    screen = pd.read_csv(comparative/'exact_screen.csv.gz')
    assert screen.cohort.eq('giant').sum()==216262
    scope = pd.read_csv(comparative/'screen_prevalence.csv')
    assert tuple(scope[['species','records','giant_records']].sum())==(1000,11283178,245649)
    mapping=pd.read_csv(ROOT/'supplementary/SUPPLEMENTARY_TABLE_TO_DATA_MAP.csv').fillna('')
    assert len(mapping)==219 and mapping['Physical filename'].nunique()==11
    assert mapping['Supplementary table'].nunique()==21
    licensing = pd.read_csv(ROOT/'data/manifests/data_licensing.tsv',sep='\t')
    withheld = set(licensing.loc[licensing.redistribution_status.eq('held-source-reconstruction'),
                                 'relative_file_path'])
    assert len(withheld)==3
    for file,rows in mapping.groupby('Physical filename'):
        path=ROOT/'supplementary/data'/file
        if path.suffix=='.xlsx':
            w=openpyxl.load_workbook(path,read_only=True)
            included = {sheet for sheet in rows.Worksheet
                        if f'supplementary/data/{file}#{sheet}' not in withheld}
            assert set(w.sheetnames)==included|{'Contents'}
            if 'S16_ProteinGym_Assay_Provenance' in included:
                values = iter(w['S16_ProteinGym_Assay_Provenance'].values)
                columns = next(values)
                target = columns.index('target_seq')
                assert all(row[target] in (None,'') for row in values)
            w.close()
        else:
            assert path.is_file() and len(rows)==1
    readme = (ROOT/'README.md').read_text()
    for markdown, html in re.findall(r'\]\(([^()\s]+)\)|\bsrc="([^"]+)"', readme):
        target = (markdown or html).split('#')[0]
        if target and '://' not in target:
            assert (ROOT/target).exists(), f'Broken README link: {target}'
    print('Release integrity passed: 179 proteins, 207 assays, 2,301,718 rows, 79 at R ≥ 77; 219 indexed supplementary datasets (216 available, three held) and eight principal figures.')


if __name__ == '__main__':
    verify()
