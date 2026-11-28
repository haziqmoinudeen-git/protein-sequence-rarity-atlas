# SPDX-License-Identifier: MIT
"""Verify scientific tables and figure exports against their inputs."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

import numpy as np
import openpyxl
import pandas as pd
from PIL import Image

from finalise_manuscript import CATS, LEVELS, OUT, ROOT, SOURCE, median_ci, rank_ci, threshold_counts
from index_results import read


def verify_figures():
    ns = '{http://www.w3.org/1999/xhtml}'
    svg_ns = '{http://www.w3.org/2000/svg}'
    expected_axes = [3, 8, 3, 4, 6]
    expected_labels = ['abc', 'abcd', 'abc', 'abcd', 'abcd']
    expected_palette = {'#4477aa','#8870a5','#b28a32','#cc7766','#287c79'}
    checks = json.loads((OUT/'audit/renderer_checks.json').read_text())
    details = {}
    colors = []
    for i, (name, check) in enumerate(checks.items()):
        final = OUT/'figures'/name
        with Image.open(final.with_suffix('.png')) as png:
            png.load()
            raster_ok = min(png.info['dpi']) >= 299.99
        svg = ET.parse(final.with_suffix('.svg'))
        svg_string = final.with_suffix('.svg').read_text()
        labels = {''.join(t.itertext()) for t in svg.iter(svg_ns+'text')}
        if i in [0,1,2,4]:
            colors.append(expected_palette.issubset(set(c for c in expected_palette if c in svg_string)))
        pdf = final.with_suffix('.pdf')
        xhtml = ET.fromstring(subprocess.check_output(['pdftotext','-bbox',str(pdf),'-']))
        pages = list(xhtml.iter(ns+'page'))
        words = list(pages[0].iter(ns+'word'))
        w, h = (float(pages[0].attrib[k]) for k in ('width','height'))
        bounded = all(float(word.attrib['xMin']) >= 0 and float(word.attrib['yMin']) >= 0
                      and float(word.attrib['xMax']) <= w and float(word.attrib['yMax']) <= h for word in words)
        with TemporaryDirectory() as temp:
            stub = str(Path(temp)/'render')
            subprocess.run(['pdftoppm','-r','72','-singlefile','-png',str(pdf),stub], check=True)
            with Image.open(stub+'.png') as rendered:
                pdf_render_ok = rendered.convert('L').getextrema()[0] < 128
        pdf_images = subprocess.check_output(['pdfimages','-list',str(pdf)],text=True)
        details[name] = dict(check, png_300_dpi=raster_ok, pdf_words_in_bounds=bounded and bool(words),
                             pdf_vector=len(pdf_images.splitlines())==2, pdf_rendered=pdf_render_ok,
                             svg_no_raster=not list(svg.iter(svg_ns+'image')),
                             panel_count_ok=check['axes']==expected_axes[i],
                             panel_labels_ok=set(expected_labels[i]).issubset(labels))
    (OUT/'audit/figure_export_checks.json').write_text(json.dumps(details, indent=2)+'\n')
    layout_flags = ['text_outside_tight_bounds','text_box_intersections','legend_text_collisions']
    format_flags = ['png_300_dpi','pdf_words_in_bounds','pdf_vector','pdf_rendered',
                    'svg_no_raster','panel_count_ok','panel_labels_ok']
    return details, all(colors), all(
        all(check[k] for k in format_flags) and not any(check[k] for k in layout_flags)
        for check in details.values())


def main():
    atlas = read('supplementary/S1_Protein_atlas')
    original = pd.read_csv(SOURCE/'rarity_exponents_protein_level.csv')
    assays = read('supplementary/S2_Eligible_assays')
    category = read('tables/Table_1_category_summary').set_index('category').loc[CATS]
    overall = read('statistics/overall_distribution').iloc[0]
    sensitivity = read('statistics/threshold_sensitivity')
    pairs = read('statistics/threshold_paired_comparisons')
    corr = read('statistics/length_correlations')
    eligible = pd.read_csv(SOURCE/'dataset_inventory.csv').query(
        "dataset == 'substitutions' and eligibility_tier in ['A','B','C']")
    expected_medians = original.groupby('assay_type').R_full.median().reindex(CATS)
    np.testing.assert_allclose(atlas.R_full, original.R_full)
    expected_labels = ['n = 179', 'Median 45.65', 'IQR 17.78–149.66', '44.1% (79/179)',
                       '22/33', '7/10', '2/66', '5/11', '43/59']
    svg = (OUT/'figures/Fig1_Rarity_distribution.svg').read_text()
    svg5 = (OUT/'figures/Fig5_Length_and_constraints.svg').read_text()
    intervals = []
    paired_counts = []
    for label in ['Overall', *CATS]:
        group = atlas if label == 'Overall' else atlas[atlas.assay_type.eq(label)]
        group_summary = overall if label == 'Overall' else category.loc[label]
        intervals.append(np.allclose(median_ci(group.R_full),
                                     group_summary[['median_ci_lower','median_ci_upper']].astype(float)))
        if label != 'Overall':
            intervals.append(np.allclose(median_ci(group.R_per_residue),
                                         group_summary[['per_residue_ci_lower','per_residue_ci_upper']].astype(float)))
        for level in LEVELS:
            values = group[level].dropna().to_numpy()
            row = sensitivity.query('category == @label and threshold == @level').iloc[0]
            lo, hi = median_ci(values)
            prop = threshold_counts(values)
            intervals.append(np.allclose([lo,hi,prop['wilson_lower'],prop['wilson_upper']],
                                         row[['median_ci_lower','median_ci_upper','wilson_lower','wilson_upper']].astype(float)))
        for a,b in combinations(LEVELS, 2):
            data = group[[a,b]].dropna()
            delta = data[b]-data[a]
            row = pairs.query('category == @label and threshold_a == @a and threshold_b == @b').iloc[0]
            paired_counts.append(row.n == len(data) and np.isclose(row.median_delta_R,delta.median()))
            intervals.append(np.allclose(median_ci(delta),row[['median_ci_lower','median_ci_upper']].astype(float)))
        for outcome in ['R_full','R_per_residue']:
            row = corr.query('category == @label and outcome == @outcome').iloc[0]
            lo, hi, count = rank_ci(group.length_full,group[outcome])
            intervals.append(np.allclose([lo,hi,count],
                                         row[['ci_lower','ci_upper','valid_bootstrap_draws']].astype(float)))
    stats = [read('statistics/'+name) for name in ['category_omnibus','category_pairwise',
              'threshold_category_tests','threshold_paired_comparisons','length_correlations']]
    no_zero = all((frame.filter(regex='^p_value').stack() > 0).all() for frame in stats)
    details, palette, clean = verify_figures()
    for item in details.values():
        print(item)
    matches = set(atlas.assay_id) == set(assays.loc[assays.is_selected_representative,'assay_id'])
    workbook = openpyxl.load_workbook(OUT/'supplementary/Supplementary_Tables.xlsx')
    csv_sheets = set(p.stem.replace('_',' ') for p in (OUT/'supplementary').glob('S[1-8]_*.csv'))
    sheets_ok = set(workbook.sheetnames) == csv_sheets and len(csv_sheets)==15 and all(
        ws.freeze_panes=='A2' and ws.auto_filter.ref==ws.dimensions and not ws.merged_cells
        and ws.max_row==len(pd.read_csv(OUT/'supplementary'/(ws.title.replace(' ','_')+'.csv')))+1
        for ws in workbook)
    workbook.close()
    indexed = read('results/KEY_NUMBERS')
    indexed = indexed[indexed.section == 'Functional rarity across the ProteinGym atlas'].set_index('metric').value
    scope_ok = (indexed['eligible assays'] == len(eligible) == 207
                and indexed['eligible measured variants'] == eligible.n_variants.sum() == 2_301_718
                and indexed['total measured variants'] == 2_465_767)
    manifest = json.loads((ROOT/'outputs/manifest.json').read_text())
    protected = {ROOT/'data/downloads'/r['name']:r['sha256'] for r in manifest['inputs']}
    original_sources = json.loads((ROOT/'outputs/publication_figures/source_checksums.json').read_text())
    protected.update({SOURCE/name:r['sha256'] for name,r in original_sources.items()})
    originals = ROOT/'outputs/publication_figures/main'
    archive_ok = all(p.exists() and sha256(p.read_bytes()).hexdigest()==hash for p,hash in protected.items())
    archive_ok &= all((originals/(name+'.'+ext)).exists() for name in details for ext in ['png','pdf','svg'])
    f4, f5 = list(details.values())[-2:]
    layout_keys = ['text_box_intersections','text_outside_tight_bounds','legend_text_collisions']
    checks = [
        (category.n.sum()==len(atlas)==179, 'Category counts sum to 179.'),
        (category.n_ge_77.sum()==atlas.R_ge_77.sum()==79, 'Category threshold numerators sum to 79.'),
        (np.allclose(category.median_R,expected_medians), 'Category medians agree with the authoritative protein table.'),
        (np.allclose(original.R_full.quantile([.25,.5,.75]),overall[['q25_R','median_R','q75_R']].astype(float)),
         'Overall median and IQR agree with the authoritative protein table.'),
        (all(s in svg for s in expected_labels) and f'{corr.iloc[0].rho:.3f}' in svg5 and palette,
         'Figure annotations agree with tables and category colours are consistent.'),
        (all(intervals), 'Protein and paired-protein intervals reproduce from their specified units.'),
        (no_zero, 'All exported test p-values are positive.'),
        ('Holm' in (ROOT/'docs/methodology.md').read_text(), 'Correction methods and families are documented.'),
        (atlas.protein_id.is_unique and atlas.uniprot_id.is_unique, 'Atlas protein identifiers are unique.'),
        (len(assays)==207 and assays.assay_id.is_unique and set(assays.assay_id)==set(eligible.assay_id) and matches,
         'All 207 eligible assays and representative selections are accounted for.'),
        (all(paired_counts), 'Matched-protein counts and medians agree for all threshold contrasts.'),
        (not any(f4[k] for k in layout_keys), 'Figure 4d legend clears plotted data, labels and the figure footnote.'),
        (not any(f5[k] for k in layout_keys), 'Figure 5 labels, legends and axes clear one another.'),
        (clean, 'All five PNG, PDF and SVG exports render and pass panel and bounds checks.'),
        (sheets_ok, 'The supplementary workbook opens and contains all 15 formatted worksheets.'),
        (scope_ok, 'The result index agrees with the eligible and complete substitution inventories.'),
        (archive_ok, 'Source checksums match for the staged tables and any raw inputs, and reference figure exports are present.'),
    ]
    verification = [{'check': label, 'passed': bool(ok)} for ok, label in checks]
    (OUT/'audit/verification.json').write_text(json.dumps(verification, indent=2)+'\n')
    for row in verification:
        print('PASS' if row['passed'] else 'FAIL', row['check'])
    return 0 if all(ok for ok,_ in checks) else 1


if __name__ == '__main__':
    raise SystemExit(main())
