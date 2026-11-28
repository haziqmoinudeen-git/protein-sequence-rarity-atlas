# SPDX-License-Identifier: MIT
"""Give the manuscript data products stable download names."""
import csv
from pathlib import Path
from shutil import copyfile

import pandas as pd

TABLES = {
    'assay_rarity_atlas': 'supplementary/S2_Eligible_assays',
    'category_summary': 'tables/Table_1_category_summary',
    'threshold_sensitivity': 'statistics/threshold_sensitivity',
    'beta_lactamase': 'tables/Table_3_beta_lactamase',
    'positional_contributions': 'supplementary/S7_Position_data',
}


def export_atlas(manuscript, destination):
    destination.mkdir(parents=True, exist_ok=True)
    for name, source in TABLES.items():
        copyfile(manuscript/(source+'.csv'), destination/(name+'.csv'))
    with (manuscript/'supplementary/S1_Protein_atlas.csv').open(newline='') as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames
        rows = list(reader)
    rarity = pd.to_numeric([row['R_full'] for row in rows])
    percentile = pd.Series(rarity).rank(method='max')*100/len(rows)
    with (destination/'protein_rarity_atlas.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, [*fields,'atlas_percentile'], lineterminator='\n')
        writer.writeheader()
        for row, rank in zip(rows, percentile, strict=True):
            writer.writerow(dict(row, atlas_percentile=rank))
