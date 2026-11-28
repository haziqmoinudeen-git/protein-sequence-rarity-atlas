from pathlib import Path
import sys

from protein_rarity import estimate

here = Path(__file__).resolve().parent
destination = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('results/custom_example')
frame = estimate(here/'example_input.csv', here/'example_metadata.csv', destination,
                 ('primary', 'q10', 'q25', 'q50', 'q75'))
print(frame[['definition', 'R_full', 'R_full_ci_lower', 'R_full_ci_upper']].to_string(index=False))
