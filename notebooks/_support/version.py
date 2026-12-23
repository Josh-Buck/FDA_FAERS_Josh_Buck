"""Which signal list a notebook uses, and where it saves.

adjusted    the main results: odds ratios adjusted for number of drugs, country, age and sex (notebook 03b)
unadjusted  the comparison: plain reporting odds ratios (notebook 03)

Notebooks 06 to 11, 13 and 14 use the adjusted signals unless the environment variable SIGNAL_VERSION
is "unadjusted". Each version saves to its own folder, so the two are never mixed.
"""
import os

import matplotlib.pyplot as plt

VERSION = os.environ.get('SIGNAL_VERSION', 'adjusted')
if VERSION not in ('adjusted', 'unadjusted'):
    raise ValueError(f"SIGNAL_VERSION must be adjusted or unadjusted, not {VERSION}")

ADJUSTED = VERSION == 'adjusted'
ODDS = 'Adjusted reporting odds ratio' if ADJUSTED else 'Reporting odds ratio'
ALL_PAIRS = '../data/signals/FAERS_DDI_ADJUSTED_ALL.csv' if ADJUSTED else '../data/signals/FAERS_DDI_ROR_ALL.csv'
HIGH_CONFIDENCE = ('../data/signals/FAERS_DDI_ADJUSTED_HIGH_CONFIDENCE.csv' if ADJUSTED
                   else '../data/signals/FAERS_DDI_SIGNALS_HIGH_CONFIDENCE.csv')
RESULTS, FIGURES, NETWORK = (f'../{folder}/{VERSION}' for folder in ('results', 'figures/thesis', 'network'))
for folder in (RESULTS, FIGURES, NETWORK):
    os.makedirs(folder, exist_ok=True)
print(f"Signal version: {VERSION}")


def save_figure(name):
    """Save the current figure to this version's folder. Unadjusted figures carry a label."""
    if not ADJUSTED:
        plt.gcf().text(0.0, -0.01, 'Unadjusted version, for comparison', fontsize=9, color='#5B6066', va='top')
    plt.savefig(f'{FIGURES}/{name}', dpi=300, bbox_inches='tight', facecolor='white')
