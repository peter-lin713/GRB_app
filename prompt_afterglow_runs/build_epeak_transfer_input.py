#!/usr/bin/env python3
"""Input for run 19: run 10's data (Swift peak flux) + log10Epeak on the Swift BAT scale.

  BAT measured       bat_epeak (bat_match_281_v2.csv), kept as is
  GBM only           GBM flnc_comp_epeak (corrected match, Spencer's quality filter)
                     transferred with the Theil-Sen fit log Ep(BAT) ~ log Ep(GBM) on the
                     GRBs with both, intercept through the median residual (plot_epeak_fit.py)
  neither            NA, left for MICE

The fit uses no redshift. epeak_transferred flags the transferred rows.
Writes Data/superlearner_training_theilsen_errcut_relative_epeak_transfer.csv."""
import os
import numpy as np
import pandas as pd
from scipy.stats import theilslopes
from build_inputs import DATA, HERE

d = pd.read_csv(os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative.csv'), index_col=0)
gbm = pd.read_csv(os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative_gbmpf2_epeakmice.csv'),
                  index_col=0).log10Epeak.reindex(d.index)
B = pd.read_csv(os.path.join(HERE, 'inputs', 'bat_match_281_v2.csv')).set_index('key')
bat = np.log10(B.bat_epeak.where(B.bat_epeak > 0)).reindex(d.index)

both = gbm.notna() & bat.notna()
gonly = gbm.notna() & bat.isna()
m, b, lo, hi = theilslopes(bat[both], gbm[both], method='joint')
out = d.copy()
out['log10Epeak'] = bat.where(bat.notna(), m * gbm + b)
out['epeak_transferred'] = gonly.astype(int).values
out.to_csv(os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative_epeak_transfer.csv'))

frame = pd.read_csv(os.path.join(os.path.dirname(HERE), 'GAM_supercomputer', 'pa_04_all_swiftpf_formula_generation',
                                 'grb_xray_imputed.csv'), index_col=0).index
print(f'Fit on {int(both.sum())} GRBs: log Ep(BAT) = {m:.3f} log Ep(GBM) {b:+.3f} (slope CI {lo:.2f}-{hi:.2f})')
for name, idx in (('all rows', d.index), ('281 frame', frame)):
    print(f'{name}: {len(idx)} GRBs | BAT measured {int(bat[idx].notna().sum())} | GBM transferred {int(gonly[idx].sum())} '
          f'| left for MICE {int(out.log10Epeak[idx].isna().sum())}')
print(f'log10Epeak range {out.log10Epeak.min():.2f} to {out.log10Epeak.max():.2f}')
