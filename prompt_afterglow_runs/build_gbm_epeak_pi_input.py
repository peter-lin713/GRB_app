#!/usr/bin/env python3
"""Input for runs 21 / 21b: GBM peak flux + Epeak + GBM photon index, all on the Swift scale.

  log10PeakFlux  run 18's values (gbmpf2cal_joint): GBM flux_1024 calibrated to the BAT
                 scale with Theil-Sen (intercept through the median residual), bootstrap
                 median, on every GRB with a GBM match
  log10Epeak     run 20's column (build_epeak_transfer_input.py): BAT measured where
                 available, GBM flnc_comp_epeak transferred to the BAT scale otherwise
  PhotonIndex    new: GBM flnc_plaw_index (sign flipped to Swift's convention) calibrated
                 to the BAT scale the same way as the peak flux -- Theil-Sen Swift ~ GBM
                 on the overlap, method='joint', 1000 bootstrap refits, GBM errors and
                 intrinsic scatter propagated; median -> value, half 68% range -> error.
                 Replaces the Swift value on every GRB with a GBM power-law index.

No redshift is used in any calibration. gbm_photonindex_substituted flags the replaced rows.
Writes Data/superlearner_training_theilsen_errcut_relative_gbmpf2cal_joint_epeak_pi.csv."""
import os
import numpy as np
import pandas as pd
from scipy.stats import theilslopes
from build_inputs import DATA, HERE, N_BOOT, MIN_ERR

pf = pd.read_csv(os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative_gbmpf2cal_joint.csv'), index_col=0)
ep = pd.read_csv(os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative_epeak_transfer.csv'), index_col=0)
assert pf.index.equals(ep.index)
cw = pd.read_csv(os.path.join(HERE, 'gbm_crosswalk_time_all.csv'), index_col=0)

out = pf.copy()
out['log10Epeak'] = ep.log10Epeak
out['epeak_transferred'] = ep.epeak_transferred

g = -cw.flnc_plaw_index.reindex(out.index)
ge = ((cw.flnc_plaw_index_pos_err + cw.flnc_plaw_index_neg_err) / 2).reindex(out.index)
ok = g.notna() & np.isfinite(g)
x, xe = g[ok], ge[ok].fillna(MIN_ERR).clip(lower=MIN_ERR)
both = ok & pf.PhotonIndex.notna()
xs, ys = g[both].values, pf.loc[both, 'PhotonIndex'].values
m, b, lo, hi = theilslopes(ys, xs, method='joint')
sigma_int = np.median(np.abs(ys - (m * xs + b))) * 1.4826
rng = np.random.default_rng(2000)
boot = np.array([theilslopes(ys[ix], xs[ix], method='joint')[:2]
                 for ix in (rng.integers(0, len(xs), len(xs)) for _ in range(N_BOOT))])
rng = np.random.default_rng(42)
xp = x.values[None, :] + rng.standard_normal((N_BOOT, len(x))) * xe.values[None, :]
pred = boot[:, :1] * xp + boot[:, 1:] + rng.standard_normal((N_BOOT, len(x))) * sigma_int
out.loc[x.index, 'PhotonIndex'] = np.median(pred, 0)
out.loc[x.index, 'PhotonIndexErr'] = (np.percentile(pred, 84, 0) - np.percentile(pred, 16, 0)) / 2
out['gbm_photonindex_substituted'] = out.index.isin(x.index).astype(int)
path = os.path.join(DATA, 'superlearner_training_theilsen_errcut_relative_gbmpf2cal_joint_epeak_pi.csv')
out.to_csv(path)

print(f'PhotonIndex: Swift = {m:.3f} GBM {b:+.3f} (slope CI {lo:.2f}-{hi:.2f}), r = {np.corrcoef(xs, ys)[0, 1]:.3f}, '
      f'sigma_int = {sigma_int:.3f}, N_overlap = {len(xs)} | substituted {int(ok.sum())} GRBs')
print(f'peak flux substituted {int(out.gbm_peakflux_substituted.sum())} | Epeak BAT {int((out.log10Epeak.notna() & (out.epeak_transferred == 0)).sum())}, '
      f'transferred {int(out.epeak_transferred.sum())}, NA {int(out.log10Epeak.isna().sum())}')
print(f'PhotonIndex substituted: value range {out.PhotonIndex[ok].min():.2f}-{out.PhotonIndex[ok].max():.2f}, '
      f'median err {out.PhotonIndexErr[ok].median():.3f} (Swift median err {pf.PhotonIndexErr[ok].median():.3f})')
print('wrote', path)
