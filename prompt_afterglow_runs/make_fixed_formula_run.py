#!/usr/bin/env python3
"""Run 20: all 10 features + Epeak (build_epeak_transfer_input.py), flagship formula.

No formula search: the prep (filter, non-negotiable cuts, MICE) and the M-estimator
cut are copied unchanged from make_run_scripts.make_gam's script, with the flagship
formula fixed in place of the search winner. The flagship formula has no Epeak term,
so Epeak only reaches this run through MICE and SuperLearner's non-formula learners.
Run from the formula directory with Rscript, then the SuperLearner as usual."""
import os
import re
import shutil
import sys
from make_run_scripts import make_gam, HERE, REPO

# defaults = run 20; run 21b: python3 make_fixed_formula_run.py 21b all_gbmpf_epeak_pi_emceeformula \
#     superlearner_training_theilsen_errcut_relative_gbmpf2cal_joint_epeak_pi.csv
NN, NAME, CSV = (sys.argv[1:4] if len(sys.argv) > 3 else
                 ('20', 'all_epeak_transfer_emceeformula', 'superlearner_training_theilsen_errcut_relative_epeak_transfer.csv'))

line = open(os.path.join(HERE, 'best_formula_backup', 'Best_formula_GAM.txt')).readline()
formula = re.fullmatch(r'\[1\] "(.*)"\s*', line).group(1)
for v in ('log10Fa', 'log10T90', 'log10PeakFlux', 'log10NH', 'PhotonIndex', 'log10Ta', 'Alpha'):
    assert re.search(rf'\b{v}\b', formula), v
assert 'Epeak' not in formula

d = make_gam(int(re.match(r'\d+', NN).group()), NAME, CSV, 'all_epeak')
if not NN.isdigit():  # e.g. 21b: move to its own directory name
    want = os.path.join(REPO, 'GAM_supercomputer', f'pa_{NN}_{NAME}_formula_generation')
    assert not os.path.exists(want), want
    shutil.move(d, want)
    d = want
p = os.path.join(d, 'GAM_analysis_8variables.R')
t = open(p).read()
marker = '### FORMULA GENERATION #####'
assert t.count(marker) == 1
sqr = re.search(r'SqrTermGen <- function\(inputData\)\{.*?\n\}\n', t[t.index(marker):], re.S)
assert sqr, 'SqrTermGen'
cut = re.search(r'  require\(MASS\)\n  M_est <- .*?-> final_outliers_removed\.csv\\n"\)\n', t, re.S)
assert cut, 'cut block'
fixed = f'''{marker} (none: flagship formula fixed, make_fixed_formula_run.py)
{sqr.group(0)}
lassovar <- c("log10Fa", "log10T90", "log10PeakFlux", "log10NH", "PhotonIndex", "log10Ta", "Alpha")
Predictor = subset(TrainData, select = lassovar)
SqrData   = SqrTermGen(Predictor)
SqrData$Response <- TrainData$log10z
Formula_for_outlier <- as.formula("{formula}")
print(Formula_for_outlier)
writeLines(deparse(Formula_for_outlier), "Formula_for_outlier.txt")

{cut.group(0)}'''
open(p, 'w').write(t[:t.index(marker)] + fixed)
print(p)
