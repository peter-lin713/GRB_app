#!/usr/bin/env python3
"""Figs 7-13 for the r = 0.709 result (run 21b: GBM peak flux, Epeak and photon
index on the Swift scale, Eq. 3 fixed). Copy of paper_figures_theilsen/scripts/make_figures.py
pointed at run 21b, with the 0.707 flagship added to the bias-correction summary as a
reference. Figs 1-6 come from paper_figures_run21b/scripts (copied in by the README's steps).

Every number printed on a figure is computed from the per-burst CV files; only the parent
paper's published values (Narendra et al. 2025) are typed in.
Writes PNGs to ../figures/ and the numbers to ../figure_numbers.csv.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import theilslopes

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(os.path.dirname(HERE), 'figures')
os.makedirs(os.path.join(OUT, 'supplementary_all213'), exist_ok=True)

RUN = os.path.join(REPO, 'runs', 'pa_21b_all_gbmpf_epeak_pi_emceeformula')
FLAG_ALL = os.path.join(REPO, 'runs', 'theilsen_cleaned_linearz_5pct_mice20_RETRAIN_nesteddata', 'Results',
                        '10fCVResults_with_catOutl_correlation_plot.csv')
CV_ALL = os.path.join(RUN, 'Results', '10fCVResults_with_catOutl_correlation_plot.csv')
MC = os.path.join(RUN, 'OutputFiles', 'mc_predictions.csv')
NOPLAT_ALL = os.path.join(REPO, 'combination_scheme_comparison', 'no_plateau_formula_run', 'Results',
                          '10fCVResults_with_catOutl_correlation_plot.csv')
MULTI_ALL = os.path.join(REPO, 'plateau_ablation_experiments', 'runs', 'multivariate_emcee_reused_formula',
                         'Results', '10fCVResults_with_catOutl_correlation_plot.csv')
DATA = os.path.join(REPO, 'Data', 'superlearner_training_theilsen_errcut_relative.csv')
FLAGGED = ['090516A', '100621A', '131117A', '230328B']  # non-negotiable cuts, 285 -> 281

# Parent paper (Narendra et al. 2025, Sect. 5.1 / Fig. 13): all 180 CV bursts, no 2-sigma clip
PARENT = dict(r_before=0.646, r_after=0.886)

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'dejavusans', 'font.size': 11})
C_PT, C_11, C_1S, C_2S = '#3a87c4', '#e8822a', '#2e8b47', '#8a55b5'

numbers = []


def note(fig, **kw):
    kw['figure'] = fig
    numbers.append(kw)


# ----------------------------------------------------------------------------- helpers
def load_cv(path):
    d = pd.read_csv(path, index_col=0)
    d['L'] = d.InvZphot            # predicted log10(z+1)
    d['Ls'] = d.InvZspec           # observed log10(z+1)
    return d


def clip_mask(d, col='L'):
    """2-sigma clip exactly as the pipeline: |log residual| < 2 sd(log residuals)."""
    res = d[col] - d.Ls
    return (res.abs() < 2 * res.std()).values


def bias_correct(d):
    """Narendra et al. 2025 Sect. 4.6: three redshift ranges (0-2, 2-3.5, >3.5),
    quantile-matched linear fit (sorted obs ~ sorted pred) per range, applied to
    that range. Ranges are chosen by the spectroscopic z, which is what reproduces
    the parent's 0.646 -> 0.89 and our earlier 0.707 -> 0.909."""
    out = d.copy()
    for k in ('Lc', 'Lc_max', 'Lc_min'):
        out[k] = np.nan
    bins = [(-np.inf, 2), (2, 3.5), (3.5, np.inf)]
    for lo, hi in bins:
        m = (d.Zspec > lo) & (d.Zspec <= hi)
        if m.sum() < 2:
            continue
        a, b = np.polyfit(np.sort(d.L[m]), np.sort(d.Ls[m]), 1)
        out.loc[m, 'Lc'] = a * d.L[m] + b
        out.loc[m, 'Lc_max'] = a * d.pred_max[m] + b
        out.loc[m, 'Lc_min'] = a * d.pred_min[m] + b
    return out


def metrics(pred_L, obs_L):
    zp, zo = 10 ** pred_L - 1, 10 ** obs_L - 1
    return dict(N=len(zp), r_z=np.corrcoef(zp, zo)[0, 1], rmse_z=np.sqrt(np.mean((zp - zo) ** 2)),
                bias_z=np.mean(zp - zo), r_log=np.corrcoef(pred_L, obs_L)[0, 1],
                rmse_log=np.sqrt(np.mean((pred_L - obs_L) ** 2)), bias_log=np.mean(pred_L - obs_L))


def stat_box(ax, lines):
    ax.text(0.965, 0.04, '\n'.join(lines), transform=ax.transAxes, ha='right', va='bottom',
            fontsize=10.5, bbox=dict(boxstyle='round,pad=0.4', fc='white', ec='0.35'))


def pred_obs_plot(ax, obs_L, pred_L, lo_L, hi_L, sigma, scale, box, lim):
    """scale='log' plots log10(z+1); scale='z' plots linear z. Cones use the log-residual sigma."""
    if scale == 'log':
        x, y, ylo, yhi = obs_L, pred_L, lo_L, hi_L
        g = np.linspace(0, lim, 200)
        f = lambda k: g + k * sigma
        xl, yl = r'Spectroscopic $\log_{10}(z+1)$', r'Predicted $\log_{10}(z+1)$'
    else:
        x, y, ylo, yhi = 10 ** obs_L - 1, 10 ** pred_L - 1, 10 ** lo_L - 1, 10 ** hi_L - 1
        g = np.linspace(0, lim, 200)
        f = lambda k: (g + 1) * 10 ** (k * sigma) - 1
        xl, yl = r'Spectroscopic redshift, $z_{\rm spec}$', r'Predicted redshift, $z_{\rm pred}$'
    ax.plot(g, g, '--', color=C_11, lw=2, label='1:1 relation')
    for k, c, ls, lab in ((1, C_1S, ':', r'$\pm1\sigma$ cone'), (2, C_2S, '-.', r'$\pm2\sigma$ cone')):
        ax.plot(g, f(k), ls, color=c, lw=1.6, label=lab)
        ax.plot(g, f(-k), ls, color=c, lw=1.6)
    yerr = np.vstack([np.clip(y - ylo, 0, None), np.clip(yhi - y, 0, None)])
    ax.errorbar(x, y, yerr=yerr, fmt='o', ms=3.5, color=C_PT, ecolor=C_PT, elinewidth=1,
                alpha=0.85, label='Predictions')
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xlabel(xl, fontsize=13); ax.set_ylabel(yl, fontsize=13)
    ax.legend(loc='upper left', framealpha=1, edgecolor='0.5')
    stat_box(ax, box)


def box_lines(m, scale, extra=None):
    r, rmse, bias = (m['r_log'], m['rmse_log'], m['bias_log']) if scale == 'log' else (m['r_z'], m['rmse_z'], m['bias_z'])
    out = [f'$r$ = {r:.3f}', f'RMSE = {rmse:.3f}', f'bias = {bias:.3f}', f'$N$ = {m["N"]}']
    return out + (extra or [])


def save(fig, name):
    fig.savefig(os.path.join(OUT, name), dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('wrote', name)


# ----------------------------------------------------------------------------- data
ts = load_cv(CV_ALL)
assert len(ts) == 213, len(ts)
keep = clip_mask(ts)
assert keep.sum() == 208, keep.sum()
sig_ts = (ts.L - ts.Ls).std()

# ----------------------------------------------------------------------------- Figs 7 and 8
# Main figures: 2-sigma outliers removed (N = 208), the basis compared with the
# parent's r = 0.646. The all-213 versions go to supplementary_all213/.
for scale, fig_no, lim in (('log', '07', 1.05), ('z', '08', 9.0)):
    for sel, lab, fname in ((keep, '2σ outliers removed (main)', f'fig{fig_no}'),
                            (np.ones(len(ts), bool), 'all cross-validated bursts (supplementary)',
                             f'supplementary_all213/fig{fig_no}_all213')):
        d = ts[sel]
        m = metrics(d.L.values, d.Ls.values)
        note(f'Fig {fig_no}', sample=lab, **m)
        fig, ax = plt.subplots(figsize=(6.2, 5.2))
        pred_obs_plot(ax, d.Ls.values, d.L.values, d.pred_min.values, d.pred_max.values, sig_ts, scale,
                      box_lines(m, scale), lim)
        save(fig, f'{fname}_{"log10z1" if scale == "log" else "linear_z"}.png')

# ----------------------------------------------------------------------------- Fig 9 (MC, inside 1 sigma)
mc = pd.read_csv(MC)
inside = mc[mc.inside_cone.astype(bool)]
m9 = dict(N=len(inside), r_log=np.corrcoef(inside.log10z_mc_mean, inside.y_true)[0, 1],
          rmse_log=np.sqrt(np.mean((inside.log10z_mc_mean - inside.y_true) ** 2)),
          frac_inside=len(inside) / len(mc))
note('Fig 09', sample='MC, truth inside own 68% interval', **m9)
fig, ax = plt.subplots(figsize=(6.2, 5.2))
g = np.linspace(0, 1.05, 50)
ax.plot(g, g, '--', color=C_11, lw=2, label='1:1 relation')
ax.errorbar(inside.y_true, inside.log10z_mc_mean,
            yerr=[inside.log10z_mc_mean - inside.log10z_lower, inside.log10z_upper - inside.log10z_mc_mean],
            fmt='o', ms=3.5, color=C_PT, elinewidth=1, alpha=0.85, label=r'MC predictions (1$\sigma$ intervals)')
ax.set_xlim(0, 1.05); ax.set_ylim(0, 1.05)
ax.set_xlabel(r'Spectroscopic $\log_{10}(z+1)$', fontsize=13)
ax.set_ylabel(r'Monte Carlo predicted $\log_{10}(z+1)$', fontsize=13)
ax.legend(loc='upper left', framealpha=1, edgecolor='0.5')
stat_box(ax, [f'$r$ = {m9["r_log"]:.3f}', f'RMSE = {m9["rmse_log"]:.3f}', f'$N$ = {m9["N"]} of {len(mc)}'])
save(fig, 'fig09_mc_inside_1sigma_log10z1.png')

# ----------------------------------------------------------------------------- bias correction (Figs 10-13)
# Main figures: 2-sigma outliers removed first, then the correction is fitted and
# applied on that set (the draft's original method). Supplementary: fitted on all 213.
configs = {
    'Full model, GBM prompt data\n(run 21b)': ts,
    'Full model, Swift prompt data\n(Theil–Sen flagship)': load_cv(FLAG_ALL),
    'Full model\n(multivariate emcee)': load_cv(MULTI_ALL),
    'Without plateau\nparameters': load_cv(NOPLAT_ALL),
}
bc_rows = []
for name, d in configs.items():
    assert len(d) == 213, (name, len(d))
    k = clip_mask(d)
    dk = d[k]
    ck, ca = bias_correct(dk), bias_correct(d)
    row = dict(name=name, dk=dk, ck=ck, d=d, ca=ca,
               before=metrics(dk.L.values, dk.Ls.values), after=metrics(ck.Lc.values, ck.Ls.values),
               before_all=metrics(d.L.values, d.Ls.values), after_all=metrics(ca.Lc.values, ca.Ls.values))
    bc_rows.append(row)
    flat = name.replace('\n', ' ')
    note(f'Figs 10-13 {flat}', sample=f'{k.sum()} (2σ outliers removed), before correction', **row['before'])
    note(f'Figs 10-13 {flat}', sample=f'{k.sum()} (2σ outliers removed), after correction', **row['after'])
    note(f'Figs 10-13 {flat}', sample='supplementary: all 213, before', **row['before_all'])
    note(f'Figs 10-13 {flat}', sample='supplementary: all 213, after (fit on all 213)', **row['after_all'])
print(f"check: 21b corrected r on the 208 = {bc_rows[0]['after']['r_z']:.3f} (paper_figures_run21b: 0.902)")


def corrected_plot(d, c, m, fname, before=False):
    L, lo, hi = (d.L, d.pred_min, d.pred_max) if before else (c.Lc, c.Lc_min, c.Lc_max)
    sig = (L - d.Ls).std()
    fig, ax = plt.subplots(figsize=(6.2, 5.2))
    pred_obs_plot(ax, d.Ls.values, L.values, lo.values, hi.values, sig, 'z', box_lines(m, 'z'), 10)
    save(fig, fname)


ts_r, np_r = bc_rows[0], bc_rows[3]
corrected_plot(ts_r['dk'], ts_r['ck'], ts_r['after'], 'fig10_run21b_bias_corrected.png')
corrected_plot(np_r['dk'], np_r['ck'], np_r['before'], 'fig12a_no_plateau_before_correction.png', before=True)
corrected_plot(np_r['dk'], np_r['ck'], np_r['after'], 'fig12b_no_plateau_after_correction.png')
corrected_plot(np_r['dk'], np_r['ck'], np_r['after'], 'fig13_no_plateau_bias_corrected.png')
corrected_plot(ts_r['d'], ts_r['ca'], ts_r['after_all'], 'supplementary_all213/fig10_all213_run21b_bias_corrected.png')
corrected_plot(np_r['d'], np_r['ca'], np_r['before_all'], 'supplementary_all213/fig12a_all213_no_plateau_before.png', before=True)
corrected_plot(np_r['d'], np_r['ca'], np_r['after_all'], 'supplementary_all213/fig12b_all213_no_plateau_after.png')


def lollipop(key_b, key_a, fname, parent_label):
    labels = [r['name'] for r in bc_rows] + [parent_label]
    fig, ax = plt.subplots(figsize=(8, 4.6))
    for i, r in enumerate(bc_rows):
        y = len(labels) - 1 - i
        b, a = r[key_b]['r_z'], r[key_a]['r_z']
        ax.plot([b, a], [y, y], color='0.72', lw=2.5, zorder=1)
        ax.scatter([b], [y], s=110, color='0.6', zorder=2)
        ax.scatter([a], [y], s=110, color=C_PT, zorder=2)
        ax.text(b, y - 0.28, f'{b:.3f}', ha='center', va='top', fontsize=10, color='0.4')
        ax.text(a, y + 0.2, f'{a:.3f}', ha='center', va='bottom', fontsize=10, color='#1f4f7a', weight='bold')
        ax.text(b, y + 0.2, f'N = {r[key_b]["N"]}', ha='center', va='bottom', fontsize=9, color='0.45')
    b, a = PARENT['r_before'], PARENT['r_after']
    ax.plot([b, a], [0, 0], color='0.82', lw=2.5, ls='--', zorder=1)
    ax.scatter([b], [0], s=110, facecolor='white', edgecolor='0.5', zorder=2)
    ax.scatter([a], [0], s=110, facecolor='white', edgecolor=C_PT, lw=2, zorder=2)
    ax.text(b, -0.28, f'{b:.3f}', ha='center', va='top', fontsize=10, color='0.4')
    ax.text(a, 0.2, f'{a:.3f}', ha='center', va='bottom', fontsize=10, color='#1f4f7a')
    ax.text(b, 0.2, 'N = 180', ha='center', va='bottom', fontsize=9, color='0.45')
    ax.set_xlim(0.55, 1.0); ax.set_ylim(-0.7, len(labels) - 0.4)
    ax.grid(axis='x', color='0.9'); ax.set_axisbelow(True)
    for sp in ('top', 'right', 'left'):
        ax.spines[sp].set_visible(False)
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels[::-1])
    ax.set_xlabel(r'Pearson $r$ between $z_{\rm pred}$ and $z_{\rm spec}$', fontsize=12)
    ax.scatter([], [], s=90, color='0.6', label='Before bias correction')
    ax.scatter([], [], s=90, color=C_PT, label='After bias correction')
    ax.legend(loc='upper left', bbox_to_anchor=(0.0, -0.16), ncol=2, frameon=False)
    save(fig, fname)


lollipop('before', 'after', 'fig11_bias_correction_summary.png', 'Narendra et al. (2025)\n(outliers removed)')
lollipop('before_all', 'after_all', 'supplementary_all213/fig11_all213_bias_correction_summary.png',
         'Narendra et al. (2025)')

# ----------------------------------------------------------------------------- numbers
pd.DataFrame(numbers).to_csv(os.path.join(os.path.dirname(HERE), 'figure_numbers.csv'), index=False,
                             float_format='%.4f')
print('wrote figure_numbers.csv')
