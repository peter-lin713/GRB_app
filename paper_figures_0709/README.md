# Paper figures: r = 0.709 (run 21b)

Source run: `runs/pa_21b_all_gbmpf_epeak_pi_emceeformula`. It is the Theil–Sen flagship
pipeline with the Fermi GBM prompt data put on the Swift scale:

- **Peak flux:** GBM `flux_1024` on the 91 matched bursts, calibrated with Theil–Sen
  (intercept through the median residual).
- **Epeak:** BAT where measured (57); GBM transferred to the BAT scale otherwise (61).
- **Photon index:** GBM power-law index on 88 bursts, Theil–Sen to the Swift scale.

The formula is Eq. 3, fixed, and the cut is the usual 281 → 266 M-estimator cut. The input is
built by `prompt_afterglow_runs/build_gbm_epeak_pi_input.py`.

Numbering follows the draft (`RedshiftEstProj_transfer_learning.pdf`) and
`paper_figures_theilsen/`. Every number on a figure is in `figure_numbers.csv`
(Figs 7–13), `paper_figures_run21b/figure_numbers_21b.csv` (Figs 1–6), or computed in
the scripts.

## Comparison basis

Headline: **0.709 (N = 208) against the parent's 0.646 (N = 180)**, both after outlier
removal. The 0.709 is after the M-estimator cut and the 2σ clip (208 of 213
cross-validated bursts). On all 213 it is 0.687.

21b is level with the Swift-only flagship (0.707), not better. On the 191 bursts both runs
keep after the clip, the flagship scores 0.722 and 21b 0.716. Seed-to-seed noise hasn't been
measured; every number here comes from one seed.

## Figure by figure

| Fig. | File | Shows |
|---|---|---|
| 1 | `fig01_pipeline.png` | Pipeline with the GBM step: 306 → 296 → 285 → 281 → 266; 213 cross-validated + 53 held out; 213 → 208 after the 2σ clip, r = 0.709; bias-corrected 0.902 |
| 2 | `fig02_scatter_matrix.png` | Scatter matrix of the 285-burst input, X-ray-native vs optical-sourced, with log Epeak (115 bursts) |
| 3 | `fig03_theilsen_calibrations.png` | Every Theil–Sen calibration in this run: Fa, Ta, α, β optical → X-ray (a **reconstruction**, see caveats), and peak flux, Epeak, photon index GBM → Swift |
| 3b | `fig03b_photon_index_gbm_to_swift.png` | The photon-index adaptation: N = 88, slope 1.18, r = 0.52, scatter 0.23; and the value used vs the original BAT value |
| 4 | `fig04_fundamental_plane.png` | Fa–Ta–α plane coloured by β, with the 4 bursts removed by the non-negotiable cuts marked |
| 5 | `fig05_lasso.png` | LASSO ranking on 21b's 266 imputed bursts. Epeak, fluence and Γ are 0. The SuperLearner keeps all features regardless |
| 6 | `fig06_formula_selection_emcee_search_Eq3.png` | The emcee formula search that found Eq. 3. Run 21b did not search; it reuses Eq. 3, so the caption must say so |
| 7 | `fig07_log10z1.png` | Predicted vs observed log10(z+1), N = 208: r = 0.711, RMSE 0.122 |
| 8 | `fig08_linear_z.png` | Same in linear z: r = 0.709, RMSE 0.898 |
| 9 | `fig09_mc_inside_1sigma_log10z1.png` | Monte Carlo predictions whose truth falls inside their own 68% interval: 57 of 213 (27%), r = 0.948 |
| 10 | `fig10_run21b_bias_corrected.png` | After the three-range bias correction, N = 208: r = 0.902, RMSE 0.553 |
| 11 | `fig11_bias_correction_summary.png` | Before → after correction: 21b 0.709 → 0.902; Swift-only flagship 0.707 → 0.909; multivariate emcee 0.714 → 0.909; without plateau parameters 0.644 → 0.910; parent 0.646 → 0.886 |
| 12a, 12b, 13 | `fig12a_…`, `fig12b_…`, `fig13_…` | The model without plateau parameters, N = 204. It uses Swift prompt data, so these are the same as in `paper_figures_theilsen/`. 12b and 13 are the same image; drop one if both aren't needed |

- **`supplementary_all213/`:** Figs 7, 8, 10, 11, 12a and 12b on all 213 cross-validated
  bursts, with no 2σ clip.
- **`supplementary/`:** the multivariate emcee calibration (fig03c) and its coefficients;
  the GBM → Swift Epeak and peak-flux transfer (supp03); and 21b's LASSO coefficients.

## Bias and the correction

The bias on the plots is ⟨z_pred − z_spec⟩ (−0.112 on the 208 before correction). The parent
uses the opposite sign. The correction is the parent's three-range method (z ≤ 2, 2–3.5,
> 3.5). Bursts are assigned to a range by their spectroscopic z, so it can't be applied to
bursts without one. See `paper_figures_theilsen/README.md` for the full description.

## Caveats

- **Fig. 3 (afterglow panels) is a reconstruction.** The original optical → X-ray Theil–Sen
  script was never committed. These fits are re-derived on the overlap bursts; the slopes are
  close but not exactly the originals.
- **Fig. 6 is from the emcee formula search**, not from this run's data.
- **The cut** is the M-estimator cut on the full sample, the same leakage limitation as the
  flagship.
- **Every burst with GBM data also has a measured Swift value**, so the GBM swap adds no
  bursts. It tests whether GBM measurements are an adequate substitute for Swift ones.

## Regenerate (from the repo root)

```
Rscript paper_figures_run21b/scripts/lasso_21b.R
Rscript paper_figures_run21b/scripts/make_fig02_scatter_matrix_21b.R
python3 paper_figures_run21b/scripts/make_figures_21b.py      # Figs 1-8, then copy 1-6 here
python3 paper_figures_0709/scripts/make_figures_0709.py       # Figs 7-13 here
```
