# Referee remediation log: 04-gls-vs-ttest/report.Rmd
*2026-11-18 23:58 PST*

Work list: `referee-report-2026-11-18.md` (this directory). Built on
the 2026-11-18 voice and humanizer pass, on
`docs/pub_review_remediation_2026-08-16.md`, and on the sibling logs in
`../01-runin-power/`, `../02-correlation/` and `../03-allocation/`.
None was reverted. Nothing was staged, committed, rendered, or pushed.
Scratch scripts are in `/private/tmp/claude-501/rem-04-04/`.

Evidence labels: `[verified]` means code was run and the output
checked; `[applied, unverified]` means the edit was made but not
confirmed by execution or render.

## Fixed

### Section 4 (Major)

- **M1, robustness claim false for ANCOVA.** Section 4 rewritten.
  The $G$ figure now shows ANCOVA (2.963), the slope change (3.000)
  and correct GLS. Crossovers come from `uniroot`, not the grid:
  misspecified GLS loses to ANCOVA for assumed
  $\sigma_b^2 < 0.246$ and to the slope change below 0.238. The
  $R$ figure shows GLS under Paper 2's Conventions A and B, correct
  GLS (`var_gamma_ar1`), ANCOVA and the slope change. Under
  Convention A ANCOVA wins for $\rho > 0.69$ (0.44 vs 0.74 at 0.9,
  matching the referee). Under Convention B misspecified GLS stays
  within 2% of correct GLS and below ANCOVA throughout (enforced by
  `stopifnot`). Misspecified-vs-correct GLS reported (1.713 vs 1.666
  at $\rho = 0.5$; 88% excess at 0.9). Abstract, 2.5 recast,
  `longpower` item (ii), both `fig.cap`s, Section 6.2 and Discussion
  paragraph 2 corrected. `[verified]`
- **M2, $J_0 \to \infty$ and sufficiency claims.** Both deleted. New
  subsection `sec-limits` with inline values (ANCOVA RE 0.87 to 0.32
  over $J_0 = 1..64$; 0.73 to 0.44 over $J_1 = 2..32$; averaged
  0.0004 at $J_0 = 64$), guarded by monotonicity `stopifnot`. The
  'largest in small designs' Discussion sentence reversed.
  `[verified: matches the referee's numbers]`
- **M3, level contrast retains $b_i$.** Added the slope-change
  estimator (section `sec-slope`, RE table `re-table-slp`, MIRIAD
  column). Section 2.2 states that the averaged contrast carries
  $3 b_i t$ at $(2,2,0)$. The factor-45 sentence now attributes the
  loss to the retained slope. Proposition extended only through its
  Gauss-Markov step; the text says the slope change is unordered
  relative to ANCOVA. `[verified]`
- **M4, no feasible-GLS evidence.** New driver
  `analysis/scripts/sim-feasible-gls.R` (REML GLS via `nlme::lme`,
  unstructured MMRM with Kenward-Roger via `mmrm`, feasible ANCOVA,
  averaged and slope-change $t$-tests; 12 cells, $m \in \{20, 50\}$,
  500 replicates, 5.4 min on 8 cores). Output
  `analysis/data/derived_data/sim_feasible_gls.rds`, read by the new
  section `sec-feasible`. In 8 of 8 run-in cells REML GLS had the
  smallest empirical SE of the five analyses and higher power than
  every summary test; coverage 0.930 to 0.974 (MC SE about 0.010).
  MMRM-US covered 0.912 to 0.952 at $m = 20$. No fit errored (6000
  per estimator); convergence warnings were not inspected. Two
  reruns at nsim = 20 gave identical output; the claim that results
  do not depend on the core count rests on per-cell seeding
  (inspected, not tested). The known-components table gained
  coverage columns (size = 1 - coverage by shift equivariance);
  correct-GLS and averaged arms cover 0.932 to 0.969. `[verified]`
- **M5, mean model.** New subsection `sec-model` states model
  \eqref{eq:mean-model}, the estimand and the per-pair scaling. New
  subsection `sec-mean-misspec` with a plateau table from
  `expected_gamma()`: averaged/ANCOVA overstate by up to 50%; GLS
  understates without a common close (0.67 and 0.48 at $(2,3,0)$,
  step effect). `[verified]`
- **M6, SUR and BLUP.** SUR subsection deleted; Discussion no longer
  claims a 'compromise'. BLUP subsection replaced by a short GLS
  optimality note citing Kruskal (1968); the '$V_i \propto I$' claim
  removed. `[applied, unverified: prose]`
- **M7, cLDA placement.** Both 'between' claims were wrong, not just
  inconsistent: sibling 01's `var_gamma_clda()` gives ratios 0.35 to
  0.996 below change-score GLS at $(2,2,0)$. Both passages now state
  Paper 1's result and that cLDA lies outside this comparison.
  `[verified]`

### Section 6 (References), both bib files

- `mallinckrodt2021`: the DOI is not in Crossref. The title resolves
  to Schuler A, *Ther Innov Regul Sci* 56(1):145-154,
  10.1007/s43441-021-00348-y (single author). Fields corrected; key
  kept (only Paper 4 cites it). `[verified: Crossref]`
- Added `kackar1984`, `kruskal1968`, `chen2018` (all Crossref);
  `kenward1997` already present, now cited. `[verified]`
- `ard2011` already fixed by sibling 01. `frost2008` key checked.
- Both bib files: 81 keys, same set, no duplicates; the four touched
  entries are identical in both.

### Section 5 (Minor)

- 1: Frison-Pocock ordering corrected. `[applied; 0.5 threshold from
  the referee and standard results, not re-read]`
- 2: wrong GLS display formula for $(0,2,0)$ replaced (see New
  issues); per-pair normalization stated. `[verified]`
- 3, 10: negative correlation and population $\phi$ stated.
- 4: '103 of 115' now inline. 5: working model and AR(1) described
  precisely. 6: `v_avg_ar1` now uses `sigma_change_scores()`.
  7: all 23 designs shown; units, source and the 11% effect stated.
  8: Section 6.2 placeholder replaced. 9: $z$ remark restricted to the
  averaged arm. 11: done above. 12: `gh repo view` reports
  `rgt47/runinpower` as PUBLIC. `[verified where code]`
- Intro and Section 3 'closed-form' wording changed to 'exact,
  evaluated numerically', matching sibling 01. `[applied]`
- Reproducibility: R version now inline (it said 4.4.x; host is
  4.6.0); 'no external mixed model fitter' and the drivers path
  corrected.

## Deferred

- Feasible-GLS simulation under an AR(1) truth and at $m < 20$;
  1000 replicates. Command: `R CMD INSTALL .` then
  `Rscript analysis/scripts/sim-feasible-gls.R 1000` (about 11 min).
- Section 7: slope-on-slope ANCOVA; closed-form limits.
- Title still lists three estimators (author's choice).
- `mmrm` (and `nlme`) are used only by the driver and are not in
  `DESCRIPTION` or `renv.lock`. Add them (Suggests) before the
  container build. The `.rds` is not git-ignored and must be
  committed for the manuscript to render from a clone.
- `bullets.Rmd` not updated; carries the withdrawn claims.
- Render: `bash tools/render.sh analysis/report/04-gls-vs-ttest/report.Rmd`.
  New `\@ref` labels, the 12-column simulation table width and the
  figures were not checked in output.

## New issues found while fixing

- The displayed $(0,2,0)$ GLS estimator was wrong (wrong signs and
  undefined $C$). GLS uses the final visit only (weights 0, 0.5).
- Frost Eq. 17: GLS $N$ changes by at most 1 per group, ANCOVA 3,
  averaged 1, slope change 8. The 2.64 and 45.3 ratios are
  unchanged; the slope-change range moves from 1.12-1.71 to
  1.12-1.72 (reported inline).
- Paper 1 (sibling 03 note) cites the package file count; it is now
  twelve with `R/summary-estimators.R`. Not edited.

## Shared code and sibling impact

- New `R/summary-estimators.R`: `summary_weights()`,
  `sigma_change_scores()`, `var_gamma_summary()`,
  `var_gamma_slope_change()`, `expected_gamma()`. No existing
  function changed. No sibling calls them.
- New `inst/tinytest/test_summary_estimators.R` (34 results).
- Sibling 03's changes (`optimal_allocation`,
  `var_gamma_replicated`) are not called here; all baseline numbers
  reproduced before editing.

## Checks

- tinytest after `load_all`: 157 results, all pass.
- `R CMD INSTALL .` run after the package edit.
- `knitr::purl()` succeeds; purled code sourced (nsim 1000), all 86
  inline `r` expressions evaluate.
- Every `@key` exists in the live bib. Em dashes 0 before, 0 after.
- YAML loads with `yaml::yaml.load()`.
- Body sentence scan: three new sentences over 25 words, split;
  remaining hits are display-math or list artifacts.

## Abstract voice pass

- Word count: 451 -> 369. 33 sentences, longest 19 words. Mean
  sentence length (about 11 words) is below the 15-20 target; some
  short pairs could be merged.
- Factual changes:

  1. 'GLS never loses its advantage' and '5.3 against 8.9' removed;
     GLS now said to fall behind ANCOVA in two named settings (M1).
  2. Slope-change estimator added, with 1.1 to 1.7 sample-size
     ratio (M3).
  3. 'Factor of roughly 45' tied to the retained random slope (M3).
  4. ANCOVA efficiency said to fall as visits are added, scoped to
     the slices examined (M2).
  5. Feasible-GLS results added (coverage 0.93 to 0.97) (M4).
  6. Plateau result added; estimand stated (M5).
  7. 'To the best of our knowledge ... not comprehensively
     characterized' removed (unsupported novelty).
  8. 'Teaching tool' conclusion replaced: averaged contrast not a
     suitable slope estimator.
  9. Open question restated as misspecified truth with estimated
     components.
- No sentence over 25 words.
