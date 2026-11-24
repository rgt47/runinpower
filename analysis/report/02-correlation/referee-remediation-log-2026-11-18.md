# Referee remediation log: 02-correlation/report.Rmd
*2026-11-18 23:10 PST*

Work list: `referee-report-2026-11-18.md` (this directory). Built on
the 2026-11-18 voice pass, on `docs/pub_review_remediation_2026-08-16.md`
and on the sibling log `../01-runin-power/referee-remediation-log-2026-11-18.md`.
None of these was reverted. Nothing was staged, committed, rendered,
or pushed. Scratch scripts are in `/private/tmp/claude-501/rem-04-02/`.

Evidence labels: `[verified]` means code was run and the output
checked; `[applied, unverified]` means the edit was made but not
confirmed by execution or render.

## Fixed

### Section 4 (Major)

- **M1, CS comparator not matched.** The robustness section now
  defines two conventions. A: `var_gamma_matrix()` at the same
  $\sigma^2$, stated to be rho-free and equal to AR(1) at
  $\rho = 0$. B: equal marginal variance and lag-one correlation,
  `var_gamma_matrix()` at $(1-\rho)\sigma^2$. Figure 1 is now two
  panels (A, B) with $J_2 \in \{0,1\}$. Table 3 gives $N$ under CS-A,
  CS-B and AR(1). All prose numbers are inline `r`. Taxonomy Case 1
  now states the $(1-\rho)\sigma^2$ form. Discussion and
  recommendations rewritten: the Paper 1 formulas are no longer
  called conservative (CS-A is conservative in 71% of grid cells;
  CS-B needs 39% to 80% fewer than AR(1) for $J_0 \ge 2$ in the
  MIRIAD example). `[verified: CS(rho-free) equals AR(1) at
  rho = 0 for J0 = 0..4; MIRIAD ratios 1.04/1.40/1.83 at J0 = 0/2/4.
  The referee gave 1.03 at J0 = 0; I get 1.0398]`
- **M2, slope-to-noise claim.** New subsection and figure
  `slope-noise` (both conventions, $J_0 = 0, 2, 4$, $\rho = 0.9$).
  Discussion paragraph 1 restricted to $J_0 = 0$, with the
  cancellation explanation and an inline check that
  $\Var(\hat\gamma)$ tends to a finite limit (2.044, 2.049, 2.049 at
  $\sigma_b^2 = 10^2, 10^4, 10^6$). `[verified: reproduces the
  referee's 0.325/0.73/0.961, 0.297/0.184/0.15, 0.276/0.229/0.221]`
- **M3, moment variance.** Added the term
  $\sigma_b^2 t^2(\bar d_K - \bar d_0)^2$ (eq. `moment-var`) and the
  slope-scale phase-mean estimator (divisor $t\bar d_K$, since the
  effect accrues only after randomization). New table compares both
  estimators of $\gamma$. Removed 'no specification of
  $\sigma_b^2$' and 'lies between'. The old recommendation 'not a
  bound on the GLS variance' was wrong once the estimator is put on
  the slope scale: it is linear and unbiased for $\gamma$ from the
  same change scores, so it bounds GLS from above (0.636 < 1.083,
  1.666 < 9.083). Reworded. `[verified: closed form equals a
  direct raw-covariance computation, 1.219 and 10.219, enforced by
  stopifnot in the chunk]`
- **M4, single design slice.** New table `design-slices`:
  $J_1 \in \{2,3,4\}$, $J_2 \in \{0,1,2\}$, $J_0 = 0..4$,
  $\rho = 0.05..0.95$. Stated that $\rho$ is per visit interval and
  that the grid skips baseline. Result: the Convention A
  anticonservative peak is 6.4% at $(J_1, J_2) = (2, 0)$, 8.0% over
  $J_2$ at $J_1 = 2$, and 28.3% at $J_1 = 4$ (peak $\rho$ moves from
  0.2 to 0.4). The old 'at most about 6%' was slice-specific and is
  now scoped; the 4-36% reduction is scoped to $J_1 = 2$.
  `[verified]`
- **M5, scope.** Retitled '... under AR(1) Correlation'. Cases 3 to 5
  marked out of scope. Case 5 renamed 'Stationary (Toeplitz)'.
  `[applied]`

### Section 6 (References)

- `wang2019` DOI fixed to 10.1016/j.trci.2019.07.007 in the live bib
  (see New issues). `[verified: Crossref title and authors match]`
- Added `jung2003` (10.1002/sim.1384) and `morgan2023`
  (10.1186/s12874-023-02093-2) to both bib files. `[verified:
  Crossref]` The Jung and Ahn abstract was unavailable (Semantic
  Scholar elided, PubMed/Europe PMC failed), so the prose cites them
  only for what the title supports, and an HTML `TODO(author)`
  comment asks the author to check their matching and direction.
  `morgan2023` is cited only for the linearity assumption (title).
- Paper 1 no longer attributed to `@frost2008`. `[applied]`
- Abstract 'empirically rejected' claim removed rather than cited;
  `zhao2022` not used because I could not confirm it reports that.
- Munoz family claim corrected (CS boundary, AR(1) interior,
  lag-one limit). `[applied: the limit is algebra; theta >= 0 is
  the referee's recall, not re-read]`

### Section 5 (Minor)

- 1, 2, 8, 9, 12, 13, 14: prose fixes. `[applied]`
- 3: see Munoz above. 5 (dense inverse): wording now says 'in
  general dense' `[applied, relies on the referee's check]`.
- 4: `edland.linear.power()` adds an independent residual to a
  random intercept/slope covariance; `diggle.linear.power()` takes
  an arbitrary `R`. `[inspected: CRAN source via the cran/longpower
  GitHub mirror]`
- 6: 'semi-analytic' throughout. `[applied]`
- 7: equal-spacing qualifier. `[applied; the formulas were verified
  by the referee]`
- 10: one `n_from_var()` helper; a `stopifnot` checks it matches
  `sample_size()` for CS-A. `[verified]`
- 11: non-monotone reduction and peak at $J_0 = 1$, inline.
  `[verified]`
- 15: inline `R.version.string` and `packageVersion()`; the render
  footer records the git version (checked in `tools/stamp-render.R`).
  `[inspected]`

## Deferred

- Section 7 suggestions: `nlme` Monte Carlo check of the GLS variance,
  the Diggle three-component model, and an empirical $\rho$ from
  MIRIAD or ADNI.
- `bullets.Rmd` here not updated; it carries the old title (lines 2,
  42) and the withdrawn 'generally conservative' claim (lines 137,
  146).
- Jung and Ahn (2003) direction claim: author to check (TODO
  comment in the Robustness section).
- Render. Command: `bash tools/render.sh
  analysis/report/02-correlation/report.Rmd`. Cross-references
  (`tab:moment-based`, `tab:design-slices`, `fig:slope-noise`,
  `eq:moment-var`) not checked in output.
- Three chunk-header lines with long `fig.cap` exceed 78 characters
  (same style as before).

## New issues found while fixing

- **All four manuscripts' `references.bib` symlinks resolve to
  `analysis/references.bib`, not `analysis/report/references.bib`.**
  Sibling 01 edited the latter, which no manuscript reads. I ported
  01's hunks (`ard2011`, `liuseifert2015`, `schechtman1993`,
  `tariot2018`, `wang2019`) into the live `analysis/references.bib`
  and mirrored my two new entries in both files. No symlink was
  changed. Siblings 03 and 04 should edit `analysis/references.bib`.
- Sibling hits (not edited): `03-allocation/report.Rmd` line ~943
  says 'The AR(1) analysis of Paper 2 implies a shift' of the
  allocation optimum toward fewer run-in visits. Paper 2 contains no
  allocation analysis, so Paper 2 does not support that sentence.
  The 03 agent should check it.
  No sibling uses the old Paper 2 title or 'generally conservative'.
- Under Convention B the ratio falls below one only for $J_0 \le 1$,
  $J_1 = 2$, $\rho \ge 0.6$ (minimum 0.86). For $J_0 \ge 2$ it is
  1.04 to 3.93.
- Residual structure (sibling 01 note): keeping the 0.0025 scan
  error independent across change scores changes the CS-A and AR(1)
  sample sizes by at most 1 per group (computed in the chunk and
  reported inline). Immaterial here.

## Shared code and sibling impact

No package code was changed. All new helpers live in the
manuscript chunks. Bib changes affect all four papers (inherited
fixes only; no key renamed).

## Checks

- tinytest after `load_all`: all ok, 88 results.
- `knitr::purl()` succeeds; the purled code was sourced and all 36
  inline `r` expressions evaluated (rerun after the last edit).
- Every `@key` (13) exists in the resolved bib. Both bib files have
  77 entries, the same key set, and no duplicates.
- Em dashes: 0 before, 0 after.
- YAML loads with `yaml::yaml.load()`.
- Body sentence scan: one new sentence over 25 words, split.

## Abstract voice pass

- Word count: 306 -> 270. 22 sentences, longest 18 words.
- Factual changes:

  1. 'Closed-form' replaced by 'semi-analytic' (Minor 6).
  2. 'Empirically rejected in most data' removed (Minor 14).
  3. Two matching conventions named (M1).
  4. 'AR(1) 4-36% smaller' now tied to Convention A and two
     treatment visits (M1, M4).
  5. 'At most about 6%' replaced by up to 8% at two and 28% at four
     treatment visits, 'low' by 'low to moderate' $\rho$ (M4).
  6. Added: under Convention B, CS understates the variance for
     every examined design with $J_0 \ge 2$; AR(1) needs 39% to 80%
     more participants in the MIRIAD example (M1).
  7. Added: with run-in, the residual structure matters at any
     slope variance (M2).
  8. Added: the moment variance needs a random-slope term (M3).
  9. Conclusion 'CS generally conservative' replaced by 'not
     reliably conservative' (M1).
  10. 'Taxonomy of five cases' dropped (M5).
  11. Paper 1 described as compound symmetry, that is, random
      intercept plus independent errors.
- No sentence over 25 words.
