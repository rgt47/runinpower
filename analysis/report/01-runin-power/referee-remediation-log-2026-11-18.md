# Referee remediation log: 01-runin-power/report.Rmd
*2026-11-18 22:53 PST*

Work list: `referee-report-2026-11-18.md` (this directory). Built on
the 2026-11-18 voice and humanizer pass and on
`docs/pub_review_remediation_2026-08-16.md`; neither was reverted.
Nothing was staged, committed, rendered, or pushed. Scratch files are
in `/private/tmp/claude-501/rem-04-01/`.

Evidence labels: `[verified]` means code was run and the output
checked; `[applied, unverified]` means the edit was made but not
confirmed by execution or render.

## Fixed

### Section 4 (Major)

- **M1, closed-form overclaim.** `report.Rmd`: abstract, the
  Introduction 'three results' paragraph, the 'no general closed-form
  formula' paragraph, the Ard-Edland pointer, the Numerical
  implementation subsection, the Remark, and the Discussion opener now
  say 'closed form for $(2,1,0)$, exact matrix expression evaluated
  numerically for general $(J_0,J_1,J_2)$'. Frost et al. Eq. 18 is
  credited as the general run-in precedent, and the common close is
  named as the new element. `[applied, unverified: prose]`
- **M2, false cLDA equivalence.** Removed the equivalence claim and
  the 'therefore apply to both' sentence; replaced the
  `@laird1982; @wang2022` citation with `@liu2009; @lu2010`. Added
  Section 'Comparison with the full-data constrained analysis'
  (`sec-clda`) with a table of variance ratios over
  $\sigma_a^2/\sigma^2$, plus a Limitations sentence. New package
  function `var_gamma_clda()`. `[verified: reproduces the referee's
  M2 table to 3 decimals, converges to the change-score variance as
  sigma_a2 grows; tinytest]`
- **M3(a), shared slope.** New function `var_gamma_period_slopes()`
  (run-in, on-treatment, close slopes, correlations $\rho_0$,
  $\rho_2$). New Section 'Sensitivity to the model assumptions'
  (`sec-sensitivity`) with a five-column table. `[verified: equals
  var_gamma_matrix at rho = 1 for f > 0; reproduces the referee's
  M3 row 170/194/237/332]`
- **M3(b), decaying offset.** New function `bias_gamma_decay()` and a
  bias table. These numbers are mine, not the referee's. The bias is
  upward (12% at $\lambda = 0.1$, 40% at $\lambda = 0.5$ for
  $(2,2,2)$). `[verified: zero at lambda = 0 and f = 0; seeded Monte
  Carlo (20000 reps) agrees within 4 MC SE]`
- **M3(c), tempering.** Rewrote the 'remain correct algebraically'
  sentences in the Carryover paragraph; renamed the Discussion
  paragraph 'Common close: a conditional efficiency gain'; removed
  'at no cost to the treatment comparison'. Abstract states the
  sensitivity. `[applied, unverified: prose]`
- **M4, cost matching.** New Section 'Comparisons at equal trial
  length' (`sec-equal-length`): all designs with $J = 4$ and
  $J = 6$ (15 rows); notes that on-treatment exposure differs. The
  headline 62%/82% are now stated as holding $J_1$ fixed (abstract
  and body). `[verified: 339/145/77 at J = 4; 332/69 at J = 6]`
- **M5, MIRIAD effect size and Table III.** The placebo rate is now
  2.2261%/yr (Frost Table II, checked in `docs/frost.pdf`), so
  $\Delta = 0.25$ is labeled about 11%. Kept $\Delta = 0.25$ because
  siblings 02, 03, 04 use it. Added chunk `frost-table3` reproducing
  four Table III cells at Frost's $\Delta = 0.445$: 175, 122, 48
  exact; 12/12 cell gives 149 against 148. The prose attributes the
  difference to model structure: in Frost Eq. 17 the 0.0025 term
  attaches to each measured change, not each visit. With that
  structure a scratch script reproduces all 14 Table III cells
  exactly (`/private/tmp/claude-501/rem-04-01/frost17.R`). Deleted
  'earlier drafts'; replaced the 'degenerate' claim with computed
  values (329 conventional; 2 and 1 for run-in designs).
  `[verified]`
- **M6, 'common close' terminology.** Introduction now defines the
  term against the established AD-prevention usage and cites
  `@tariot2018`. Kept the term (see Deferred). `[verified: the
  Europe PMC full text (PMC6021543) defines common close as
  treatment and blinded assessments maintained until 260 weeks
  after the last participant is randomized]`

### Section 6 (References), `analysis/report/references.bib`

All verified against Crossref on 2026-11-18.

- `ard2011`: volume 21(2) corrected to 26(Suppl 3); `issue` field
  renamed to `number`. Used also by sibling 04.
- `wang2019`: DOI 10.1016/j.trci.2019.08.002 (a Souvenaid paper)
  corrected to 10.1016/j.trci.2019.07.007 (title and authors match);
  added number 1. Used also by siblings 02 and 04.
- `liuseifert2015`: added number 3 and DOI.
- `schechtman1993` (pre-existing, newly cited): DOI
  10.1002/sim.4780120203 (a Maxwell paper) corrected to
  10.1002/sim.4780120204.
- Added `tariot2018` (new entry). Cited existing `brittain1990`,
  `schechtman1993`, `liu2009`, `kenward1997` (all Crossref-checked).
- Frost Section 4.3.2 / Table III now cited at the $J_0 = 1$ caveat.

### Section 5 (Minor)

- 1: Hard-coded section numbers replaced by `\@ref()` to new IDs.
  `[applied, unverified: needs a render]`
- 2: Deleted the first duplicate design-matrix display and the
  garbled $Z'R^{-1}Z$ display. `[applied, unverified: render]`
- 3: Displayed $A$ (eq. `A_r2k1`). `[verified: det and (3,3)
  element match 9216 aD(a+2bt^2) and var_gamma_r2 numerically]`
- 4: Added the two-line Edland argument; $n$ changed to $m$.
  `[applied, unverified: prose; the formula itself was verified by
  the referee]`
- 6: Added a paragraph on $t$/Kenward-Roger. `[verified in a
  scratch script (tadj.R), not in the manuscript: t-quantile
  iteration with 2(m-1) df adds about one per arm]`
- 7: Qualified as a grid finding; cited Frost Section 4.3.2 and
  Table III. `[verified against docs/frost.pdf]`
- 8: Monte Carlo chunk now prints the 3.2% relative SE and the mean;
  prose states the benchmark's scope. `[verified]`
- 9: `filled.contour` replaced by a cell heat map with values.
  `[verified: chunk runs; appearance not inspected]`
- 10, 11: 'below' changed to 'above'; draft history removed.
  `[applied]`
- 12: Wang correspondence corrected. `[verified against
  docs/wang.pdf: Scenario 2 has period-specific random slopes
  u1i, u2i]`
- 13: 'slope variability' changed to 'each participant's slope'.
  `[applied]`
- 14 (partial): Limitations now names pre- and post-randomization
  attrition; no worked dropout scenario (Deferred).
- Frost Eq. 16 citation for the correlation point checked against
  `docs/frost.pdf`. `[verified]`

## Deferred

- M6 rename (for example 'post-treatment follow-up'): touches the
  title, package argument documentation, and siblings 02 to 04.
  Author's decision.
- ICH E9(R1) and Liang and Zeger (2000): no DOI to verify against
  Crossref, so not added. ICH E9(R1) is named in prose without a bib
  entry.
- `bullets.Rmd` in this directory was not updated. It may still
  carry the old closed-form, cLDA, and 25% claims.
- Minor 5 (notation clashes: $\alpha$, $\beta$, $\delta$, $a$, $b$):
  global renaming is risky without a render.
- Minor 14 worked dropout scenario; Section 7 suggestions (symbolic
  general cofactor, cost model, `nlme` simulation with estimated
  variance components).
- Render. New functions are called from the manuscript, so the
  installed package must be updated first (inferred: the render
  wrapper does not call `load_all`). Commands, from the inner repo:
  `R CMD INSTALL .` then
  `bash tools/render.sh analysis/report/01-runin-power/report.Rmd`.

## New issues found while fixing

- The `wang2019` and `schechtman1993` DOIs resolved to unrelated
  papers. Both fixed in the shared bib.
- At equal length, $(0,2,2)$ (77) beats $(2,2,0)$ (145), and
  $(0,3,3)$ needs 30. Under this model almost all equal-length gain
  comes from the common close, which is the least robust part.
- The decaying offset inflates $\hat\gamma$ (anticonservative);
  the referee only said 'biased'.
- The Model section's statement that $\sigma_u^2$ and
  $\sigma_\varepsilon^2$ 'enter only through their sum' is exact
  for this paper's per-visit model but only approximates Frost's
  Eq. 17, where $\sigma_\varepsilon^2$ attaches to each change.
  Siblings 02 to 04 use the same combined 0.3363. Not changed.

## Shared code and sibling impact

- New file `R/sensitivity.R` (`var_gamma_period_slopes()`,
  `var_gamma_clda()`, `bias_gamma_decay()`, and the unexported
  helper `.gls_var_direct()`). No existing function was changed. No sibling
  manuscript calls the new functions (grep). `exportPattern` exports
  them, so no NAMESPACE change.
- New test file `inst/tinytest/test_sensitivity.R` (20 assertions).
- Bib corrections affect siblings: `ard2011` (04), `wang2019` (02,
  04). The text of those citations is unchanged.

## Checks

- `tinytest::run_test_dir('inst/tinytest')` after `load_all`: all
  ok, 88 results (68 before, plus 20 new).
- `knitr::purl()` succeeds; the purled code was also sourced under
  `load_all` without error, and all 23 inline `r` expressions were
  evaluated.
- Every `@key` exists in `references.bib`.
- Em dashes: 0 before and after in `report.Rmd` and the bib; 0 in
  `R/sensitivity.R`, the new test file, and this log.
- YAML front matter loads with `yaml::yaml.load()`.
- `\begin`/`\end` counts balance (77/77); chunk labels unique. Three
  lines exceed 78 characters: author and `knit` (pre-existing) and
  the figure chunk header (pre-existing, lengthened by one caption
  sentence).
- Body prose: a sentence-length scan found one new sentence over 25
  words, which was split. Remaining hits are heading or display-math
  artifacts of the scan.

## Abstract voice pass

- Word count: 285 -> 284 (bold labels counted).
- Factual changes:

  1. 'We derive closed-form ... formulas for three nested cases'
     replaced by 'closed form for $(2,1,0)$; exact matrix expression
     evaluated numerically' (M1).
  2. Conclusions 'We report closed-form expressions' removed (M1).
  3. Claim that closed forms remove the need for simulation removed
     (M1).
  4. 62% and 82% now stated as holding two on-treatment visits fixed
     (M4).
  5. Added: augmented designs still win at equal length (M4).
  6. Added: $\rho = 0.9$ raises 145 to 194; a decaying offset biases
     the estimate upward (M3).
  7. Conclusions now say the common close gain rests on untestable
     assumptions (M3).
  8. Added that the expression reduces to Frost and Ard-Edland.
  9. 'common close' marked as this paper's usage (M6).
  10. Paper 2 to 4 list compressed to 'the three companion papers'.
- Sentences: 22, longest 20 words; none over 25. The 'where the
  signal-to-noise ratio' clause was split.
