# Referee remediation log: 03-allocation/report.Rmd
*2026-11-18 23:32 PST*

Work list: `referee-report-2026-11-18.md` (this directory). Built on
the 2026-11-18 voice and humanizer pass, on
`docs/pub_review_remediation_2026-08-16.md`, and on the sibling logs
in `../01-runin-power/` and `../02-correlation/`. None was reverted.
Nothing was staged, committed, rendered, or pushed. Scratch scripts
are in `/private/tmp/claude-501/rem-04-03/`.

Evidence labels: `[verified]` means code was run and the output
checked; `[applied, unverified]` means the edit was made but not
confirmed by execution or render.

## Fixed

### Section 4 (Major)

- **M1, zero run-in driven by free $\delta$.** New package function
  `var_gamma_shared_slope()` ($\delta = \beta$). New subsection
  `sec-shared-slope` with Table `shared-slope`. Under
  $\delta = \beta$ a design and its mirror (run-in and close counts
  swapped) tie, so each optimum with a close phase has a run-in
  twin, for example $(0,3,3) = (3,3,0)$. Single visits are not
  interchangeable: no design with visits in both phases reaches the
  minimum (enforced by `stopifnot`). The chunk checks that $(J_0,J_1,J_2)$ and
  $(J_2,J_1,J_0)$ tie for 99 designs at three ratios (largest
  relative gap 2e-15) and that the free-$\delta$ optimum is one
  member of every tied set. New subsection 'Model assumptions that
  drive the results' (`sec-assumptions`) in Section 2 states the assumption and cites
  `@wang2019`, whose scenarios 1 and 2 are the two choices (checked
  in `docs/wang.pdf`). The plausibility paragraph, Section 4 prose,
  Discussion and abstract are now conditional on free $\delta$.
  `optimal_allocation()` gained `var_fun`, `...` and a `ties`
  component (defaults unchanged). `[verified: reproduces 1.22905,
  0.50560, 0.24926]`
- **M2, correlation formula.** Replaced with
  $\Var(C_j) = 2\sigma^2 + \sigma_b^2 t_j^2$ and
  $\Cov = \sigma^2 + \sigma_b^2 t_j t_l$. Inline values 0.000,
  -0.236, -0.348 come from `cov2cor()` on the package matrices. The
  'constant in $J_0$' claim and the AR(1) 'faster diminishing
  returns' claim were removed. `[verified]`
- **M3, crossover is not the entry point.** Table
  `common-close-crossover` now has a single-swap column (0.806 to
  0.295) and an entry column (0.806 to 0.258). They split from
  $J = 6$. The $J = 7$ counterexample is given inline. A chunk
  `stopifnot` checks one sign change of the entry gap on a scan.
  Abstract and Discussion now quote the entry threshold (0.81 to
  0.26). `[verified]`
- **M4, close phase carries the contrast.** Sentence corrected.
  Full retention stated in Section 2. New subsection
  `sec-retention`, new function `var_gamma_close_decay()` (decay
  modeled), Table `retention` with optima at
  $\lambda = 0, 0.2, 0.5, 1$ and the bias of the full-retention
  analysis at $\lambda = 0.2$ (`bias_gamma_decay()`, from sibling 01:
  23% to 53% at the optimal designs, $\sigma_b/\sigma = 1$). Cites
  `@liuseifert2015`. Notes that complete washout gives a large but
  assumption-bound gain (3.00 to 0.37). `[verified]`
- **M5, one-point optimization.** Section 6 deleted. Free
  within-phase times are now named as out of scope in Section 2.1
  (with `@winkens2005`, closing Minor 6). Discussion no longer draws
  a recommendation from it. `[applied]`
- **M6, 'below 1 replication always won'.** New Table
  `extras-crossover` (ratios 0.5 to 2, up to 8 extras): run-in wins
  from 6, 4, 3, 2 extras at 0.5, 0.6, 0.75, 0.9. Discussion now
  quotes these. `[verified: matches the referee's 0.75 and 0.9]`
- **M7, dropout and numerical example.** (a) Dropout now enumerates
  all allocations for $J = 4, 5, 6$ at 0 to 30% dropout, using the
  no-dropout optimum, not $(2,2,1)$. (b) This delivers the promised
  $J = 4, 5, 6$ comparison; the old Section 9 was merged into
  Section 4 (`sec-ad-example`, closing Minor 11). (c) The spurious
  `fig.cap` was removed from `ad-optimal`. Rounding rule changed:
  stratum $N_s$ are no longer ceiled, only the overall $N$, so
  rankings are not decided by ceilings. This gives 159/203 for
  $(2,2,1)$ where the referee (old rule) had 160/204. The
  $(0,1,0)$ stratum uses the closed form $2(2\sigma^2 +
  \sigma_b^2t^2)/t^2$ (checked: 3.2942). `[verified]`
- **M8, replicable share.** `var_gamma_replicated()` gained
  `sigma2_rep` (default `sigma2`, so old values are unchanged). Text
  splits $\sigma^2 = \sigma_v^2 + \sigma_m^2$. Table
  `replication-table` labeled as an upper bound. New Table
  `replicable-share`: gain is roughly proportional to the share; at
  the MIRIAD share five replicates give 0.04%. `[verified]`
- **M9, intro diminishing-returns claim.** Rewritten to what Table
  `marginal-value` shows (second run-in visit worth more than the
  first). Also noted that Paper 1 now compares equal-length designs
  but does not optimize. `[applied]`

### Section 6 (References)

- Added `ma2023` (Crossref-verified: Ma S, Wang T, BMC Med Res
  Methodol 23:72, 10.1186/s12874-023-01893-w) to both bib files.
  Cited for what its abstract states. `[verified]`
- Two-period model: this is the existing `wang2019`. Now cited.
- Delayed-start: existing `liuseifert2015` cited at the retention
  assumption.
- `morgan2023` (existing) cited for the linearity assumption
  (title-level support only).
- Frison and Pocock: the Crossref abstract says ANCOVA is superior
  to post-means and mean-change analyses. The misattributed
  'ANCOVA can reduce power' sentence was replaced with an accurate,
  abstract-level statement. `[verified against abstract]`

### Section 5 (Minor)

- 1: per-pair variance defined. 2: 'about 5 percent'. 3: all
  Section 7 prose numbers now inline R (2.625 renders as 2.62). 4:
  Section 2.2 merged into 2.1. 5: see Frison above. 6: done via M5.
  7: AR(1) remark rewritten (see New issues). 8: already done by the
  voice pass. 9: dead code removed from `var_gamma_replicated()`.
  10: `issue` changed to `number` in `goulet2019`, `nash2021` and
  `liuliang1997`, both bib files. 11: done via M7. 12: scaling
  $V = (\sigma^2/t^2)\,g(\sigma_b t/\sigma)$ stated, with a tinytest
  at a non-unit prefactor. `[verified where code; else applied]`

## Deferred

- Section 7: analytical sign condition for
  $V(0,k,f+1) - V(0,k+1,f)$; unequal spacing in the change-score
  model.
- The Washington University two-period paper is `wang2019`; I read
  only its pages 1 to 4. Whether its results favor a shared slope
  was not checked, so the text cites it only for the two scenarios.
- `bullets.Rmd` here not updated; it carries the old headline,
  Section 6 and the 0.81/0.30 crossover.
- Render. From the inner repo: `R CMD INSTALL .` then
  `bash tools/render.sh analysis/report/03-allocation/report.Rmd`.
  New cross-references not checked in output.
- One pre-existing chunk header (`rep_vs_runin` `fig.cap`) exceeds
  78 characters and was lengthened by four words. The `both-ends`
  table caption now also says 'upper bound'.

## New issues found while fixing

- Under dropout the best design shifts in 4 of 9 cells, and not
  always away from the close phase: at $J = 5$ it moves to
  $(0,2,3)$; at $J = 6$ with 30% dropout it becomes $(3,3,0)$
  (123 versus 150 per group). The run-in result relies on the
  assumption that run-in visits are never lost. Stated in Section 7
  (dropout), Discussion and abstract (scoped to the imaging
  example).
- Discussion line ~943 (sibling 02 note): Paper 2 has no allocation
  analysis. I ran the enumeration with `var_gamma_ar1()` at
  $\rho = 0.2, 0.5, 0.8$ (this paper's computation, at fixed
  $\sigma^2$, that is Paper 2's Convention A). Zero run-in in all
  54 cells; the optimum differs from compound symmetry in 6 cells,
  all at the low setting. Paper 2 is now cited only for what its
  revised abstract says.
- Frost Eq. 17 residual (sibling 01 note): at the MIRIAD values it
  changes the $J = 5$ ranking's $N$ by at most 1 per group (reported
  inline). Immaterial.
- Section 4 previously said the $J = 8$ even split holds 'from 0.6
  upward'; no 0.6 setting is in the table. Changed to 1.0.

## Shared code and sibling impact

- New `R/allocation-sensitivity.R`: `var_gamma_shared_slope()`,
  `var_gamma_close_decay()` (use the unexported `.gls_var_direct()`
  from sibling 01's `R/sensitivity.R`).
- `optimal_allocation()`: new optional arguments and a `ties`
  component; old components unchanged. No sibling calls it (grep).
- `var_gamma_replicated()`: new `sigma2_rep`, dead code removed;
  output unchanged at defaults (checked against the old function).
  Used only by this paper and `analysis/scripts/verify-functions.R`.
- `build_design()` was not changed.
- New `inst/tinytest/test_allocation_sensitivity.R` (35 results).
- Bib: `ma2023` added; three `issue` fields renamed. Affects all
  four papers only through rendering of those entries.

## Checks

- tinytest after `load_all`: all ok, 123 results.
- `R CMD INSTALL .` run after the package edits.
- `knitr::purl()` succeeds; the purled code was sourced and all 53
  inline `r` expressions evaluated without error.
- Every `@key` exists in `analysis/references.bib`. Both bib files
  have 78 entries, the same key set, no duplicates.
- Em dashes: 0 before, 0 after.
- YAML loads with `yaml::yaml.load()`.
- Body sentence scan: four new sentences over 25 words, all split.
- Sibling sweep (grep of 01, 02, 04 for the withdrawn Paper 3
  claims: unconditional zero run-in, 0.81 to 0.30, the unequal-
  spacing section, 31%): no hits. One stale sibling statement: Paper
  1 (line ~1797) says the package has ten source files; it now has
  eleven (`allocation-sensitivity.R`). Not edited.

## Abstract voice pass

- Word count (all tokens, bold labels included): 338 -> 332. 24
  sentences, longest 25 words; none over 25.
- Factual changes:

  1. 'Existing guidance is heuristic, and the optimum has not been
     characterized' removed (unverified novelty claim).
  2. Model assumptions stated: free run-in slope, full retention
     (M1, M4).
  3. Zero run-in now conditional on free $\delta$ and no dropout
     (M1, M7).
  4. Added: under $\delta = \beta$ a design and its mirror image
     have equal variance; Conclusions say a run-in phase can then
     replace a close phase (M1).
  5. Added: in the imaging example, 30% dropout with no run-in
     losses gives a run-in optimum at $J = 6$ (M7).
  6. 'Introduces $\delta$ without contributing to the treatment
     contrast' removed (M4).
  7. Crossover 0.81 to 0.30 replaced by the entry threshold 0.81 to
     0.26 (M3).
  8. Added: ignored decay biases the estimate upward by 23% to 53%
     in the cases examined (M4).
  9. 'At most 5%' changed to 'about 5%' (Minor 2); replication
     figures labeled as upper bounds; MIRIAD gain negligible (M8).
  10. 'Roughly half the budget goes to the common close' removed.
  11. Conclusions rewritten as conditional statements; 'simple
      decision procedure' removed.
- The long Methods parenthetical on replication was cut.
