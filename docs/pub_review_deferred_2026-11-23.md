# pub_review Deferred-Item Pass
*2026-11-23 12:45 PST*

Scope: the Deferred section (and the two "New issues" items) of
`docs/pub_review_remediation_2026-08-16.md`, which answers
`docs/pub_review_whitepaper_2026-08-16.md`. Each item was checked
against the git history since 2026-08-16 (commits `112fe3a`
through `79eeab2`) and against the current working tree, which
carries substantial uncommitted work from a 2026-11-18 referee
remediation (`analysis/report/*/referee-remediation-log-2026-11-18.md`)
and a 2026-11-19 render. Nothing was staged or committed.

## 1. Inventory

| # | Source log item | Class |
|---|---|---|
| 1 | Major 1 / (b)4: collapse the `.orig`/`rgt`/`bullets` scaffold in all four manuscripts; remove the environments from `claudecode.tex`; decide whether `bullets.Rmd` ships | RESOLVED-SINCE (scaffold); residual folded into Author decision A1 |
| 2 | Minor 3 / (b)6 remainder: replace "Paper N" compendium cross-references with citable preprint references | AUTHOR-DECISION |
| 3 | Minor 1 / (b)8: Paper 4 SUR stub subsection | RESOLVED-SINCE |
| 4 | Full-scale simulation reruns (recorded as not needed) | NO-LONGER-APPLIES |
| 5 | `CLAUDE.md` describes `testthat`, but the suite is `tinytest` | AUTHOR-DECISION |
| 6 | Render of all four reports through `tools/render.sh` | RESOLVED-SINCE |
| 7 | `inst/tinytest/` files named `test_*.R`, not `test-*.R` | AUTHOR-DECISION |

Evidence per item:

1. `grep` for `::: {.orig`, `{.rgt}`, `\begin{orig|rgt|bullets}` in
   all four `analysis/report/*/report.Rmd` returns zero matches.
   `git log -S'::: {.orig'` places the removal in `ac5792a`
   (2026-09-07, 98/36/68/46 lines deleted from papers 1 to 4).
   Residual: each report still has `in_header: claudecode.tex`,
   which defines the now-unused `orig`/`rgt`/`bullets`/`claudecode`
   environments (harmless at compile time), and the four
   `bullets.Rmd` companions still exist.
2. No preprint identifiers exist: `grep -i 'arxiv|medrxiv|preprint'`
   in both `references.bib` files returns nothing. Current
   "Paper [1-4]" counts: Paper 1 report 0, Paper 2 report 16,
   Paper 3 report 13, Paper 4 report 9.
3. The `## SUR` heading is gone from
   `analysis/report/04-gls-vs-ttest/report.Rmd`; the Discussion
   (around line 1668) now says the SUR variance was not derived and
   no efficiency claim is made. Done by the 2026-11-18 remediation
   (`04-gls-vs-ttest/referee-remediation-log-2026-11-18.md`, item
   M6), uncommitted.
4. The August log recorded this as "not needed"; it was never an
   open task. (Paper 4 has since gained a feasible-GLS simulation,
   `analysis/scripts/sim-feasible-gls.R`, with saved output; that is
   later work, not this item.)
5. `CLAUDE.md` lines 40, 66, and 70 still refer to `testthat`
   (`testthat::test_file('tests/testthat/test-basic.R')`, CI "runs
   testthat", lockfile "testthat 3.3.1"). There is no
   `tests/testthat/`; `tests/tinytest.R` and `inst/tinytest/` exist,
   and `.github/workflows/r-package.yml` (lines 124-133) runs
   `tinytest::run_test_dir('inst/tinytest')`. This pass is
   forbidden to edit `CLAUDE.md`.
6. `analysis/report/share/MANIFEST.md` has rows for all four
   reports at 2026-11-19 12:53 PST (`79eeab2-wip`); each
   `report.pdf` is newer than its `report.Rmd` (latest Rmd edit
   2026-11-19 00:01). `04-gls-vs-ttest/report.tex` line 248 carries
   the corrected title "GLS, ANCOVA, and Averaged Change-Score
   Estimators ...".
7. Current files: `test_allocation.R`, `test_allocation_sensitivity.R`,
   `test_ancova.R`, `test_ar1.R`, `test_averaged.R`, `test_basic.R`,
   `test_cross_paper_consistency.R`, `test_gls-consistency.R`,
   `test_replicated.R`, `test_sensitivity.R`,
   `test_summary_estimators.R`. Both patterns satisfy tinytest's
   default `^test.*\\.[rR]$`, so this is convention only.

## 2. Done now

No source, manuscript, or test file was changed in this pass; every
deferred item was either already resolved or requires the author.

Verification run (not a fix, a state check):

```
Rscript -e 'pkgload::load_all(".", quiet = TRUE);
  tinytest::run_test_dir("inst/tinytest")'
# All ok, 157 results (0.3s)
```

[verified] The suite passes on the current working tree, including
the three untracked test files added on 2026-11-18. No render was
run, since the 2026-11-19 render postdates the last `.Rmd` edit.

## 3. Long runs

None.

## 4. Author decisions

**A1. Scaffold residue and `bullets.Rmd` (from item 1).** Options:
(a) remove `in_header: claudecode.tex` from the four YAML headers
and drop or archive the four `bullets.Rmd`/`.tex`/`.pdf` sets;
(b) keep `bullets.Rmd` as a plain-language supplement, but
regenerate it from the current text; (c) leave as is. Evidence: all
four `bullets.Rmd` were last modified 2026-08-16, before the
2026-09-06/07 rewrites and the 2026-11-18 remediation, so their
summaries describe superseded text (the 01 Nov log, line 133, says
the same for Paper 1). `claudecode.tex` is a portfolio-shared file
and only adds `xcolor` plus unused environments. Recommendation:
(a), removing the include and verifying one render, unless a
supplement is wanted for submission; stale bullets should not ship.

**A2. "Paper N" cross-references (item 2).** Options: (a) post
preprints (arXiv stat.ME or medRxiv) and replace the 38 "Paper N"
references with `@key` citations; (b) submit as a linked series and
cite as "companion paper, submitted"; (c) cite the repository URL
already in each Data Availability statement as a working-paper
series. Recommendation: (a) for Paper 1 at minimum, since papers 2
to 4 lean on its results (for example Paper 4's cLDA statement,
report.Rmd line 1673); a referee cannot verify an uncited
"Paper 1" result.

**A3. `CLAUDE.md` testing description (item 5).** Replace lines
40, 66, and 70 with the tinytest command shown in section 2
and note that CI runs tinytest. Recommendation: make the edit; it
is three lines and the current text misdirects contributors.

**A4. Test-file naming (item 7).** Options: rename the eleven files
to `test-*.R` with `git mv` (history-preserving), or keep the
underscore convention, which tinytest accepts. Recommendation: low
priority; if renamed, do it in one commit with `git mv` so blame is
kept, and also normalize the mixed `test_gls-consistency.R`.

## 5. New issues found

- **Manuscripts depend on untracked files.** Papers 1, 3, and 4
  call functions defined only in untracked `R/sensitivity.R`,
  `R/summary-estimators.R`, and `R/allocation-sensitivity.R`
  (10, 11, and 22 call sites respectively), and Paper 4 reads the
  untracked `analysis/data/derived_data/sim_feasible_gls.rds`
  (report.Rmd line 1372), produced by the untracked
  `analysis/scripts/sim-feasible-gls.R`. A clean clone, or the
  CI render workflow, will fail until these are committed. The
  2026-11-18 Paper 4 log mentions the commit requirement; it is
  repeated here because it now spans three papers.
- **Render provenance points at a commit without the sources.** The
  2026-11-19 PDFs are stamped `79eeab2-wip`; commit `79eeab2` does
  not contain the November text or the new R files. After
  committing, re-render so the stamp names a commit that
  reproduces the PDFs:
  `bash tools/render.sh analysis/report/0N-*/report.Rmd`.
- **Stale `bullets.Rmd` companions** (see A1): not flagged as stale
  in the August log, which predates the rewrites.
