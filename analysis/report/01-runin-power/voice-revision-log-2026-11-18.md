# Voice and humanizer revision log: report.Rmd
*2026-11-18*

Manuscript: `analysis/report/01-runin-power/report.Rmd`. No
supplement. Passes 2 (voice, `use_rgtvoice`) and 3 (humanizer, file
mode) were applied together through the Edit tool, in 36 Edit
operations producing 80 diff hunks (about 334 prose lines replaced).
Nothing was staged, committed, rendered, or pushed.

## Pass 2: voice revision

Kinds of change:

- Long sentences with subordinate clauses were split into two or
  three sentences, each with one idea, joined by a plain connective
  at the head of the second sentence ('As a result', 'However',
  'That is', 'Hence', 'The reason is that'). This was the bulk of the
  work, mainly in the Introduction, the change-score and covariance
  subsections, the carryover paragraph, the $J_0 = 1$ caveat, the
  Discussion, and the Reproducibility section.
- Latinate or inflated words were replaced by common ones:
  'demonstrated' to 'showed', 'approximately' to 'about',
  'provides' to 'gives', 'cessation' to 'treatment stops' (in prose
  only), 'conciseness' to 'brevity', 'embeds' to 'contains',
  'accrue' to 'come', 'specialization' to 'case'.
- Light voice signposts: 'We shall present three results', 'We note
  one practical caveat', 'We begin by checking', and one
  'Unfortunately,' opening the no-dropout limitation.
- Restructured definitions so that a math display is followed by
  'Here ...' or a separate sentence instead of a trailing clause.

## Pass 3: humanizer

Kinds of change:

- Dashes: the one en-dash range '30--45%' became '30 to 45%'. No em
  or en dashes remain.
- AI-typical and inflated words removed: 'key insight' to 'central
  point', 'key computational tool' to 'main computational tool',
  'key intermediate quantities' to 'main intermediate quantities',
  'valuable information' to 'useful information', 'established the
  theoretical foundation' to 'set out the theoretical basis',
  'encompassing' to 'covers', 'This encodes' to 'This is', 'This
  serves as the baseline' to a direct statement.
- Bold list labels in the observation-schedule list (**Run-in:**
  and so on) were un-bolded.
- Headings changed to sentence case only: 'Variance of the treatment
  effect estimator', 'Power and sample size formulas', 'Numerical
  examples'. No heading was renamed, added, removed, or reordered.

## Passages deliberately left alone

- The abstract and the whole YAML header (rule: do not change).
- All code chunks, display and inline math, citation keys, and
  cross-references, including the hard-coded section numbers in the
  Introduction ('Section 3.2', '3.3', '3.4') that the referee report
  flags as off by one. Fixing them is a later step.
- Claims the referee report flags as wrong were reworded only, not
  corrected: the cLDA equivalence claim (Major 2), the 'approximately
  1.0%' placebo rate and '25% reduction' (now 'about 1.0%', Major 5),
  the 'reproduces Frost's reported sample sizes' sentence, the
  'earlier drafts' sentence, the 'closed-form' framing (Major 1), and
  the 'below' references in the Reproducibility section.
- Bold paragraph labels in the Discussion ('When run-in observations
  are most beneficial.' and so on), 'Carryover assumption.' (it is
  cross-referenced by name from the Introduction), 'Random-number
  generator.', and the bold math labels ($Z'R^{-1}Z$, $X'R^{-1}X$,
  'Woodbury correction') in the general-$J_0$ derivation. These act
  as run-in paragraph heads; removing the bold would leave sentence
  fragments or break the cross-reference.
- Short derivation glue ('Computing directly:', 'For placebo:', 'The
  design matrices are:') and the garbled Case 2 display and duplicated
  design matrix, which are math content (Minor 2 in the report).
- Symbol-definition sentences that follow equations with 'where ...'
  (model, covariance, GLS, sample-size formula). They exceed 25 words
  only because of the enumerated definitions; the voice guide endorses
  this 'where ...' form.
- The enumerations of fixed effects ('The fixed effects are: ...')
  kept as one sentence because the list items are parallel
  definitions.
- 'not through the slope during the common close' was kept as a
  separate sentence. It is an informative contrast, not a staging
  device.

No sentence was deleted. No sentence that literally repeated the
previous one was found, so no merges were made.

## Verification

Script: compares `git show HEAD:analysis/report/01-runin-power/report.Rmd`
with the working file (trailing period, comma, colon, or semicolon
stripped from each token).

| Check | Result |
|---|---|
| YAML header (including abstract), 74 lines | identical |
| Code-chunk lines, 253 | identical |
| Numbers (multiset), 1398 | identical |
| `@` citation keys (multiset), 29 | identical |
| Inline R expressions, 1 | identical |
| `\ref`, `\eqref`, `\label`, 39 | identical |
| Display math environments, 66 | identical |
| Headings, case-folded, 29 | identical |
| Em or en dashes in revised file | 0 |
| Sentences over 25 words (rough check, math collapsed) | 6, all symbol-definition sentences or list artifacts described above |
