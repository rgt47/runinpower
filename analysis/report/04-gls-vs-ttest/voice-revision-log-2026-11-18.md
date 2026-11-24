# Voice and humanizer revision log: 04-gls-vs-ttest/report.Rmd
*2026-11-18 16:06 PST*

Scope: Pass 2 (rgtvoice) and Pass 3 (humanizer, File mode) on the
prose of `report.Rmd`. No supplement. The referee report for Pass 1 is
`referee-report-2026-11-18.md` in this directory. Nothing was
committed, staged, or rendered.

## Size of the revision

There were 32 Edit operations covering about 30 prose paragraphs. The
git diff has 47 hunks (301 insertions, 292 deletions, mostly from
rewrapping). One Edit operation counts as one edit here. Every prose
section from the Introduction through Reproducibility was touched.

## Kinds of changes (Pass 2, voice)

- Sentence splitting. Before the pass, the lint found 43 prose
  sentences over 25 words, with the longest at 49. After the pass the
  count is zero, apart from one false positive (see below). Subordinate
  and relative clauses ('which ...', 'where ...', 'so ...', and ', and
  we ...') became separate sentences. Each one opens with a plain
  connective such as 'therefore', 'however', 'That is,', or 'then'.
- Long 'When X, Y' and 'As X grows, Y' openers became a 'Suppose X'
  or 'Consider X' sentence followed by the consequence.
- 'sidesteps' became 'avoids'. 'exploits' became 'uses' (twice).
  'key advantage' became 'main advantage' (twice).
- Two open questions in the Discussion now take the voice's
  pose-then-answer form ('Does feasible GLS keep its advantage ...?',
  'Does that instability erode ...?'). Each was already stated as an
  open question in the source, so the strength of the claim did not
  change.
- Sentences enumerating (i) and (ii) in the `longpower` paragraph were
  split, one item per sentence.

## Kinds of changes (Pass 3, humanizer)

- Staged run-ups removed: 'One feature of the table warrants comment.'
  (Section 5.2) and 'The scale of the comparison is worth noting:'
  (Section 4.1). In each case the content that followed was kept in
  full.
- Not-X-but-Y constructions restated as two plain statements, with
  both halves kept:
  - 'What is new here is not the ordering itself but ...' became 'The
    ordering itself is therefore not new. What is new here is ...'.
  - 'reflects only an anticonservative ... error, not additional
    information' became two sentences.
  - 'erodes but does not overturn' became two sentences.
  - 'a graded recommendation rather than a single winner' became 'a
    graded recommendation. No single estimator is preferred in every
    setting.'
- Closing line. 'That is precisely the setting in which ... become
  decisive' became 'The robustness distinctions drawn here become
  decisive in that setting.' Only the intensifier 'precisely' was
  dropped.
- Decorative bold removed. The lead-ins in Section 2.5
  ('**Averaged change-score**', '**ANCOVA**') became 'Label:' list
  items. The run-in labels in Reproducibility ('Random-number
  generator.', 'Data and code availability.') are now plain text.
- No em dashes, en dashes, double hyphens, or curly quotes are present
  in the prose, before or after. Headings were already sentence case
  and were not changed.

## Passages deliberately left alone

- The YAML header, including the abstract. This is required by the
  instructions, and the abstract repeats claims the referee report
  disputes.
- All code chunks, including the `fig.cap` strings in the chunk
  headers. As a result, the figure captions still say that GLS 'remains
  below' and 'remains at least fourfold more efficient', unchanged.
- The Proposition statement, and the '**Proposition.**' and
  '*Proof.*' labels. These are theorem conventions, not decoration.
- The bullet list in Section 5.1 (simulation design). It is a genuine
  enumeration. The lint reports it as one 35-word 'sentence' because
  the bullets have no periods. That is a false positive.
- Conflict of interest, Funding, the references block, inline code,
  and paths.
- Number words ('two families', 'four to eleven times', 'Two
  estimators') were not converted to digits or the reverse.
- Passages that the referee report flags as incorrect were reworded
  only. Their claims were not weakened, strengthened, or corrected.
  These passages are:
  - Section 2.5 on '$V_i \propto I$' and the
    '$J_0 \to \infty$ ... sufficient statistic' bullet.
  - Section 2.5 and the Discussion on GLS staying below the simpler
    estimators under misspecification.
  - The Discussion on phase-mean sufficiency, 'converge toward one',
    'neither robustness property is enough', and the regime claim.
    'exactly the regime' became 'This is the regime'; only the
    intensifier was dropped.
  - Both cLDA placements (Introduction and Discussion).
  - The SUR 'compromise' sentence.
  - The Frison-Pocock ordering in the Introduction.
- No hedges were added to flat claims. No existing hedge or qualifier
  was removed.
- No sentence was deleted. No merge of duplicate sentences was needed.

## Verification

Baseline: `git show HEAD:analysis/report/04-gls-vs-ttest/report.Rmd`,
saved to scratch before the first edit. The script
(`verify.py`, in the agent's scratch directory) compares the baseline
with the revised file after whitespace normalization:

| Check | Result |
|---|---|
| YAML header (lines 1 to 97, includes abstract) byte-identical | PASS |
| Code-chunk lines, including fence headers and `fig.cap`, identical in sequence | PASS |
| Multiset of numbers (excluding inline R) | PASS |
| Multiset of `@` citation keys (trailing punctuation stripped) | PASS |
| Multiset of inline R expressions | PASS |
| Multiset of inline `$...$` math spans | PASS |
| Multiset of display-math blocks | PASS |
| Heading lines identical | PASS |
| Prose sentences over 25 words (inline math or code counted as one word) | 0, plus the one bullet-list false positive |
| Em or en dashes, ` -- `, curly quotes in prose | none |
| British spellings | none. 'analyses' is flagged by the regex but is correct US English (plural noun). |

One intermediate run failed. A new sentence restated '5%' and added
one occurrence to the number multiset. It was reworded to 'that
threshold', and the final run passes every multiset check.

Not done: no rendering, so the PDF and LaTeX output of the revised
prose were not checked; no commit.
