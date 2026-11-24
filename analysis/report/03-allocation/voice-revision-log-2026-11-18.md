# Voice and humanizer revision log: 03-allocation/report.Rmd
*2026-11-18 16:20 PST*

Passes 2 (voice, `use_rgtvoice`) and 3 (humanizer, file mode) were
applied to `report.Rmd`. There is no supplement. The companion referee
report is `referee-report-2026-11-18.md`. Nothing was committed, staged,
or rendered.

## Scope

Edited: prose in Sections 1 to 9, the Discussion, the Data availability
statement and the Reproducibility section. In total there were 24 Edit
operations, each covering one paragraph or a small group of
paragraphs.

Not touched: the YAML header, including the abstract and title; all code
chunks, chunk options and captions (every caption lives inside a chunk);
display equations; inline math; inline R; citation keys; `\@ref`
cross-references; the numbers; section headings and their order. The
headings were already in sentence case.

## Kinds of changes (Pass 2, voice)

- Long sentences were split at subordinate clauses and semicolons. A
  plain connective now opens the second sentence ('That is', 'However',
  'The reason is that', 'therefore', 'then'). The heaviest splitting was
  in the Introduction's literature paragraph, Section 4, Section 8 and
  all three Discussion paragraphs.
- Clauses opening with 'If ... , then' or 'When ... ,' were recast as a
  'Suppose ...' sentence followed by the consequence (Sections 2.2 and
  7).
- Two questions were rewritten as direct rhetorical questions in the RGT
  style: 'How, then, should observations be distributed ...?' (Section 1)
  and 'Is it better spent on run-in observations or on endpoint
  replicates?' (Section 7.3). The content is unchanged.
- Common words replaced some longer ones: 'main' for 'dominant', 'differs
  from' for 'is distinct from', 'uses up' for 'consuming', 'set order' for
  'prescribed ordering', and 'with' for 'via'.
- Three paragraphs were split into two at their natural topic break: the
  optimal-design literature paragraph in the Introduction, the Section 4
  paragraph, and the Data availability paragraph, which was reordered so
  the repository link comes first. No sentence was dropped.

## Kinds of changes (Pass 3, humanizer)

- Decorative bold was removed. The bold recommendation in Section 3.2 is
  now plain text with the same content. The labels '**Scope.**' (Section
  6), '**Random-number generator.**' and '**Data and code
  availability.**' (Reproducibility) were also dropped (pattern 19). The
  sentences they introduced are kept in full.
- Not-X-but-Y constructions where the negative half added only weight
  (pattern 1):
  - 'should plan at least two, not one' became 'should plan at least two
    of them'.
  - 'not whether the common close helps in isolation, but whether ...'
    became a direct question. The preceding sentence already states that
    it helps in isolation.
  - 'not just measurement-error reduction' became 'as well as
    measurement-error reduction', which keeps both halves.
  - In Section 6, 'rather than fixed and equally spaced' became a
    separate sentence, 'Here those times are fixed and equally spaced.'
  - 'rather than develop it here' was removed from 'We leave it as future
    work'. It repeats that clause.
- 'regime-specific:' plus a colon run-up became 'depends on the regime.'
  (pattern 4).
- 'provides' became 'gives', and 'is consistent with' became 'agrees
  with' (pattern 18, light touch).
- 'The comparison of Section 7 clarifies the choice ...' became 'bears on
  how to spend an additional measurement'. This removes a mild inflation.
- No em dashes, en dashes or curly quotes were present before or after.
  Spelling was already US.

## Passages deliberately left alone

- The abstract, which the instructions protect. It contains the claims
  the referee report flags (Major comments 1 and 3). They remain as
  written.
- Section 3.3. The formula and the claim 'which is constant in $J_0$'
  are kept verbatim, although the referee report (Major comment 2) shows
  both are wrong. An earlier draft of this pass added 'therefore' before
  'arise from the information matrix structure'. It was removed because
  it strengthened a flagged inference.
- Section 5: 'without contributing to the treatment comparison directly'
  (Major comment 4) is kept word for word.
- Section 6: the raw-outcome derivation and its 'maximally separated'
  conclusion (Major comment 5) are reworded only.
- Discussion: 'Below $\sigma_b / \sigma = 1$, replication won at every
  budget we examined' (Major comment 6) is kept in its original
  past-tense, scope-limited wording. The phrases 'in the settings
  examined here', 'we examined' and 'in our view' are all kept.
- The intro sentence 'Most of the attainable variance reduction is
  recovered by the first two run-in observations' (Major comment 9) was
  split but not reworded.
- The not-X-but-Y contrasts that carry information on both sides were
  kept. Two examples: 'This finding does not contradict the efficiency
  gains of Paper 1' and 'They do not come from a declining correlation'.
  Both correct a reading the reader could plausibly hold.
- 'We note that' appears three times. It was already in the source, and
  no new signposts were added.
- No literal repetitions were found, so no sentences were merged for
  that reason.

## Verification

Script: `check.py` in the private scratch directory. It reads
`git show HEAD:analysis/report/03-allocation/report.Rmd` and compares it
with the working file. Numbers, keys and expressions are compared as
multisets. A token that only gained or lost an adjacent period, comma,
colon or semicolon counts as unchanged.

Result: OVERALL PASS.

- YAML header (including the abstract): unchanged.
- Code-chunk lines: unchanged.
- Numbers: unchanged.
- `@` citation keys: unchanged.
- Inline R expressions: unchanged.
- `\@ref` cross-references: unchanged.
- Inline math (prose only): unchanged.
- Display equations: unchanged.
- Em dashes, en dashes and curly quotes: none present.

Sentence length check: each inline math span counts as one word, and
headings are excluded. Every prose sentence has 25 words or fewer. The
script flagged one sentence at 30 words. That is an artifact of the
splitter: it joined the equation lead-in ('a weighted average:') with
the 'where ...' clause that follows the display. The 'where' sentence
alone has 20 words. The abstract was not length-checked, because it is
outside scope.

Limitations of the check: it compares token multisets, not positions.
It does not detect a reordered claim, and it cannot judge meaning. The
meaning-preservation review was done by reading each edit against the
original. The manuscript was not rendered, so the LaTeX build of the
edited prose is unverified.
