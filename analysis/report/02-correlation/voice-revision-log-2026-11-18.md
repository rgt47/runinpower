# Voice revision log: 02-correlation/report.Rmd
*2026-11-18 15:48 PST*

Passes covered: Pass 2 (voice, per `use_rgtvoice.md`) and Pass 3
(humanizer, File mode). Manuscript only; no supplement. Nothing was
committed, staged, or rendered.

## Edit count

21 edited passages, made with the Edit tool. They span every prose
section from the Introduction to Reproducibility. Most passages contain
two to six sentence-level changes.

## Kinds of changes

- Sentence splitting (the main change). Sentences joined by ', and',
  ', so', ', whereas', 'which', 'because', or ';' were split into
  separate sentences. A plain connective now heads the second sentence
  ('As a result,', 'However,', 'That is,', 'then'). Examples: the
  Introduction opening, the Section 2.2 parameterization note, Section
  3.1 on Sherman-Morrison, the three Section 5 paragraphs, all three
  Discussion paragraphs, and the 'Scope' paragraph.
- Conditional run-ups turned into statements. Examples: 'When
  participants differ in ...' became 'Participants may differ in
  ...'. 'Second, when the design places ...' became 'Second, some
  designs place ...'.
- Humanizer staged openers removed, keeping the claim: 'We note at
  the outset that' (Section 5), 'It is worth emphasizing that'
  (Section 5), and 'We emphasize that' (Discussion). 'We note that'
  was kept elsewhere because it is a voice signpost.
- Wording simplified at equal strength: 'proceeds identically to'
  became 'proceeds in the same way as in'. 'Can be used in place of'
  became 'can replace'. 'Credits them to be' became 'treats them as
  being'. 'Additionally exploits' became 'also exploits'. 'And vice
  versa' became a separate sentence, 'We also ask the converse
  question.'
- Reproducibility: removed a nested parenthesis by moving 'the AR(1)
  machinery is in `covariance-ar1.R`' into its own sentence.
- The 'rather than an efficiency ordering' contrast in Section 5 was
  kept as two sentences. Both halves carry information.

## Passages deliberately left alone

- The YAML header, including the abstract and title. Constraint.
- All code chunks, chunk options, `fig.cap` and `kable` caption
  strings, and `cat()` text. Constraint.
- All display and inline math. A few inline spans break across a line
  in the source (for example `$a =` / `\sigma^2$`). They were kept
  byte-identical, so one source line is now short. This does not
  affect rendering.
- Bold labels: the taxonomy item labels, the equation labels
  ('**Compound symmetry (...):**', '**AR(1):**'), and the paragraph
  labels ('**Scope: balanced designs only.**', '**Random-number
  generator.**', '**Data and code availability.**'). They work as
  enumeration or paragraph headings, and removing them would change
  the visible structure.
- Section headings. They are already in sentence case.
- The taxonomy list, the 'For the run-in design with ...' lead-in,
  Section 3.1 opening, the Section 4.1 opening sentence, Data and code
  availability, Conflict of interest, and Funding. They were already
  short and plain.
- Claims the referee report flags as wrong or questionable were
  reworded only, at the same strength. These are the 'constant
  change-score correlation' sentence, the 'two boundary members'
  sentence, the `diggle.linear.power()` description, the 'tridiagonal
  inverse' remark, the 'exact variance ... no specification of
  $\sigma_b^2$' sentence, and the slope-to-noise paragraph. No hedges
  were added or removed. No sentence carrying information was
  deleted, and no sentences were merged.

## Verification

Script: `verify.R` in the private scratch directory of this session.
It compares the working file against `git show HEAD:` of the
manuscript. Results:

- YAML header: byte-identical (77 lines).
- Code-chunk lines: identical, in order (179 lines).
- Numbers, whole file: identical multiset (508).
- `@` citation keys: identical (10).
- Inline R expressions: identical (1).
- Inline code spans: identical (21).
- Display math blocks: identical (8).
- Inline math spans: byte-identical (95).
- Headings: identical (21).
- 'AR(1)' tokens: identical (44).
- Em or en dashes: 0. Curly quotes: 0.

A rough sentence-length scan found no prose sentence over 25 words
once headings and equations were excluded. That scan splits on
whitespace and counts math tokens as words. The longest remaining
sentences are about 20 to 24 words, and they contain inline math.
