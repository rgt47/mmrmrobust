# Voice and humanizer revision log: report.Rmd
*2026-11-19 13:11 PST*

Manuscript: `analysis/report/report.Rmd` (compared against `HEAD`).
Passes: Pass 2 (`use_rgtvoice`) and Pass 3 (humanizer, File mode).
Nothing was staged, committed, rendered, or pushed. The unrelated
deleted 'conflicted copy' Rmd in the working tree was left alone.

## Scope of edits

About 30 prose paragraphs were revised, through 32 primary Edit
operations plus 7 follow-up corrections after self-review (listed
below),
covering every prose section outside the abstract: Data and code
availability, Introduction (all subsections), Methods (ADEMP,
data-generating model, parameter values, analysis models, simulation
procedure), Results prose (headline findings, treatment effect shape,
Table 2 lead-in, bias, power comparison, estimator definition check,
type I error), Discussion, Limitations, Future research, and the
Reproducibility statement.

## Kinds of changes (Pass 2, voice)

- Long sentences with subordinate clauses were split into two or
  three sentences, with a connective at the head of the second
  ('However,', 'As a result,', 'That is,', 'In that case'). The
  sentence-length check (script, prose with math and inline R
  masked) flags two spans over 25 words. One is a parsing artifact
  (two ADEMP list items read as one sentence). The other counts the
  four-word run-in heading of the constrained-model paragraph; the
  sentence itself is 24 words.
- Common words replaced Latinate ones where no term of art was
  involved: 'demonstrated' to 'showed', 'approximately 900' to
  'about 900', 'integrates' to 'combines', 'illustrates' to
  'shows', 'emphasizes' to 'states', 'aligns with' to 'agrees
  with', 'intermediate option' to 'middle option'.
- Passive constructions that hid the actor in citations were turned
  into narrated prior work ('@mallinckrodt2008recommendations
  recommend this model', '@ard2011 discuss power calculations').
- 'Unfortunately,' added once in the Introduction where the paper
  states the gap in the literature. 'In symbols,' added as the bridge
  to the outcome equation.
- 'perfectly linear' changed to 'exactly linear' in two places. This
  is wording only; the claim is unchanged.

## Kinds of changes (Pass 3, humanizer)

- §1 (not X but Y): the 'this estimator choice, and not nonlinearity
  per se, is a plausible driver' construction was kept in substance
  because both halves carry the paper's claim. It was restated as a
  positive claim plus a separate sentence, with the hedge
  ('plausible') preserved.
- §12 (AI-typical words): 'underscores' removed from the
  Introduction ('We note that this underscores that' became 'We take
  this as a reminder that').
- §19 (bold labels): bold removed from list labels in 'The linearity
  question', 'Why linearity may not hold', 'Present study', 'Future
  research', and the open item in the Reproducibility statement. The
  labels themselves were kept as plain text, so list structure and
  numbering are unchanged.
- §8 (dashes): '20--30\%' in Limitations (a LaTeX en dash) became
  '20 to 30\%'. Both numbers are preserved.
- §25 (writing about the document): left as is where the text gives
  a cross-reference the reader needs (see 'left alone' below).

## Follow-up corrections after self-review

- TRAILBLAZER-ALZ 2 sentence: an intermediate split had turned
  'slowing ... in participants with low/medium tau burden' into a
  claim about trial enrollment. The qualifier was folded back into
  the result sentence, matching the original meaning.
- Methods, unconstrained model: an intermediate split had made 'not
  nonlinearity per se' a flat assertion. Restored to 'this estimator
  choice, rather than nonlinearity per se, is a plausible driver'.
- Power comparison: same 'rather than linearity itself' form used.
- Estimator definition check: 'Its empirical SE' became 'The
  constrained model's empirical SE' to fix an antecedent broken by
  splitting.
- Power comparison: 'we discuss it there' became 'We discuss it in
  that subsection' for the same reason.
- EMA sentence: 'accepts' reverted to the original 'acknowledges',
  which is less strong.
- One '$\kappa = 1$' that had become 'that value' was restored
  (caught by the number check).

## Residual limitations of the voice pass

- Some subordinate clauses remain (relative clauses such as 'that is
  not anchored to', and 'when'/'since' clauses). The rule was applied
  to long sentences first; short sentences with one embedded clause
  were left where splitting would produce choppy prose.
- Long conditional sentences inside inline R strings could not be
  revised.

## Passages deliberately left alone

- The abstract (hard constraint). It is byte-identical to `HEAD`.
- All code chunks, chunk options, figure captions (they are chunk
  options), table content, YAML header, display and inline math.
- Inline R expressions, including the long conditional sentences in
  the Discussion. One of them contains ' -- ' as a dash
  ('main effect -- not linearity per se -- drove'). It is inside an
  inline R string and could not be changed under the constraints. It
  is listed here for the later remediation step.
- Methods run-in headings (**Random-slopes model (unconstrained).**
  etc.) and the ADEMP labels keep their bold. They act as paragraph
  headings and the ADEMP labels follow the cited framework.
- Section headings were already in sentence case; none was changed.
- Substantive claims the referee report flags as wrong were reworded
  only, never strengthened or corrected. These include: power and
  coverage 'worse ... at every $\kappa$'; 'higher, or effectively
  tied, at every $\kappa$'; 'all three estimators control type I
  error near the nominal 0.05 level'; the 'unidentified' main
  effect; the cLDA label; 'Both models' and 'Neither model' for three
  models; the stale '(0.54-0.66)' power range; the convex/concave
  labels; the visit 3 reference-level justification; the FDA quote;
  and the internal 'pub_review whitepaper' and 'earlier revision'
  references.
- No sentence was merged or deleted. No qualifier or hedge was
  removed.

## Verification

Script `/private/tmp/claude-501/rvh-08/verify.py` compared the
working file with `git show HEAD:analysis/report/report.Rmd`:

- YAML header: identical.
- Code-chunk lines (368, fences included): identical multiset.
- Inline R expressions (61): identical multiset.
- Numbers in prose outside inline R (292): identical multiset. A
  first run caught one dropped '1' (a '$\kappa = 1$' replaced by 'that
  value'); it was restored and the check rerun.
- `@` citation keys (41): identical multiset.
- Display math (2), inline math (131), and inline code spans (37),
  compared after whitespace normalization: identical multisets.
- Abstract: byte-identical.
- Headings: 32 before and after, none changed.
- No em dashes, en dash characters, or curly quotes in the file.

Result: ALL OK (final run after the follow-up corrections). The
document was not rendered, so LaTeX and knitr behavior of the edited
prose is unverified.
