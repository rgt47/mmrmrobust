# pub_review Deferred-Item Pass: 08-mmrm-linearity-robust
*2026-11-23 12:48 PST*

Scope: the Deferred section and the explicit "not fixed in this
pass" notes of `docs/pub_review_remediation_2026-08-20.md` (the
only `pub_review_remediation_*.md` in the workspace), checked
against `docs/pub_review_whitepaper_2026-08-16.md`, the git
history since 2026-08-19, and the current working tree. Paths are
relative to the `mmrmrobust` package root.

The working tree already held a large uncommitted revision from
2026-11-19 (`analysis/report/referee-remediation-log-2026-11-19.md`
and `voice-revision-log-2026-11-19.md`; `report.Rmd`,
`references.bib`, the simulation scripts, and the tests modified).
That log is not a `pub_review_remediation_*` log, so its own
deferred items are listed separately in section 1b and are not
counted in the ITEMS totals. Items fixed only in that uncommitted
work are cited by file and log, not by commit. Nothing was
staged or committed in this pass.

Evidence labels: [verified] means code was run and the output
checked; [inspected] means the source was read.

## 1. Inventory

### 1a. Items from `pub_review_remediation_2026-08-20.md`

| # | Item (whitepaper reference) | Class | Evidence |
|---|-----------------------------|-------|----------|
| 1 | Major 2: constrained estimator into Table 1 at full scale | RESOLVED-SINCE | `e316ee7`; `sim_08.rds$res` has `slope_c_*` columns, 7000 rows [verified] |
| 2 | Major 3, null half: delta = 0 scenario | RESOLVED-SINCE | `8c9b81c` added `sim_08_null.rds`; extended by the uncommitted AR(1) null run (`run_sim_08_null_ar1.R`, `sim_08_null_ar1.rds`) [verified] |
| 3 | Major 3, transient half: effect nonzero at interim visits, zero at month 18 | AUTHOR-DECISION | Still absent; Limitations "First" paragraph and Future work describe it as not done [inspected] |
| 4 | Major 7: second sample size near 900/arm, MAR dropout, n_rep >= 2,100 | LONG-RUN | No dropout code in `simulate_one_trial()`; Limitations "Second" and "Third" disclose it [inspected] |
| 5 | Minor 3: per-model coverage critical values | DO-NOW (done) | Section 2 |
| 6 | Minor 8: terminology sweep ("random-slopes MMRM") | RESOLVED-SINCE | No "random-slopes MMRM" remains; the Nov-19 pass renamed the models (its log, M3) [verified by grep] |
| 7 | Minor 11: remove `lineno` and `toc` for submission | AUTHOR-DECISION | `toc: true` (YAML line 10) and `lineno` (line 27) still present [inspected] |
| 8 | Stale knitr cache hazard (no `dependson`) | RESOLVED-SINCE | `bc3f412` untracked `analysis/report/cache/`; `setup` chunk now sets `cache = FALSE` (uncommitted, Nov-19 pass) [inspected] |
| 9 | Minor 6: Palmer-penguins boilerplate in `analysis/data/README.md` | DO-NOW (done) | Section 2 |

Totals: 9 items; 4 resolved-since; 0 no-longer-applies; 2 done
now; 1 long-run; 2 author-decision.

### 1b. Open items from the 2026-11-19 referee remediation log (not counted)

| Item | Status after this pass |
|------|------------------------|
| No render after the Nov-19 rewrite | Done now (section 2) |
| `dplyr::case_match()` deprecation | Done now (section 2) |
| 5.4 per-model coverage critical values | Same as item 5; done now |
| True cLDA arm and baseline-adjusted MMRM | LONG-RUN plus author decision (section 3, 4) |
| Robust (sandwich) SE and a larger null run | LONG-RUN (section 3) |
| Pseudo-true target of the common-intercept model | AUTHOR-DECISION (section 4) |
| PMRM, spline, proportional comparators | AUTHOR-DECISION (overlaps item 4) |
| 5.14 "others" in four author lists | AUTHOR-DECISION (section 4) |
| 5.15 `liang2000sankhya` has no DOI | AUTHOR-DECISION (section 4) |
| Introduction "1.3 to 1.7 points per year" unverified | AUTHOR-DECISION (section 4) |
| "Visual inspection" of CLARITY-AD and TRAILBLAZER-ALZ 2 curves | AUTHOR-DECISION (section 4) |
| Saved results do not reproduce on this host (R 4.6.0, renv skipped) | LONG-RUN in the locked environment (section 3) |

## 2. Done now

- **Item 5, per-model coverage critical values** [verified].
  The saved replicates store each contrast's estimate, SE, and
  two-sided p-value, so the degrees of freedom can be recovered
  without a rerun by solving `2 * pt(-|est/se|, df) = p`. Added
  `implied_df()` and `coverage_model_df()` to
  `analysis/scripts/sim_mmrm_linearity.R` (new functions;
  `summarize_results()` and every saved `.rds` file are
  unchanged). On `sim_08.rds` the implied df is 1998 for both
  `lme` fits at every replicate where it is identifiable and
  397.8 to 398.2 for `mmrm` (Satterthwaite), giving critical
  values 1.961 and 1.966. In `analysis/report/report.Rmd` the
  `limitations-08` chunk now computes this, and the Limitations
  "Fifth" paragraph reports it with inline R instead of stating
  that each model "should" use its own critical value. Largest
  change in any Table 1 coverage value: 0.002 (rendered
  `report.pdf`, Limitations). Table 1 itself still uses 1.96,
  which the paragraph states. Four new tinytest assertions check
  that `implied_df()` recovers a known df, returns `NA` when p is
  near 1, and that `coverage_model_df()` gives the expected
  coverage on a hand-built input.
- **Item 9, data README** [verified against the files].
  Replaced the Palmer-penguins template in
  `analysis/data/README.md` with a description of the three
  `.rds` files: generating script, design, seed, list
  structure (`res`, `summary`, and `run_info` only in
  `sim_08_null_ar1.rds`), column naming, and how to regenerate.
  Structure and column names were checked with `readRDS()`.
- **`dplyr::case_match()` deprecation** (Nov-19 new issue)
  [verified by render]. The two figure chunks (`fig-bias`,
  `fig-power`) now map model labels with a named-vector lookup.
  Base R only, so it does not depend on the dplyr version
  installed (1.2.1 here) or locked.
- **Render** (Nov-19 log, "Not done") [verified].
  `bash tools/render.sh analysis/report/report.Rmd` completed
  33/33 chunks and wrote `analysis/report/report.pdf`, staged as
  `analysis/report/share/report-2026-11-23-1248-049eca1-wip.pdf`
  with a `share/MANIFEST.md` row. The render also regenerated
  `report.tex` and the three figure PDFs. This confirms what the
  Nov-19 log listed as unverified: Tables 1 to 4 are numbered in
  source order, the new Table 3 typesets, and the EMA page
  locator renders (as a superscript "(pp16-17)" under the
  Statistics in Medicine CSL).
  The render replaced the 2026-08-20 `report.pdf` and
  `report.tex` with output from the uncommitted Nov-19 source
  plus this pass's edits; the previous PDF remains in git and in
  `share/report-2026-08-20-1840-e316ee7-wip.pdf`.
- **Tests** [verified]. `pkgload::load_all(".");
  tinytest::run_test_dir("inst/tinytest")`: 33/33 pass (29
  before this pass plus 4 new). The new R blocks were converted
  to single quotes after the render; the suite was rerun after
  that change (33/33). The change is string-literal only, so the
  rendered output is unaffected (not re-rendered).

No simulation was rerun and no `.rds` file was modified.
`references.bib`, `run_sim_08.R`, and `run_sim_08_null.R` have
the same SHA-1 as at the start of this pass [verified].

## 3. Long runs

All of these must run inside the project's locked environment
(`Dockerfile` and `renv.lock` exist; `make r` opens a container
session, but its help text says it falls back to host R when no
container runtime is found, so confirm the session is in the
container). The Nov-19 log found that this host (R 4.6.0 outside
renv) does not reproduce the saved first replicates, so a rerun
here would silently change every number in the report.

Time basis. A timed single-core trial on this host today
(shared with other agents; `run_simulation()`, kappa = 1, all
three default fits, nothing written) gave 0.28 s per replicate
at 200/arm (20 replicates, 5.6 s) and 1.17 s per replicate at
900/arm (10 replicates, 11.7 s). The 2026-08-20 null run (83 s
for 1,000 replicates on 7 cores, about 0.58 s per replicate
per core) is consistent with this within host-load variation.
The header of `run_sim_08.R` states 1.7 s per replicate and
"~3.3 hours serial"; that figure looks stale or pessimistic and
is not used below. The estimates are extrapolations from short
trials, not measured full runs.

1. **Design expansion (item 4).** Needs code first: a dropout
   mechanism in `simulate_one_trial()` (for example MAR, with
   dropout probability depending on the last observed value), a
   per-arm `n` argument passed through
   `run_simulation_parallel()`, and a new driver
   `analysis/scripts/run_sim_08_n900.R` saving to a new `.rds`
   (do not overwrite `sim_08.rds`). Time: 900/arm at
   n_rep = 2,100 and 7 values of kappa is 14,700 replicates x
   1.17 s, about 4.8 hours serial or 45 to 60 minutes on 7 cores,
   before the extra cost of a dropout mechanism. Update
   afterwards: Methods (design, n_rep), a new results table,
   Limitations "Second" and "Third", Future work item 1.
2. **cLDA and baseline-adjusted MMRM arms (Nov-19, M3/M5).** Add
   opt-in `fit_models()` branches, then
   `Rscript analysis/scripts/run_sim_08.R` writing to a new file.
   The current three fits take 7,000 x 0.28 s, about 33 minutes
   serial; two more fits per replicate would bring this to
   roughly 55 minutes serial or 10 minutes on 7 cores (the Nov-19
   log estimated 25 minutes or more under heavier host load).
   Update afterwards: Methods "Analysis models", Tables 1 to 3,
   Limitations "Fourth".
3. **Larger null run with sandwich SEs (Nov-19, M2).**
   `Rscript analysis/scripts/run_sim_08_null.R` with `n_sim_reps`
   raised (for example to 5,000) and a seed distinct from
   20260310, 20260320, and 20260330. About 5 to 10 minutes
   serial per 1,000 replicates (0.28 s per replicate today;
   0.58 s per replicate per core in the 2026-08-20 run), so 25
   to 50 minutes serial for 5,000; sandwich SEs add little to
   fit time. Update afterwards: Results "Type I error
   under the null", Table 4, the pooled common-intercept figure
   in the abstract and Limitations "First".

## 4. Author decisions

- **Transient-effect scenario (item 3).** Options: (a) specify a
  trajectory (for example `g(t) = sin(pi * t / 18)`, scaled to a
  peak effect of 0.45) and run it at 1,000 replicates, about 5
  to 10 minutes serial; (b) keep it as stated future work. The
  whitepaper calls it "ideally" part of Major 3, and the null
  half is done. Recommendation: (a), because this is the case in
  which a slope model can produce false positives, and the code
  change is small (a `g` function argument to
  `simulate_one_trial()`). The shape and peak are a scientific
  choice.
- **`lineno` and `toc` (item 7).** Keep while the draft is under
  revision; remove both at submission, since most target
  journals do not want them.
- **Common-intercept pseudo-true target (Nov-19, M4).** Under
  this finite design the mean of the 1,000 estimates per kappa
  is already a Monte Carlo estimate of that target, so "bias
  against the pseudo-true value" is near zero by construction.
  The open question is whether the target has a clinical
  meaning. Recommendation: state this in one sentence rather
  than derive the limit.
- **Introduction, "1.3 to 1.7 points per year" (Nov-19).**
  Neither cited source is available locally and the claim is
  unverified. The CLARITY-AD placebo figure two paragraphs later
  (1.66 over 18 months, about 1.1 per year) falls below this
  range. Options: verify against @hartz2025clinical and
  @cedarbaum2013rationale, or remove the range as was done for
  the dropout figure. Recommendation: verify; if the sources do
  not give the range, remove it.
- **"Visual inspection" of published trajectories (Discussion).**
  Check against the published figures or soften to "the
  published curves suggest". Only the author can make this check.
- **"others" in four author lists, and no DOI for
  `liang2000sankhya`.** The bundled CSL truncates lists of 7 or
  more authors to the first 3 (`et-al-min="7"
  et-al-use-first="3"`). In the rendered PDF, Sims et al.
  prints as "Sims JR, Zimmer JA, Evans CD, et al." and
  Jamalian et al., which has only 5 named authors plus
  "others", prints as "Jamalian S, ..., Franco Y, et al."
  [verified]. So "others" renders as "et al." and gives no
  broken output; completing `jamalian2023modeling` would
  change it to the 3-author truncated form. Sankhya
  Series B 2000 articles are not known to carry DOIs (the Nov-19
  Crossref search found none). Recommendation: leave both as
  they are.

## 5. New issues found

- The share copy is stamped with commit `049eca1` and marked
  `-wip` because the tree is dirty. That commit does not contain
  the rendered source. Commit the Nov-19 and Nov-23 changes and
  re-render before citing a share PDF.
- `analysis/report/report (Rg Thomas's conflicted copy
  2026-08-20).Rmd` shows as deleted in the working tree but is
  still tracked (added in `4435c81`). The author should confirm
  the deletion when committing; it was left alone here.
- The header of `analysis/scripts/run_sim_08.R` says 1.7 s per
  replicate and "~3.3 hours serial". A timed trial today gave
  0.28 s per replicate (section 3). The comment was not edited,
  since it records the author's earlier measurement; update it
  at the next rerun.
- Table 1 coverage still uses 1.96. The change is at most 0.002,
  so the inline disclosure is adequate. If the main simulation is
  rerun (section 3), `summarize_results()` could use
  `coverage_model_df()` directly.
