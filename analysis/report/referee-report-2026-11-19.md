# Referee report: Bias and Power of Slope Versus Final-Visit Estimands Under Nonlinear Treatment Effects in Alzheimer's Disease Trials
*2026-11-19 13:11 PST*

Manuscript: `analysis/report/report.Rmd` (HEAD of `mmrmrobust`).
Target journal tier considered: Statistics in Medicine.

## 1. Summary of the manuscript

The manuscript reports a Monte Carlo study of an 18-month Alzheimer's
disease (AD) trial with CDR-SB as the endpoint, 200 participants per
arm, and quarterly visits. The treatment effect accrues as
$\delta (t/t_{\max})^\kappa$ with $\delta = -0.45$ and seven values of
$\kappa$ from 0.3 to 3.0. Three estimators of the month-18 treatment
contrast are compared, each fit to post-baseline data only: an
unconstrained random-slopes model (`nlme::lme`, treatment main effect
retained, contrast taken as the interaction times 1.5); a constrained
random-slopes model with no treatment main effect, described as cLDA;
and a categorical-time MMRM with unstructured covariance (`mmrm`).
Performance measures follow the ADEMP framework with Monte Carlo SEs.
The stated contributions are that (i) the random-slopes model is
biased away from $\kappa = 1$ while the categorical MMRM is not, (ii)
the unconstrained random-slopes model is less powerful than the
categorical MMRM even under exact linearity, (iii) this deficit is
attributable in part to the retained treatment main effect, and (iv)
all three estimators control type I error near 0.05.

## 2. Overall assessment and recommendation

**Recommendation: major revision** (bordering on reject in its current
framing for a top-tier methods journal).

The simulation code is clean, reproducible from cached output, and
reports MCSEs and convergence as Morris et al. recommend. However,
several prose claims are contradicted by the shipped results, the
headline type I error claim is not supported for the constrained
estimator, and the central comparison is framed around an
unconstrained estimator that no practitioner would use, while the
practically relevant finding (the constrained slope model is more
powerful than the categorical MMRM at most $\kappa$ values, including
several nonlinear ones) is under-reported. The bias metric for the
slope models is computed against the final-visit estimand, which
conflates estimands in a paper whose title promises a comparison of
estimands. These are fixable, but they change the paper's message.

## 3. Significance and novelty

The question (robustness of slope-based analysis to nonlinearity in
the treatment effect) is relevant to current AD trial practice. The
contribution is a parametric sweep over a single shape family at a
single design point. Relative to the literature it is incremental:

- Chen et al. (2018) already compared the slope model and MMRM for
  ADAS-Cog under linear and nonlinear scenarios.
- Wang et al. (2022, proportional cLDA), Raket (2022, progression
  models for repeated measures, *Stat Med* 41:5537-5557), and Donohue
  et al. (2023, natural cubic splines, *Pharm Stat*) offer
  continuous-time or proportional models designed for exactly this
  problem, with simulation evidence on power and type I error. Only
  the first is cited, and none is included as a comparator.
- Lu (2010, *Biometrics* 66:891-896) and Liang and Zeger (2000)
  characterize the efficiency of cLDA, which includes baseline in the
  response vector. That literature bears directly on the
  baseline-exclusion design choice here.

The work would fit a clinical-methods or applied journal after
revision. For Statistics in Medicine it would need modern comparators
(PMRM, spline cLDA, proportional cLDA), a baseline-including design,
and at least one more design point (sample size, dropout).

## 4. Major comments

1. **Prose contradicts the shipped results on power and coverage
   (verified).** Results, "Headline findings" states that the
   random-slopes model's "power and coverage are worse than the
   categorical-time MMRM's at every $\kappa$ examined" and that "the
   categorical-time model's power is higher, or effectively tied, at
   every $\kappa$". "Power comparison" repeats "higher power than the
   unconstrained random-slopes model at every $\kappa$ examined". In
   `sim_08.rds` the unconstrained power exceeds the categorical power
   at $\kappa = 1.5$ (0.662 vs 0.649), 2.0 (0.675 vs 0.635), and 3.0
   (0.657 vs 0.641). At $\kappa = 2$ the paired difference is
   significant (McNemar $p = 0.017$, 154 vs 114 discordant pairs).
   Coverage at $\kappa = 3$ is 0.948 (slope) vs 0.944 (categorical).
   The higher power at $\kappa > 1$ is expected: the linear fit
   overstates the effect magnitude there (bias $-0.06$ to $-0.08$),
   which inflates rejection. Remedy: rewrite these sentences from the
   data, and state that power gains at $\kappa > 1$ are bought with
   bias, not efficiency. Because these sentences are hard-coded rather
   than generated from `sim_summary`, convert them to computed text.

2. **Type I error is inflated for the constrained estimator
   (verified).** The abstract, Results, and Discussion state that
   "all three estimators control type I error near the nominal 0.05
   level". The null run gives 0.070 for the constrained model (70 of
   1000; exact binomial $p = 0.006$ against 0.05). Its model-based SE
   (0.181) is below its empirical SE (0.191), a 5% underestimate,
   consistent with the `lme` working covariance ignoring the AR(1)
   residual structure in the generating model (suspected mechanism,
   not tested). Under the alternative the pattern is not uniform: the
   shortfall recurs at $\kappa = 1$ (0.182 vs 0.188) and $\kappa =
   0.3$ (0.182 vs 0.190), is near nil at $\kappa = 1.5$, and reverses
   at $\kappa = 0.5$ (0.181 vs 0.176).
   This matters because the constrained model's power advantage over
   the categorical MMRM (0.678 vs 0.619 at $\kappa = 1$) is partly
   bought with a liberal test. Remedy: report the inflation honestly;
   add an AR(1) or unstructured residual (`correlation = corAR1()`) or
   a robust sandwich SE for the `lme` fits; compare size-adjusted
   power; increase the null $n_{\mathrm{rep}}$ so the MCSE is small
   enough to separate 0.05 from 0.06.

3. **The constrained model is mislabeled as cLDA, and the
   "unidentified main effect" explanation is incorrect (inspected).**
   cLDA (Liang and Zeger 2000; Lu 2010) includes the baseline
   measurement in the response vector and constrains the arms to a
   common baseline mean. Here both slope models are fit to
   post-baseline data only, so the constrained model forces the two
   arms' fitted lines to meet at an unobserved $t = 0$. That is a
   valid model under randomization, but it is not cLDA. Separately,
   the treatment main effect in the unconstrained model is not
   "unidentified": it is the extrapolated intercept difference and is
   estimable from post-baseline data. Its cost is efficiency (one
   extra, highly collinear parameter), not identifiability.
   Discarding it does not bias the $\kappa = 1$ contrast, since its
   true value is zero. Remedy: rename the estimator ("common-intercept
   random-slopes model"), replace "unidentified" with "redundant under
   randomization" throughout, and add a true cLDA arm that includes
   $t = 0$.

4. **Bias of the slope models is computed against the wrong estimand
   (inspected).** The title and Introduction frame a comparison of a
   slope estimand and a final-visit estimand. Every bias, coverage,
   and power figure is then computed against the final-visit
   estimand, $\delta = -0.45$. Under $\kappa \neq 1$ the slope
   estimand (difference in the least-squares rate of change over
   months 3 to 18) has its own true value, computable from the
   generating model. The reported "bias" of the slope models is
   therefore the gap between two estimands, not estimator bias. This
   is the ICH E9(R1) distinction the manuscript itself invokes.
   Remedy: compute the true slope-estimand value per $\kappa$, report
   bias for each model against its own target, and report the
   estimand gap separately.

5. **Baseline is generated and then discarded, and the justification
   is incorrect (inspected).** Methods, "Analysis models" says a
   categorical model "with visit 3 as the reference level already
   absorbs baseline-like information". The reference level is a
   parameterization choice; it does not recover baseline information.
   With $\sigma_{b_0} = 1.0$ and residual variance 1.44, baseline
   carries a large share of between-subject variance. Omitting it
   inflates variance for all three models, and not equally: the slope
   models lose the anchoring point that motivates their use. The
   power ranking may change under the standard baseline-adjusted or
   cLDA analysis. Remedy: add baseline-adjusted MMRM and a
   baseline-including slope model, or at minimum delete the incorrect
   justification and state the direction of the expected effect.

6. **Stale hard-coded numbers and model counts (verified).**
   Limitations, second paragraph, gives "powers observed here
   (0.54-0.66)". Actual ranges are 0.163-0.675 (unconstrained),
   0.595-0.716 (constrained), 0.618-0.651 (categorical). Methods,
   "Analysis models" says "Both models" and "Neither model" for three
   models; Limitations, fourth and fifth points, also say "both" and
   "neither". Results, "Headline findings" places the full MCSEs and
   convergence rates in Table 1; they are in Table 2. Remedy:
   generate the range inline; fix the counts and the table pointer.

7. **Calibration to CLARITY-AD is inconsistent (verified
   arithmetic).** Parameter values claim to approximate the CLARITY-AD
   placebo arm, but $\beta_1 = 1.5$ points/year gives 2.25 points over
   18 months, against the 1.66 cited in the Introduction. The placebo
   slope does not affect the contrast in any of the three models, so
   results are unaffected, but the calibration claim should be
   corrected. The power figures at $n = 200$ are also driven by the
   ratio $\delta$ to variance, which is not calibrated to any trial.

8. **Convex and concave are reversed for $g$ (inspected).** The
   manuscript calls $\kappa < 1$ "convex" and $\kappa > 1$ "concave".
   For $g(t) = (t/t_{\max})^\kappa$ the reverse holds. The labels are
   correct only for the signed effect $\delta g(t)$ with
   $\delta < 0$, which is never stated. Introduction item 1 calls an
   accelerating effect "concave". Remedy: define the convention once
   or use "early-onset" and "delayed-onset" only.

## 5. Minor comments

1. Results, "Type I error under the null" cites "pub_review
   whitepaper 2026-08-16, major issue 3", and "Estimator definition
   check" refers to "an earlier revision of this manuscript". Internal
   review history does not belong in a submitted manuscript; remove.
2. Reproducibility statement: `run_sim_08.R` sets
   `mc.cores = detectCores() - 1`. The results are reproducible only at
   a fixed `mc.cores`, which is neither recorded in `sim_08.rds` nor
   stated. Record it, or fix job partitioning independent of cores.
3. The fallback path in chunk `load-sim-08` calls the serial
   `run_simulation()`, which will not reproduce the cached numbers.
   A render without the cache would silently report different values.
   Fail instead, as the null chunk does.
4. Coverage uses 1.96 for all models (disclosed). The constrained
   model's coverage is unlikely to be the issue; its SE is.
5. Methods, "Simulation procedure": $n_{\mathrm{rep}} = 1000$ is
   described as "adequate for initial iteration but which should be
   raised for publication". Either raise it or remove the hedge.
6. Discussion claims the unconstrained model's power deficit
   "contradicts ... a qualitative expectation from Chen et al." It is
   a property of a nonstandard estimator; Chen et al. did not use it.
   Rephrase.
7. Discussion recommends categorical MMRM as "the safer choice
   regardless of estimator" under delayed onset. At $\kappa = 3$ the
   constrained model has coverage 0.951, bias 0.035, and power 0.629
   vs 0.641. The data support "comparable", not "safer".
8. Figure 2 caption says both random-slopes variants show
   "increasing bias" away from linearity. Constrained bias is at most
   0.049 and not monotone (0.011 at $\kappa = 2$). Soften.
9. Table 3 (null) is referenced as "Table 3" in the Reproducibility
   statement but never cross-referenced in Results.
10. Dropout of "20--30%" in Limitations needs a citation.
11. Statements quoted from the FDA 2018 draft guidance ("the course of
    the disease is predictable and approximately linear") could not
    be located in searchable text of that guidance. Quote verbatim
    with a page number, or paraphrase.
12. `fda2018guidance` URL (fda.gov/media/110903): a search summary
    indicated this link now serves the 2024 revised draft (suspected;
    the PDF was not opened). If so, cite an archived 2018 copy.
13. `ich2019e9r1` is listed as an article authored by ICH in *Stat
    Med* 39(27). From recall (suspected, not checked), the guideline
    is an ICH document (2019) and the *Stat Med* item is a separate
    paper with named authors. Verify the entry against the DOI.
14. `vandyck2023lecanemab`, `sims2023donanemab`, `budd2022aducanumab`
    truncate author lists with "others"; acceptable but inconsistent
    with full lists elsewhere.
15. `liang2000sankhya` lacks a DOI or stable URL.

## 6. Missing and questionable references

| Claim location | Issue | Suggested source |
|---|---|---|
| Introduction, "Why linearity may not hold"; Discussion | Continuous-time alternatives omitted | Raket LL. Progression models for repeated measures: estimating novel treatment effects in progressive diseases. *Stat Med*. 2022;41(28):5537-5557. doi:10.1002/sim.9581 |
| Discussion; Future research | Spline cLDA omitted | Donohue MC, et al. Natural cubic splines for the analysis of Alzheimer's clinical trials. *Pharm Stat*. 2023. doi:10.1002/pst.2285 (PMID 36627206; volume and pages not confirmed) |
| Methods, "Analysis models" (cLDA) | cLDA efficiency vs ANCOVA | Lu K. On efficiency of constrained longitudinal data analysis versus longitudinal analysis of covariance. *Biometrics*. 2010;66(3):891-896 |
| Discussion, FDA quote | Quote not located | Verify against the February 2018 draft PDF; give page |
| Limitations, dropout 20-30% | Uncited | Cite CLARITY-AD or TRAILBLAZER-ALZ 2 discontinuation rates |
| Introduction, 1.3-1.7 points/year | Source support unverified | Confirm in Hartz et al. 2025 or cite placebo-arm reports |

## 7. Suggestions for strengthening the paper

- Reframe around the constrained (common-intercept) slope model as
  the realistic slope analysis. Its power exceeds the categorical
  MMRM at $\kappa \in \{0.7, 1, 1.5, 2\}$ (paired McNemar
  $p \le 0.002$), which is the result practitioners need, provided
  type I error is fixed.
- Report size-adjusted power, or fix the SE first.
- Add bias against each model's own estimand.
- Add a baseline-including design and one larger sample size.
- Add PMRM, spline cLDA, and proportional cLDA comparators.
- Add the transient-effect null scenario named in Limitations.
- Generate every numerical statement in prose from `sim_summary`.

## 8. Scope of this review

- **Verified (executed):** read `sim_08.rds` and `sim_08_null.rds`;
  reproduced the summary tables; computed paired McNemar tests for
  power differences at each $\kappa$; exact binomial tests of null
  rejection rates; empirical vs model-based SE under the null;
  arithmetic for the CLARITY-AD calibration and the stale power
  range.
- **Inspected:** `report.Rmd` in full, `sim_mmrm_linearity.R`,
  `run_sim_08.R`, `references.bib`; model formulas against prose;
  convexity labels; cLDA definition against Lu (2010) abstract.
- **Not checked:** the simulation was not rerun; the report was not
  rendered; `run_sim_08_null.R` was not read line by line; full texts
  of FDA, EMA, and the cited AD trials were not read.
- **Literature searches run:** Raket PMRM (found, *Stat Med* 2022);
  FDA 2018 draft guidance slope and "approximately linear" wording
  (not found); Donohue natural cubic splines (found, *Pharm Stat*
  2023); Lu 2010 cLDA efficiency (found, *Biometrics*).
