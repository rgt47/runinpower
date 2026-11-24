# Referee report: 'Power Analysis for Longitudinal Clinical Trials with Run-In and Common Close Observations'
*2026-11-18*

Manuscript: `analysis/report/01-runin-power/report.Rmd` (git HEAD
version; the source was not modified during this review). Companion
package: `runinpower` (`R/variance.R`, `R/design.R`, `R/power.R`).

## 1. Summary of the manuscript

The manuscript studies two-arm longitudinal trials with a linear
random-slope model in which each participant contributes $J_0$
pre-randomization (run-in) visits, a randomization visit, $J_1$
on-treatment visits, and $J_2$ post-treatment visits during which
both arms are off treatment (called the 'common close'). Working
with change scores relative to the randomization visit, it writes the
marginal covariance as $R + \sigma_b^2 ZZ'$ with
$R = \sigma^2(I + 11')$ and uses the Woodbury identity to express
the information matrix. It reports a closed form for
$\Var(\hat\gamma)$ when $(J_0, J_1, J_2) = (2, 1, 0)$, recovers the
Frost et al. (2008) conventional-design result at $(0, 2, 0)$ and the
Ard-Edland slope formula at $J_0 = J_2 = 0$, and evaluates the
general case numerically with a package routine. Using MIRIAD
variance components, it reports that two run-in visits reduce the
per-arm sample size from 385 to 145 (62%), and that two further
common-close visits raise the reduction to 82%. The stated
contribution is closed-form power and sample-size formulas for the
three nested cases, which are to serve as the foundation for three
companion papers.

## 2. Overall assessment and recommendation

**Recommendation: major revision** (for a methods-oriented applied
journal such as *Statistics in Medicine* or *Pharmaceutical
Statistics*; the work does not currently clear the bar for JASA,
JRSS-B, or Biometrika).

The algebra that is presented is correct where I checked it, and the
package routine reproduces Frost et al. (2008) exactly, including
their run-in formula (16) and a cell of their Table III. These are
real strengths. The problems lie in what is claimed around the
algebra. The abstract and conclusions promise closed-form formulas for
arbitrary $J_0$ and for $J_0 + J_2$, but the body states that no
closed form exists and evaluates these cases numerically. The claimed
equivalence of the change-score analysis with cLDA is false under the
manuscript's own model. The efficiency gains, especially from the
common close, rest entirely on two strong assumptions (a single
subject-specific slope shared across all three phases, and a frozen
post-treatment offset) whose consequences are not quantified. The
applied example misstates the MIRIAD placebo atrophy rate, so the
effect size is mislabeled, and the claim that it 'reproduces Frost's
Table III' is not true for the design and effect size actually used.
Each of these is fixable, but together they change how the paper's
contribution should be stated.

## 3. Significance and novelty

- **What is new.** (a) The closed form at $(J_0, J_1) = (2, 1)$,
  eq. (\ref{eq:var_r2k1}); (b) a parameterization that adds an
  off-treatment post-randomization phase with a frozen treatment
  offset; (c) numerical exploration of run-in and post-treatment
  visit counts.
- **What is not new.** The $(0, 2, 0)$ result is Frost et al. (2008)
  eq. (13). The $(1, 1, 0)$ run-in result is Frost et al. eq. (16),
  which the package routine reproduces exactly (verified below). The
  $J_0 = J_2 = 0$ reduction is the Ard-Edland formula. Frost et al.
  (2008, eq. 18) already give a general run-in model with arbitrary
  visit times, and evaluate it numerically for designs with several
  run-in and on-treatment scans (their Tables III and IV). The
  general-$(J_0, J_1)$ evaluation here is therefore a special case
  (equally spaced visits) of a model Frost et al. already computed.
  Wang et al. (2019) give a two-period model that relaxes the shared
  slope assumption.
- **The Woodbury framing.** For $J \le 10$ the Woodbury route has no
  computational advantage over direct inversion, and the package
  routine itself calls `solve(R)` rather than using eq.
  (\ref{eq:Rinv}). The validation chunk shows the two agree to
  machine precision. The identity is useful for the $(2,1,0)$ hand
  derivation, but it is not a contribution in itself.
- **Fit.** The genuinely new element is the post-treatment phase.
  Its value depends on an assumption about treatment carryover that
  is untestable at the design stage (Major 3). As written, the paper
  is a useful applied design note. It would need either a symbolic
  general result, or a careful treatment of model misspecification
  and cost-matched comparisons, to be competitive in a top methods
  journal.
- **Contemporariness.** The manuscript does not engage with the
  estimand framework (ICH E9(R1)) even though the common-close phase
  defines a new estimand, nor with small-sample inference for mixed
  models (Kenward-Roger), nor with existing 'common-close' trial
  designs in AD prevention (Major 6).

## 4. Major comments

Evidence labels: **verified** means I re-derived or executed it;
**inspected** means I read the source and judged it inconsistent;
**suspected** means a concern I did not confirm.

**M1. The abstract and conclusions claim closed-form results that the
paper does not deliver (inspected).** Abstract, Methods: 'We derive
closed-form power and sample-size formulas for three nested cases ...
(ii) an arbitrary number $J_0$ ... (iii) $J_0$ run-in plus $J_2$ common
close observations.' Conclusions: 'We report closed-form expressions
... under ... designs with run-in and common close observations.' The
Introduction (lines 185-192) repeats this. But Section 'Numerical
implementation' states that 'the variance ... for general $J_0$ and
$J_1$ does not admit a simple closed-form expression' and implements
it numerically. The Limitations and Reproducibility sections confirm
that the general case rests only on the numerical routine and that no
symbolic derivation exists beyond $J_0 = 1$. Case (i) in the abstract
is also only $(2, 1, 0)$, not two run-in visits with arbitrary $J_1$.
*Why it matters:* this is the paper's headline contribution, and a
reader will take it at face value. *Remedy:* either derive the general
closed form (the information matrix is $3 \times 3$ and its entries
are given in eq. (\ref{eq:XRX_general}); the Woodbury correction has
explicit rank-two structure, so a symbolic $(3,3)$ cofactor should be
attainable), or rewrite the abstract, introduction, and conclusions to
say 'a closed form for $(2,1,0)$ and an exact matrix expression,
evaluated numerically, for general $(J_0, J_1, J_2)$'.

**M2. The change-score analysis is not equivalent to cLDA under this
model (verified).** Section 'Change-score parameterization' states
that the change-score approach 'is algebraically equivalent to
constrained longitudinal data analysis (cLDA) under compound
symmetry', and that the variance formulas 'therefore apply to both
change-score and cLDA analyses'. I computed the GLS variance of
$\hat\gamma$ from the full outcome vector (including $Y_{i0}$) with a
common intercept across arms (the cLDA constraint) and random
intercept variance $\sigma_a^2$, with $\sigma^2 = \sigma_b^2 = t = 1$:

| $(J_0,J_1,J_2)$ | $\sigma_a^2=0.01$ | $\sigma_a^2=1$ | $\sigma_a^2=100$ | change score |
|---|---|---|---|---|
| (0,2,0) | 2.407 | 2.727 | 2.995 | 3.000 |
| (2,1,0) | 2.378 | 4.133 | 5.313 | 5.333 |
| (2,2,2) | 0.556 | 0.973 | 1.132 | 1.134 |

The two coincide only in the limit $\sigma_a^2 \to \infty$. For
finite $\sigma_a^2$ the constrained full-data analysis is more
efficient, sometimes substantially. The change-score analysis
discards the information that the randomization-visit level has a
common mean across arms. The statement that the change-score approach
avoids the Zhao-Edland problem 'at the cost of discarding information
about $\sigma_a^2$' understates this: it also discards information
about $\gamma$. *Why it matters:* trials are typically analyzed by
likelihood on the raw outcomes (MMRM or a random-slope LMM with a
common baseline), so the paper's sample sizes are conservative for the
analysis most readers will run, and the RE values are relative to a
specific, less efficient analysis. *Remedy:* remove the equivalence
claim; state that the formulas are for the change-score GLS analysis;
add a short comparison with the full-data constrained analysis as a
function of $\sigma_a^2$ (or of the intercept-slope structure),
citing Liu et al. (2009) and Lu (2010) appropriately. (My check uses
my own implementation of the full-data model; see Section 8.)

**M3. The gains rest on a shared subject slope across all phases and
a frozen offset, and neither is stress-tested (verified for the
first; inspected for the second).** Model (\ref{eq:model}) uses one
$b_i$ for run-in, on-treatment, and post-treatment periods. That makes
the run-in and post-treatment slopes perfectly correlated with the
on-treatment slope at the subject level, so $\gamma$ is identified
within subject as a change in slope. Frost et al. (2008, eq. 16)
show the gain is governed by the correlation between period-specific
rates, and Wang et al. (2019) fit period-specific random slopes. I
extended the package routine to period-specific slopes (run-in versus
post-randomization) with correlation $\rho$, using the MIRIAD
parameters and $(J_0, J_1, J_2) = (2, 2, 0)$:

| $\rho$ | 1.00 | 0.95 | 0.90 | 0.80 | 0.50 |
|---|---|---|---|---|---|
| $m$ per group | 145 | 170 | 194 | 237 | 332 |

(standard design: 385). A 10% departure from perfect correlation
erases a third of the claimed gain. For the common close the
dependence is stronger. At the MIRIAD values, $(0, 2, 2)$ needs 77
per group, nearly as few as $(2, 2, 2)$ at 69, and far fewer than
$(2, 2, 0)$ at 145 (verified). Almost all of the abstract's step from
62% to 82% comes from treating the post-treatment observations as
having the same slope as before and a constant between-arm offset.
The 'Carryover assumption' paragraph says that under convergence or
divergence 'the variance and power expressions ... remain correct
algebraically' and only the estimand changes. That is incomplete. If
the mean model is wrong (for example a symptomatic effect that decays
after cessation), the GLS estimator of $\gamma$ is biased for the
on-treatment slope difference, and the test has wrong size for the
null of no disease modification. *Remedy:* (a) add period-specific
random slopes with correlation $\rho$ (or a phase-specific variance
inflation) as a design parameter and report sensitivity tables; (b)
quantify the bias of $\hat\gamma$ under a decaying offset
$\gamma J_1 t \exp(-\lambda s t)$ for a few $\lambda$; (c) temper the
abstract and Discussion ('low-cost efficiency gain') accordingly.

**M4. The comparisons are not cost-matched (inspected; numbers
verified).** All RE values and the headline 62% and 82% hold $J_1$
fixed, so the run-in and common-close designs are longer and have
more visits than the baseline. Frost et al. (2008) put 'most emphasis'
on comparisons of the same length and number of scans, and their
'30-45 per cent' figure, cited in the Introduction, is for that
comparison. The manuscript cites that figure but does not make the
comparable comparison itself. For orientation (MIRIAD values,
$\Delta = 0.25$): $(0,4,0)$ needs 339, $(0,6,0)$ needs 332, $(2,2,0)$
needs 145, and $(2,2,2)$ needs 69 per group. Equal-duration
comparisons may still favor the augmented designs under this model,
but the paper should show them. *Remedy:* add a table at fixed total
visits and fixed total calendar time, and state in the abstract which
comparison the percentages refer to.

**M5. The MIRIAD application misstates the effect size and the
reproduction of Frost's Table III (verified).** Section 'Application'
says $\Delta = 0.25$ is a '25% reduction in atrophy rate relative to
placebo rate of approximately 1.0% brain volume loss per year'. Frost
et al. Table II gives the MIRIAD mean atrophy rate as 2.2261% per
year, so $\Delta = 0.25$ is about an 11% reduction. Frost et al. use a
20% reduction ($\Delta = 0.445$). The text then says the conventional
design 'reproduces Frost's reported sample sizes (Table III)'. With
the manuscript's $\Delta = 0.25$ the conventional design gives 385,
which does not appear in Table III. With Frost's $\Delta = 0.445$ and
the combined residual, I reproduce Table III's conventional cells (175
at 12 months, 122 at 24 months) and the 24-month run-in plus 24-month
on-treatment cell (48), using `var_gamma_matrix(1, 1, 0, ., ., 2)`.
So the combined-residual choice is correct and the package is
correct, but the sentence describes a check the shown code does not
perform. The remark that using only 0.0025 'yields degenerate sample
sizes' is also inaccurate for the conventional design (329 per
group); it is degenerate for the run-in designs (2 and 1 per group).
*Remedy:* correct the placebo rate and the percentage, or adopt
Frost's $\Delta$; add the Table III reproduction as an explicit code
check; remove the 'as in earlier drafts' history.

**M6. 'Common close' conflicts with established usage (inspected;
usage confirmed by a protocol search).** In AD prevention trials
'common close' denotes a design in which all participants are
followed on blinded treatment until a common calendar end date, so
follow-up length varies (for example the API crenezumab ADAD trial,
NCT01998841). The manuscript uses the term for a fixed number of
off-treatment visits after cessation, which is closer to a
randomized-withdrawal or washout follow-up. *Why it matters:* readers
from that field will misread the design and the source of the gain.
*Remedy:* rename (for example 'post-treatment follow-up' or 'washout
phase'), or define the term explicitly against the established
meaning with a citation.

## 5. Minor comments

1. **Section cross-references are off by one (inspected).** The
   Introduction says two run-in visits are in Section 3.2, arbitrary
   $J_0$ in 3.3, the common close in 3.4, and that the
   Ard-Edland reduction is shown in 'Section 3.3'. With the current
   numbering these are 3.3, 3.4, 3.5, and 3.4. Use `\ref{}` labels.
2. **Case 2 has duplicated and garbled displays (inspected).** The
   design matrices are displayed twice (lines 545-551 and 574-580).
   The first display of $Z'R^{-1}Z$ (lines 603-607) is a sum of terms
   that does not correspond to the quadratic form; the subsequent
   direct computation (value $5t^2/a$) is correct. Delete the garbled
   display and one of the duplicate matrices.
3. **Case 2 cofactor step (verified).** The ratio of the stated
   cofactor and determinant does give eq. (\ref{eq:var_r2k1}), and
   the routine matches it. The matrix $A$ itself is not shown, so the
   minor $1536\,aD$ and determinant cannot be checked by a reader.
   Show $A$.
4. **Edland remark (verified numerically).** Eq. (\ref{eq:var_edland})
   matches the routine for $J_1 = 2, \dots, 5$. The text says the
   'Sherman-Morrison cancellations collapse' the correction without
   showing it. Give the two-line argument (the per-subject OLS slope
   from equally spaced change scores has variance
   $\sigma_b^2 + \sigma^2/S_{xx}$).
5. **Notation clashes (inspected).** $\alpha$ is both the intercept
   and the significance level; $\beta$ is both the placebo slope and
   the type II error (the subscript 'pow' helps but is awkward);
   $\delta$ is the run-in slope while `delta` in the code is the
   effect size $\Delta$; eq. (\ref{eq:var_edland}) uses $n$ per arm
   while the rest uses $m$; $a, b$ are reused for $\sigma^2,
   \sigma_b^2$ after $a_i, b_i$ denote random effects.
6. **Normal-theory sample size (inspected).** Eq.
   (\ref{eq:sample_size}) treats the variance components as known and
   uses $z$ quantiles. For the smaller per-arm sizes in the tables
   (22 to 50 in several cells) a $t$ or Kenward-Roger correction
   matters. State this
   and give the adjustment.
7. **$J_0 = 1$ claim (verified on the stated grid).** I confirm
   $\Var(\hat\gamma)|_{J_0=1} \le \Var(\hat\gamma)|_{J_0=0}$ over the
   grid in the text (maximum relative difference $-1.0 \times
   10^{-5}$). It is a numerical claim and should not be stated as
   'never harmful' without that qualifier. Frost et al. Table III
   (2- versus 4-month run-in) is a direct precedent and should be
   cited here.
8. **Monte Carlo benchmark (verified).** I reran the chunk:
   empirical $m\Var(\hat\gamma) = 1.104$ against 1.134 analytic, and
   mean $\hat\gamma = 0.301$ against 0.3. The relative Monte Carlo
   standard error of a variance from 2000 replicates is about 3.2%,
   so the agreement is within one standard error. Report that SE, and
   note the benchmark checks only the variance under a correctly
   specified model at one design.
9. **Figure 1 (inspected).** `filled.contour` interpolates over
   integer-valued $J_0$ and $J_2$, suggesting a continuum. A heat map
   of cells or a table is more honest.
10. **Forward/backward references in Reproducibility (inspected).**
    It refers to the Numerical Examples section and the Limitations
    paragraph as 'below', but both are above.
11. **Draft history (inspected).** 'as in earlier drafts' (line 1287)
    should not appear in a manuscript.
12. **Discussion, Wang (2019) correspondence (inspected).** Wang's
    'different slopes' scenario includes period-specific random
    slopes, which the present model does not. The claim that it
    'corresponds to the general case' is not accurate.
13. **Discussion, 'slope variability' (inspected).** The common close
    helps by sharpening estimates of each participant's slope $b_i$,
    not by estimating 'the underlying slope variability'.
14. **Dropout (inspected).** The per-participant form
    (\ref{eq:perpt_info}) makes a monotone-dropout extension
    straightforward; given that run-in designs incur pre-randomization
    attrition and long post-treatment phases incur more, at least one
    worked dropout scenario would strengthen the practical message.

## 6. Missing and questionable references

| Location | Issue | Suggested source |
|---|---|---|
| Change-score section, cLDA claim | `laird1982` and `wang2022` do not establish cLDA or its relation to change scores | Liu GF, Lu K, Mogg R, Mallick M, Mehrotra DV. Should baseline be a covariate or dependent variable in analyses of change from baseline in clinical trials? *Stat Med* 2009;28:2509-2530. doi:10.1002/sim.3639. Liang KY, Zeger SL. Longitudinal data analysis of continuous and discrete responses for pre-post designs. *Sankhya B* 2000;62:134-148. |
| Bibliography, `ard2011` | Volume and issue are wrong (bib: 21(2)); index lists 26(Suppl 3):369-377 | Ard MC, Edland SD. Power calculations for clinical trials in Alzheimer's disease. *J Alzheimers Dis* 2011;26(Suppl 3):369-377. doi:10.3233/JAD-2011-0062. |
| Bibliography, `wang2019` | DOI should be checked: the bib gives 10.1016/j.trci.2019.08.002; a search index gives 10.1016/j.trci.2019.07.007 (unverified which is correct) | Check against the journal page. |
| Bibliography, `liuseifert2015` | Missing issue number and DOI | *PLoS One* 2015;10(3):e0119632. |
| Introduction, run-in history | `packer2017` is a short cardiology commentary; foundational run-in efficiency work is absent | Brittain E, Wittes J. The run-in period in clinical trials: the effect of misclassification on efficiency. *Control Clin Trials* 1990;11:327-338. Schechtman KB, Gordon ME. A comprehensive algorithm for determining whether a run-in strategy will be a cost-effective design modification in a randomized clinical trial. *Stat Med* 1993;12:111-128. |
| Common close terminology | Established 'common close' usage not acknowledged | Tariot PN et al. The Alzheimer's Prevention Initiative Autosomal-Dominant Alzheimer's Disease Trial. *Alzheimers Dement (N Y)* 2018;4:150-160. |
| $J_0 = 1$ caveat | Frost et al. Table III discussion is the direct precedent | Frost C, Kenward MG, Fox NC. *Stat Med* 2008;27:3717-3731, Section 4.3.2. |
| Sample-size formula | Small-sample inference not addressed | Kenward MG, Roger JH. Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 1997;53:983-997. |
| Common close estimand | No estimand framing | ICH E9(R1) Addendum on estimands and sensitivity analysis, 2019. |

## 7. Suggestions for strengthening the paper

1. Give the general symbolic $(3,3)$ element, or at least the
   $(J_0, 1, 0)$ and $(J_0, J_1, 0)$ families, with a computer-algebra
   trail; this would justify the 'closed-form' framing.
2. Add a cost model (per-visit and per-participant costs, and
   calendar time) and present optimal $(J_0, J_1, J_2)$ under a
   budget, as Frost et al. Table IV does for run-in designs.
3. Add period-specific random slopes and a decaying-offset mean model
   to the package, and report robustness of both variance and bias.
4. Compare with the full-data constrained (cLDA or MMRM-type)
   analysis, which is what most trials will run.
5. Add a simulation that fits the model with `nlme` or `lme4`
   (estimated variance components, REML, Kenward-Roger) to check
   power at the tabulated sample sizes.
6. Express inputs on a standardized scale ($\sigma_b t / \sigma$),
   which the abstract already uses, and give a one-page nomogram.

## 8. Scope of this review

- **Verified (executed in R 4.4 with `pkgload::load_all()` on the
  package):** both closed-form checkpoints against the routine; the
  abstract numbers (385, 145, 69; 62%, 82%; $\sigma_b/\sigma = 1.70$;
  13.7% and 75.6% for the low and high scenarios in the run-in table);
  the Edland reduction for $J_1 = 2, \dots, 5$; the $J_0 = 1$ grid
  claim; the Monte Carlo chunk; Frost eq. (16) and Table III cells
  (175, 122, 48) at Frost's $\Delta$; the cLDA comparison (M2) and
  the $\rho$ sensitivity (M3), both using my own direct-GLS
  implementations that extend `build_design()`; equal-duration
  comparators (M4).
- **Inspected:** all prose, equations, and code chunks of the
  manuscript; `R/variance.R`, `R/design.R`, `R/power.R`; the Frost et
  al. (2008) PDF in `docs/` (Sections 3.1, 4.2-4.3, Tables II-III);
  bibliography entries for every cited key.
- **Not checked:** the full Case 2 hand algebra beyond the final
  cofactor ratio; the Mathematica scripts; rendering of the PDF; the
  three companion papers; the full texts of Wang et al. (2019), Hu et
  al. (2021), Lu (2010), and Zhao and Edland (2022) (claims attached
  to them were judged from titles, abstracts, and search snippets
  only); the bias analysis suggested in M3(b).
- **Literature searches run (web):** run-in period sample size with
  random slopes and closed-form power in AD; Ard and Edland (2011)
  bibliographic details; Liu et al. (2009) cLDA; 'common close'
  design with off-treatment follow-up. No prior paper deriving the
  $(J_0, J_1, J_2)$ off-treatment extension was found, but the search
  was brief and not exhaustive.
- A prior referee report (`referee-report-2026-06-13.md`) exists in
  this directory; it was not used as an input to this review.
