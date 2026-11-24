# Referee report: 'Power Analysis for Run-In Clinical Trials under AR(1) and General Correlation Structures'
*2026-11-18 15:48 PST*

Manuscript: `analysis/report/02-correlation/report.Rmd` (Paper 2 of the
four-paper `runinpower` compendium). Reviewed at git `HEAD` with a
clean working tree. No supplement.

Evidence labels: VERIFIED (I executed code or an independent algebraic
check and observed the result), INSPECTED (I read the source and judged
it by reasoning), SUSPECTED (a probable defect I did not fully confirm).
Check scripts: `check.R` and `check2.R` in the private scratch
directory of this review session (not committed).

## 1. Summary of the manuscript

The manuscript extends the closed-form run-in power results of a
companion paper (Paper 1, compound symmetry) to AR(1) residual
correlation. It derives the GLS variance of the slope-difference
treatment effect under an AR(1) change-score covariance via the
Woodbury identity, for arbitrary numbers of run-in ($J_0$) and common
close ($J_2$) observations. It gives a separate moment-based variance
for the unweighted phase-mean difference, following Frison and Pocock
(1992). It lists a five-case taxonomy of correlation structures and
gives closed-form change-score correlations under compound symmetry
and AR(1). Numerically, using MIRIAD atrophy parameters, it reports
that at a 'matched nominal $\rho$' the AR(1) sample size is 4 to 36
percent smaller than the compound-symmetric one at $\rho = 0.5$, with a
narrow anticonservative regime ($J_0 = 4$, small $\rho$) of at most
about 6 percent. It concludes that the Paper 1 formulas are generally
conservative.

## 2. Overall assessment and recommendation

**Recommendation: major revision.**

The manuscript has improved substantially relative to the June 2026
draft (no `TODO` placeholders remain, the moment-based formula is now
correct, the two estimands are distinguished, and `longpower` is cited
accurately for `power.mmrm.ar1`). The GLS code is correct and every
number I checked in the tables and prose reproduces. However, the
paper's headline conclusion rests on a comparison convention that is
not a matched comparison at all. The compound-symmetry variance in
the code does not depend on $\rho$. 'CS at nominal $\rho$' is therefore
AR(1) at $\rho = 0$ with the same $\sigma^2$, and the direction of the
result follows from that choice. Under the definition of compound
symmetry that the paper itself gives in the taxonomy (raw correlation
$\rho$ with fixed marginal variance), the direction reverses and the
discrepancy is much larger. Two further statements in the Discussion
and Section 5 are contradicted by the paper's own functions. The work
fits a specialist trials-methodology journal once corrected; it does
not currently clear a top-tier methods bar, because the contribution
is a numerical evaluation of a standard GLS variance under one
alternative residual structure.

## 3. Significance and novelty

The applied question (does the run-in efficiency gain derived under
compound symmetry survive AR(1) residuals?) is of practical interest
for Alzheimer's disease imaging trials. The run-in framework itself is
due to Frost, Kenward and Fox (2008). The GLS variance under a general
residual covariance plus random slope is standard (Laird and Ware
1982; Diggle et al. 2002, Section 2.4; the general formula of
`longpower::diggle.linear.power`, which accepts an arbitrary
covariance matrix `R`). What is new is (i) the specific AR(1)
change-score covariance with a run-in visit grid that skips baseline,
(ii) the numerical comparison, and (iii) the package implementation.
This is a modest methods note. The title promises 'General Correlation
Structures', but only AR(1) is developed. Cases 3 to 5 of the taxonomy
are stated and never analyzed.

Relevant literature not engaged: Jung and Ahn (2003) report that, for
GEE slope comparisons, AR(1) requires larger samples than compound
symmetry at matched marginal correlation. This is the opposite of the
present headline and it is a direct comparator for the matching
question in Major comment 1. Morgan, White and Frost (2023) examine
misspecification in random-slope sample-size calculations. Galbraith
and Marschner (2002), already in the bibliography, discuss AR(1)
alongside random-effects structures for design.

## 4. Major comments

**M1. The compound-symmetry comparator is not matched at $\rho$, and
the headline direction depends on it. (VERIFIED.)** Section 5,
Section 6.1, Discussion paragraph 2, abstract. `var_gamma_matrix()`
takes no correlation argument; it uses $R = \sigma^2(I + 11')$, the
change-score covariance under independent raw errors with variance
$\sigma^2$. I confirmed that `var_gamma_matrix(r, 2, 0, ...)` equals
`var_gamma_ar1(r, 2, 0, ..., rho = 0)` exactly for $J_0 = 0, \ldots, 4$.
So every 'CS at nominal $\rho$' value is the AR(1) value at $\rho = 0$,
and Figure 1 plots $V(\rho)/V(0)$ within a single AR(1) family. Taxonomy
Case 1 defines compound symmetry as raw correlation $\rho$. With a
random intercept and fixed marginal residual variance $\sigma^2$, the
within-subject error variance is $\sigma^2(1 - \rho)$, and the shared
intercept cancels in the change scores. Using that comparator
(`var_gamma_matrix` with $\sigma^2(1-\rho)$, MIRIAD parameters,
$J_1 = 2$, $J_2 = 0$), the ratio $V_{AR(1)}/V_{CS}$ is 1.03, 1.40 and
1.83 at $\rho = 0.5$ for $J_0 = 0, 2, 4$, and 1.03 to 2.09 over
$\rho \in \{0.3, 0.5, 0.7\}$. Under that matching, compound symmetry is
anticonservative everywhere examined, by up to a factor of two. This
agrees in direction with Jung and Ahn (2003). The paper acknowledges
that its conclusion is convention-specific, but it does not tell the
reader that the convention amounts to holding the innovation variance
at the independence value. Remedy: state explicitly that the CS
calculation is $\rho$-free, report both conventions (equal $\sigma^2$
and equal marginal variance with equal lag-one correlation), and
rewrite the abstract and the first recommendation accordingly.

**M2. The slope-to-noise claim in the Discussion fails once run-in is
present. (VERIFIED.)** Discussion paragraph 1 states that when
$\sigma_b^2 t^2/\sigma^2$ is large the choice between AR(1) and CS is
'largely immaterial'. With $\sigma^2 = 1$, $J_1 = 2$, $J_2 = 0$, the
ratio $V_{AR(1)}/V_{CS}$ at $\rho = 0.9$ is 0.325, 0.73, 0.961 for
$\sigma_b^2 = 0.1, 1, 10$ at $J_0 = 0$, which supports the claim. At
$J_0 = 2$ it is 0.297, 0.184, 0.15, and at $J_0 = 4$ it is 0.276,
0.229, 0.221. That is, with run-in the discrepancy grows or stays flat
as the slope variance increases. The claim is not supported by any
computation in the manuscript; no figure varies $\sigma_b^2$. Remedy:
add a figure over $\sigma_b^2 t^2/\sigma^2$ for several $J_0$ and
restrict the claim to what it shows. A short algebraic explanation
would help: with run-in, $\hat\gamma$ is a contrast of within-subject
slopes, and the random slope largely cancels from that contrast, so
$R$ continues to drive the variance.

**M3. The moment-based variance is not 'the exact variance of the
simple pre-post difference' under the paper's model. (VERIFIED.)**
Section 5, paragraph 2. The moment formula omits the random slope. On
the grid $(-2, -1, 1, 2)$ with $\sigma^2 = 1$, $\rho = 0.5$, the direct
variance of $\bar X_K - \bar X_0$ is 1.219 at $\sigma_b^2 = 0$, which
matches the paper. At $\sigma_b^2 = 1$ it is 10.219, because the slope
contributes $\sigma_b^2 (\bar t_K - \bar t_0)^2 = 9$. The sentence
'requires no specification of $\sigma_b^2$' is therefore true only when
$\sigma_b^2 = 0$. In addition, the statement that 1.219 'lies between'
0.636 and 1.666 compares a per-subject level difference with a
per-pair slope-difference variance. These quantities are on different
scales, and the ordering carries no meaning. Remedy: add the
$\sigma_b^2 (\bar t_K - \bar t_0)^2$ term, compare estimators of the
same treatment effect (for example, convert the phase-mean contrast
into a slope estimate and compute its between-arm variance), or drop
the numerical comparison.

**M4. The comparison and recommendations rest on a single design
slice. (INSPECTED.)** All numerical work uses $J_1 = 2$, $J_2 = 0$,
unit spacing, and AR(1) defined per visit index. The common close
($J_2 > 0$) is advertised in the abstract but never evaluated. The
time unit of $\rho$ matters, because the run-in-to-treatment lag is two
index steps on the grid that skips baseline. Remedy: add at least one
$J_2 > 0$ configuration and one alternative $J_1$, and state that
$\rho$ is per visit interval.

**M5. Scope of title and taxonomy. (INSPECTED.)** The title and
Section 2.1 present five cases, but Cases 3, 4 and 5 receive no
results. The 'Scope' paragraph says the stratified extension 'has not
been derived or numerically verified'. Case 5 is labeled
'unstructured' but its definition, $\sigma_{|k-k'|}/\sigma^2$, is a
stationary Toeplitz structure. Remedy: retitle (for example, '...under
AR(1) Correlation'), mark Cases 3 to 5 as outside scope, and rename
Case 5 'stationary (Toeplitz)'.

## 5. Minor comments

1. Introduction, paragraph 1. Under compound symmetry with a random
   slope, the correlation between change scores is not constant;
   Section 2.2 itself gives $\Corr(C_1, C_2) \ne \Corr(C_1, C_3)$.
   (INSPECTED.)
2. Introduction, paragraph 2. 'Paper 1 [@frost2008]' conflates the
   companion paper with Frost, Kenward and Fox (2008). Cite Paper 1
   separately. (INSPECTED.)
3. Introduction, paragraph 3. In Muñoz et al. (1992) the damped
   exponential has $\theta \ge 0$. AR(1) at $\theta = 1$ is an interior
   member, not a boundary; $\theta \to \infty$ approaches a lag-one
   structure. (INSPECTED, from recall of the source.)
4. Introduction, paragraph 4. `diggle.linear.power()` accepts an
   arbitrary working covariance matrix `R`, so it does not 'assume ...
   independent or compound-symmetric residuals'. It cannot express a
   shared pre-randomization slope, which is the real gap. (INSPECTED,
   from the CRAN help page.)
5. Section 3.2. 'Via the AR(1) tridiagonal inverse' is incorrect for
   this $R$. The raw AR(1) precision is tridiagonal, but the
   change-from-baseline covariance is not; its inverse at $J_0 = 2$,
   $J_1 = 2$, $\rho = 0.5$ is dense. (VERIFIED.)
6. Section 3.1. 'Woodbury ... reduces $\Sigma^{-1}$ to a scalar
   inversion' overstates; a $p \times p$ inverse of $R$ is still needed,
   and the code calls `solve(R)`. 'Closed-form' in the Introduction
   should be 'semi-analytic'. (INSPECTED.)
7. Section 2.2. Verified: both AR(1) consecutive-difference
   correlations match a direct covariance computation (0.4375 and
   0.375 at $\rho = 0.5$, $a = b = t = 1$). The claim that they 'hold
   for arbitrary $(J_0, J_1, J_2)$' requires equal spacing; say so.
8. Section 2.2. The statement that consecutive-difference and
   change-from-baseline parameterizations give the same GLS variance
   is correct but needs the qualifier that the map must not involve
   the treatment indicator. (INSPECTED.)
9. Section 4.1. $c = \rho$ is defined twice in consecutive lines.
   (INSPECTED.)
10. Section 6.1. The table mixes `sample_size()` for CS with an inline
    formula for AR(1). I verified they agree for CS, but a single
    helper would remove the risk. (VERIFIED.)
11. Section 6.1. The reduction is not monotone in $J_0$ (3.6, 36.4,
    26.2, 15.0, 7.7 percent). The text should note the peak at
    $J_0 = 1$. (VERIFIED.)
12. Discussion, 'Scope'. The stratified variance needs no delta
    method; it is a weighted sum. Also, it is stated for the
    moment-based estimator, not the GLS estimator of the main results.
    (INSPECTED.)
13. Discussion, third recommendation. Maximizing over $\rho$ within
    AR(1) guards only within that family. (INSPECTED.)
14. Abstract. 'Empirically rejected in most longitudinal-trial data'
    needs a citation. (INSPECTED.)
15. Reproducibility. 'R 4.4.x' should give the exact version, and the
    `runinpower` version or commit should be recorded. (INSPECTED.)

## 6. Missing and questionable references

| Location | Issue | Suggested source |
|---|---|---|
| Intro para 2 | Paper 1 attributed to `@frost2008` | Cite the compendium's Paper 1 directly |
| Section 5, Discussion | AR(1) vs CS direction at matched marginal correlation | Jung, S.-H. and Ahn, C. (2003). Sample size estimation for GEE method for comparing slopes in repeated measurements data. *Statistics in Medicine*, 22(8), 1305-1315. |
| Discussion | Misspecification of random-slope sample sizes | Morgan, K. E., White, I. R. and Frost, C. (2023). How important is the linearity assumption in a sample size calculation for a randomised controlled trial where treatment is anticipated to affect a rate of change? *BMC Medical Research Methodology*, 23, 274. (Volume and article number not independently checked.) |
| Abstract | 'empirically rejected' claim uncited | Zhao and Edland (2022), already in the bibliography, report poor fit of AR(1) and CS in progressive disease data |
| Intro para 3 | Muñoz family boundary claim | Muñoz et al. (1992), as cited; correct the claim |

## 7. Suggestions for strengthening the paper

- Replace Figure 1 by a two-panel figure: both matching conventions,
  several $J_0$, and $J_2 \in \{0, 1\}$.
- Add a Monte Carlo check of the GLS variance with `nlme::lme` and
  `corAR1`, at one or two configurations, to confirm the analytic
  variance matches the empirical variance of the fitted estimator.
- Add a random slope plus AR(1) plus measurement-error structure
  (the Diggle three-component model), which is the realistic case for
  imaging outcomes and nests both structures compared here.
- Estimate $\rho$ from MIRIAD or ADNI data so that the numerical
  example uses an empirically grounded value rather than 0.5.

## 8. Scope of this review

Verified by execution (`pkgload::load_all` of `runinpower`, R):
Table 1 values; CS equals AR(1) at $\rho = 0$; robustness peak 1.0595
at $J_0 = 4$, $\rho = 0.2$; MIRIAD sample sizes and the 3.6 to 36.4
percent range; GLS values 0.636 and 1.666 and moment value 1.219;
direct-covariance check of the moment formula with and without a
random slope; density of $R^{-1}$; both AR(1) consecutive-difference
correlations; the equal-marginal-variance comparison in M1; the
$\sigma_b^2$ sweep in M2; agreement of `sample_size()` with the inline
formula. Inspected: the change-score covariance $R_{jl}$ and the phase-mean
cross-covariance and $S_n$ closed form (also checked algebraically for
$n = 2, 3$); `covariance-ar1.R`; bibliography entries. Not checked: the
manuscript was not rendered; Papers 1, 3 and 4 were not read; the
`longpower` package was not installed, so the `diggle.linear.power`
point rests on its CRAN help page; Muñoz et al. was not re-read.
Literature searches run: `longpower diggle.linear.power` working
correlation argument; run-in plus random slope plus autoregressive
sample size; random-slope AR(1) sample-size formulas (Morgan, White and
Frost 2023). The search surfaced Jung and Ahn (2003) on AR(1) versus CS
for slope comparisons.
