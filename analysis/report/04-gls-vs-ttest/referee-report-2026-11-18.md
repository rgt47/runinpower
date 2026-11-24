# Referee report: GLS, ANCOVA, and averaged change-score estimators for clinical trials with run-in observations
*2026-11-18 15:59 PST*

Manuscript: `analysis/report/04-gls-vs-ttest/report.Rmd` (Paper 4 of the
`runinpower` compendium). Target venue assumed: *Statistics in Medicine*.

## 1. Summary of the manuscript

The manuscript compares three estimators of a treatment-by-time slope
effect $\gamma$ in a parallel-group trial with $J_0$ run-in, $J_1$
treatment-period, and $J_2$ common-close visits under a random-slope
model. The estimators are (a) GLS under the known marginal covariance,
(b) ANCOVA of the post-randomization mean on the run-in mean, and (c)
an 'averaged change-score' contrast (post-randomization mean minus
run-in mean) analyzed by a two-sample $t$-test. The averaged and ANCOVA
contrasts are rescaled by a design constant $c$ so that all three
estimate $\gamma$. The paper proves the ordering
$\Var_{\text{GLS}} \le \Var_{\text{ANC}/c} \le \Var_{\text{avg}/c}$,
tabulates relative efficiencies over 23 designs and 5 signal-to-noise
ratios (115 cells), studies GLS under misspecified $G$ and $R$ through
known-covariance sandwich variances, runs a 12-cell Monte Carlo study
with known variance components, and gives MIRIAD-based sample sizes.
The stated contribution is closed-form efficiency margins as functions
of $(J_0, J_1, J_2)$ and $\sigma_b/\sigma$, and the claim that GLS
keeps its advantage over 'the simpler estimators' under the
misspecifications studied.

## 2. Overall assessment and recommendation

**Recommendation: major revision.**

The algebra that is implemented is correct. I reproduced every
headline number from the shipped code: the 115-cell ordering with no
violations, the 0.81 to 0.64 ANCOVA range at $(2,2,0)$, the 12 cells
with ANCOVA RE of at least 0.95, the 5.30 and 8.89 values in the $G$
sweep, the 0.74 to 2.16 and 8.4 to 9.1 ranges in the $R$ sweep, and the
2.6 and 45 sample-size ratios. However, three problems go to the
substance of the conclusions. First, the central robustness claim
('GLS never loses its advantage over the simpler estimators') is false
for ANCOVA in both of the paper's own sweeps. Second, two asymptotic
statements in Section 2.5 and the Discussion are contradicted by the
package's own variance functions. Third, the averaged change-score
comparator is a level contrast that carries the random slope, so its
very low efficiency mostly reflects the choice of comparator. The
natural simple competitor in a run-in design (a subject-level
slope-change summary) is not studied. With these issues the paper does
not yet clear the bar for a top methods journal. With them fixed, and
with the feasible-GLS simulation the paper itself identifies as the
open question, it would be a reasonable *Statistics in Medicine* or
*Pharmaceutical Statistics* contribution.

## 3. Significance and novelty

The ordering result is, as the authors acknowledge, a specialization of
Frison and Pocock (1992, 1997). The Gauss-Markov step and the
optimal-$\phi$ step in the proof are routine. The novelty therefore
rests on the closed-form margins in the run-in random-slope
parameterization with a common-close phase. That is a modest but real
applied contribution. It overlaps with Frost, Kenward and Fox (2008),
who already give GLS variances for run-in designs, and with Wang et al.
(2019), whose two-period mixed model is the practical competitor in
Alzheimer's disease trials. The comparison with summary-statistic
methods would be more relevant if it included the slope-based summary
statistics of Frison and Pocock (1997), which are designed for exactly
the 'linearly divergent' effect studied here. The paper does not engage
with the small-sample feasible-GLS literature (Kackar and Harville
1984; Kenward and Roger 1997), although its own Introduction names
variance-component estimation as the reason the comparison matters.

## 4. Major comments

1. **The robustness conclusion is false for ANCOVA (verified).**
   Abstract ('GLS never loses its advantage over the simpler
   estimators'), end of Section 2.5, Section 4.1 and 4.2 text, and
   Discussion paragraph 2 ('neither robustness property is enough to
   overcome its efficiency deficit'). Both sweeps compare misspecified
   GLS only against the averaged estimator. At the reference design
   $(2,2,0)$ with $\sigma^2 = \sigma_b^2 = 1$, the $\gamma$-scale
   ANCOVA variance is 2.963. Running the manuscript's own
   `var_misspec_gls()`, the misspecified GLS sandwich variance exceeds
   2.963 for every assumed $\sigma_b^2 \le 0.21$ (peak 5.30 at 0.01).
   In the $R$ sweep, I computed the population ANCOVA variance under the
   same AR(1) truth used by `var_misspec_r()`. ANCOVA is more efficient
   than CS-assumed GLS for $\rho \ge 0.70$ (for example 0.44 versus 0.74
   at $\rho = 0.9$; 0.86 versus 1.01 at $\rho = 0.8$). As a check on
   my ANCOVA computation, correctly specified GLS under the same AR(1)
   truth (`var_gamma_ar1()`) is 1.12, 0.77, and 0.40 at
   $\rho = 0.7, 0.8, 0.9$, below ANCOVA as it must be. The 'peaks at
   5.3 against 8.9' sentence is therefore a comparison with the weakest
   competitor only. Remedy: add the ANCOVA curve to both figures,
   report the crossover regions, and restate the abstract and
   Discussion conclusions accordingly. Also report misspecified GLS
   relative to correctly specified GLS (at $\rho = 0.5$ the loss is
   only 1.713 versus 1.666), which is the more informative robustness
   measure.

2. **The asymptotic claims about $J_0 \to \infty$ and phase-mean
   sufficiency are wrong (verified).** Section 2.5, ANCOVA bullet: 'the
   resulting efficiency loss vanishes as $J_0 \to \infty$ since the
   run-in mean becomes a sufficient statistic'. Discussion paragraph 3:
   'the phase means approach sufficiency ... and the relative
   efficiencies of all three estimators converge toward one'. Using
   `var_gamma_matrix()` and `var_gamma_ancova()` at $(J_0, 2, 0)$,
   $\sigma_b/\sigma = 1$, the ANCOVA RE is 0.87, 0.73, 0.54, 0.42,
   0.36, 0.33, 0.32 for $J_0 = 1, 2, 4, 8, 16, 32, 64$. It decreases
   and appears to approach about 0.31. The averaged RE goes to zero.
   Increasing $J_1$ at $J_0 = 2$ also lowers both REs (ANCOVA 0.73 to
   0.44 as $J_1$ goes from 2 to 32). The reason is structural. The model
   has no random intercept (data are change from baseline, with
   $R = \sigma^2(I + J)$), and GLS recovers each subject's slope from
   the run-in visits. A run-in mean is not sufficient for that slope.
   The Discussion also says the gap is largest 'in small designs with
   few observations per phase', which the tables contradict. Remedy:
   delete both claims and replace them with the computed limits.

3. **The averaged change-score comparator is a level contrast that
   retains the random slope (verified numerically; interpretation
   inspected).** With run-in times $-J_0, \dots, -1$ and post times
   $1, \dots, J_1 + J_2$, the per-subject contrast $d_{ik}$ contains
   $b_i(\bar t_{\text{post}} - \bar t_{\text{pre}})$; at $(2,2,0)$
   this is $3 b_i$. Its $\gamma$-scale variance therefore grows without
   bound in $\sigma_b^2$ (8.9, 32.9, 201, 3201 for $\sigma_b/\sigma =
   1, 2, 5, 20$), while GLS stays below 2.86. The RE of 0.0009 and the
   factor-of-45 sample-size ratio are consequences of this choice, not
   of 'ignoring the correlation structure' in general. A practitioner
   with run-in data who wants a simple, fully prespecified analysis
   would use the subject-level change in OLS slope (treatment-period
   slope minus run-in slope) in a two-sample $t$-test, in the spirit of
   Frison and Pocock (1997). That summary removes $b_i$ exactly. Remedy:
   add the slope-change summary statistic as a fourth estimator, or
   justify why the level contrast is the relevant comparator and
   temper the language ('substantial', 'factor of roughly 45') in the
   abstract.

4. **No feasible-GLS evidence, although the paper is motivated by it
   (inspected).** The Introduction opens with the instability of
   estimated variance components. The Simulation section uses known
   components in `analyze_gls()`, so it reproduces the analytic
   variances with Monte Carlo noise (I confirmed agreement: empirical
   SD 0.213 versus analytic 0.208 at $(2,2,0)$, $m = 50$). The
   'misspecified GLS' arm uses a fixed wrong $\sigma_b^2$ with a
   model-based SE, which is a different question from REML estimation.
   Its powers (for example 0.71 versus 0.09 at $(0,2,0)$,
   $\sigma_b/\sigma = 5$, $m = 50$ in my 300-replicate rerun) are
   uninterpretable without size, as the authors concede. Remedy: fit
   REML GLS (for example `nlme::gls` or `mmrm` with Kenward-Roger
   degrees of freedom) and feasible ANCOVA at $m \in \{20, 50\}$, and
   report bias, empirical SE, size, and coverage. Without this the
   Simulation section adds little beyond the tables.

5. **The mean model that GLS exploits is never stated or stress-tested
   (inspected).** `build_design()` imposes linear trajectories, no
   intercept, a common run-in slope $\delta$ and post slope $\beta$ in
   both arms, and a linearly accruing effect. GLS uses all of this. The
   averaged and ANCOVA contrasts estimate $\gamma$ only after division
   by $c$, which also assumes linear accrual. Under a nonlinear
   trajectory or a non-linear treatment effect the three estimators
   target different estimands, and the comparison is not one of
   efficiency alone. Remedy: write the full mean model in Section 2,
   state the estimand, and add at least one mean-misspecification
   scenario (for example a plateauing effect).

6. **Sections 2.4 (SUR) and 2.5 (BLUP) are not part of the analysis
   (inspected).** The SUR subsection gives two equations with notation
   ($X_1$, $X_2$, $\alpha_2$, $\beta_{11}$, $\delta_j$) used nowhere
   else, and states that nothing is derived. The Discussion then says
   SUR 'offers a compromise between the averaged estimator and full
   GLS', which is unsupported. The BLUP subsection presents the BLUP of
   $b_i$ as a benchmark, but $\gamma$ is a fixed effect, and the
   relevant benchmark is the GLS BLUE that the paper already uses. The
   claim that the averaged estimator 'is optimal only when
   $V_i \propto I$' is also inaccurate. Here $R = \sigma^2(I + J)$ is
   never proportional to $I$, and the correct condition is Kruskal's
   (1968) column-space condition. Remedy: remove SUR to future work and
   recast 2.5 as a short note on GLS optimality.

7. **cLDA placement is inconsistent and unsupported (inspected).**
   Introduction: cLDA lies 'between the averaged estimator and GLS'.
   Discussion: it 'should fall between ANCOVA and GLS'. Neither is
   derived. Remedy: compute it (it is a constrained GLS and is easy
   with the existing machinery) or remove the ordering claims.

## 5. Minor comments

1. Introduction, paragraph 3: the Frison-Pocock ordering is misstated.
   The change score does not dominate the raw post-treatment
   comparison in general; it is more efficient only when the
   pre-post correlation exceeds 0.5 (Frison and Pocock 1992). ANCOVA
   dominates both.
2. Section 2.1: $C_{ij}$ in the Frost estimator is undefined. The
   variance formula $(\sigma^2 + 2\sigma_b^2 t^2)/t^2$ is correct for
   the per-pair scale (verified against `var_gamma_matrix(0,2,0,...)`
   and `var_gamma_frost()`), but the per-pair normalization ($m = 1$)
   used for all tabulated variances (2.157, 8.89, 5.30) is not stated
   anywhere.
3. Section 2.3: '$\rho_{\text{pre,post}}$ is large, that is, when
   $\sigma_b^2$ dominates' should note that the correlation is negative
   (run-in and post means load on $b_i$ with opposite signs); the
   $(1 - \rho^2)$ factor hides this.
4. Section 3.2 opening: 'The answer ... is that this holds in most
   cells' has an unclear referent. State that the gap exceeds 5% in 103
   of 115 cells.
5. Section 4.2 and the simulation: the 'compound symmetry' working
   model is $\sigma^2(I + J)$, a change-from-baseline transform of
   independent raw errors with correlation fixed at 0.5. It is not a
   CS model with a free correlation. The 'AR(1)' truth is likewise
   AR(1) on the raw scale. Say so.
6. `v_avg_ar1` builds `d_all` without the common-close visits; harmless
   at $J_2 = 0$ but wrong if the chunk is reused.
7. Section 6.1: the units of $\Delta = 0.25$ and the source of the
   MIRIAD variance components are not given in this paper. The table
   shows only the 15 lowest-variance designs; the abstract's 2.6 and 45
   ratios happen to fall in the shown rows (verified), but readers
   cannot see the eight omitted designs.
8. Section 6.2 is a placeholder ('we defer it to a revision'). A
   submitted paper should not contain this.
9. The simulation uses $z$ critical values throughout. For the two
   GLS arms the variance components are known, so $z$ is exact there.
   The averaged arm uses sample variances, so the remark about $t$
   versus $z$ applies to that arm only; say so.
10. The Proposition is stated for the population ANCOVA coefficient; the
    tables use the same. Say once, in Section 2.3, that the ANCOVA
    variance formula ignores estimation of $\phi$.
11. Bibliography: `ard2011` gives volume 21; the article is in
    volume 26, supplement 3, pages 369 to 377 (verified by search), and
    uses a non-standard `issue` field. `mallinckrodt2021` lacks volume
    and pages and lists 'and others'.
12. Data availability: the GitHub URL should be checked for public
    access before submission.

## 6. Missing and questionable references

| Location | Issue | Suggested source |
|---|---|---|
| Intro para 1; Discussion | Small-sample behavior of feasible GLS discussed without citation | Kackar RN, Harville DA. Approximations for standard errors of estimators of fixed and random effects in mixed linear models. *JASA* 1984;79:853-862. Kenward MG, Roger JH. Small sample inference for fixed effects from restricted maximum likelihood. *Biometrics* 1997;53:983-997. |
| Section 2.5 | Condition for an unweighted estimator to equal GLS | Kruskal W. When are Gauss-Markov and least squares estimators identical? *Ann Math Stat* 1968;39:70-75. |
| Section 2.1 | Run-in design variances | Frost C, Kenward MG, Fox NC. Optimizing the design of clinical trials where the outcome is a rate. *Stat Med* 2008;27:3717-3731 (already cited as `frost2008`; check that key points here). |
| Intro para 3; Major 3 | Slope-based summary statistics | Frison L, Pocock SJ. 1997 (already cited) should be used for a slope-change comparator, not only for the ordering. |
| Intro | Slope model versus MMRM in AD trials | Chen Y et al. A simulation study comparing slope model with mixed model repeated measure to assess cognitive data in clinical trials of Alzheimer's disease. *Alzheimers Dement (N Y)* 2018;4:46-53 (PMID 29955651; verify details). |
| Bibliography | `ard2011` volume | Ard MC, Edland SD. *J Alzheimers Dis* 2011;26(Suppl 3):369-377. |

## 7. Suggestions for strengthening the paper

- Add the subject-level slope-change $t$-test as the simple comparator
  (Major 3) and a slope-on-slope ANCOVA. Both are closed form with the
  existing `build_design()` machinery.
- Replace the known-components simulation with a REML-based one,
  including size and coverage (Major 4).
- Report a small set of misspecification results as RE relative to
  correctly specified GLS and to ANCOVA, not only to the averaged
  estimator.
- Give the asymptotic RE limits as $J_0 \to \infty$ and
  $\sigma_b/\sigma \to \infty$ in closed form; they are informative and
  easy to derive here.
- Show all 23 MIRIAD designs, perhaps in a supplement.

## 8. Scope of this review

Verified (executed): the 115-cell ordering and the count of 12 cells
with ANCOVA RE of at least 0.95; the $(2,2,0)$ RE range 0.81 to 0.64;
the $G$-sweep values 5.30 and 8.89; the $R$-sweep ranges and the
4.1- to 11.3-fold ratio; the MIRIAD ratios 2.64 and 45.3; the Frost
variance formula; the ANCOVA-versus-misspecified-GLS crossovers (Major
1); the RE trends in $J_0$ and $J_1$ (Major 2). I purled the manuscript
code and ran it with `nsim = 300` (not 1000), so my simulation numbers
differ from the rendered table; they were used only for qualitative
checks. The ANCOVA variance under the AR(1) truth is my own computation
using the package's formula and the manuscript's `Sigma_true`.

Inspected only: the proof of the Proposition (correct for population
$\phi$); the mean-model and estimand concerns (Major 5); the SUR, BLUP,
and cLDA passages. Not checked: Paper 1's MIRIAD parameter derivation;
the rendered PDF; the package test suite.

Literature searches run: run-in slope-change summary statistics versus
mixed models in AD trials (returned Wang et al. 2019, Frost et al.
2008, Chen et al. 2018); bibliographic check of Ard and Edland (2011).
The Frison-Pocock pre-post correlation threshold (Minor 1),
Kackar-Harville, Kenward-Roger, and Kruskal citations are from my own
knowledge and were not re-fetched.
