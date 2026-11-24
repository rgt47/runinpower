# Referee report: 'Optimal Allocation of Observations across Run-In, Treatment, and Common Close Phases in Longitudinal Clinical Trials'
*2026-11-18 15:57 PST*

Manuscript: `analysis/report/03-allocation/report.Rmd` (Paper 3 of the
`runinpower` compendium). Target venue assumed: *Statistics in Medicine*.
Line references are to the `.Rmd` source at `HEAD`.

## 1. Summary of the manuscript

The manuscript asks how a fixed budget of $J$ post-baseline visits should
be split across a run-in phase ($J_0$), a treatment phase ($J_1$), and a
common close phase ($J_2$). The criterion is the per-pair variance of the
treatment-effect estimator $\hat\gamma$ in a change-score random-slope
model, computed with the Woodbury machinery of Paper 1. The optimum is
found by exhaustive enumeration. The paper reports four claims: (a) the
optimal run-in count is zero in every configuration examined; (b) the
common close enters the optimum once $\sigma_b/\sigma$ exceeds a
budget-dependent crossover (0.81 at $J=3$ to 0.30 at $J=8$); (c) endpoint
replication reduces variance by up to 31 percent at $\sigma_b/\sigma=0.5$
and by at most 5 percent at $\sigma_b/\sigma=2$; and (d) a
pattern-mixture adjustment for monotone dropout following Frost, Kenward
and Fox (2008). It also includes a two-point non-equally-spaced example
from a different (raw-outcome) model.

## 2. Overall assessment and recommendation

**Recommendation: major revision.**

The manuscript has improved substantially since the 2026-06-13 review.
The TODOs are gone, the optimal-design literature is now engaged, and the
numerical claims in Sections 3 to 5 reproduce from the package code. The
remaining problems are of substance, however. The headline result (zero
run-in is always optimal) is an artifact of a single modeling choice, the
free pre-randomization slope $\delta$. When $\delta=\beta$ is imposed,
run-in allocations tie exactly with close-phase allocations (verified).
The paper presents this as a general design finding rather than a
consequence of that assumption. Second, the correlation formula in
Section 3.3 is wrong under the paper's own model, and the conclusion drawn
from it (constant in $J_0$) is false (verified). Third, the one-visit
crossover of Section 5 does not mark where the close phase enters the
optimum, contrary to the abstract (verified counterexample at $J=7$).
Fourth, Section 6 optimizes over a constraint set with one point. These
are fixable, but each touches a sentence of the abstract or Discussion.
In its present form the work fits a methods-applications venue
(*Statistics in Medicine*, *Contemporary Clinical Trials*) rather than a
top theoretical journal, because the results are numerical on a narrow
grid with no analytical characterization.

## 3. Significance and novelty

The three-phase partition with a pre-randomization slope parameter and a
post-treatment common close is not, to my knowledge, treated as an
allocation problem elsewhere. That is the genuine contribution. The
manuscript now positions itself against Atkinson and Donev (1992),
Fedorov and Hackl (1997), Mentre et al. (1997), and Tekle et al. (2008),
and correctly notes the $c$-optimality criterion.

Overlap and omissions:

- Ma and Wang (2023, *BMC Med Res Methodol* 23:72,
  doi:10.1186/s12874-023-01893-w) derive the optimal split of pre- versus
  post-treatment measurements under a fixed visit total. They report that
  repeating follow-up measurements is generally more advantageous than
  repeating baselines. This is the closest prior result to claim (a) and
  to Section 7, and it is not cited. (Found by search; abstract-level
  reading only.)
- The two-period linear mixed-effects model for run-in plus randomized
  data (Washington University group, about 2019) models run-in and
  randomized slopes jointly; the treatment of $\delta$ versus $\beta$
  there bears directly on Major comment 1. (Found by search; not opened.)
- Morgan, White and Frost (2023, *BMC Med Res Methodol*,
  doi:10.1186/s12874-023-02093-2) on sample size when treatment changes a
  rate of change. (Found by search; not opened.)
- The common close phase is structurally a randomized-withdrawal or
  delayed-start second period. The delayed-start/withdrawal literature
  (e.g., Liu-Seifert and colleagues; the 'two-period designs' chapter in
  *Clinical Trials in Neurology*) is relevant to the retained-effect
  assumption in Major comment 4 and is not cited.

## 4. Major comments

**1. The zero-run-in headline is driven by the free run-in slope
$\delta$ (Section 4, lines 363-385; abstract; Discussion, lines
873-893). Verified.**
`build_design()` gives run-in change scores their own fixed slope
$\delta$, separate from the post-randomization placebo slope $\beta$. I
re-implemented the variance with $\delta=\beta$ (one common fixed slope,
same $R$, $Z$ and $\gamma$ column). It matches the package exactly at
$J_0=0$. Under $\delta=\beta$ with $\sigma=t=1$, $\sigma_b/\sigma=1$, the
mirror allocations tie to machine precision: $(2,2,0)$ and $(0,2,2)$ both
give 1.22905; $(3,3,0)$ and $(0,3,3)$ both give 0.50560; $(4,4,0)$ and
$(0,4,4)$ both give 0.24926. The enumerator then returns run-in
allocations in many cells (e.g., $(3,3,0)$ at $J=6$). So the claim 'a
run-in visit always has a better use elsewhere' holds only when $\delta$
is free. Remedy: state the assumption in the abstract and Section 2;
report the $\delta=\beta$ variant alongside; discuss which is plausible
(e.g., regression to the mean at screening, practice effects, or
entry-criteria selection argue for a free $\delta$). The 'central
practical message' should be reframed as conditional on that choice.

**2. The correlation formula in Section 3.3 is incorrect (lines
301-315). Verified.**
Under the change-score model, $C_j = b_i t_j + e_j - e_0$ with
$t_{-J_0}=-J_0 t$. Hence
$\Cov(C_{-J_0}, C_l) = \sigma^2 - \sigma_b^2 J_0 l t^2$ and
$\Var(C_j)=2\sigma^2+\sigma_b^2 t_j^2$. The correlation is not
$\sigma_b^2 t^2/(2\sigma^2+\sigma_b^2t^2)$ and is not constant in $J_0$.
At $\sigma=\sigma_b=t=1$, $l=1$: the correlation is 0, -0.236, -0.348 for
$J_0=1,2,3$ (confirmed with `cov2cor()` on the package's
$R + Z G Z'$), against 0.333 from the stated formula. The sentence
'diminishing returns ... arise from the information matrix structure, not
from declining correlation' therefore rests on a false premise. Remedy:
replace with the correct expression and rewrite the paragraph.

**3. The one-visit crossover does not characterize when the close phase
enters the optimum (Section 5, lines 437-455; abstract lines 38-41;
Discussion lines 895-906). Verified.**
The crossover in Table `common-close-crossover` compares $(0,J-1,1)$ with
$(0,J,0)$. The objective is not convex along this direction. At $J=7$,
$\sigma_b^2=0.1$ ($\sigma_b/\sigma=0.316$, below the $J=7$ crossover of
0.336): $V(0,7,0)=0.24762$, $V(0,6,1)=0.25146$, yet $V(0,5,2)=0.24129$.
The full optimizer correctly returns $(0,5,2)$ (Table `optimal-grid`).
So the close phase enters the optimum below the reported crossover. The
abstract's 'enters the optimal design once $\sigma_b/\sigma$ exceeds a
budget-dependent crossover' is therefore inaccurate. Remedy: compute the
threshold at which $\min_{J_2\ge1} V$ falls below $V(0,J,0)$, report it,
and label the existing table as the single-swap threshold.

**4. The common close phase carries the treatment contrast directly, and
this rests on a full-retention assumption (Section 5, lines 389-391;
`R/design.R`). Inspected.**
The text says the close phase contributes 'without contributing to the
treatment comparison directly'. In `build_design()` the $\gamma$ column
equals $J_1$ in every close-phase row, so each close visit observes the
accrued treatment difference directly. That is, it assumes a purely
disease-modifying effect that is fully retained after stopping, with
parallel slopes thereafter. Under a symptomatic or partially washing-out
effect the close-phase contribution would change, possibly reversing
claim (b). Remedy: correct the sentence, state the retention assumption,
and add a sensitivity analysis with a decaying close-phase effect. Cite
the delayed-start/withdrawal literature.

**5. Section 6 optimizes over a single point (lines 459-488). Verified
(algebra).**
With two time points, $t_1+t_2=0$ and $t_1^2+t_2^2=1$ force
$t_1=-t_2=1/\sqrt2$ and $t_1t_2=-1/2$. The displayed variance is then the
constant $2\sigma^2+2\sigma_b^2$. There is nothing to minimize, and the
'maximally separated' conclusion is not a result. The model is also
different from the rest of the paper, as the text concedes. The
Discussion (lines 915-919) nevertheless draws a design recommendation
from it. Remedy: delete the section, or replace it with a genuine
change-score computation over free within-phase times.

**6. Discussion overgeneralizes the replication-versus-run-in comparison
(line 935-936). Verified.**
'Below $\sigma_b/\sigma=1$, replication won at every budget we examined'
is false. Only 0.5 was examined in Section 7. At 0.75 run-in wins from
three extra measurements (1.53 versus 1.70); at 0.9 it wins from two
(2.05 versus 2.25). Remedy: restrict the statement to 0.5 or report the
crossover in extras as a function of $\sigma_b/\sigma$.

**7. The dropout and numerical-example sections do not deliver what they
promise (Sections 8-9, lines 745-869). Inspected and verified.**
(a) The dropout table uses $(J_0,J_1,J_2)=(2,2,1)$ in variables named
`r_opt`, `k_opt`, `f_opt`. Under the paper's own result this is not
optimal: at $J=5$ the AD optimum $(0,3,2)$ needs $N=50$ per group against
$N=104$ for $(2,2,1)$ (verified). (b) Section 9 promises a comparison for
$J=4,5,6$ 'with and without dropout'; the code computes only $J=5$
without dropout. (c) Chunk `ad-optimal` has a `fig.cap` describing a
scatter of points, but emits a table. Remedy: use the optimal allocation
in Section 8, deliver or drop the $J=4,6$ and dropout comparison, and fix
the caption.

**8. Endpoint replication conflates visit-level and measurement error
(Section 7, lines 502-522). Inspected.**
The model divides the whole residual $\sigma^2$ by $n_{\text{rep}}$. In the
paper's own AD parameterization, $\sigma^2=0.3338+0.0025$, where 0.3338
is between-visit variation and 0.0025 is between-scan error (chunk
comments, lines 746-747). Replicate scans days apart would average only
the 0.0025 component. The 31 percent figure thus applies only if all of
$\sigma^2$ is pure measurement error. Remedy: split $\sigma^2$ into a
replicable and a non-replicable component and recompute; at the MIRIAD
values the gain would be negligible.

**9. The introduction's diminishing-returns claim is not supported by the
paper's own Table 1 (lines 94-101). Verified at one setting.**
At $J_1=2$, $\sigma_b/\sigma=1$, the marginal reductions are 0.176,
0.667, 0.512, 0.318, ... The third exceeds the first, and the first two
account for 39 percent of the total over eight run-in visits. 'Most of
the attainable variance reduction is recovered by the first two' may
hold in Paper 1's Figure 1 parameterization, but Table 1 here shows
otherwise. Remedy: cite the setting where it holds, or rephrase.

## 5. Minor comments

1. $\Var_1(\hat\gamma)$ is used (line 166) without definition in this
   paper; define 'per-pair' variance.
2. Abstract: 'at most 5%' at $\sigma_b/\sigma=2$; the computed value is
   5.1 percent (verified). Say 'about 5 percent'.
3. Line 661: the quoted variances (2.73, 2.82, 2.16, 2.63, 1.64, 2.57)
   are hard-coded in prose. They reproduce (2.63 is 2.625 rounded half
   up), but should be inline R expressions so they track the code.
4. Section 2.2 ('Fixed total duration') is equivalent to Section 2.1
   under equal spacing and is never solved. Merge or drop.
5. Line 287-290: the Frison and Pocock (1992) attribution. Their result is
   that ANCOVA with one baseline is never less efficient than the
   post-only analysis; it is the change-score analysis that loses power
   when $\rho<0.5$. Suspected misattribution; check the source.
6. Line 494-495: 'Winkens et al. 2005' typed as text; use
   `@winkens2005`.
7. Line 942-945: the AR(1) remark says the optimum shifts toward 'fewer
   and more closely spaced run-in observations', but the optimum already
   has none. Rephrase.
8. Bold sentence at lines 291-294 and the bold 'Scope.' label are
   decorative; remove.
9. `var_gamma_replicated()` contains dead code (an unused `R` matrix and
   an `if/else` with identical branches). Not a correctness issue.
10. Bibliography: `goulet2019` and `nash2021` use `issue` rather than
    `number`, which BibTeX styles ignore.
11. 'Numerical examples' contains a single subsection; consider merging
    into Section 4.
12. All results use $t=1$ and $\sigma^2=1$; state that $V$ scales as
    $\sigma^2/t^2$ times a function of $\sigma_b t/\sigma$ (if true), so
    the grid is general.

## 6. Missing and questionable references

| Claim location | Issue | Suggested source |
|---|---|---|
| Sec. 4, Sec. 7 | Prior result on pre/post visit allocation under fixed total | Ma W, Wang M. The optimal pre-post allocation for randomized clinical trials. *BMC Med Res Methodol*. 2023;23:72. doi:10.1186/s12874-023-01893-w |
| Sec. 2, Major 1 | Joint modeling of run-in and randomized slopes | Two-period linear mixed-effects model for run-in designs (Washington University, ca. 2019); citation to be confirmed |
| Sec. 5, Major 4 | Retained effect in a post-treatment period | Delayed-start / randomized-withdrawal design literature (e.g., Liu-Seifert H et al.); citation to be confirmed |
| Sec. 1 | Sample size for rate-of-change trials | Morgan KE, White IR, Frost C. *BMC Med Res Methodol*. 2023. doi:10.1186/s12874-023-02093-2 |
| Lines 287-290 | Attribution of a power loss to ANCOVA | Frison and Pocock (1992), recheck; possibly cite for change-score analysis instead |

## 7. Suggestions for strengthening the paper

- Report results under both $\delta$ free and $\delta=\beta$, and frame
  the allocation recommendation by which applies.
- Seek an analytical sign condition for $V(0,k,f+1)-V(0,k+1,f)$; the
  Woodbury form with a rank-one $Z$ should make this tractable.
- Add a decaying close-phase effect and an unequal-spacing computation in
  the change-score model.
- Add tinytest checks that the allocation tables reproduce (structural
  checks only exist now).

## 8. Scope of this review

Verified (executed in R 4.4 with `pkgload::load_all()` on the package):
Table `optimal-grid` (all cells $J_0^*=0$; no $J_0>0$ optimum on a wider
scan of $J=2..10$ and nine ratios); the anomaly band (0.533, 1.508); the
crossover values (0.806 to 0.295); the free common close always reducing
variance on the stated grid; the replication reductions (30.8 percent and
5.1 percent); the replicate-versus-run-in values; the dropout sample sizes
(104, 128, 160, 204); the $J=5$ AD ranking; the $\delta=\beta$ variant;
the correlation values; the $J=7$ counterexample. Algebraically verified:
Section 6 constraint degeneracy. Inspected: model structure in
`R/design.R`, `R/variance.R`, `R/replicated.R`, `R/covariance.R`,
`R/power.R`, `R/allocation.R`; bibliography keys (all present).
Not checked: the Mathematica notebook behind Section 6; Papers 1, 2 and 4
beyond the cross-references; the rendered PDF; the content of the cited
papers beyond titles (except where noted).

Literature searches run (web): 'optimal pre-post allocation randomized
clinical trials number of baseline and follow-up measurements'; 'run-in
period baseline slope efficiency trial design rate of change optimal
number of visits mixed model'; 'delayed-start design randomized
withdrawal disease-modifying slope common close period design efficiency'.
No PubMed tool search was run.

Verification scripts: scratch files `verify.R`, `verify2.R`, `verify3.R`
(not committed).
