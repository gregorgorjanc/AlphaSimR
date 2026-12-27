# Phenotype observation models: review plan and prototype

## Review and way forward (2026-12-20)

This section supersedes the 2026-10-24 plan below where they differ. The
older plan stays as a record. Nothing in this section is implemented yet.

### Status

- `upstream/devel` was merged into `observationModels` (merge `d8be8cef`).
  PR 402 was not needed. The prototype is still uncommitted on top of the
  merge. A backup from before the merge is in
  `worktree-backups/observationModels-20261220-124926/`.
- After the merge, the pages of `setPhenoModel`, `getPhenoModel` and
  `clearPhenoModel` were converted to upstream's `@section Arguments:` and
  `\describe{}` form, which `test-SimParamDocs.R` enforces. The help was
  regenerated with roxygen2 8.1.1. Regenerate it with the pinned 8.1.2
  before committing.
- Full suite: 1021 tests and 12,788 assertions, with 0 failures and 31
  skips. `test-phenoModels.R` has 17 tests and 255 assertions, all passing.

### The goal, restated

A user declares, per trait and at the founders, a GLM-like phenotype model:
a distribution, a link and parameters given in terms they know. Phenotypes
are then generated automatically. The user should not have to work out
which latent parameters give the intended observed mean, variance and
heritability. Both observed and latent values should be accessible.

The prototype does this for the **mean** only. Most of the expertise
needed is in the **variance**: the latent `var` of `addTrait*` and the
latent `varE` set the observed variance and heritability nonlinearly.

### Review findings (checked numerically against the prototype)

| # | Finding | Measured |
|---|---|---|
| 1 | Mean calibration assumes normally distributed founder genetic values. The exact founder value, `log(mean(exp(g_i)))`, is just as cheap. | Poisson with target mean 10, 2 QTL per chromosome plus dominance: founder expected mean 8.44 |
| 2 | `includeVarE=FALSE`, the default for sampling distributions, silently ignores a configured `varE`. | `setVarE(h2=0.3)` then a Poisson model: varE 0.23 is stored and unused |
| 3 | A later `setVarE` silently makes a calibration out of date. | Lognormal with target mean 10, then `setVarE(2)`: mean phenotype 22.9 |
| 4 | The latent variance determines the observed scale. This is where the expertise is still needed. | Poisson with mean 10 and latent var 1: observed variance 156, observed h2 about 0.63, latent h2 1 |
| 5 | `reps` has no effect for sampling distributions. | Poisson variance 19.9 with reps=1 and 19.2 with reps=100 |
| 6 | With models registered, `hybridCross` applies `finalizePheno`; without models it does not. | Found by reading `R/hybrids.R` |

### Proposed way forward

**A. Fix the foundation.**
- Calibrate exactly from the founders' genetic values, integrating over E
  numerically, without drawing random numbers.
- Keep a single `varE` store and remove `includeVarE`; `varE=0` means no
  Gaussian error (as in section 2 of the 2026-10-24 plan).
- Warn in `setVarE` and `rescaleTraits` when a calibrated model goes out of
  date.
- Refuse `reps` other than 1 for sampling distributions until its meaning
  is defined (see the E section below).
- Make `hybridCross` consistent about `finalizePheno`.

**B. Accept observed-scale targets.** For example:

```r
SP$addTraitA(nQtlPerChr=100)                       # genetic architecture only
SP$setPhenoModel("eggs", dist="poisson", mean=10, h2=0.2, var=30)
SP$setPhenoModel("disease", dist="binary", p=0.1, h2=0.3, scale="liability")
```

- At the founders, solve for the offset or thresholds, the latent VE and,
  when `var` or `cv` is given, the latent VA through `rescaleTraits`.
- Compute the founders' observed mean, VP and VA from their actual genetic
  values, integrating over E. Observed-scale VA uses Psi-scaling
  (de Villemereuil et al. 2016, *Genetics*, QGglmm), with
  `Psi = E[dmu/deta]`, which is `E[mu]` for a log link. Binary threshold
  traits use Dempster and Lerner (1950); lognormal has closed forms.
- Give an error, with the reason, for targets that cannot be reached. For
  example, Poisson noise alone caps the observed h2 that is possible.
- Because it may rescale VA, run it before populations exist, as
  `setSexes` does, or with `force=TRUE`.
- Specifying latent parameters directly (`offset`, `threshold`, `shape`,
  `size`) keeps working. Both routes store the same model.

**C. Report the observed scale.** `getPhenoModel()`, or a small
`phenoModelSummary()`, gives the founder values each model implies: observed
mean, VP, VA, observed h2 and latent or liability h2. Then a latent
specification is no longer opaque.

**D. Store latent values in a new slot.** The proposed name is
`@latentPheno`, with an accessor `latentPheno(pop)`. `@latent` alone is
ambiguous, because `gv` is latent too.
- It holds `gv + GxE + E` for every trait, without the offset, so that
  `latentPheno - gv` is E. For default Gaussian traits it equals `pheno`
  before `finalizePheno`.
- What exactly it holds depends on whether the trait uses the transform
  or the sample approach, which is still open (see "Transform and sample
  approaches" below).
- The extra memory is one more nInd x nTraits matrix. The code cost is in
  the 11 R files that touch `@pheno`: validity checks, `[`, `mergePops` and
  `c()`, `HybridPop` and partial `setPheno`. The accessor needs a `.hasSlot`
  fallback for Pops saved before the change.
- Rejected: storing it in `@misc`, which `mergePops` drops when populations
  do not carry the same elements.

**E. Later.**
- More terms in the linear predictor: `fixEff`, permanent environment and
  maternal effects (the whiteboard's "future + other").
- A user-supplied sampler, `dist=function(mu, ...)`, as on the whiteboard.
- Observed-scale `genParam`. Observed-scale VA depends on the population it
  is computed for, so it should share the `refPop` design of the
  bv-across-pops work.

Order: A, then D, then B with C, then the vignette (the outline in
section 6 of the 2026-10-24 plan still applies).

Open decisions:
1. The slot name.
2. Whether observed-scale targets may rescale the latent VA of `addTrait*`
   (recommended: yes, before populations exist).
3. The default scale of `h2` for binary traits (recommended: liability).

### Transform and sample approaches: what E is, and where residual variation comes from

The models the prototype supports produce phenotypes in one of two ways,
and the two get their non-genetic variation from different places. This
section sets out the difference, because it decides what "latent",
"varE", "h2", `reps` and `latentPheno` mean for each distribution. The
documentation and the API should use these two names.

#### The two approaches

**Transform approach.** Draw the whole latent phenotype, then map it to
the observation with no further randomness:

```r
l = gv + gxe + E          # E ~ N(0, varE), correlated across traits by corE
y = h(l + offset)         # identity, exp(), or cut(l, threshold)
```

Gaussian, lognormal and threshold (binary or ordered categorical) models.
**All** non-genetic variation is E: E is *the* residual. Without E
(`varE = 0`), the phenotype is a deterministic function of the genotype:
every individual with the same genetic value gets the same category.

**Sample approach.** Build a linear predictor, then draw the observation
from a distribution with that mean:

```r
eta = gv + gxe + E + offset         # E optional: varE = 0 gives a "pure" GLM
y   = rdist(n, mu = h^-1(eta), ...) # rpois, rbinom, rgamma, rnbinom
```

Poisson, binomial and Bernoulli, gamma and negative binomial models. The
distribution supplies its own residual: Poisson counting noise, binomial
noise, or gamma and negative binomial dispersion. E is an **optional,
second** residual on top of it, which the GLMM literature calls
overdispersion or an observation-level random effect. Even with
`varE = 0`, a Poisson phenotype is random given the genotype.

#### Each distribution, classified

| `dist` (link) | Approach | Observation step | Residual from | Role of E | Without E | Also written the other way? |
|---|---|---|---|---|---|---|
| gaussian (identity) | transform | `y = l` | E | the residual | `y = gv`, deterministic | yes: `y ~ N(eta, varE)` |
| lognormal (log) | transform | `y = exp(l)` | E | the residual | deterministic | yes: `rlnorm(meanlog=eta, sdlog=sqrt(varE))`, the whiteboard's `meanlog`/`sdlog` |
| categorical, binary threshold (probit) | transform | `y = cut(l, threshold)` | E | the residual | deterministic category | yes: cumulative probit or Bernoulli-probit (see below) |
| binomial or Bernoulli (probit) | sample | `rbinom(size, Phi(eta))` | binomial draw | extra | still random | yes: threshold with residual variance `1 + varE` |
| binomial or Bernoulli (logit, cloglog) | sample | `rbinom(size, h^-1(eta))` | binomial draw | extra | still random | only with a non-Gaussian latent residual: logistic for logit, Gumbel for cloglog |
| poisson (log) | sample | `rpois(exp(eta))` | Poisson draw | extra (Poisson-lognormal) | still random | no |
| gamma (log) | sample | `rgamma(shape, scale=mu/shape)` | gamma dispersion | extra | still random | no |
| negbinomial (log) | sample | `rnbinom(mu, size)` | NB dispersion | extra | still random | no |

In the "written the other way" forms of the transform rows, `eta` leaves
out E, because the distribution's variance (`varE`, `sdlog`) takes its
place. Writing the same model both ways must not count E twice.

The last column shows that the split is not really about the distribution.
It is about whether the distribution's own residual is a **Gaussian
residual on the latent scale**. If it is, it can be drawn as E and the
transform approach applies; if it is not, only the sample approach exists.

**How the prototype encodes the split.** `applyPhenoModel` has a transform
branch (gaussian, lognormal, categorical) and a sample branch (the rest).
The default of `includeVarE`, TRUE for the first three and FALSE
otherwise, is the approach in disguise: E is the residual in the transform
approach and an extra in the sample approach. Removing `includeVarE`
(proposal A) means this choice must instead be made visible through the
default `varE` of each approach (see the consequences below).

#### Where the two approaches give the same model

For binary and ordered categorical traits, the two approaches are one
model written two ways:

- Bernoulli with a probit link and no E: `y ~ Bernoulli(Phi(g - t))`. This
  is exactly a threshold model with liability `g + e`, where
  `e ~ N(0, 1)`, cut at `t`. The probit draw *is* sampling a
  unit-variance latent residual and cutting.
- Bernoulli-probit **with** Gaussian E of variance vE is the threshold
  model with residual variance `1 + vE`. Checked by simulation
  (2 million individuals, latent genetic variance 0.5, vE 0.7, threshold
  0.8): P(y=1) was 0.2949 for the threshold model and 0.2944 for
  Bernoulli-probit with E; cor(y, g) was 0.3611 and 0.3598.
- Bernoulli-logit is a threshold model with a logistic residual, of
  variance `pi^2/3`. Cumulative-probit ordered models are threshold
  models with several cut points.

The two forms give the same distribution of observations. They differ in
what is explicit. In the transform form, the residual is drawn, can be
stored, and can be correlated with other traits through `corE`. In the
sample form, it is implicit in the probability and independent across
traits.

**Poisson has only the sample form.** Counting noise is not a function of
a Gaussian residual that could be added to `eta`. Adding Gaussian E to
`log(lambda)` gives a Poisson-lognormal, which is overdispersed and keeps
its Poisson noise. It does not replace the Poisson noise. This is the
asymmetry behind the confusion: for threshold traits, "construct the full
latent and cut it" (transform) and "sample from probabilities" (sample)
are interchangeable; for Poisson, gamma and negative binomial only the
sample approach exists.

#### Unifying the two: the inverse-CDF form

Every model, in either approach, can be written as a deterministic
function of the linear predictor and one uniform latent variable U:

```
y = F^-1(U | mu = h^-1(eta)),   U ~ Uniform(0, 1)
```

- Threshold (transform): `U = Phi(e / sd(e))`, which is the latent
  residual itself.
- Poisson (sample): `y = qpois(U, lambda)`. Checked by simulation: this
  gives the same mean and variance as `rpois` (3.489 and 11.35 against
  3.489 and 11.37 with 1 million draws).

In this form every model is a transform of `(eta, U)`, which makes several
things possible:

- **Complete latent storage.** Storing `eta` and U for every trait
  recovers y exactly for every distribution. Storing `eta` alone recovers
  y only in the transform approach.
- **Correlated observation noise across traits.** Draw correlated Gaussian
  `z`, set `U = Phi(z)` and apply each trait's `F^-1`. This is a Gaussian
  copula. It would extend `corE` to the sample approach, whose traits today
  get independent sampling noise, so their observed residual correlations
  are attenuated.
- **The cost.** It uses a different stream of random numbers from `rpois`
  and its relatives (seeded results change), and `qpois` and the other
  quantile functions are slower than the samplers.

#### Consequences to settle before implementing B and D

- **Meaning of `latentPheno`.** In the transform approach it is the full
  latent phenotype, or liability, and determines y. In the sample
  approach, `eta` minus the offset does not determine y. Options:
  (a) store `eta` for all traits and document the difference;
  (b) also store U, or a residual defined by it;
  (c) move binary and ordered traits to the transform approach (draw the
      liability residual explicitly, then cut), so their latent value is
      complete, and leave only count and continuous models in the sample
      approach.
  Option (c) seems natural for binary traits, because of the equivalence
  above. Option (b) is the general solution.
- **Default `varE`.** The transform approach needs `varE > 0`, or
  phenotypes are a deterministic function of genotype. The sample approach
  defaults naturally to `varE = 0`, the "pure" GLM.
- **Latent-scale h2.** In the transform approach it is `VA / (VA + VE)`.
  In the sample approach the denominator must include the
  distribution-specific latent variance (Nakagawa and Schielzeth 2010 and
  2017). That is 1 for probit, `pi^2/3` for logit, and about
  `log(1 + 1/lambda)` for Poisson with a log link. Otherwise latent h2 is
  1 whenever `varE = 0`, as seen in finding 4.
- **`reps`.** In the transform approach, dividing the variance of E by
  `reps` gives the mean of `reps` records that share the genetic value. In
  the sample approach, the corresponding operation averages, or sums,
  `reps` independent draws. A mean of Poisson counts is no longer an
  integer, and a sum of Bernoulli draws is binomial. Each distribution
  needs a defined meaning before `reps` other than 1 is accepted.
- **Correlations across traits.** `corE` acts only on E. In the transform
  approach that is all the residual noise; in the sample approach it is
  only the extra part. Mixed-trait examples must state which noise is
  correlated. The copula form above is the possible extension.
- **API language.** The help and the vignette should name the approach of
  every distribution, as in the table above, so that users know whether
  `varE` is the residual or an addition to it. `getPhenoModel()` could
  report it as an `approach` element.

## Review plan (2026-10-24)

The plan below is proposed work for review. The fundamentals after the plan
describe the current prototype, including its `includeVarE` argument and
Gaussian approximation for calibration. The proposed error interface and
empirical-founder calibration have **not** been implemented yet.

### Current work

- Work is isolated in the `observationModels` branch of the observation-model
  worktree. `upstream/devel` was fetched and merged (merge `2ab553ee`).
- `SimParam$setPhenoModel()`, `getPhenoModel()`, and `clearPhenoModel()` store
  one observation specification per trait. Supported distributions are
  Gaussian, lognormal, Gamma, categorical, binomial, negative binomial, and
  Poisson, with a deliberately limited set of valid links.
- Models affect phenotypes only. Genetic values, breeding values, locus
  effects, and existing genetic summaries keep their original meaning.
- The model list stays aligned with traits when adding, removing, or replacing
  traits. A `NULL` entry means Gaussian identity and preserves the classical
  path, including seeded results. Replacing a trait resets its model.
- Population creation and `setPheno()` apply the models, including selected
  traits, MultiPop, HybridPop, and the existing `finalizePheno` hook.
- `mean` targets the founder observed expectation; `offset` is an additive
  predictor shift. Category probabilities use `p`. Calibration currently
  assumes Gaussian founder values, is deterministic, and stays fixed until
  explicitly requested again. The two means are not silently added.
- Added helpers have ordinary names (`phenoModelTraits`, `makePhenoModel`,
  `applyPhenoModel`, etc.), without leading dots. Existing `as*` functions
  retain their public behavior.
- Tests already cover distributions, calibration, lifecycle/alignment,
  partial phenotyping, covariance, hooks, GxE, compatibility, and sampling
  moments. This review pass adds the Gaussian-only heritability checks and
  regression tests described below. The new vignette is still to be written.
- Validation for this review pass: 512 focused assertions passed with no
  failures, warnings, or skips. Package coverage exercised all 12 instrumented
  expressions in the new heritability guard. Roxygen help was regenerated
  using the pinned version. A full package/vignette/site check was not rerun
  for this limited change; those checks remain in the implementation plan.

### 1. Agree on the generative model and variance meanings

For individual `i` and traits `j`, retain the genotype-derived vector `G_i`.
Draw one joint Gaussian error vector `E_i ~ MVN(0, R)` and form
`eta_ij = G_ij + GxE_ij + E_ij + offset_j`. Conditional sampling distributions
then generate observations independently given this vector. Genetic
relationships and cross-trait genetic covariance arise from the existing
trait model; they are not replaced with newly sampled Gaussian genetic values.

| Observation model | How an observation is generated | Meaning of additional variation |
|---|---|---|
| Gaussian identity | `Y = eta` | `R` supplies observation error |
| Lognormal | `Y = exp(eta)` | `R` supplies Gaussian log-scale error; no second draw |
| Ordered categorical, including binary | Threshold `eta` | `R` supplies liability error; no second draw |
| Bernoulli/binomial | Sample with inverse-link probability, `size` trials | Binomial sampling plus any Gaussian predictor error |
| Poisson | Sample with mean `exp(eta)` | Poisson sampling plus any Gaussian log-rate error |
| Gamma | Sample with mean `exp(eta)` and `shape` | Conditional variance `mu^2/shape`, plus predictor heterogeneity |
| Negative binomial | Sample with mean `exp(eta)` and `size` | Conditional variance `mu + mu^2/size`, plus predictor heterogeneity |

This distinguishes correlated Gaussian predictor errors from distribution
sampling variation. They cannot share an unspecified single "error variance."
Neither `R` nor the genetic covariance matrix generally equals an
observed-scale covariance matrix after a nonlinear mapping.

A probit Bernoulli draw already implies a unit-variance latent residual.
Adding `E` to that predictor adds further variation. It must not be presented
as the same multivariate threshold model with residual covariance `R`:
independent Bernoulli draws add an independent latent residual component.
Use explicit binary threshold phenotypes for the liability-based mixed-trait
example, and explain Bernoulli sampling separately.

### 2. Make setPhenoModel the configuration entry point

Recommended interface change, subject to this review:

- Add optional `varE`, `h2`, and `H2` arguments to `setPhenoModel()`, accepting
  at most one per call. The latter two apply only to Gaussian identity models.
  Keep `setVarE()` as a supported way to configure error for all traits,
  including the full Gaussian covariance matrix or `corE`.
- Keep exactly one live Gaussian error specification, `SP$varE`. The model
  must not store a second independently mutable variance. Stored calibration
  references are historical metadata, not live settings.
- Replace `includeVarE` with explicit variance semantics: `varE=0` means no
  Gaussian predictor error. A positive configured value is used. This removes
  the current possibility of silently ignoring a configured `SP$varE` value.
- When `varE` is omitted, retain an existing finite setting. If none is set,
  initialize it to zero for conditional sampling distributions. For Gaussian,
  lognormal, and threshold models, leave error unspecified until explicitly
  configured; calibration requiring it must explain what is missing. Preserve
  the classical behavior of traits whose Gaussian error is still unset.
- Switching distributions must not silently reset an existing variance or
  recalibrate the other traits. Documentation must show `varE=0` explicitly
  when a pure conditional Poisson/binomial/Gamma model is intended.
- Stage and validate the model, variance update, covariance, and calibration
  before committing any changes. A failed call leaves all SP settings intact.

For a scalar variance update inside an existing covariance matrix, recommend
preserving the other variances and the existing defined correlations, and
rescaling the affected covariance row/column. Setting a variance to zero
zeros that row/column. Increasing it from zero starts with zero cross-trait
covariances unless the user supplies a full covariance/correlation update.
Validate symmetry, nonnegative variances, and positive semidefiniteness;
allow a valid singular matrix. Put this logic in one shared implementation.

`setPheno()` remains the operation that generates new records. Its `varE`
override is temporary and does not modify SP or recalibrate its models.
`setVarE()` configures future generation of phenotypes; it does not regenerate
phenotypes in already existing population objects. Calling `setPheno()` does.

Keep the existing `reps` meaning in this phase: it scales Gaussian error
variances (and associated covariance by the corresponding standard-deviation
factors). It does not average independent Poisson, binomial, or Gamma records.
Explain this prominently rather than promising observed-record replication.
A more general observation/replication design is separate future work.

### 3. Restrict heritability now; defer scale conversions

Implemented in this review pass:

- `setVarE(h2=...)` and `setVarE(H2=...)` reject any non-Gaussian trait.
- `setPheno(h2=...)` and `setPheno(H2=...)` check only selected traits.
  Gaussian subsets of mixed populations remain usable.
- Explicit Gaussian models with `includeVarE=FALSE` also reject these requests:
  a heritability-derived residual variance would otherwise be ignored.
- Checks run before mutation or random draws. Default Gaussian traits retain
  the previous behavior. The checks concern registered models; an arbitrary
  user `finalizePheno` transformation cannot be inferred or validated here.

Apply the same rule to the proposed `setPhenoModel(h2/H2=...)` interface.
If a user first derives Gaussian `varE` from heritability and subsequently
switches to a non-Gaussian model, the retained numeric variance is an
underlying variance, not a promise that the old heritability still holds.

Later, define and implement underlying/observed `VarG`, `VarA`, `VarE`,
phenotypic variances/covariances, `h2`, and `H2` with explicit population,
environment, replication, and category-coding conventions. Keep this outside
the present implementation. See
[Notes_on_latent_vs_obs_genParam.md](Notes_on_latent_vs_obs_genParam.md).

### 4. Make the founder mean promise precise

Keep `addTrait*(mean=mG)` for the underlying genetic mean, `setPhenoModel(mean=M)`
for a founder observed expectation, and `offset=a` for a direct shift.
For Gaussian identity, `mean=M` solves `a=M-mG`; `offset=a` gives `mG+a`.
Use category probabilities `p`, not a mean of arbitrary category codes.
For binomial counts, the target mean is a count; divide by `size` to obtain
average success probability.

**Recommendation for review:** make calibration against the actual founder
genetic values the default, integrating over Gaussian error without sampling.
Retain the normal approximation as an explicitly labeled option if it is
useful, rather than presenting it as exact for finite-locus founders.

For a log mapping, equally weighted founder values `g_i`, a reference
Gaussian error variance `vE`, one replicate, and the central GxE environment:

```
a = log(M) - log(mean(exp(g_i))) - vE/2
```

Compute the log-mean-exp stably. This makes the expected mean over those
founders equal to `M` for Poisson, Gamma, negative binomial, and direct
lognormal observations (up to numerical precision). It does not guarantee
that one sampled population has exactly that mean. Do not rescale generated
counts or regenerate observations until a target happens to be reached.

For binomial, integrate the inverse-link probability over Gaussian error for
each founder and solve for the fixed offset. For categorical models, solve
mixture-CDF thresholds for cumulative target probabilities. Use bounded-memory
integration and explicit tolerances. At zero residual variance, finite founder
liabilities may have ties and only discrete attainable category frequencies;
report unattainable targets rather than silently splitting tied liabilities.

The normal approximation remains useful for explanation: with total underlying
variance `v`, log-scale observations have

```
M = exp(mG + a + v/2)
Var(lognormal phenotype) = M^2 * (exp(v) - 1)
```

Thus an offset can target a mean but does not independently target a variance.
To target both `M` and `V` under this approximation requires
`v=log(1+V/M^2)` and, with independent G and E, a nonnegative
`vE=v-varG`. A requested variance below the genetic contribution is infeasible.
For actual finite-founder calibration, calculate the first and second
exponential moments instead of claiming these Gaussian formulas are exact.
The initial API should not promise a general observed-variance solver.
The formulas and mean/median distinction follow the
[R lognormal documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Lognormal.html).

Likewise, Gamma `shape` controls conditional dispersion, not total observed
variance; Poisson marginal variance need not equal marginal mean when its
rate varies among individuals. Every example must distinguish conditional
moments, founder expected moments, and sampled moments.

### 5. Explain what changes across generations

The founder target, calibration reference, offset, thresholds, shape, and
size remain fixed unless explicitly reset. Allele frequencies, underlying
genetic means/variances, phenotype means/variances, prevalence, and observed
correlations can change under selection, drift, mating, and environmental
changes. They are population properties, not immutable base settings.

Do not recenter each generation or automatically recalibrate after
`rescaleTraits()`, `setVarE()`, or founder replacement. Explicitly changing
Gaussian error can change the observed mean under a nonlinear mapping even
when the genetic mean does not change. The target stored in a model is a
historical calibration request, not the current achieved mean.

Show a short multigeneration example with unchanged model parameters and a
table/plot of changing genetic means/variances and phenotype means/prevalences.
Then show what an explicit recalibration changes, and explain that it defines
a new observation setup rather than preserving the original one.

### 6. Write the phenotype-model vignette and connect the traits vignette

Add `vignettes/PhenotypeModels.Rmd` as a packaged vignette, following the
explanatory prose, executable examples, `rmarkdown::html_vignette` setup,
chunk conventions, and shared `inst/REFERENCES.bib` approach used in
`Genome.Rmd` and the package articles. Use a fixed seed, `SP$nThreads=1L`,
moderate population sizes, labeled scales, and reproducible figures/tables.
Do not introduce new dependencies or present simulation noise as a bug.

The existing `traits.Rmd` explains genetic values and ADEG but has no
`setVarE()`/`setPheno()` walkthrough. Add a short classical Gaussian example
there and link to the new vignette; preserve its current format and focus.
Cross-link the new vignette to genetic-trait and quantitative-genetics articles,
include the new method help topics in pkgdown, and check the website links.

Planned teaching sequence:

1. **Classical Gaussian phenotype.** `addTraitA()` then `setVarE()` then
   `newPop()`; also show `addTraitA()` then explicit `setPheno(varE=...)`.
   Explain that setters configure SP and population creation generates
   phenotypes. Introduce `h2`/`H2` only in this Gaussian section.
2. **Gaussian through setPhenoModel.** Same model and seeded outcome through
   the new entry point. Show nonzero genetic mean, observed target `mean`, and
   direct `offset`, including the difference between 10 and 2+10.
3. **Lognormal.** Positive responses, log-scale Gaussian error, arithmetic
   mean versus median, expected variance, and feasibility of mean/variance
   targets. Compare theoretical and sampled moments with their assumptions.
4. **Gamma.** Log conditional mean, shape, conditional versus marginal
   variance, and the effect of optional Gaussian predictor heterogeneity.
5. **Binary.** Bernoulli (`binomial`, `size=1`) with mean as prevalence;
   also show a binary liability threshold and distinguish 0/1 from 1/2 coding,
   scale conventions, and the probit residual issue above.
6. **Ordered categorical.** Multiple target probabilities or explicit
   thresholds, fixed category boundaries, and observed category frequencies.
7. **Binomial.** Multiple trials, mean count versus success probability,
   and why `size` and `reps` have different meanings.
8. **Negative binomial.** Mean and size, extra sampling dispersion relative
   to Poisson, and its distinction from Gaussian predictor heterogeneity.
9. **Poisson.** Conditional rate, founder marginal mean, the Jensen effect,
   deterministic calibration, and why one realized mean fluctuates.
10. **Multitrait Gaussian.** Correlated genetic values and Gaussian errors;
    seeded agreement between the classical and new workflows.
11. **Mixed Gaussian, Gamma, binary, and Poisson.** One genetic architecture
    and one joint Gaussian residual covariance, followed by different
    observation mappings. Use binary liability here. Contrast specified
    underlying correlations with measured observed correlations, without
    claiming an arbitrary observed-correlation targeting facility.
12. **Across generations.** Fixed calibration versus changing population
    summaries, explicit environmental change, and explicit recalibration.
13. **Existing conversion helpers and future summaries.** When to use `as*`,
    avoid double transformation, and identify the deferred scale-aware
    quantitative-genetic work.

### 7. Tests and release checks

Keep and expand the existing tests alongside each implementation stage:

- **Lifecycle:** zero/one/many traits; add, import, remove first/middle/last,
  remove all, replace, clear, change distribution, clone, and serialize.
  Assert model/trait order and lengths after every operation, and preserve
  unaffected models. Rescaling genetics preserves fixed model settings.
- **Error settings:** equivalence of configuration paths, full covariance,
  scalar variance updates, zero/singular covariance, invalid matrices,
  atomic failure, temporary `setPheno` overrides, and mixed trait subsets.
  Ensure inherited error cannot be silently ignored by the proposed API.
- **Heritability:** Gaussian default and explicit models succeed; every
  non-Gaussian distribution rejects both `h2` and `H2`; errors leave SP and
  RNG state unchanged; selected Gaussian traits in mixed populations work.
- **Observations:** seeded comparisons with R distribution draws, support and
  boundaries, conditional moments, lognormal transformation, category
  assignment, missing phenotypes, and no double residual draw. Statistical
  tests use justified tolerances and `skip_on_cran()` where appropriate.
- **Calibration:** nonzero genetic means, actual nonnormal founders, numerical
  integration, extreme valid means, infeasible targets/ties, and stable
  exponential calculations. Separate expected calibration from Monte Carlo
  realization. Configuration consumes no RNG and creates no individuals.
- **Multitrait/integration:** Gaussian covariance and mixed four-trait behavior,
  selected trait order, untouched phenotype columns, nested MultiPop,
  HybridPop, GxE, hooks, repeated phenotyping, and automatic population creation.
- **Evolution and compatibility:** fixed observation parameters under
  selection/environmental change, explicit recalibration, old serialized SP
  fallback, unchanged classical seeded results and thread reproducibility.

Run focused tests and local coverage during each stage. After the reviewed
implementation, run the full test suite, package build/check with the new
vignette, roxygen checks using the pinned version, and pkgdown article/link
checks. Render and inspect the vignette; passing unit tests alone does not
validate its explanations or plots.

### 8. Relation to the quantitative-genetic literature and existing helpers

Korsgaard et al. (2003), with Sorensen among the authors, analyze joint
Gaussian, censored Gaussian, and thresholded Gaussian traits. Their binary
and ordinal observations arise from latent liabilities. This supports the
joint underlying-trait formulation; their estimation algorithm is not needed
for forward simulation. Gamma and Poisson sampling are extensions beyond
that paper's stated distribution set.
[Primary paper](https://link.springer.com/article/10.1186/1297-9686-35-2-159).

Our proposed connection is to retain correlated underlying genetic values and
Gaussian residuals, then apply trait-specific observation mechanisms. For
simulation, choose explicit liability scales and thresholds; avoid importing
estimation identifiability conventions as unexplained simulation constraints.
A review of observed-scale genetic covariance and heritability belongs to the
later quantitative-genetic phase, not to this observation setter.

Retain `asCategorical()`, `asLogNormal()`, and `asPoisson()` as supported
low-level transformations/samplers for arbitrary input and custom workflows.
Recommend stored models for repeated phenotype generation in simulations.
They overlap in mathematics, but the helpers do not store founder settings or
integrate automatically with population creation. Share internal calculations
where it preserves behavior and RNG order; do not deprecate them in this work.
Warn against applying them again to already transformed `pop@pheno` values.

### Review checkpoints and implementation order

Review the single error store, removal of `includeVarE`, inherited/default
variance rules, covariance-update policy, and empirical-founder calibration
before changing the prototype's API. Then implement the error configuration
and validation, calibration, mixed-trait validation, and vignette in that
order, with tests alongside each stage. Keep the latent/observed summary
functions and non-Gaussian heritability solvers as a separately reviewed phase.

---

## Current prototype: fundamentals

## The model

Keep the genetic model on its existing underlying scale. For one trait,
let `x = genetic value + GxE + optional Gaussian error` and
`eta = x + offset`. For a conditional observation distribution,

```
mu = inverse_link(eta)
y | eta ~ dist(mean = mu, additional parameters)
```

For binomial, the inverse link gives success probability and the mean count
is `size * mu`. The link acts on a conditional mean/probability, not on an
observed outcome: a Poisson count of zero does not need to be logged.
Gaussian genetic effects are a modeling choice; a finite set of loci,
dominance, epistasis, and selection need not produce exactly Gaussian values.

Three existing models use direct transformations instead: Gaussian returns
`eta`, lognormal returns `exp(eta)`, and categorical assigns an interval
of `eta`. Their observation noise is already supplied by the Gaussian
residual. Do not add a second observation draw. In particular, lognormal's
log scale describes the conditional median, not its arithmetic mean.

## One stored specification per trait

```r
SP$addTraitA(nQtlPerChr=100, mean=0, var=1)
SP$setVarE(varE=1)
SP$setPhenoModel(trait=1, dist="poisson", link="log", mean=10)
pop = newPop(founderPop, simParam=SP)
pop = setPheno(pop, simParam=SP)
```

`setPhenoModel()` stores validated parameters once. `getPhenoModel()` returns
a list of specifications; `clearPhenoModel()` restores the default Gaussian
calculation. Names and indices both select traits. No separate model
constructors, compile methods, or dirty-state machinery are needed.

| `dist` | Supported/default link | Additional parameters | Gaussian error by default |
|---|---|---|---|
| `gaussian` | identity | `setVarE()` | yes |
| `lognormal` | log scale | `setVarE()` | yes |
| `categorical` | probit liability | `p` or `threshold` | yes |
| `poisson` | log | none | no |
| `binomial` | logit (default), probit, cloglog | `size`, default 1 | no |
| `gamma` | log | `shape` | no |
| `negbinomial` | log | `size` | no |

All models accept a fixed link-scale `offset`. `includeVarE=TRUE` adds the
Gaussian residual to conditional sampling models; for Poisson this creates
additional log-rate heterogeneity. Conditional variances are respectively
`mu`, `size * prob * (1-prob)`, `mu^2/shape`, and `mu + mu^2/size`.
Gamma's rate is determined by `shape/mu`, so mean, shape, and rate are not
three independently chosen parameters. Binomial with size 1 returns 0/1;
a two-category threshold model returns 1/2, matching `asCategorical()`.

## Two means on two scales

The argument name is `mean` in both setters, but the function determines its
scale and role:

- `SP$addTrait*(mean=mG, ...)`: underlying genetic mean.
- `SP$setPhenoModel(mean=M, ...)`: target founder phenotype mean on the
  observed scale, used to calibrate a fixed observation offset.
- `SP$setPhenoModel(offset=a, ...)`: direct additive shift on the underlying
  predictor scale, without calibration to a phenotype mean.

The phenotype setter never changes genetic values or QTL effects. Starting
with genetic `mean=0` is convenient, but not required. `mean` and a nonzero
`offset` are alternative specifications and cannot both be supplied.

If two location terms are meant to add, use `offset` for the second term.
With identity mapping and zero-mean error, the phenotype expectation is
`mG + a`. Thus genetic `mean=2` and phenotype `offset=10` give expectation
12, whereas phenotype `mean=10` calibrates `offset=8` and gives expectation
10. The latter does not add another 10 to the genetic mean.

For nonlinear mapping, first combine terms on the underlying scale, then
apply the inverse link to each predictor. Averaging and inverse-link
transformation generally do not commute:

```
E[Y] = E[inverse_link(G + E + a)]
     != inverse_link(mG + a)   # in general
```

For a log mapping and Gaussian underlying values with total variance `v`,
`E[Y] = exp(mG + a + v/2)`. Targeting `M` therefore gives
`a = log(M) - mG - v/2`. For example, genetic `mean=2`, `var=1` and a
Poisson model with `mean=10` (excluding Gaussian environmental noise) give
`offset=log(10)-2-0.5`. The rate at genetic value 2 is about 6.07; 10 is
the marginal founder expectation. Later changes in genetic mean do not
alter the stored offset.

For categorical phenotypes, use `p=c(...)` to target founder category
probabilities, rather than a mean of arbitrary category codes. Thresholds
are calibrated once. For Bernoulli (`dist="binomial", size=1`), the mean
of the 0/1 outcome is its success probability, so `mean=0.2` targets 20%
successes. With `size=n`, `mean` is a target count and `mean/n` is the
average success probability.

Genetic values remain on the usual underlying, approximately Gaussian scale;
only phenotypes are converted/sampled. Observed-scale quantitative-genetic
summaries are deferred to [the separate notes](Notes_on_latent_vs_obs_genParam.md).

## Calibration is optional and explicit

Specify an `offset` directly, or supply an observed-scale founder `mean`.
For categorical, specify full breaks including `-Inf` and `Inf`, or target
probabilities `p`. Calibration uses underlying founder mean `m` and variance
`v = varG + varE` (omit `varE` when `includeVarE=FALSE`), with `reps=1` and
the central GxE environment. It assumes a Gaussian underlying distribution:

- Identity: `offset = target_mean - m`.
- Log scale: `offset = log(target_mean) - m - v/2`.
- Categorical: interior breaks are `qnorm(cumsum(p), m + offset, sqrt(v))`,
  excluding the final cumulative probability of 1.
- Binomial: solve `E[inverse_link(m + offset + sqrt(v)*Z)] = mean/size`
  for standard normal `Z`; probit has an analytic solution.

The stored reference records these assumptions. Calibration consumes no
random numbers, makes no population objects, and is approximate when founder
values are not Gaussian. A target mean is a population expectation, not a
guarantee for a particular random sample. Explicit parameters require no
founder calibration.

Parameters stay fixed as selection changes the underlying distribution.
Changing error variance, rescaling genetics, or replacing founders also leaves
observation parameters fixed. Call `setPhenoModel()` again to recalibrate.
`switchTrait()` clears the replaced trait's model; `removeTrait()` removes
matching models; adding a trait gives it the usual Gaussian default.

## Integration and limits

`setPheno()` computes underlying values, generates the needed Gaussian errors,
applies stored models to regenerated traits only, then calls `finalizePheno()`.
Population creation and MultiPop operations use the same path. `asPoisson()`,
`asLogNormal()`, and `asCategorical()` retain their existing explicit interfaces.
Custom observation models can use `finalizePheno()`.

Genetic variances and Gaussian error correlations remain defined on the
underlying scale. The `h2` and `H2` configuration arguments now require
Gaussian identity phenotypes with Gaussian error enabled; other distributions
raise an error until non-Gaussian heritability conversion is designed. Nonlinear transformations change observed-scale moments
and correlations. `reps` divides Gaussian error variance only; it does not
request an average of independent counts, binary records, or gamma records.
Observation draws are conditionally independent given predictors. No
observed-scale heritability solver, arbitrary custom distribution protocol,
zero inflation, or general correlated observation sampler is introduced here.

## What changed from the earlier proposal

- Use `dist` instead of `family`, avoiding the genetics meaning of family.
- Keep distribution, link, and dispersion distinct; lognormal and threshold
  transformations are explicitly distinguished from conditional GLM sampling.
- Replace constructors and lazy compilation with one setter and fixed values.
- Remove automatic invalidation/recalibration: it contradicted the promise
  that observation parameters stay fixed as the simulation changes.
- Use deterministic, documented Gaussian calibration rather than sampling
  reference residuals or taking empirical genetic quantiles that omit them.
  Empirical integration could be added later if exact finite-founder targets
  prove necessary; it is not required for the initial model definition.

## Statistical context

The conditional distribution/link distinction follows the
[R GLM family documentation](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/family.html).
The Gaussian-liability interpretation is the quantitative-genetic threshold
model, described for example by
[Felsenstein (2005)](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569509/).
Related estimation work includes Sorensen, Andersen, Gianola and Korsgaard
(1995), [*Bayesian inference in threshold models using Gibbs sampling*](https://pmc.ncbi.nlm.nih.gov/articles/PMC2708245/), and
Korsgaard et al. (2003), *Multivariate Bayesian analysis of Gaussian, right
censored Gaussian, ordered categorical and binary traits using Gibbs
sampling* ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC2732693/)). Here parameter values are supplied and responses simulated;
no estimation algorithm is needed.
