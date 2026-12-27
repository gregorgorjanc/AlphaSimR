# Underlying versus observed quantitative-genetic parameters

This is a design note for later work. The phenotype-model implementation
changes phenotypes only. It does not transform `gv`, `bv`, QTL effects, or
the genetic variance components currently reported by AlphaSimR.

## Current restriction and later scope

For now, `setVarE(h2/H2=...)` accepts only Gaussian identity phenotype models,
and `setPheno(h2/H2=...)` applies that restriction to the selected traits.
Non-Gaussian models raise an error. Configure their underlying Gaussian
variance directly with `varE` and their conditional sampling variance through
distribution parameters. No non-Gaussian heritability target is inferred.
Existing genetic summaries keep their underlying-scale definitions.

After the phenotype-generation system is reviewed, design scale-aware genetic
and residual variances/covariances, additive projections, and heritabilities
as a separate phase. This includes computation of summaries, not only solving
for a requested heritability. The review plan and vignette outline are in
[Notes_on_pheno_models.md](Notes_on_pheno_models.md#review-plan-2026-10-24).

## Two distinct roles for means

- `SP$addTrait*(mean=mG, var=vG, ...)` sets the underlying genetic model.
- `SP$setVarE(...)` sets Gaussian error on that underlying scale.
- `SP$setPhenoModel(mean=M, ...)` optionally calibrates a fixed
  observation-model offset to a founder phenotype expectation.
- `SP$setPhenoModel(offset=a, ...)` specifies the mapping directly.

Using `mG=0` is convenient, but not required. In a log-link model, adding a
constant to every underlying genetic value and subtracting it from the
offset gives the same observation model. Two unrestricted location
parameters are redundant; the API therefore treats `mean` as a
calibration request, not another freely added mean. The calibrated offset
stays fixed, so changes in genetics affect phenotypes.

For underlying Gaussian `G ~ N(mG,vG)` and independent Gaussian
`E ~ N(0,vE)`, the current log-scale calibration is

```
a = log(M) - mG - (vG + vE)/2
```

Set `vE=0` here when the model excludes Gaussian predictor error. A target
`M` is marginal over founder genetic/environmental variation; it is not
the conditional phenotype mean for an individual with `G=mG`.

If the intended model has two additive locations, use `offset=a` for the
observation-model contribution. With identity mapping, the phenotype mean is
`mG+a`; with log mapping and Gaussian underlying values it is
`exp(mG+a+(vG+vE)/2)`. In contrast, `setPhenoModel(mean=M)` solves for `a`
to target the final mean `M`. It does not add `M` to the genetic mean.
For general nonlinear links, this requires averaging over underlying
variation and may require numerical integration/root finding. A finite
sample will fluctuate around its expectation, and approximate calibration
need not match a non-Gaussian founder distribution exactly.

Ordered categories use target probabilities `p`, because the mean of category
codes depends on the coding. For Bernoulli 0/1 phenotypes, the mean itself is
a success probability; for binomial counts it is trials times average success
probability.

## Quantities we must keep separate

1. **Underlying genetic value and breeding value.** Keep AlphaSimR's
   existing definitions and population/reference conventions. An underlying
   Gaussian approximation is not a guarantee that a finite-locus genetic
   distribution is exactly normal after dominance, epistasis, or selection.
2. **Expected observed phenotype given genotype.** Average over the
   environment and observation noise under a stated environment/replication
   design. This may be nonlinear in the underlying genetic value.
3. **Observed-scale additive genetic value.** A population-specific additive
   projection of the genotype-dependent expected phenotype. It is generally
   not the inverse link applied to the underlying breeding value.
4. **Realized observed phenotype.** One sampled record, including observation
   noise. Its sample variance is not a genetic variance component.

Even a purely additive underlying trait can have nonadditive effects on the
observed scale because of a nonlinear observation mapping. Allele frequencies,
LD, the reference population, prevalence, and the environment can all matter
for observed-scale additive variance and response to selection.

## Start with the laws of total expectation and variance

For genotype `Q`, define the integrated conditional mean `m(Q)=E[Y|Q]` and
conditional variance `s2(Q)=Var(Y|Q)`. Integration here includes environmental
noise that is not part of the genotype.

```
E[Y]   = E_Q[m(Q)]
Var(Y) = Var_Q[m(Q)] + E_Q[s2(Q)]
```

The first variance term is a natural broad genetic contribution under the
specified environment. It is not automatically additive genetic variance.
For additive variance, we need an explicit projection/reference convention.
GxE requires deciding whether to condition on a fixed environment or average
over an environmental distribution, including shared environmental effects.

For Poisson with `log(lambda)=a+G+E` and independent `E ~ N(0,vE)`,

```
m(G)  = exp(a + G + vE/2)
s2(G) = m(G) + m(G)^2 * (exp(vE)-1)
```

The first conditional-variance term is Poisson observation noise; the second
is Gaussian log-rate heterogeneity. For direct lognormal phenotypes
`Y=exp(a+G+E)`, `m(G)` is the same and `s2(G)` has only the second term.
These expressions assume one record; dividing underlying error variance by
`reps` is not equivalent to averaging independent observed records.

For binomial with `n` trials and environment-dependent probability `P`,

```
E[Y|G]   = n * E[P|G]
Var(Y|G) = n * E[P*(1-P)|G] + n^2 * Var(P|G)
```

For a threshold trait with Gaussian residual SD `s`, the probability of
category `k` given `G` is

```
Phi((t[k+1] - a - G)/s) - Phi((t[k] - a - G)/s)
```

The `s=0` case is deterministic interval assignment. Numeric category scores
are a coding choice; their mean and variance change if the scores change.

## Questions for a later implementation

- Which summaries should be exposed first: mean/variance, broad genetic
  variance, additive variance, or observed-scale heritability?
- Which reference population defines observed-scale substitution effects?
  Current and founder populations must be distinguishable.
- Can existing `genParam()` decompositions be extended by an explicit scale
  argument, or should a separate observation-summary function return both?
  Existing results must not silently change their meaning.
- When are analytic Gaussian formulas adequate, and when should we integrate
  over actual founder genotypes or use controlled Monte Carlo simulation?
- How should multivariate transformed genetic and residual covariances be
  computed? Transforming a correlation matrix elementwise is insufficient.
- How should prevalence, case/control ascertainment, category coding,
  replication, and exposure affect binary/count heritability definitions?
- Should a requested observed-scale heritability solve for an underlying
  variance, and how would unattainable combinations be reported?
- How should observed-scale prediction and selection response relate to
  underlying breeding values and predictors of expected phenotypes?

Until these questions are resolved, report existing genetic parameters on
the underlying scale and phenotype summaries on the observed scale, with
explicit labels. Do not reinterpret `setVarE(h2=...)` as an observed-scale
heritability setter, or silently recalculate latent effects from observed
parameters.

## Starting references

- [Sorensen et al. (1995), Bayesian inference in threshold models using Gibbs sampling](https://pmc.ncbi.nlm.nih.gov/articles/PMC2708245/).
- [Korsgaard et al. (2003), Multivariate Bayesian analysis of Gaussian, right censored Gaussian, ordered categorical and binary traits using Gibbs sampling](https://pmc.ncbi.nlm.nih.gov/articles/PMC2732693/).
- [Felsenstein (2005), Using the quantitative genetic threshold model for inferences between and within species](https://pmc.ncbi.nlm.nih.gov/articles/PMC1569509/).

These provide statistical context; an estimation algorithm is not needed to
simulate observations with supplied parameters. The definitions and scale
transformations still need care.
