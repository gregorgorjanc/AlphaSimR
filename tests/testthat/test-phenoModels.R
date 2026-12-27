context("phenoModels")

phenoModelSetup = function(nTraits=1L, varE=1){
  set.seed(140)
  founder = quickHaplo(nInd=200, nChr=1, segSites=30)
  sp = SimParam$new(founder)
  sp$nThreads = 1L
  sp$addTraitA(30, mean=rep(0,nTraits), var=rep(1,nTraits))
  sp$traitNames = paste0("trait", seq_len(nTraits))
  sp$setVarE(varE=rep(varE,nTraits))
  list(sp=sp, founder=founder)
}

test_that("DEFAULT preserves Gaussian phenotypes and RNG consumption", {
  z = phenoModelSetup(2)
  sp = z$sp
  pop = newPop(z$founder, simParam=sp)
  expect_identical(sp$getPhenoModel(), list(NULL, NULL))
  set.seed(71)
  expected = AlphaSimR:::addError(pop@gv, sp$varE, c(1,3))
  seed = .Random.seed
  set.seed(71)
  actual = setPheno(pop, reps=c(1,3), p=0.5, onlyPheno=TRUE, simParam=sp)
  expect_equal(unname(actual), unname(expected))
  expect_identical(.Random.seed, seed)
  sp$setPhenoModel("trait1")
  set.seed(71)
  expect_equal(setPheno(pop, reps=c(1,3), p=0.5, onlyPheno=TRUE, simParam=sp), actual)
  sp$clearPhenoModel()
  expect_identical(sp$getPhenoModel(), list(NULL, NULL))
})

test_that("CALIBRATION uses founder moments once without RNG or ID changes", {
  z = phenoModelSetup()
  sp = z$sp
  seed = .Random.seed
  id = sp$lastId
  sp$setPhenoModel(dist="lognormal", mean=10)
  model = sp$getPhenoModel()[[1]]
  expect_equal(model$offset, log(10)-1, tolerance=1e-10)
  expect_equal(model$reference$varG, 1)
  expect_equal(model$reference$varE, 1)
  expect_identical(.Random.seed, seed)
  expect_identical(sp$lastId, id)
  sp$setVarE(varE=3)
  sp$rescaleTraits(mean=2, var=4)
  expect_identical(sp$getPhenoModel()[[1]], model)
  sp$setPhenoModel(dist="lognormal", mean=10)
  expect_equal(sp$getPhenoModel()[[1]]$offset, log(10)-2-3.5)
  returned = sp$getPhenoModel()
  returned[[1]]$offset = 100
  expect_false(sp$getPhenoModel()[[1]]$offset==100)
})

test_that("TRANSFORM matches expert helpers and allows selection response", {
  z = phenoModelSetup(2)
  sp = z$sp
  sp$setPhenoModel(1, "lognormal", mean=3, includeVarE=FALSE)
  sp$setPhenoModel(2, "categorical", threshold=c(-Inf,0,Inf), includeVarE=FALSE)
  pop = newPop(z$founder, simParam=sp)
  expect_equal(unname(pop@pheno[,1]), as.numeric(asLogNormal(pop@gv[,1], log(3)-0.5)))
  expect_equal(unname(pop@pheno[,2]), as.numeric(asCategorical(pop@gv[,2], threshold=c(-Inf,0,Inf))))
  models = sp$getPhenoModel()
  shifted = pop
  shifted@gv = shifted@gv+1
  shifted = setPheno(shifted, simParam=sp)
  expect_equal(shifted@pheno[,1], pop@pheno[,1]*exp(1))
  expect_true(mean(shifted@pheno[,2])>mean(pop@pheno[,2]))
  expect_identical(sp$getPhenoModel(), models)
  expect_equal(AlphaSimR:::applyPhenoModel(c(NA,0), models[[1]]), c(NA,exp(models[[1]]$offset)))
  expect_length(AlphaSimR:::applyPhenoModel(numeric(), models[[1]]), 0)
  expect_error(AlphaSimR:::applyPhenoModel(1000, models[[1]]), "non-finite")
})

test_that("PARTIAL only regenerates selected traits before the custom hook", {
  z = phenoModelSetup(3)
  sp = z$sp
  sp$setPhenoModel(1, "lognormal", includeVarE=FALSE)
  sp$setPhenoModel(3, "categorical", threshold=c(-Inf,0,Inf), includeVarE=FALSE)
  pop = newPop(z$founder, simParam=sp)
  result = setPheno(pop, traits=c("trait3","trait2"), varE=c(NA,0), simParam=sp)
  expect_identical(result@pheno[,1], pop@pheno[,1])
  expect_equal(result@pheno[,2], pop@gv[,2])
  expect_identical(result@pheno[,3], pop@pheno[,3])
  sp$finalizePheno = function(pheno, pop, simParam, extra=0){pheno+extra}
  result = setPheno(pop, varE=rep(0,3), onlyPheno=TRUE, extra=10, simParam=sp)
  expect_equal(result[,1], exp(pop@gv[,1])+10)
  expect_equal(result[,3], pop@pheno[,3]+10)
  multi = new("MultiPop", pops=list(a=pop, b=new("MultiPop", pops=list(c=pop))))
  result = setPheno(multi, varE=rep(0,3), extra=10, simParam=sp)
  expect_equal(result@pops$a@pheno[,1], exp(pop@gv[,1])+10)
  expect_equal(result@pops$b@pops$c@pheno[,1], exp(pop@gv[,1])+10)
})

test_that("NOISE retains covariance among Gaussian components only", {
  z = phenoModelSetup(3)
  sp = z$sp
  sp$setVarE(varE=matrix(c(2,0.3,0.5, 0.3,1,0.2, 0.5,0.2,3),3))
  sp$setPhenoModel(2, "poisson")
  pop = newPop(z$founder, simParam=sp)
  set.seed(45)
  expected = AlphaSimR:::addError(pop@gv[,c(1,3)], sp$varE[c(1,3),c(1,3)], c(2,4))
  set.seed(45)
  actual = setPheno(pop, p=0.5, reps=c(2,3,4), onlyPheno=TRUE, simParam=sp)
  expect_equal(actual[,c(1,3)], expected)
  expect_true(all(actual[,2]>=0 & actual[,2]==floor(actual[,2])))
  expect_silent(setPheno(pop, traits=1, simParam=sp))
  sp$setPhenoModel(1, "lognormal")
  sp$setPhenoModel(3, "categorical", threshold=c(-Inf,0,Inf))
  set.seed(45)
  actual = setPheno(pop, p=0.5, reps=c(2,3,4), onlyPheno=TRUE, simParam=sp)
  expect_equal(actual[,1], exp(expected[,1]))
  expect_equal(unname(actual[,3]), as.numeric(asCategorical(expected[,2], threshold=c(-Inf,0,Inf))))
})

test_that("SAMPLING agrees with conditional distribution draws", {
  z = phenoModelSetup(varE=NA_real_)
  sp = z$sp
  sp$setPhenoModel(dist="poisson", mean=10)
  pop = newPop(z$founder, simParam=sp)
  for(dist in c("poisson","binomial","gamma","negbinomial")){
    args = switch(dist, poisson=list(), binomial=list(size=4),
                  gamma=list(shape=2), negbinomial=list(size=3))
    do.call(sp$setPhenoModel, c(list(dist=dist, offset=0.2), args))
    set.seed(15)
    actual = setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp)[,1]
    set.seed(15)
    eta = pop@gv[,1]+0.2
    expected = switch(dist,
      poisson=rpois(pop@nInd, exp(eta)),
      binomial=rbinom(pop@nInd, 4, plogis(eta)),
      gamma=rgamma(pop@nInd, shape=2, scale=exp(eta)/2),
      negbinomial=rnbinom(pop@nInd, size=3, mu=exp(eta)))
    expect_equal(unname(actual), expected)
  }
  sp$setVarE(varE=2)
  sp$setPhenoModel(dist="poisson", includeVarE=TRUE)
  set.seed(16)
  latent = AlphaSimR:::addError(pop@gv, 2, 1)
  expected = rpois(pop@nInd, exp(latent[,1]))
  set.seed(16)
  expect_equal(unname(setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp)[,1]), expected)
})

test_that("LINKS calibrate probabilities and distinguish means from predictors", {
  z = phenoModelSetup()
  sp = z$sp
  for(link in c("logit","probit","cloglog")){
    sp$setPhenoModel(dist="binomial", link=link, size=5, mean=1)
    m = sp$getPhenoModel()[[1]]
    inverse = stats::make.link(link)$linkinv
    probability = integrate(function(x) inverse(x+m$offset)*dnorm(x), -Inf, Inf)$value
    expect_equal(probability, 0.2, tolerance=1e-7)
    expect_equal(AlphaSimR:::applyPhenoModel(rep(NA_real_,3),m), rep(NA_real_,3))
  }
  sp$setPhenoModel(dist="categorical", p=c(0.2,0.5,0.3))
  expect_equal(sp$getPhenoModel()[[1]]$threshold, c(-Inf,qnorm(c(0.2,0.7),sd=sqrt(2)),Inf))
  sp$setPhenoModel(dist="gaussian", mean=4)
  expect_equal(sp$getPhenoModel()[[1]]$offset, 4)
  for(dist in c("poisson","gamma","negbinomial")){
    args = switch(dist, poisson=list(), gamma=list(shape=3), negbinomial=list(size=2))
    do.call(sp$setPhenoModel, c(list(dist=dist, mean=7),args))
    m = sp$getPhenoModel()[[1]]
    expect_equal(exp(m$offset+0.5), 7)
    expect_identical(m$includeVarE, FALSE)
  }
})

test_that("LIFECYCLE keeps models aligned and independent on cloning", {
  z = phenoModelSetup(3)
  sp = z$sp
  sp$setPhenoModel(1,"poisson")
  sp$setPhenoModel(2,"lognormal")
  sp$setPhenoModel(3,"binomial")
  expect_length(sp$.__enclos_env__$private$.phenoModels, sp$nTraits)
  cloned = sp$clone(deep=TRUE)
  cloned$clearPhenoModel(1)
  expect_equal(sp$getPhenoModel(1)[[1]]$dist,"poisson")
  sp$removeTrait("trait2")
  expect_equal(vapply(sp$getPhenoModel(), `[[`, "", "dist"), c("poisson","binomial"))
  sp$addTraitA(30)
  expect_length(sp$.__enclos_env__$private$.phenoModels, sp$nTraits)
  expect_null(sp$getPhenoModel(3)[[1]])
  sp$switchTrait(1,sp$traits[[1]])
  expect_null(sp$getPhenoModel(1)[[1]])
  expect_equal(sp$getPhenoModel(2)[[1]]$dist,"binomial")
  serialized = unserialize(serialize(sp,NULL))
  expect_identical(serialized$getPhenoModel(), sp$getPhenoModel())
  sp$removeTrait(c(1,2,3))
  expect_length(sp$.__enclos_env__$private$.phenoModels, 0L)
  expect_identical(sp$getPhenoModel(),list())
  expect_silent(sp$clearPhenoModel())
})

test_that("VALIDATION rejects incomplete and incompatible specifications atomically", {
  z = phenoModelSetup()
  sp = z$sp
  sp$setPhenoModel(dist="poisson")
  original = sp$getPhenoModel()
  bad = list(
    list(trait=0), list(trait=1.5), list(trait=NA), list(trait=TRUE),
    list(trait=c(1,1)), list(trait="unknown"), list(trait=function(x)x),
    list(dist="unknown"), list(dist=NA), list(dist="poisson",link="identity"),
    list(includeVarE=NA), list(includeVarE=1), list(offset=Inf),
    list(dist="poisson",mean=-1), list(mean=2,offset=1), list(mean=NA),
    list(dist="gamma"), list(dist="gamma",shape=-1), list(shape=2),
    list(dist="negbinomial"), list(dist="binomial",size=1.5),
    list(dist="binomial",size=2,mean=2), list(size=2), list(p=c(0.5,0.5)),
    list(dist="categorical"), list(dist="categorical",mean=1),
    list(dist="categorical",p=c(0.2,0.2)), list(dist="categorical",p=c(0,1)),
    list(dist="categorical",p=c(0.5,0.5),threshold=c(-Inf,0,Inf)),
    list(dist="categorical",threshold=c(0,1)),
    list(dist="categorical",threshold=c(-Inf,1,1,Inf)),
    list(dist="categorical",threshold=c(-Inf,NA,Inf)))
  for(args in bad){
    expect_error(do.call(sp$setPhenoModel,args))
    expect_identical(sp$getPhenoModel(),original)
  }
  sp$setVarE(varE=NA_real_)
  expect_error(sp$setPhenoModel(dist="lognormal",mean=1),"varE")
  expect_silent(sp$setPhenoModel(dist="lognormal",offset=1))
})

test_that("LEGACY SimParams without model methods retain Gaussian behavior", {
  z = phenoModelSetup()
  sp = z$sp
  pop = newPop(z$founder, simParam=sp)
  set.seed(11)
  expected = setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp)
  unlockBinding("getPhenoModel", sp)
  sp$getPhenoModel = NULL
  set.seed(11)
  expect_identical(setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp), expected)
})

test_that("GXE uses environment-adjusted values for conditional models", {
  z = phenoModelSetup()
  sp = SimParam$new(z$founder)
  sp$nThreads = 1L
  sp$addTraitAG(30, varGxE=1, varEnv=1)
  sp$setPhenoModel(dist="lognormal", includeVarE=FALSE)
  pop = newPop(z$founder, simParam=sp)
  pEnv = 0.8
  expected = exp(pop@gv[,1] + pop@gxe[[1]]*qnorm(pEnv))
  actual = setPheno(pop, p=pEnv, onlyPheno=TRUE, simParam=sp)
  expect_equal(unname(actual[,1]), as.numeric(expected))
  sp$setPhenoModel(dist="poisson")
  hybrid = hybridCross(pop, pop, crossPlan=matrix(c(1L,2L),nrow=1),
                        returnHybridPop=TRUE, simParam=sp)
  expect_s4_class(hybrid,"HybridPop")
  expect_true(all(hybrid@pheno>=0 & hybrid@pheno==floor(hybrid@pheno)))
})

test_that("DEGENERATE calibration handles zero underlying variance", {
  z = phenoModelSetup()
  sp = z$sp
  sp$rescaleTraits(mean=2,var=0)
  sp$setVarE(varE=0)
  sp$setPhenoModel(dist="binomial", mean=0.2)
  expect_equal(sp$getPhenoModel()[[1]]$offset, qlogis(0.2)-2)
  expect_error(sp$setPhenoModel(dist="categorical",p=c(0.5,0.5)),"positive variance")
  sp$setPhenoModel(dist="categorical",threshold=c(-Inf,2,Inf))
  expect_equal(AlphaSimR:::applyPhenoModel(c(1,2,3),sp$getPhenoModel()[[1]]),c(1,2,2))
})

test_that("MOMENTS obey sampling variance and marginal calibration", {
  skip_on_cran()
  z = phenoModelSetup(varE=0)
  sp = z$sp
  n = 100000L
  set.seed(128)
  for(dist in c("poisson","binomial","gamma","negbinomial")){
    args = switch(dist, poisson=list(), binomial=list(size=5),
                  gamma=list(shape=2), negbinomial=list(size=3))
    do.call(sp$setPhenoModel,c(list(dist=dist),args))
    y = AlphaSimR:::applyPhenoModel(rep(0,n),sp$getPhenoModel()[[1]])
    expectedMean = if(dist=="binomial") 2.5 else 1
    expectedVar = switch(dist,poisson=1,binomial=1.25,gamma=0.5,negbinomial=4/3)
    expect_lt(abs(mean(y)-expectedMean), 6*sqrt(expectedVar/n))
    expect_lt(abs(var(y)-expectedVar), 0.04*expectedVar)
  }
  # A deterministic normal quantile grid separates calibration error from
  # fluctuations in a finite set of QTL or Gaussian random draws.
  x = qnorm((seq_len(n)-0.5)/n)
  sp$setPhenoModel(dist="lognormal",mean=10)
  y = AlphaSimR:::applyPhenoModel(x,sp$getPhenoModel()[[1]])
  expect_equal(mean(y),10,tolerance=0.001)
  sp$setPhenoModel(dist="categorical",p=c(0.2,0.5,0.3))
  y = AlphaSimR:::applyPhenoModel(x,sp$getPhenoModel()[[1]])
  expect_equal(tabulate(y)/n,c(0.2,0.5,0.3))
})

test_that("MEANS distinguish a final phenotype target from an added location", {
  z = phenoModelSetup(varE=0)
  sp = z$sp
  sp$rescaleTraits(mean=2, var=1)
  pop = newPop(z$founder, simParam=sp)
  geneticModel = sp$traits
  sp$setPhenoModel(dist="gaussian", mean=10)
  expect_equal(sp$getPhenoModel()[[1]]$offset, 8)
  expect_equal(sp$getPhenoModel()[[1]]$target$mean, 10)
  expect_equal(mean(setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp)), 10)
  sp$setPhenoModel(dist="gaussian", offset=10)
  expect_equal(mean(setPheno(pop, p=0.5, onlyPheno=TRUE, simParam=sp)), 12)
  sp$setPhenoModel(dist="poisson", mean=10)
  expect_equal(sp$getPhenoModel()[[1]]$offset, log(10)-2-0.5)
  expect_identical(sp$traits, geneticModel)
  expect_equal(mean(pop@gv), 2)
})

test_that("HERITABILITY rejects non-Gaussian models before mutation or RNG draws", {
  z = phenoModelSetup()
  sp = z$sp
  pop = newPop(z$founder, simParam=sp)
  for(dist in c("lognormal", "categorical", "poisson", "binomial",
                "gamma", "negbinomial")){
    extra = switch(dist, categorical=list(p=c(0.4,0.6)),
                   gamma=list(shape=2), negbinomial=list(size=3), list())
    do.call(sp$setPhenoModel, c(list(dist=dist), extra))
    model = sp$getPhenoModel()
    variance = sp$varE
    for(arg in c("h2", "H2")){
      args = setNames(list(0.5), arg)
      seed = .Random.seed
      expect_error(do.call(sp$setVarE, args), "only supported for Gaussian identity")
      expect_identical(sp$varE, variance)
      expect_identical(sp$getPhenoModel(), model)
      expect_identical(.Random.seed, seed)
      expect_error(do.call(setPheno, c(list(pop=pop, simParam=sp), args)),
                   "only supported for Gaussian identity")
      expect_identical(.Random.seed, seed)
    }
    # Explicit underlying variances remain available for every distribution.
    expect_error(sp$setVarE(varE=1), NA)
    expect_error(setPheno(pop, varE=1, simParam=sp), NA)
  }
})

test_that("HERITABILITY permits Gaussian subsets and follows model changes", {
  z = phenoModelSetup(2)
  sp = z$sp
  pop = newPop(z$founder, simParam=sp)
  for(arg in c("h2", "H2")){
    sp$clearPhenoModel()
    args = setNames(list(c(0.5,0.5)), arg)
    expect_error(do.call(sp$setVarE, args), NA)
    expect_equal(sp$varE, c(1,1), tolerance=1e-10)
    set.seed(81)
    original = do.call(setPheno, c(list(pop=pop, simParam=sp), args))
    seed = .Random.seed
    sp$setPhenoModel(1, "gaussian")
    sp$setPhenoModel(2, "gaussian")
    set.seed(81)
    explicit = do.call(setPheno, c(list(pop=pop, simParam=sp), args))
    expect_identical(explicit@pheno, original@pheno)
    expect_identical(.Random.seed, seed)
    sp$setPhenoModel(2, "poisson")
    expect_error(do.call(sp$setVarE, args), "non-Gaussian traits: 2")
    expect_error(do.call(setPheno, c(list(pop=pop, simParam=sp), args)),
                 "non-Gaussian traits: 2")
    selectedArgs = setNames(list(0.5), arg)
    subset = do.call(setPheno, c(list(pop=pop, traits="trait1", simParam=sp), selectedArgs))
    expect_identical(subset@pheno[,2], pop@pheno[,2])
    expect_identical(sp$varE, c(1,1))
    expect_error(do.call(setPheno, c(list(pop=pop, traits="trait2", simParam=sp),
                                     selectedArgs)), "non-Gaussian traits: 2")
    sp$clearPhenoModel(2)
    expect_error(do.call(sp$setVarE, args), NA)
    sp$setPhenoModel(1, "gaussian", includeVarE=FALSE)
    expect_error(do.call(sp$setVarE, args), "includeVarE=TRUE")
    expect_error(do.call(setPheno, c(list(pop=pop, traits=1, simParam=sp),
                                     selectedArgs)), "includeVarE=TRUE")
  }
})

test_that("HERITABILITY handles old SimParam objects without a model getter", {
  z = phenoModelSetup()
  sp = z$sp
  unlockBinding("getPhenoModel", sp)
  sp$getPhenoModel = NULL
  expect_error(sp$setVarE(h2=0.5), NA)
  pop = newPop(z$founder, simParam=sp)
  expect_error(setPheno(pop, H2=0.5, simParam=sp), NA)
})
