# Trait selectors are validated before conversion, which otherwise truncates
# fractional indices and accepts functions intended for selection routines.
phenoModelTraits = function(trait, simParam, single=FALSE){
  if(!(is.character(trait) || is.numeric(trait)) || anyNA(trait) ||
     (is.numeric(trait) && any(!is.finite(trait) | trait!=floor(trait)))){
    stop("trait must contain trait names or integer indices")
  }
  trait = convertTraitsToIndex(trait, simParam)
  if((single && length(trait)!=1L) || anyDuplicated(trait) ||
     any(trait<1L | trait>simParam$nTraits)){
    stop("trait must select valid, distinct traits; setPhenoModel requires one trait")
  }
  trait
}

# Heritability conversion currently assumes additive Gaussian observation error.
# Check before drawing random numbers or changing the stored error covariance.
checkPhenoHeritability = function(traits, simParam){
  if(is.null(simParam$getPhenoModel)) return(invisible(NULL))
  models = simParam$getPhenoModel(traits)
  gaussian = vapply(models, function(model){
    is.null(model) || (model$dist=="gaussian" && model$link=="identity")
  }, logical(1))
  if(any(!gaussian)){
    stop("h2 and H2 are only supported for Gaussian identity phenotype models; ",
         "non-Gaussian traits: ", paste(traits[!gaussian], collapse=", "),
         ". Specify varE and distribution parameters instead.")
  }
  usesError = vapply(models, function(model){
    is.null(model) || model$includeVarE
  }, logical(1))
  if(any(!usesError)){
    stop("h2 and H2 require Gaussian phenotype models with includeVarE=TRUE")
  }
  invisible(NULL)
}

phenoModelScalar = function(x, name, positive=FALSE){
  if(!is.numeric(x) || length(x)!=1L || !is.finite(x) ||
     (positive && x<=0)){
    stop(name, " must be a finite ", if(positive) "positive " else "", "number")
  }
  invisible(x)
}

makePhenoModel = function(dist, link, mean, offset, includeVarE, size,
                           shape, p, threshold, trait, simParam){
  links = list(gaussian="identity", lognormal="log", categorical="probit",
               poisson="log", binomial=c("logit", "probit", "cloglog"),
               gamma="log", negbinomial="log")
  if(!is.character(dist) || length(dist)!=1L || is.na(dist) ||
     !dist %in% names(links)){
    stop("dist must be one of: ", paste(names(links), collapse=", "))
  }
  if(is.null(link)) link = links[[dist]][1L]
  if(!is.character(link) || length(link)!=1L || is.na(link) ||
     !link %in% links[[dist]]){
    stop("Unsupported link for ", dist, "; use ", paste(links[[dist]], collapse=", "))
  }
  if(is.null(includeVarE)){
    includeVarE = dist %in% c("gaussian", "lognormal", "categorical")
  }
  if(!is.logical(includeVarE) || length(includeVarE)!=1L || is.na(includeVarE)){
    stop("includeVarE must be TRUE or FALSE")
  }
  phenoModelScalar(offset, "offset")
  if(!is.null(mean)){
    phenoModelScalar(mean, "mean")
    if(offset!=0) stop("Supply mean or a nonzero offset, not both")
    if(dist=="categorical") stop("Use p or threshold for categorical models")
    if(dist %in% c("lognormal", "poisson", "gamma", "negbinomial") && mean<=0){
      stop("mean must be positive for ", dist)
    }
  }
  if(dist %in% c("binomial", "negbinomial")){
    if(is.null(size) && dist=="binomial") size = 1
    phenoModelScalar(size, "size", positive=TRUE)
    if(dist=="binomial" && size!=floor(size)) stop("binomial size must be an integer")
  }else if(!is.null(size)){
    stop("size is only used by binomial and negbinomial models")
  }
  if(dist=="gamma"){
    phenoModelScalar(shape, "shape", positive=TRUE)
  }else if(!is.null(shape)){
    stop("shape is only used by gamma models")
  }
  if(dist=="binomial" && !is.null(mean) && (mean<=0 || mean>=size)){
    stop("binomial mean must be strictly between 0 and size")
  }
  if(dist=="categorical"){
    if(is.null(p)==is.null(threshold)) stop("Supply exactly one of p or threshold")
    if(!is.null(p) && (!is.numeric(p) || length(p)<2L ||
                      any(!is.finite(p)) || any(p<=0) || abs(sum(p)-1)>1e-8)){
      stop("p must contain at least two positive probabilities summing to 1")
    }
    if(!is.null(threshold) && (!is.numeric(threshold) || length(threshold)<3L ||
                              anyNA(threshold) ||
                              any(!is.finite(threshold[-c(1L,length(threshold))])) ||
                              any(diff(threshold)<=0) ||
                              threshold[1L]!=-Inf || threshold[length(threshold)]!=Inf)){
      stop("threshold must increase strictly from -Inf to Inf, with an interior cutpoint")
    }
  }else if(!is.null(p) || !is.null(threshold)){
    stop("p and threshold are only used by categorical models")
  }

  reference = NULL
  if(!is.null(mean) || !is.null(p)){
    # Calibrate without making a Pop, changing IDs, or drawing random numbers.
    gv = calcGenParam(simParam$traits[[trait]], simParam$founderPop,
                       simParam$nThreads)$gv
    refMean = base::mean(gv)
    refVar = as.numeric(popVar(as.matrix(gv))[1L])
    varE = 0
    if(includeVarE){
      varE = if(is.matrix(simParam$varE)) simParam$varE[trait,trait] else simParam$varE[trait]
      if(length(varE)!=1L || !is.finite(varE) || varE<0){
        stop("Set a finite nonnegative varE before calibrating this phenotype model")
      }
    }
    variance = refVar + varE
    if(!is.finite(refMean) || !is.finite(variance) || variance<0){
      stop("Founder mean and variance must be finite for calibration")
    }
    reference = list(mean=refMean, varG=refVar, varE=varE,
                      assumption="Gaussian underlying values; reps=1; p=0.5 for GxE")
    if(!is.null(p)){
      if(variance<=0) stop("Categorical probability calibration requires positive variance")
      threshold = c(-Inf, stats::qnorm(cumsum(p)[-length(p)],
                                       mean=refMean+offset, sd=sqrt(variance)), Inf)
    }else if(dist=="gaussian"){
      offset = mean-refMean
    }else if(link=="log"){
      offset = log(mean)-refMean-variance/2
    }else{
      prob = mean/size
      if(link=="probit"){
        offset = stats::qnorm(prob)*sqrt(1+variance)-refMean
      }else{
        inverse = stats::make.link(link)$linkinv
        # Integrating over a standard normal avoids sampling during setup.
        objective = function(intercept){
          if(variance==0) return(inverse(intercept)-prob)
          stats::integrate(function(z){
            inverse(intercept+sqrt(variance)*z)*stats::dnorm(z)
          }, -Inf, Inf, rel.tol=1e-10)$value-prob
        }
        bound = max(40, 10*sqrt(variance))
        offset = stats::uniroot(objective, c(-bound,bound), tol=1e-10)$root-refMean
      }
    }
  }
  if(!is.finite(offset)) stop("Calibration produced a non-finite offset")
  list(dist=dist, link=link, offset=offset, includeVarE=includeVarE,
       size=size, shape=shape, threshold=threshold,
       target=list(mean=mean, p=p), reference=reference)
}

applyPhenoModel = function(x, model){
  eta = x + model$offset
  if(model$dist=="gaussian") return(eta)
  if(model$dist=="categorical"){
    return(as.numeric(cut(eta, breaks=model$threshold, right=FALSE)))
  }
  # Missing underlying values remain missing without warnings from RNGs.
  ok = !is.na(eta)
  if(any(!is.finite(eta[ok]))) stop("Non-finite phenotype predictor")
  out = rep(NA_real_, length(eta))
  if(!any(ok)) return(out)
  mu = if(model$link=="log") exp(eta[ok]) else stats::make.link(model$link)$linkinv(eta[ok])
  if(any(!is.finite(mu))) stop("Phenotype inverse link produced a non-finite mean")
  n = sum(ok)
  out[ok] = switch(model$dist,
    lognormal=mu,
    poisson=stats::rpois(n, lambda=mu),
    binomial=stats::rbinom(n, size=model$size, prob=mu),
    gamma={
      if(any(mu<=0)) stop("Gamma means must be positive")
      stats::rgamma(n, shape=model$shape, scale=mu/model$shape)
    },
    negbinomial=stats::rnbinom(n, size=model$size, mu=mu))
  if(any(!is.finite(out[ok]))) stop("Phenotype sampling produced a non-finite value")
  out
}
