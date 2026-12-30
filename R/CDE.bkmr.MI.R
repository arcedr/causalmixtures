#' Estimate controlled direct effect for BKMR-CMA-MI
#'
#' @param a exposure variables at current level
#' @param astar exposure variables at counterfactual level
#' @param e.y effect modifier for the outcome variable
#' @param m.value values that the mediator is set to
#' @param m.quant values of the quantile that the mediator is set to
#' @param BKMRfits.Y A list of `K` model fit regressing outcome on exposures, effect modifiers, mediator and confounders on outcome
#' @param alpha 1-confidence interval
#' @param sel a vector selecting which iterations of thfe fit should be retained or inference
#' @param seed the random seed to use to evaluate the code
#'
#' @return Controlled direct effect for BKMR
#'
#' @details
#' The effects are computed within each imputed dataset (one fit per imputation,
#' all run for the same number of MCMC iterations) and the posterior samples are
#' stacked across imputations before summarizing.
#'
#' For guided examples, go to
#' https://arcedr.github.io/causalmixtures/articles/BKMRCMA_QuickStart.html
#'
#' @export

CDE.bkmr.MI <- function(a, astar, e.y, m.value=NULL, m.quant=c(0.1,0.5,0.75), BKMRfits.Y, alpha=0.05, sel, seed){
  if (!is.null(m.value) & !is.null(m.quant)){
    m.quant = NULL # if both m.value and m.quant are specified, default set to m.value
  }
  n.imp <- length(BKMRfits.Y)
  toreturn <- list()
  # mediator values pooled across the imputed datasets
  # (okay as long as m is the LAST variable in Z of each fit)
  m <- unlist(lapply(BKMRfits.Y, function(fit) fit$Z[,ncol(fit$Z)]))
  if (is.null(m.value)){
    mnew.vec <- stats::quantile(m, probs=m.quant) # mediator set to certain quantiles
    labels   <- paste0("CDE",m.quant*100, "%")
  } else {
    mnew.vec <- m.value
    labels   <- paste0("CDE",m.value)
  }
  z.y = c(a, e.y)
  zstar.y = c(astar, e.y)

  toreturn$est <- matrix(NA, nrow=length(mnew.vec), ncol=5, dimnames=list(labels, c("mean","median","lower","upper","sd")))
  print(paste("Running", length(mnew.vec), "mediator values for CDE:"))
  for(i in seq_along(mnew.vec)){
    print(paste(i, "out of", length(mnew.vec)))
    mnew  <- mnew.vec[i]
    newZm <- rbind(c(z.y,mnew),c(zstar.y,mnew))

    # compute the CDE within each imputed dataset and stack the posterior samples
    CDE <- NULL
    for(k in seq_len(n.imp)){
      fit.y <- BKMRfits.Y[[k]]
      X.predict <- rep(0,ncol(fit.y$X)) # in the calculation for CDE this value doesn't matter since it will get cancelled out
      set.seed(seed + k - 1)
      CDE.mat <- bkmr::SamplePred(fit.y, Znew = newZm, Xnew = X.predict, sel=sel)
      CDE <- c(CDE, as.vector(CDE.mat[,"znew1"] - CDE.mat[,"znew2"]))
    }
    toreturn[[paste0(labels[i],".samp")]] <- CDE
    toreturn$est[labels[i],] <- postresults(CDE, alpha=alpha)[c("mean","median","lower","upper","sd")]
  }

  return(toreturn)
}
