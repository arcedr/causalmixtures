#' Estimate total effect for BKMR
#'
#' @param a exposure variables at current level
#' @param astar exposure variables at counterfactual level
#' @param e.y effect modifier for the outcome variable
#' @param fit.y.TE total effect model fit regressing outcome on exposures, effect modifiers and confounders on outcome
#' @param X.predict.Y counfounders for outcome
#' @param alpha 1-confidence interval
#' @param sel a vector selecting which iterations of the fit should be retained or inference
#' @param seed the random seed to use to evaluate the code
#' @return Totak effect for BKMR
#' @export
#'
TE.bkmr.MI <- function(a, astar, e.y, fit.y.TE, X.predict.Y, alpha=0.05, sel, seed){

  toreturn <- list()
  toreturn$est <- matrix(NA, nrow=1, ncol=5, dimnames=list("TE", c("mean","median","lower","upper","sd")))


  YaYastar <- YaYastar.SamplePred(a, astar, e.y, fit.y.TE, X.predict.Y, sel, seed)
  Ya     <- YaYastar$Ya
  Yastar <- YaYastar$Yastar

  toreturn$TE.samp     <- as.vector(Ya - Yastar)
  toreturn$Ya.samp     <- as.vector(Ya)
  toreturn$Yastar.samp <- as.vector(Yastar)

  # TE.sum <- postresults(toreturn$TE, alpha=alpha)
  toreturn$est[1, ]  <- postresults(toreturn$TE, alpha=alpha)[c("mean","median","lower","upper","sd")]
  return(toreturn)
}
