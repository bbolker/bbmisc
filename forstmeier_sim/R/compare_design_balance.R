## Type I error rates for randomized vs. near-orthogonal predictor designs
## (m = 6 two-level factors with all two-way interactions, k = 21):
## full model ("unsel") and after backward step() ("sel").
## "random" redraws make_predictors() for every replicate; "optimized" uses
## one fixed design per N with correlations among model-matrix columns
## reduced by level swaps.
## Usage: Rscript forstmeier_sim/R/compare_design_balance.R  (a few minutes on 31 cores)
source(here::here("forstmeier_sim", "R", "simulate_fig1.R"))
RhpcBLASctl::blas_set_num_threads(1); options(contrasts=c("contr.sum","contr.poly"))
set.seed(20261229)
m <- 6; f <- build_formula(m, TRUE)
mm <- function(X) model.matrix(f[-2], X)[,-1]
score <- function(X) { C <- suppressWarnings(cor(mm(X))); if (anyNA(C)) Inf else sum(C[upper.tri(C)]^2) }
## near-orthogonal design: swap levels within a column while it reduces squared correlations
optdes <- function(N, iter=20000) { X <- make_predictors(N,m); s <- score(X)
  for (i in seq_len(iter)) { j <- sample(m,1); x <- X[[j]]
    k <- c(sample(which(x=="lo"),1), sample(which(x=="hi"),1)); Y <- X; Y[[j]][k] <- x[rev(k)]
    s2 <- score(Y); if (s2 < s) { X <- Y; s <- s2 } }
  X }
one <- function(X, sel) { d <- data.frame(y=rnorm(nrow(X)), X); fit <- do.call(lm, list(f, data=d))
  u <- any_significant(fit); c(unsel=u, sel=if (sel) any_significant(step(fit, trace=0)) else NA) }
nc <- max(1, parallel::detectCores()-1, na.rm=TRUE); RNGkind("L'Ecuyer-CMRG"); set.seed(20261229)
for (N in c(30,50,200)) {
  O <- optdes(N)
  for (type in c("random","optimized")) {
    r <- parallel::mclapply(1:5000, function(i) one(if (type=="random") make_predictors(N,m) else O, TRUE), mc.cores=nc)
    cat(N, type, "mean sq cor:", signif(if (type=="random") mean(replicate(200, score(make_predictors(N,m))))/210 else score(O)/210,2),
        " FWER:", round(rowMeans(do.call(cbind,r), na.rm=TRUE),3), "\n")
  }
}
cat("expected", 1-0.95^21, "\n")
