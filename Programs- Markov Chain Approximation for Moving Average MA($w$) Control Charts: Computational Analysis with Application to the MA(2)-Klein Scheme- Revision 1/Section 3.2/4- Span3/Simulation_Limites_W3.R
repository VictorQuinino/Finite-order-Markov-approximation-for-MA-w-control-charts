## ============================================================
## PROGRAM 1: MA(w) control chart calibration via CLASSICAL BISECTION
## Finds the control limit h (LSC = h, LIC = -h) such that the
## in-control ARL matches a target ARL0, for a moving average of
## span "span" (general w, tested here for span = 3).
##
## Output: prints h_final, which should be copied to Program 2.
## ============================================================

library(pracma)

tic()

## ============================================================
## INPUT PARAMETERS -- adjust everything here
## Adapt the control parameters below if necessary
## ============================================================

n       <- 1           # subsample size (n observations per time instant)
span    <- 2           # moving average span (w); w=2 was handled previously
ARL0    <- 370.4        # target in-control ARL
B       <- 10^7        # number of simulated run-lengths per evaluation of g(h)
lo      <- 2            # lower bound of the search interval for h
hi      <- 2.2          # upper bound of the search interval for h
tol     <- 0.01         # relative tolerance on the ARL (0.01 = 1%)
maxit   <- 30           # maximum number of bisection iterations
seed    <- NULL         # random seed (NULL = no fixed seed)

CmaxRL  <- 1e6          # run-length truncation factor (numerical safety)

n_val   <- 100000       # sample size used to validate the resulting h

## ============================================================
## FUNCTIONS -- no need to modify below this point
## ============================================================

# --------------------------------------------------------------
# 1) SINGLE RUN-LENGTH SIMULATOR for the MA(span) chart, given limit h
#    Follows the same burn-in + sequential monitoring logic used for
#    the MA(2) case, generalized to an arbitrary span.
# --------------------------------------------------------------
simula_RL_MAw <- function(h, u1 = 0, ARL0, CmaxRL, n, span) {
  
  LSC <- h
  LIC <- -h
  
  # ------------------------------------------------------------
  # Burn-in: generate sample means until the last 50 in-control
  # moving averages of order "span" fall within the control limits.
  # ------------------------------------------------------------
  n_medias <- 50 + (span - 1)
  
  repeat {
    amostras <- matrix(rnorm(n * n_medias, 0, 1), nrow = n_medias, ncol = n)
    medias   <- rowMeans(amostras)
    
    MA <- stats::filter(medias, rep(1 / span, span), sides = 1)
    MA <- MA[!is.na(MA)]
    
    if (all(MA > LIC & MA < LSC)) break
  }
  
  # Keep the last (span - 1) sample means as the "memory" carried
  # forward into the sequential monitoring phase. hist_R[1] is the
  # most recent, hist_R[span-1] is the oldest retained mean.
  hist_R <- medias[n_medias:(n_medias - span + 2)]
  
  RL_max <- CmaxRL * ARL0
  
  RL <- 0
  repeat {
    R <- mean(rnorm(n, u1, 1))
    
    # Moving average of the current mean and the (span - 1) most
    # recent retained means
    M <- (R + sum(hist_R)) / span
    
    RL <- RL + 1
    if (M < LIC || M > LSC || RL >= RL_max) break
    
    # Slide the window: drop the oldest retained mean, insert the new one
    if (span > 2) {
      hist_R <- c(R, hist_R[1:(span - 2)])
    } else {
      hist_R <- R
    }
  }
  RL
}

# --------------------------------------------------------------
# 2) ghat(h): mean of B simulated run-lengths at a fixed h, minus ARL0
# --------------------------------------------------------------
ghat_MAw <- function(h, ARL0, B, CmaxRL, n, span, verbose = FALSE) {
  RLs <- numeric(B)
  for (i in 1:B) {
    RLs[i] <- simula_RL_MAw(h, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n, span = span)
  }
  media <- mean(RLs)
  if (verbose) cat(sprintf("  h = %.6f  ->  simulated ARL = %.3f\n", h, media))
  media - ARL0
}

# --------------------------------------------------------------
# 3) CLASSICAL BISECTION
# --------------------------------------------------------------
bissecao_MAw <- function(ARL0, B, lo, hi, tol, maxit, seed, CmaxRL, n, span) {
  
  if (!is.null(seed)) set.seed(seed)
  
  g_lo <- ghat_MAw(lo, ARL0, B, CmaxRL, n, span)
  g_hi <- ghat_MAw(hi, ARL0, B, CmaxRL, n, span)
  
  if (sign(g_lo) == sign(g_hi)) {
    stop("g(lo) and g(hi) have the same sign -- widen the [lo, hi] interval.")
  }
  
  historico <- data.frame(it = integer(), h = numeric(),
                          ARL_simulado = numeric(), g = numeric())
  
  for (it in 1:maxit) {
    mid   <- (lo + hi) / 2
    g_mid <- ghat_MAw(mid, ARL0, B, CmaxRL, n, span, verbose = TRUE)
    
    historico <- rbind(historico,
                       data.frame(it = it, h = mid,
                                  ARL_simulado = g_mid + ARL0, g = g_mid))
    
    if (abs(g_mid) < tol * ARL0) break
    
    if (sign(g_mid) == sign(g_lo)) {
      lo <- mid; g_lo <- g_mid
    } else {
      hi <- mid; g_hi <- g_mid
    }
  }
  
  list(h = mid, historico = historico,
       n_avaliacoes = it, RLs_totais = it * B)
}

## ============================================================
## EXECUTION
## ============================================================

res <- bissecao_MAw(ARL0 = ARL0, B = B, lo = lo, hi = hi,
                    tol = tol, maxit = maxit, seed = seed,
                    CmaxRL = CmaxRL, n = n, span = span)

cat("\n============================================\n")
cat("estimated h              :", res$h, "\n")
cat("g(h) evaluations          :", res$n_avaliacoes, "\n")
cat("total simulated run-lengths:", res$RLs_totais, "\n")
cat("============================================\n\n")

print(res$historico)

## ------------------------------------------------------------
## Independent validation with a larger run-length sample
## ------------------------------------------------------------

h_final <- res$h
RLs_val <- numeric(n_val)
for (i in 1:n_val) {
  RLs_val[i] <- simula_RL_MAw(h_final, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n, span = span)
}

cat("Validation with", n_val, "simulations:\n")
cat("  Mean ARL :", mean(RLs_val), "\n")
cat("  SD       :", sd(RLs_val), "\n")
cat("  Standard error of the mean:", sd(RLs_val) / sqrt(n_val), "\n\n")

cat("============================================\n")
cat("COPY THIS VALUE INTO PROGRAM 2:\n")
cat("h_final <-", h_final, "\n")
cat("============================================\n")

toc()
