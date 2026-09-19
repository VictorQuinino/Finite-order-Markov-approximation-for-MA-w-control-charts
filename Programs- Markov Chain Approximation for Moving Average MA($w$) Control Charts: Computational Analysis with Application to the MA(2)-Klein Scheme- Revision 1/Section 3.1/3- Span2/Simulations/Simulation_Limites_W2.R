library(pracma)

tic()

## ============================================================
## INPUT PARAMETERS -- adjust everything here
##Adapt the control parameters below if necessary
## ============================================================

n       <- 1          # subsample size (n observations per time point)
ARL0    <- 370.4      # desired in-control ARL (calibration target)
B       <- 10^7      # number of run lengths simulated per evaluation of g(h)
lo      <- 1          # lower bound of the search interval for h
hi      <- 2.5        # upper bound of the search interval for h
tol     <- 0.001      # relative tolerance on the ARL (0.01 = 1%)
maxit   <- 30         # maximum number of bisection iterations
seed    <- NULL       # random number generator seed (NULL = no fixed seed)

CmaxRL  <- 1e6        # run-length truncation factor (numerical safety)

n_val   <- 100000     # sample size used to validate the h found

## ============================================================
## FUNCTIONS -- no need to change anything below this line
## ============================================================

# --------------------------------------------------------------
# 1) SIMULATOR OF A SINGLE RUN LENGTH, given the limit h
# --------------------------------------------------------------
simula_RL_MA2 <- function(h, u1 = 0, ARL0, CmaxRL, n = n) {
  
  LSC <- h
  LIC <- -h
  
  # burn-in: generates 50 MA(2) values within the limits, in-control process
  # each "mean" is the mean of n N(0,1) observations
  n_medias <- 51
  repeat {
    amostras <- matrix(rnorm(n * n_medias, 0, 1), nrow = n_medias, ncol = n)
    medias   <- rowMeans(amostras)
    M2 <- (medias[-1] + medias[-n_medias]) / 2
    if (all(M2 > LIC & M2 < LSC)) break
  }
  R1 <- medias[n_medias]
  
  RL_max <- CmaxRL * ARL0
  
  RL <- 0
  repeat {
    R  <- mean(rnorm(n, u1, 1))
    M  <- (R + R1) / 2
    RL <- RL + 1
    if (M < LIC || M > LSC || RL >= RL_max) break
    R1 <- R
  }
  RL
}

# --------------------------------------------------------------
# 2) ghat(h): mean of B simulated run lengths with fixed h, minus ARL0
# --------------------------------------------------------------
ghat_MA2 <- function(h, ARL0, B, CmaxRL, n, verbose = FALSE) {
  RLs <- numeric(B)
  for (i in 1:B) RLs[i] <- simula_RL_MA2(h, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)
  media <- mean(RLs)
  if (verbose) cat(sprintf("  h = %.6f  ->  simulated ARL = %.3f\n", h, media))
  media - ARL0
}

# --------------------------------------------------------------
# 3) CLASSIC BISECTION
# --------------------------------------------------------------
bissecao_MA2 <- function(ARL0, B, lo, hi, tol, maxit, seed, CmaxRL, n) {
  
  if (!is.null(seed)) set.seed(seed)
  
  g_lo <- ghat_MA2(lo, ARL0, B, CmaxRL, n)
  g_hi <- ghat_MA2(hi, ARL0, B, CmaxRL, n)
  
  if (sign(g_lo) == sign(g_hi)) {
    stop("g(lo) and g(hi) have the same sign — widen the interval [lo, hi].")
  }
  
  historico <- data.frame(it = integer(), h = numeric(),
                          ARL_simulado = numeric(), g = numeric())
  
  for (it in 1:maxit) {
    mid   <- (lo + hi) / 2
    g_mid <- ghat_MA2(mid, ARL0, B, CmaxRL, n, verbose = TRUE)
    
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

res <- bissecao_MA2(ARL0 = ARL0, B = B, lo = lo, hi = hi,
                    tol = tol, maxit = maxit, seed = seed, CmaxRL = CmaxRL, n = n)

cat("\n============================================\n")
cat("estimated h            :", res$h, "\n")
cat("evaluations of g(h)    :", res$n_avaliacoes, "\n")
cat("total simulated RLs    :", res$RLs_totais, "\n")
cat("============================================\n\n")

print(res$historico)

## ------------------------------------------------------------
## Independent validation with a larger sample of RLs
## ------------------------------------------------------------

h_final <- res$h
RLs_val <- numeric(n_val)
for (i in 1:n_val) RLs_val[i] <- simula_RL_MA2(h_final, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)

cat("Validation with", n_val, "simulations:\n")
cat("  Mean ARL  :", mean(RLs_val), "\n")
cat("  SD        :", sd(RLs_val), "\n")
cat("  Standard error of the mean:", sd(RLs_val) / sqrt(n_val), "\n\n")

cat("============================================\n")
cat("COPY THIS VALUE TO PROGRAM 2:\n")
cat("h_final <-", h_final, "\n")
cat("============================================\n")

toc()