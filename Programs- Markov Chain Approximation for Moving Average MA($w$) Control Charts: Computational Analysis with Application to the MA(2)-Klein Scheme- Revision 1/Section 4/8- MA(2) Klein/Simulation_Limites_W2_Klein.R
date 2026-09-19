## ============================================================
## PROGRAM 1 (2-of-2 rule): Calibration of the control limit h
## Finds h such that the in-control ARL equals ARL0, for the MA(2)
## chart with the "2 out of 2 consecutive points beyond the same
## limit" signaling rule.
## ============================================================

library(pracma)

tic()

## ============================================================
## INPUT PARAMETERS -- adjust everything here
##Adapt the control parameters below if necessary
## ============================================================

n       <- 5           # subgroup size (n observations per time point)
ARL0    <- 370.4       # desired in-control ARL (calibration target)
B       <- 10^7      # number of run lengths simulated per evaluation of g(h)
lo      <- 0.6         # lower bound of the search interval for h
hi      <- 0.9           # upper bound of the search interval for h
tol     <- 0.01       # relative tolerance on the ARL (0.01 = 1%)
maxit   <- 30          # maximum number of bisection iterations
seed    <- NULL        # random number generator seed (NULL = no fixed seed)

CmaxRL  <- 20          # run-length truncation factor (numerical safety) 

n_val   <- 1000      # sample size used to validate the h found

## ============================================================
## FUNCTIONS -- no need to change anything below this line
## ============================================================

# --------------------------------------------------------------
# 1) SIMULATOR OF A SINGLE RUN LENGTH under the 2-of-2 rule, given h
# --------------------------------------------------------------
simula_RL_MA2_regra22 <- function(h, u1 = 0, ARL0, CmaxRL, n) {

  LSC <- h
  LIC <- -h

  # burn-in: generates 50 MA(2) values within the limits, in-control process,
  # with no two consecutive MA(2) beyond the same limit
  n_medias <- 51
  repeat {
    amostras <- matrix(rnorm(n * n_medias, 0, 1), nrow = n_medias, ncol = n)
    medias   <- rowMeans(amostras)
    M2 <- (medias[-1] + medias[-n_medias]) / 2

    acima  <- M2 >= LSC
    abaixo <- M2 <= LIC
    duas_acima  <- any(acima[-1]  & acima[-length(acima)])
    duas_abaixo <- any(abaixo[-1] & abaixo[-length(abaixo)])

    if (!(duas_acima | duas_abaixo)) break
  }
  R1 <- medias[n_medias]

  # initialize the consecutive-violation counters from the last burn-in mean
  if (R1 > LSC)      { s1 <- 1; s2 <- 0 }
  else if (R1 < LIC) { s1 <- 0; s2 <- 1 }
  else               { s1 <- 0; s2 <- 0 }

  RL_max <- CmaxRL * ARL0

  RL <- 0
  repeat {
    R  <- mean(rnorm(n, u1, 1))
    M  <- (R + R1) / 2
    RL <- RL + 1

    if (M < LIC)      { s2 <- s2 + 1; s1 <- 0 }
    else if (M > LSC) { s1 <- s1 + 1; s2 <- 0 }
    else              { s1 <- 0; s2 <- 0 }

    if (s1 >= 2 || s2 >= 2 || RL >= RL_max) break
    R1 <- R
  }
  RL
}

# --------------------------------------------------------------
# 2) ghat(h): mean of B simulated run lengths with fixed h, minus ARL0
# --------------------------------------------------------------
ghat_MA2_regra22 <- function(h, ARL0, B, CmaxRL, n, verbose = FALSE) {
  RLs <- numeric(B)
  for (i in 1:B) RLs[i] <- simula_RL_MA2_regra22(h, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)
  media <- mean(RLs)
  if (verbose) cat(sprintf("  h = %.6f  ->  simulated ARL = %.3f\n", h, media))
  media - ARL0
}

# --------------------------------------------------------------
# 3) CLASSIC BISECTION
# --------------------------------------------------------------
bissecao_MA2_regra22 <- function(ARL0, B, lo, hi, tol, maxit, seed, CmaxRL, n) {

  if (!is.null(seed)) set.seed(seed)

  g_lo <- ghat_MA2_regra22(lo, ARL0, B, CmaxRL, n)
  g_hi <- ghat_MA2_regra22(hi, ARL0, B, CmaxRL, n)

  if (sign(g_lo) == sign(g_hi)) {
    stop("g(lo) and g(hi) have the same sign — widen the interval [lo, hi].")
  }

  historico <- data.frame(it = integer(), h = numeric(),
                          ARL_simulado = numeric(), g = numeric())

  for (it in 1:maxit) {
    mid   <- (lo + hi) / 2
    g_mid <- ghat_MA2_regra22(mid, ARL0, B, CmaxRL, n, verbose = TRUE)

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

res <- bissecao_MA2_regra22(ARL0 = ARL0, B = B, lo = lo, hi = hi,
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
for (i in 1:n_val) RLs_val[i] <- simula_RL_MA2_regra22(h_final, u1 = 0, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)

cat("Validation with", n_val, "simulations:\n")
cat("  Mean ARL  :", mean(RLs_val), "\n")
cat("  SD        :", sd(RLs_val), "\n")
cat("  Standard error of the mean:", sd(RLs_val) / sqrt(n_val), "\n\n")

cat("============================================\n")
cat("COPY THIS VALUE TO PROGRAM 2:\n")
cat("h_final <-", h_final, "\n")
cat("============================================\n")

toc()
