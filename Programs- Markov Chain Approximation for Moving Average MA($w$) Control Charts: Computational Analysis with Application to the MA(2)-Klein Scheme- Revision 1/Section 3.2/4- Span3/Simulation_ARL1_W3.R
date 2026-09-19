## ============================================================
## PROGRAM 2: MA(w) out-of-control performance
## Uses a control limit h ALREADY CALIBRATED (via Program 1) and
## generates the ARL/SDRL table for several mean shifts.
## ============================================================

library(pracma)

tic()

## ============================================================
## INPUT PARAMETERS -- adjust everything here
## Adapt the control parameters below if necessary
## ============================================================

n       <- 1                  # subsample size (n observations per time instant)
span    <- 3                  # moving average span (w)
ARL0    <- 370.4              # in-control target ARL (for reference/truncation only)
h_final <- 1.70284762735622   # <-- PASTE HERE the h obtained from Program 1

CmaxRL  <- 1e6                # run-length truncation factor (numerical safety)

n_sim   <- 10^7            # number of simulations per shift

UU      <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5)
# mean shifts to be evaluated

## ============================================================
## FUNCTION -- no need to modify below this point
## ============================================================

simula_RL_MAw <- function(h, u1 = 0, ARL0, CmaxRL, n, span) {
  
  LSC <- h
  LIC <- -h
  
  n_medias <- 50 + (span - 1)
  
  repeat {
    amostras <- matrix(rnorm(n * n_medias, 0, 1), nrow = n_medias, ncol = n)
    medias   <- rowMeans(amostras)
    
    MA <- stats::filter(medias, rep(1 / span, span), sides = 1)
    MA <- MA[!is.na(MA)]
    
    if (all(MA > LIC & MA < LSC)) break
  }
  
  hist_R <- medias[n_medias:(n_medias - span + 2)]
  
  RL_max <- CmaxRL * ARL0
  
  RL <- 0
  repeat {
    R <- mean(rnorm(n, u1, 1))
    M <- (R + sum(hist_R)) / span
    
    RL <- RL + 1
    if (M < LIC || M > LSC || RL >= RL_max) break
    
    if (span > 2) {
      hist_R <- c(R, hist_R[1:(span - 2)])
    } else {
      hist_R <- R
    }
  }
  RL
}

## ============================================================
## OUT-OF-CONTROL ARL/SDRL TABLE
## ============================================================

cat("Using h_final =", h_final, " (LSC =", h_final, ", LIC =", -h_final, ")\n\n")

Result <- matrix(0, length(UU), 3)

for (ii in seq_along(UU)) {
  u1 <- UU[ii]
  
  GG <- numeric(n_sim)
  for (i in 1:n_sim) {
    GG[i] <- simula_RL_MAw(h_final, u1 = u1, ARL0 = ARL0, CmaxRL = CmaxRL, n, span = span)
  }
  Result[ii, ] <- c(u1, mean(GG), sd(GG))
  cat(sprintf("delta = %.2f  ARL = %.4f  SDRL = %.4f\n", u1, Result[ii, 2], Result[ii, 3]))
}

Result2 <- data.frame(Result)
names(Result2) <- c("delta", "ARL", "SDRL")

cat("\n")
print(Result2)

writexl::write_xlsx(Result2, "Result_ARL1_MAw.xlsx")

toc()
