## ============================================================
## PROGRAM 2: Out-of-control performance of the MA(2) chart
## Uses a control limit h ALREADY COMPUTED (by Program 1)
## and generates the ARL/SDRL table for several mean shifts.
## ============================================================

library(pracma)
library(writexl)

tic()

## ============================================================
## INPUT PARAMETERS -- adjust everything here
##Adapt the control parameters below if necessary
## ============================================================

n       <- 1                # subsample size (n observations per time point)
ARL0    <- 370.4            # target in-control ARL (for reference/truncation only)
h_final <- 2.1083708  # <-- PASTE HERE the h obtained in Program 1

CmaxRL  <- 1e6              # run-length truncation factor (numerical safety)

n_sim   <- 10^7            # number of simulations per shift

UU      <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5)
# mean shifts to test

## ============================================================
## FUNCTION -- no need to change anything below this line
## ============================================================

simula_RL_MA2 <- function(h, u1 = 0, ARL0, CmaxRL, n = 1) {
  
  LSC <- h
  LIC <- -h
  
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

## ============================================================
## OUT-OF-CONTROL ARL/SDRL TABLE
## ============================================================

cat("Using h_final =", h_final, " (LSC =", h_final, ", LIC =", -h_final, ")\n\n")

Result <- matrix(0, length(UU), 3)

for (ii in seq_along(UU)) {
  u1 <- UU[ii]
  print(u1)
  GG <- numeric(n_sim)
  for (i in 1:n_sim) {
    GG[i] <- simula_RL_MA2(h_final, u1 = u1, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)
  }
  Result[ii, ] <- c(u1, mean(GG), sd(GG))
  cat(sprintf("delta = %.2f  ARL = %.4f  SDRL = %.4f\n", u1, Result[ii,2], Result[ii,3]))
}

Result2 <- data.frame(Result)
names(Result2) <- c("delta", "ARL", "SDRL")

cat("\n")
print(Result2)

write_xlsx(Result2, "Result_ARL1.xlsx")

toc()