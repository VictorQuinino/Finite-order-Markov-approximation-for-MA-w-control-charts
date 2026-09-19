## ============================================================
## PROGRAM 2 (2-of-2 rule): Out-of-control performance of the MA(2)
## chart under the "2 out of 2 consecutive points beyond the same
## limit" signaling rule.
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

n       <- 5                  # subgroup size (n observations per time point)
ARL0    <- 370.4              # target in-control ARL (for reference/truncation only)
h_final <- 0.7284647166  # <-- PASTE HERE the h obtained in Program 1

CmaxRL  <- 1e6                # run-length truncation factor (numerical safety)

n_sim   <- 10^7               # number of simulations per shift

UU      <- c(0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.25, 1.5)
# mean shifts to test

## ============================================================
## FUNCTION -- no need to change anything below this line
## ============================================================

simula_RL_MA2_regra22 <- function(h, u1 = 0, ARL0, CmaxRL, n) {

  LSC <- h
  LIC <- -h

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
    GG[i] <- simula_RL_MA2_regra22(h_final, u1 = u1, ARL0 = ARL0, CmaxRL = CmaxRL, n = n)
  }
  Result[ii, ] <- c(u1, mean(GG), sd(GG))
  cat(sprintf("delta = %.2f  ARL = %.4f  SDRL = %.4f\n", u1, Result[ii,2], Result[ii,3]))
}

Result2 <- data.frame(Result)
names(Result2) <- c("delta", "ARL", "SDRL")

cat("\n")
print(Result2)

write_xlsx(Result2, "Result_ARL_regra22.xlsx")

toc()
