library(pracma)
library(mvtnorm)

tic()

options(digits = 10)

########################################################
# Inputs
########################################################
w <- 10        # MA span
n <- 1         # tamanho de amostra
k <- 15        # ordem de aproximação
DESVIO <- 1 / sqrt(n)
target_ARL <- 370.4

# Relação exata para u1 = 0 (in-control): p = 1 - 1/ARL
target_p <- 1 - (1 / target_ARL)  # ~ 0.997299946

########################################################
# Matrizes de Covariância MA(w)
########################################################
Sigma_MA <- function(m, w, DESVIO){
  sigma2 <- DESVIO^2
  outer(1:m, 1:m, function(i, j){
    (sigma2 / w^2) * pmax(0, w - abs(i - j))
  })
}

Sigma2 <- Sigma_MA(k,     w, DESVIO)
Sigma3 <- Sigma_MA(k + 1, w, DESVIO)

########################################################
# Configuração GenzBretz (Alta Precisão)
########################################################
A <- GenzBretz(maxpts = 1e7, abseps = 1e-7, releps = 0)

########################################################
# Função Objetivo Direta
########################################################
f_obj <- function(LSC){
  # Fixa a semente para zerar a variância estocástica entre passos da uniroot
  set.seed(123)
  
  lower2 <- rep(-LSC, k);     upper2 <- rep(LSC, k)
  lower3 <- rep(-LSC, k + 1); upper3 <- rep(LSC, k + 1)
  
  R2 <- pmvnorm(lower = lower2, upper = upper2, mean = rep(0, k),     sigma = Sigma2, algorithm = A)[1]
  R3 <- pmvnorm(lower = lower3, upper = upper3, mean = rep(0, k + 1), sigma = Sigma3, algorithm = A)[1]
  
  p_calculado <- R3 / R2
  
  # ARL equivalente calculado diretamente
  ARL_calc <- 1 / (1 - p_calculado)
  
  return(ARL_calc - target_ARL)
}

########################################################
# Otimização
########################################################
par_optim <- uniroot(f_obj, lower = 0.2, upper = 1.0, tol = 1e-5)

LSC_final <- par_optim$root
cat('LSC (k=15, w=10, n=1) =', LSC_final, "\n")
print(par_optim)

toc()