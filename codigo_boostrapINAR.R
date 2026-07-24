if(FALSE){

InarFit1 <- function(NtMQC, VI, niter = 550, eps = 1e-12, xb_mat = NULL) {
  N <- length(NtMQC)
  
  # Cria a matriz de desenho apenas se ela não for passada como argumento
  if (is.null(xb_mat)) {
    t <- 1:N
    xb_mat <- cbind(1, sin(2 * pi * t / 52.25))
  }
  
  # Fatias de vetores para evitar indexação repetitiva (de 2 a N)
  y_curr <- NtMQC[-1]
  y_lag  <- NtMQC[-N]
  xb_sub <- xb_mat[-1, , drop = FALSE]
  
  betaI <- VI
  
  # Cálculo inicial (fora do loop, exatamente como no seu código)
  lambda <- exp(xb_sub %*% betaI[1:2])
  ct <- 1 / (((1 - betaI[3]) * betaI[3]) * y_lag + lambda)
  
  istop <- 0
  ic <- 0
  
  # ADICIONADO: verificação ic < niter para evitar loops infinitos em dados ruins
  while (istop == 0 && ic < niter) {
    ic <- ic + 1
    
    # Atualiza lambda e resíduos vetorizados (Sem loops!)
    lambda <- exp(xb_sub %*% betaI[1:2])
    et <- y_curr - betaI[3] * y_lag - lambda
    
    # Matriz de derivadas D (dimensão: [N-1] x 3)
    # Colunas equivalem aos seus X[1,], X[2,] e X[3,]
    D <- -cbind(lambda, xb_sub[, 2] * lambda, y_lag)
    
    # Vetor Gradiente (Seu X1) - somatório via produto cruzado instantâneo
    X1 <- crossprod(D, et * ct)
    
    # Matriz Hessiana / Informação (Seu Y) - somatório matricial em C
    Y <- crossprod(D, D * c(ct))
    
    # Atualização dos parâmetros: resolve(Y, X1) equivale a solve(Y) %*% X1, mas é mais rápido
    betaF <- betaI - as.vector(solve.default(Y, X1))
    
    # Critério de convergência
    if (sqrt(sum((betaF - betaI)^2)) < eps) {
      istop <- 1
    }
    
    betaI <- betaF
  }
  
  return(betaI)
}



library(parallel) # Para processamento em múltiplos núcleos

# =========================================================================
# 0. PRÉ-CÁLCULOS E FUNÇÕES DE ALTA PERFORMANCE (FORA DOS LOOPS)
# =========================================================================

N <- 500
t <- 1:N
sint <- sin(2 * pi * t / 52.25)

# Matrizes de desenho fixas para os GLMs
X_mat_sim  <- cbind(1, sint) # Para o ajuste inicial
X_mat_boot <- cbind(1, sint) # Para os bootstraps

beta0  <- log(15)
beta_1 <- 0.20
alpha  <- 0.294
mu0    <- exp(beta0 + beta_1 * sint)

# Função hiper-rápida para calcular o PACF no lag 1
fast_acf1 <- function(x) {
  x_ctr <- x - mean.default(x)
  sum(x_ctr[-1] * x_ctr[-N]) / sum(x_ctr^2)
}

# Função InarFit1 Otimizada (Vetorizada + Sem loops no sistema linear)
InarFit1 <- function(NtMQC, VI, niter = 550, eps = 1e-12, xb_mat = NULL) {
  N <- length(NtMQC)
  if (is.null(xb_mat)) {
    t <- 1:N
    xb_mat <- cbind(1, sin(2 * pi * t / 52.25))
  }
  
  y_curr <- NtMQC[-1]
  y_lag  <- NtMQC[-N]
  xb_sub <- xb_mat[-1, , drop = FALSE]
  
  betaI <- VI
  lambda <- exp(xb_sub %*% betaI[1:2])
  ct <- 1 / (((1 - betaI[3]) * betaI[3]) * y_lag + lambda)
  
  istop <- 0
  ic <- 0
  
  while (istop == 0 && ic < niter) {
    ic <- ic + 1
    lambda <- exp(xb_sub %*% betaI[1:2])
    et <- y_curr - betaI[3] * y_lag - lambda
    
    D <- -cbind(lambda, xb_sub[, 2] * lambda, y_lag)
    X1 <- crossprod(D, et * ct)
    Y  <- crossprod(D, D * c(ct))
    
    betaF <- betaI - as.vector(solve.default(Y, X1))
    
    if (sqrt(sum((betaF - betaI)^2)) < eps) {
      istop <- 1
    }
    betaI <- betaF
  }
  return(betaI)
}

# =========================================================================
# 1. FUNÇÃO PRINCIPAL DA SIMULAÇÃO (MONTE CARLO + BOOTSTRAP)
# =========================================================================

rodar_simulacao <- function(y, Nc = 100) {
  
  set.seed(y) 
  
  # --- Simular e ajustar INAR(1) ---
  lambda <- rpois(n = N, mu0)
  Nt <- numeric(N)
  Nt[1] <- round(mu0[1] / (1 - alpha), 0)
  for (i in 2:N) {
    Nt[i] <- rbinom(n = 1, size = Nt[i - 1], prob = alpha) + lambda[i]
  }
  
  # Proteção para o ajuste inicial
  fit_ini_tentativa <- tryCatch({
    fit_coef <- glm.fit(x = X_mat_sim, y = Nt, family = poisson())$coefficients
    res_fit  <- Nt - exp(X_mat_sim %*% fit_coef)
    acffit   <- fast_acf1(res_fit)
    VIb      <- c(log((1 - acffit) * mean.default(Nt)), fit_coef[2], acffit)
    InarFit1(Nt, VIb, xb_mat = X_mat_sim)
  }, error = function(e) NULL)
  
  if (is.null(fit_ini_tentativa) || any(is.na(fit_ini_tentativa))) {
    return(matrix(NA_real_, Nc, 9)) # Retorna NA se a série inicial for muito atípica
  }
  fit1 <- fit_ini_tentativa
  
  # --- Mean ---
  mu0s <- exp(X_mat_sim %*% fit1[1:2])
  muNt <- numeric(N)
  E0   <- exp(fit1[1]) / (1 - sum(fit1[3]))
  muNt[1] <- fit1[3] * E0 + mu0s[1]
  for (j in 2:N) { 
    muNt[j] <- fit1[3] * muNt[j - 1] + mu0s[j]
  }
  
  # --- Resíduos Vetorizados ---
  res <- (Nt - muNt) / sqrt(muNt)
  
  xt <- res - fit1[3] * c(0, res[-N])
  xt[1] <- res[1]
  
  Nt1 <- numeric(N)
  Nt1[1] <- Nt[1]
  for (int in 2:N) {
    Nt1[int] <- rbinom(n = 1, size = Nt[int - 1], prob = fit1[3]) + round(mu0s[int])
  }
  ResI <- Nt - Nt1
  
  Nt_lag <- c(0, Nt[-N])
  Et <- Nt_lag * fit1[3] + mu0s
  Et[1] <- Nt[1]
  Vt <- Nt_lag * fit1[3] * (1 - fit1[3]) + mu0s
  Vt[1] <- mu0s[1]
  ResC <- (Nt - Et) / sqrt(Vt)
  
  # --- Bootstraps ---
  Bo1 <- Bo2 <- Bo3 <- matrix(NA_real_, Nc, 3)
  
  for (jk in 1:Nc) {
    
    # --- Bootstrap 1 ---
    try({
      r1  <- sample(xt, N, replace = TRUE)
      rt1 <- numeric(N)
      rt1[1] <- r1[1]
      for (i in 2:N) {
        rt1[i] <- fit1[3] * rt1[i - 1] + r1[i]
      }
      
      Int1 <- muNt * (1 + rt1 * muNt^(-0.5))
      y_int1 <- round(pmax(0, Int1)) # pmax(0, ...) impede valores negativos na Poisson!
      
      fitP_coef1 <- glm.fit(x = X_mat_boot, y = y_int1, family = poisson())$coefficients
      acffit1 <- fast_acf1(y_int1 - exp(X_mat_boot %*% fitP_coef1))
      
      VIb1 <- c(log((1 - acffit1) * mean.default(Int1)), fitP_coef1[2], acffit1)
      Bo1[jk, ] <- InarFit1(NtMQC = Int1, VI = VIb1, xb_mat = X_mat_boot)
    }, silent = TRUE)
    
    # --- Bootstrap 2 ---
    try({
      r2 <- sample(ResI, N, replace = TRUE)
      Int2 <- numeric(N)
      Int2[1] <- round(mu0s[1] + r2[1])
      for (i in 2:N) {
        Int2[i] <- rbinom(n = 1, size = Int2[i - 1], prob = fit1[3]) + round(mu0s[i] + r2[i])
      }
      
      y_int2 <- round(pmax(0, Int2)) # Impede valores negativos
      fitP_coef2 <- glm.fit(x = X_mat_boot, y = y_int2, family = poisson())$coefficients
      acffit2 <- fast_acf1(y_int2 - exp(X_mat_boot %*% fitP_coef2))
      
      VIb2 <- c(log((1 - acffit2) * mean.default(Int2)), fitP_coef2[2], acffit2)
      Bo2[jk, ] <- InarFit1(NtMQC = Int2, VI = VIb2, xb_mat = X_mat_boot)
    }, silent = TRUE)
    
    # --- Bootstrap 3 ---
    try({
      r3 <- sample(ResC, N, replace = TRUE)
      Int3 <- numeric(N)
      Int3[1] <- r3[1] * sqrt(mu0s[1]) + mu0s[1]
      for (jj in 2:N) {
        Int3[jj] <- r3[jj] * sqrt(fit1[3] * (1 - fit1[3]) * Int3[jj - 1] + mu0s[jj]) + fit1[3] * Int3[jj - 1] + mu0s[jj]
      }
      
      y_int3 <- round(pmax(0, Int3)) # Impede valores negativos
      fitP_coef3 <- glm.fit(x = X_mat_boot, y = y_int3, family = poisson())$coefficients
      acffit3 <- fast_acf1(y_int3 - exp(X_mat_boot %*% fitP_coef3))
      
      VIb3 <- c(log((1 - acffit3) * mean.default(Int3)), fitP_coef3[2], acffit3)
      Bo3[jk, ] <- InarFit1(NtMQC = Int3, VI = VIb3, xb_mat = X_mat_boot)
    }, silent = TRUE)
  }
  
  return(cbind(Bo1, Bo2, Bo3))
}

# =========================================================================
# 2. EXECUÇÃO EM PARALELO
# =========================================================================

sim <- 1000
Nc  <- 100

# Aviso: mclapply funciona em Linux/Mac. Em Windows, use parLapply ou deixe mc.cores = 1.
n_cores <- max(1, detectCores() - 1) 
lista_resultados <- mclapply(1:sim, rodar_simulacao, Nc = Nc, mc.cores = n_cores)

# Empilha tudo na matriz final
result <- do.call(rbind, lista_resultados)

# =========================================================================
# 3. DIAGNÓSTICO E GERAÇÃO DA TABELA FINAL (BIAS, RMSE, WIDTH, COV%)
# =========================================================================

res_limpo <- suppressWarnings(matrix(as.numeric(result), ncol = 9))
verdadeiros <- c(log(15), 0.20, 0.294) # beta0, beta1, alpha1

sim_real <- floor(nrow(res_limpo) / Nc)
if (sim_real == 0) stop("A matriz não possui linhas suficientes para uma simulação completa.")

est_sim   <- matrix(NA, nrow = sim_real, ncol = 9)
cov_sim   <- matrix(NA, nrow = sim_real, ncol = 9)
width_sim <- matrix(NA, nrow = sim_real, ncol = 9)

for (y in 1:sim_real) {
  idx <- (1 + Nc * (y - 1)):(y * Nc)
  bloco <- res_limpo[idx, , drop = FALSE]
  
  for (col in 1:9) {
    vals <- bloco[, col]
    vals <- vals[!is.na(vals)] # Ignora falhas numéricas
    
    if (length(vals) >= 10) {
      est_sim[y, col] <- mean(vals)
      
      # IC 95% Bootstrap (Percentis)
      q_inf <- quantile(vals, probs = 0.025, names = FALSE)
      q_sup <- quantile(vals, probs = 0.975, names = FALSE)
      
      width_sim[y, col] <- q_sup - q_inf
      
      param_idx <- ((col - 1) %% 3) + 1
      val_real  <- verdadeiros[param_idx]
      cov_sim[y, col] <- as.numeric(val_real >= q_inf && val_real <= q_sup)
    }
  }
}

# Estruturação da Tabela
tabela_final <- matrix(NA, nrow = 3, ncol = 12)
rownames(tabela_final) <- c("beta0", "beta1", "alpha1")
colnames(tabela_final) <- c(
  "M1_Bias", "M1_RMSE", "M1_Width", "M1_Cov(%)",
  "M2_Bias", "M2_RMSE", "M2_Width", "M2_Cov(%)",
  "M3_Bias", "M3_RMSE", "M3_Width", "M3_Cov(%)"
)

for (metodo in 1:3) {
  for (param in 1:3) {
    col_idx  <- (metodo - 1) * 3 + param
    
    estimativas <- est_sim[, col_idx];   estimativas <- estimativas[!is.na(estimativas)]
    coberturas  <- cov_sim[, col_idx];   coberturas  <- coberturas[!is.na(coberturas)]
    larguras    <- width_sim[, col_idx]; larguras    <- larguras[!is.na(larguras)]
    
    val_real <- verdadeiros[param]
    
    col_tab <- (metodo - 1) * 4 + 1
    tabela_final[param, col_tab]     <- round(mean(estimativas - val_real), 4)
    tabela_final[param, col_tab + 1] <- round(sqrt(mean((estimativas - val_real)^2)), 4)
    tabela_final[param, col_tab + 2] <- round(mean(larguras), 4)
    tabela_final[param, col_tab + 3] <- round(mean(coberturas) * 100, 1)
  }
}

# Imprime o resultado formatado no console
print(as.data.frame(tabela_final))
} # Código Boostraps Scenario 1 - Table 4


if(FALSE){
# Instale os pacotes se não os tiver:
# install.packages(c("doParallel", "foreach"))

library(doParallel)
library(foreach)

#########################################################
# 1. FUNÇÃO DE ESTIMAÇÃO INAR(1,4) OTIMIZADA E VETORIZADA
#########################################################
InarFit3_opt <- function(NtMQC, VI, t_vec, cost_vec, niter=550, eps=1e-12) {
  N <- length(NtMQC)
  
  # Cria vetores defasados de forma rápida
  Nt_lag1 <- c(NA, NtMQC[1:(N-1)])
  Nt_lag4 <- c(rep(NA, 4), NtMQC[1:(N-4)])
  
  # Matriz de covariáveis (Intersepto, t, cost)
  Xexp <- cbind(1, t_vec, cost_vec)
  betaI <- VI
  
  # Filtra apenas os índices a partir de 5 (evita loops)
  idx <- 5:N
  Nt_sub <- NtMQC[idx]
  Nt_l1_sub <- Nt_lag1[idx]
  Nt_l4_sub <- Nt_lag4[idx]
  Xexp_sub <- Xexp[idx, ]
  t_sub <- t_vec[idx]
  cost_sub <- cost_vec[idx]
  
  istop <- 0
  ic <- 0
  
  while(istop == 0 && ic < niter) {
    ic <- ic + 1
    
    # Cálculos vetorizados (sem for loop)
    lambda_sub <- as.vector(exp(Xexp_sub %*% betaI[1:3]))
    
    ct_inv <- ((1 - betaI[4]) * betaI[4]) * Nt_l1_sub + 
      ((1 - betaI[5]) * betaI[5]) * Nt_l4_sub + 
      lambda_sub
    ct <- 1 / ct_inv
    
    et <- Nt_sub - betaI[4] * Nt_l1_sub - betaI[5] * Nt_l4_sub - lambda_sub
    
    # Construção vetorizada da Matriz X (N_sub x 5)
    X_mat <- cbind(-lambda_sub,
                   -t_sub * lambda_sub,
                   -cost_sub * lambda_sub,
                   -Nt_l1_sub,
                   -Nt_l4_sub)
    
    # X1 e Y calculados via funções C internas altamente otimizadas
    X1 <- colSums(X_mat * et * ct)
    Y <- crossprod(X_mat, X_mat * ct) # Equivale a t(X) %*% diag(ct) %*% X
    
    # Atualização dos Betas (solve(Y, X1) é mais rápido e estável que solve(Y) %*% X1)
    betaF <- as.numeric(betaI - solve(Y, X1)) 
    
    check <- sqrt(sum((betaF - betaI)^2))
    if(is.na(check)) break # Proteção contra explosão numérica
    if(check < eps) { istop <- 1 }
    
    betaI <- betaF
  }
  return(betaI)
}

#########################################################
# 2. CONFIGURAÇÃO DA SIMULAÇÃO PARALELIZADA
#########################################################
sim <- 1000
Nc <- 100
N <- 500

# Variáveis globais fixas calculadas UMA única vez
t_fixo <- seq(1, N)
cost_fixo <- cos(2 * pi * t_fixo / 52.25)
X_glm <- cbind(1, t_fixo, cost_fixo) # Matriz base para glm.fit rápido

beta0 <- log(15); beta1 <- 0.001; beta2 <- -0.15; alpha1 <- 0.294; alpha4 <- 0.111
mu0_fixo <- exp(beta0 + beta1 * t_fixo + beta2 * cost_fixo)

# Configurar processamento paralelo (Usa todos os núcleos menos 1)
num_cores <- parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)

cat("Iniciando a simulação em paralelo usando", num_cores, "núcleos...\n")

# O foreach executará as 1000 simulações simultaneamente
Result_list <- foreach(y = 1:sim, .packages = "stats", .combine = rbind) %dopar% {
  
  # Arrays pré-alocados para velocidade
  Nt <- numeric(N)
  muNt <- numeric(N)
  xt <- numeric(N)
  
  lambda <- rpois(N, mu0_fixo)
  Nt[1] <- round(mu0_fixo[1] / (1 - alpha1 - alpha4), 0)
  Nt[2] <- rbinom(1, Nt[1], alpha1) + lambda[2]
  Nt[3] <- rbinom(1, Nt[2], alpha1) + lambda[3]
  Nt[4] <- rbinom(1, Nt[3], alpha1) + lambda[4]
  for(i in 5:N) {
    Nt[i] <- rbinom(1, Nt[i-1], alpha1) + rbinom(1, Nt[i-4], alpha4) + lambda[i]
  }
  
  # Usando glm.fit é infinitamente mais rápido que glm()
  fit_glm <- glm.fit(x = X_glm, y = Nt, family = poisson())
  acffit1 <- pacf(fit_glm$residuals, plot = FALSE)
  acffit <- acffit1$acf[1:4]
  VIb <- c(log((1 - abs(acffit[1] + acffit[4])) * mean(Nt)), fit_glm$coefficients[2:3], acffit[1], acffit[4])
  
  fit1 <- InarFit3_opt(Nt, VIb, t_fixo, cost_fixo)
  
  # Resíduos e Médias 
  mu0s <- exp(X_glm %*% fit1[1:3])
  E0 <- exp(fit1[1]) / (1 - sum(fit1[4] + fit1[5]))
  
  muNt[1] <- fit1[4] * E0 + mu0s[1]
  muNt[2] <- fit1[4] * muNt[1] + mu0s[2]
  muNt[3] <- fit1[4] * muNt[2] + mu0s[3]
  muNt[4] <- fit1[4] * muNt[3] + fit1[5] * E0 + mu0s[4]
  for(jr in 5:N){ 
    muNt[jr] <- fit1[4] * muNt[jr-1] + fit1[5] * muNt[jr-4] + mu0s[jr]
  }
  
  res <- (Nt - muNt) / sqrt(muNt)
  xt[1] <- res[1]
  xt[2] <- res[2] - fit1[4] * res[1]
  xt[3] <- res[3] - fit1[4] * res[2]
  xt[4] <- res[4] - fit1[4] * res[3]
  for(k in 5:N){
    xt[k] <- res[k] - fit1[4] * res[(k-1)] - fit1[5] * res[(k-4)]
  }
  
  # Resid 2
  Nt1 <- numeric(N)
  Nt1[1] <- Nt[1]
  Nt1[2] <- rbinom(1, Nt1[1], fit1[4]) + round(mu0s[2])
  Nt1[3] <- rbinom(1, Nt1[2], fit1[4]) + round(mu0s[3])
  Nt1[4] <- rbinom(1, Nt1[3], fit1[4]) + round(mu0s[4])
  for(int in 5:N){
    Nt1[int] <- rbinom(1, Nt1[int-1], fit1[4]) + rbinom(1, Nt1[int-4], fit1[5]) + round(mu0s[int])
  }
  ResI <- Nt - Nt1
  
  # Resid 3
  Et <- numeric(N); Vt <- numeric(N)
  Et[1:4] <- c(Nt[1], fit1[4]*Nt[1]+mu0s[2], fit1[4]*Nt[2]+mu0s[3], fit1[4]*Nt[3]+mu0s[4])
  Vt[1:4] <- c(mu0s[1], fit1[4]*(1-fit1[4])*Nt[1]+mu0s[2], fit1[4]*(1-fit1[4])*Nt[2]+mu0s[3], fit1[4]*(1-fit1[4])*Nt[3]+mu0s[4])
  
  for(ii in 5:N){
    Et[ii] <- Nt[ii-1] * fit1[4] + Nt[ii-4] * fit1[5] + mu0s[ii]
    Vt[ii] <- Nt[ii-1] * fit1[4] * (1-fit1[4]) + Nt[ii-4] * fit1[5] * (1-fit1[5]) + mu0s[ii]
  }
  ResC <- (Nt - Et) / sqrt(Vt)
  
  # Matrizes locais para os bootstraps
  Bo_local <- matrix(NA, Nc, 15)
  
  for (jk in 1:Nc) {
    # Bootstrap 1
    r1 <- sample(xt, N, replace = TRUE)
    rt1 <- numeric(N)
    rt1[1:4] <- c(r1[1], fit1[4]*r1[1]+r1[2], fit1[4]*r1[2]+r1[3], fit1[4]*r1[3]+r1[4])
    for(i in 5:N) rt1[i] <- fit1[4] * rt1[i-1] + fit1[5] * rt1[i-4] + r1[i]
    
    Int1 <- muNt * (1 + rt1 * muNt^(-0.5))
    
    fitP1 <- tryCatch(glm.fit(x = X_glm, y = round(Int1), family = poisson()), error=function(e) NULL)
    if(!is.null(fitP1)){
      acffit_t1 <- tryCatch(pacf(fitP1$residuals, plot=FALSE)$acf[1:4], error=function(e) rep(NA,4))
      if(!any(is.na(acffit_t1))){
        VIb1 <- c(log((1-abs(acffit_t1[1]+acffit_t1[4]))*mean(Int1)), fitP1$coefficients[2:3], abs(acffit_t1[1]), abs(acffit_t1[4]))
        Bo_local[jk, 1:5] <- tryCatch(InarFit3_opt(Int1, VIb1, t_fixo, cost_fixo), error=function(e) rep(NA, 5))
      }
    }
    
    # Bootstrap 2
    r2 <- sample(ResI, N, replace = TRUE)
    Int2 <- numeric(N)
    Int2[1] <- round(mu0s[1] + r2[1])
    Int2[2] <- rbinom(1, max(0, Int2[1]), fit1[4]) + round(mu0s[2] + r2[2])
    Int2[3] <- rbinom(1, max(0, Int2[2]), fit1[4]) + round(mu0s[3] + r2[3])
    Int2[4] <- rbinom(1, max(0, Int2[3]), fit1[4]) + round(mu0s[4] + r2[4])
    for(i in 5:N) Int2[i] <- rbinom(1, max(0, Int2[i-1]), fit1[4]) + rbinom(1, max(0, Int2[i-4]), fit1[5]) + round(mu0s[i] + r2[i])
    
    fitP2 <- tryCatch(glm.fit(x = X_glm, y = round(Int2), family = poisson()), error=function(e) NULL)
    if(!is.null(fitP2)){
      acffit_t2 <- tryCatch(pacf(fitP2$residuals, plot=FALSE)$acf[1:4], error=function(e) rep(NA,4))
      if(!any(is.na(acffit_t2))){
        VIb2 <- c(log((1-abs(acffit_t2[1]+acffit_t2[4]))*mean(Int2)), fitP2$coefficients[2:3], acffit_t2[1], acffit_t2[4])
        Bo_local[jk, 6:10] <- tryCatch(InarFit3_opt(Int2, VIb2, t_fixo, cost_fixo), error=function(e) rep(NA, 5))
      }
    }
    
    # Bootstrap 3
    r3 <- sample(ResC, N, replace = TRUE)
    Int3 <- numeric(N)
    Int3[1] <- r3[1]*sqrt(mu0s[1])+mu0s[1]
    Int3[2] <- r3[2]*sqrt(fit1[4]*(1-fit1[4])*max(0,Int3[1])+mu0s[2])+fit1[4]*Int3[1]+mu0s[2]
    Int3[3] <- r3[3]*sqrt(fit1[4]*(1-fit1[4])*max(0,Int3[2])+mu0s[3])+fit1[4]*Int3[2]+mu0s[3]
    Int3[4] <- r3[4]*sqrt(fit1[4]*(1-fit1[4])*max(0,Int3[3])+mu0s[4])+fit1[4]*Int3[3]+mu0s[4]
    for(jj in 5:N) {
      Int3[jj] <- r3[jj]*sqrt(max(0, fit1[4]*(1-fit1[4])*Int3[jj-1]+fit1[5]*(1-fit1[5])*Int3[jj-4]+mu0s[jj])) + fit1[4]*Int3[jj-1]+fit1[5]*Int3[jj-4]+mu0s[jj]
    }
    
    fitP3 <- tryCatch(glm.fit(x = X_glm, y = round(Int3), family = poisson()), error=function(e) NULL)
    if(!is.null(fitP3)){
      acffit_t3 <- tryCatch(pacf(fitP3$residuals, plot=FALSE)$acf[1:4], error=function(e) rep(NA,4))
      if(!any(is.na(acffit_t3))){
        VIb3 <- c(log((1-abs(abs(acffit_t3[1])+abs(acffit_t3[4])))*mean(Int3)), fitP3$coefficients[2:3], abs(acffit_t3[1]), abs(acffit_t3[4]))
        Bo_local[jk, 11:15] <- tryCatch(InarFit3_opt(Int3, VIb3, t_fixo, cost_fixo), error=function(e) rep(NA, 5))
      }
    }
  }
  
  return(Bo_local) # Retorna a matriz de 100 linhas e 15 colunas para juntar no rbind
}

# Desligar cluster
stopCluster(cl)

#########################################################
# 3. EXTRAÇÃO DOS RESULTADOS (CÓDIGO ORIGINAL SEU AJUSTADO)
#########################################################

res_limpo <- suppressWarnings(matrix(as.numeric(Result_list), ncol = 15))
verdadeiros <- c(log(15), 0.001, -0.15, 0.294, 0.111)

sim_real <- floor(nrow(res_limpo) / Nc)
if (sim_real == 0) stop("A matriz não possui linhas suficientes.")

est_sim   <- matrix(NA, nrow = sim_real, ncol = 15)
cov_sim   <- matrix(NA, nrow = sim_real, ncol = 15)
width_sim <- matrix(NA, nrow = sim_real, ncol = 15)

for (y in 1:sim_real) {
  idx <- (1 + Nc * (y - 1)):(y * Nc)
  bloco <- res_limpo[idx, , drop = FALSE]
  
  for (col in 1:15) {
    vals <- bloco[, col]
    vals <- vals[!is.na(vals)]
    
    if (length(vals) >= 10) {
      est_sim[y, col] <- mean(vals)
      q_inf <- quantile(vals, probs = 0.025, names = FALSE)
      q_sup <- quantile(vals, probs = 0.975, names = FALSE)
      
      width_sim[y, col] <- q_sup - q_inf
      param_idx <- ((col - 1) %% 5) + 1
      val_real  <- verdadeiros[param_idx]
      cov_sim[y, col] <- as.numeric(val_real >= q_inf && val_real <= q_sup)
    }
  }
}

tabela_final <- matrix(NA, nrow = 5, ncol = 12)
rownames(tabela_final) <- c("beta0", "beta1", "beta2", "alpha1", "alpha4")
colnames(tabela_final) <- c(
  "M1_Bias", "M1_RMSE", "M1_Width", "M1_Cov(%)",
  "M2_Bias", "M2_RMSE", "M2_Width", "M2_Cov(%)",
  "M3_Bias", "M3_RMSE", "M3_Width", "M3_Cov(%)"
)

for (metodo in 1:3) {
  for (param in 1:5) {
    col_idx  <- (metodo - 1) * 5 + param
    
    estimativas <- est_sim[, col_idx]; estimativas <- estimativas[!is.na(estimativas)]
    coberturas  <- cov_sim[, col_idx]; coberturas  <- coberturas[!is.na(coberturas)]
    larguras    <- width_sim[, col_idx]; larguras    <- larguras[!is.na(larguras)]
    val_real    <- verdadeiros[param]
    
    col_tab <- (metodo - 1) * 4 + 1
    tabela_final[param, col_tab]     <- round(mean(estimativas - val_real), 4)
    tabela_final[param, col_tab + 1] <- round(sqrt(mean((estimativas - val_real)^2)), 4)
    tabela_final[param, col_tab + 2] <- round(mean(larguras), 4)
    tabela_final[param, col_tab + 3] <- round(mean(coberturas) * 100, 1)
  }
}

print(as.data.frame(tabela_final))
} # Código Boostraps Scenario 2 - Table 5
