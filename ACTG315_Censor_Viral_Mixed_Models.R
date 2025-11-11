library(lme4)
library(ggplot2)
library(runjags)
library(bridgesampling)
library(coda)
library(ushr)
library(DHARMa)
library(crch)
library(gridExtra)
library(xtable)
library(tidyr)
library(dplyr)
library(mvtnorm)

NCores <- 4
set.seed(12345)
setwd("C:/Users/a239866/OneDrive - Syneos Health/Divan @ Syneos Health - Linked Files/Research/Survival Quantile Regression")

KEP <- function(p) {
  kep <- 1/(2*p^(1/p)*gamma(1 + 1/p))
  return(kep)
}

LogHalfT <- function(x, mu, scale, df) {
  lt <- dt((x - mu)/scale, df, log = TRUE) - log(scale)
  pdf <- lt - log(1 - pt((0 - mu)/scale, df))
  return(pdf)
}

SEPRandom <- function(n, mu, sigma, kappa1, kappa2, p0) {
  U <- runif(n)
  W1 <- rgamma(n, shape = 1/kappa1)
  W2 <- rgamma(n, shape = 1/kappa2)
  term1 <- (p0*W1^(1/kappa1)*(sign(U - p0) - 1))/(2*gamma(1 + 1/kappa1))
  term2 <- ((1 - p0)*W2^(1/kappa2)*(sign(U - p0) + 1))/(2*gamma(1 + 1/kappa2))
  Y <- term1 + term2
  samples <- mu + sigma*Y
  return(samples)
}

SEPPDF <- function(x, mu, sigma, kappa1, kappa2, p0) {
  K1 <- KEP(kappa1)
  K2 <- KEP(kappa2)
  lt_mu <- x <= mu
  z <- abs(x - mu)
  scale <- ifelse(lt_mu, 2*p0*sigma*K1, 2*(1 - p0)*sigma*K2)
  shape <- ifelse(lt_mu, kappa1, kappa2)
  pdf <- (1/sigma)*exp(-(z/scale)^shape/shape)
  return(pdf)
}

SEPCDF <- function(x, mu, sigma, kappa1, kappa2, p0) {
  K1 <- KEP(kappa1)
  K2 <- KEP(kappa2)
  lt_mu <- x <= mu
  z <- abs(x - mu)
  scale <- ifelse(lt_mu, 2*p0*sigma*K1, 2*(1 - p0)*sigma*K2)
  shape <- ifelse(lt_mu, kappa1, kappa2)
  weight <- ifelse(lt_mu, p0, 1 - p0)
  gamma_arg <- (1/shape)*(z/scale)^shape
  cdf <- ifelse(
    lt_mu,
    p0*(1 - pgamma(gamma_arg, shape = 1/kappa1)),
    p0 + (1 - p0)*pgamma(gamma_arg, shape = 1/kappa2)
  )
  return(cdf)
}

SKLRandom <- function(n, mu, sigma, p0) {
  U <- runif(n)
  y <- ifelse(
    U < p0,
    mu + (sigma/(2*(1 - p0)))*log(U/p0),
    mu - (sigma/(2*p0))*log((1 - U)/(1 - p0))
  )
  return(y)
}

SKLPDF <- function(x, mu, sigma, p0) {
  pdf <- (2*p0*(1 - p0)/sigma)*exp(-2*(x - mu)/sigma*(p0 - as.numeric(x <= mu)))
  return(pdf)
}

SKLCDF <- function(x, mu, sigma, p0) {
  delta <- as.numeric(x > mu)
  cdf_left <- p0*exp((2*(x - mu)*(1 - p0))/sigma)*(1 - delta)
  cdf_right <- (1 - (1 - p0)*exp((-2*p0*(x - mu))/sigma))*delta
  cdf <- cdf_left + cdf_right
  return(cdf)
}

SEPLogPost <- function(samples.row, data) {
  beta_rna <- sapply(paste0("beta_rna[", 1:4, "]"), \(par) samples.row[[par]])
  gamma_rna <- samples.row[["gamma_rna"]]
  sigma_rna_res <- samples.row[["sigma_rna_resid"]]
  kappa_left <- samples.row[["kappa_left"]]
  kappa_right <- samples.row[["kappa_right"]]
  v_rna_mat <- matrix(NA_real_, nrow = data$N, ncol = 4)
  for (i in 1:data$N) {
    for (j in 1:4) {
      v_rna_mat[i, j] <- samples.row[[sprintf("v_rna[%d,%d]", i, j)]]
    }
  }
  L <- matrix(0, 4, 4)
  for (r in 1:4) {
    for (c in 1:r) {
      L[r, c] <- samples.row[[sprintf("L_chol_v_rna[%d,%d]", r, c)]]
    }
  }
  inv_Sigma <- L%*%t(L)
  log_det_prec <- 2*sum(log(diag(L)))
  log_like <- 0
  for (idx in 1:data$N_total) {
    id <- data$id[idx]
    P1 <- exp(v_rna_mat[id, 1])
    lambda1 <- v_rna_mat[id, 2]
    P2 <- exp(v_rna_mat[id, 3])
    lambda2 <- v_rna_mat[id, 4] + gamma_rna*data$cd4[idx]
    mu <- log10(P1*exp(-lambda1*data$time[idx]) + P2*exp(-lambda2*data$time[idx]))
    pdf_i <- SEPPDF(data$y[idx], mu, sigma_rna_res, kappa_left, kappa_right, data$p0)
    cdf_i <- SEPCDF(data$y[idx], mu, sigma_rna_res, kappa_left, kappa_right, data$p0)
    like_i <- pdf_i^data$censor[idx]*cdf_i^(1 - data$censor[idx])
    log_like <- log_like + log(like_i)
  }
  half_t_scale <- sqrt(1/0.5)
  log_prior <- 0
  log_prior <- log_prior + LogHalfT(sigma_rna_res, 0, half_t_scale, 3)
  log_prior <- log_prior + LogHalfT(kappa_left, 0, half_t_scale, 3)
  log_prior <- log_prior + LogHalfT(kappa_right, 0, half_t_scale, 3)
  for (b in beta_rna) {
    log_prior <- log_prior + dnorm(b, 0, 1/sqrt(0.001), log = TRUE)
  }
  log_prior <- log_prior + dnorm(gamma_rna, 0, 1/sqrt(0.001), log = TRUE)
  for (r in 1:4) {
    log_prior <- log_prior + LogHalfT(L[r, r], 0, half_t_scale, 3)
    if (r > 1) {
      for (c in 1:(r - 1)) {
        log_prior <- log_prior + dnorm(L[r, c], 0, 1/sqrt(0.001), log = TRUE)
      }
    }
  }
  dim_v <- 4
  for (i in 1:data$N) {
    diff <- v_rna_mat[i, ] - beta_rna
    quad <- diff%*%inv_Sigma%*%diff
    log_prior <- log_prior + (-0.5*dim_v*log(2*pi) + 0.5*log_det_prec - 0.5*quad[1, 1])
  }
  log_like + log_prior
}

SKLLogPost <- function(samples.row, data) {
  beta_rna <- sapply(paste0("beta_rna[", 1:4, "]"), \(par) samples.row[[par]])
  gamma_rna <- samples.row[["gamma_rna"]]
  sigma_rna_res <- samples.row[["sigma_rna_resid"]]
  
  v_rna_mat <- matrix(NA_real_, nrow = data$N, ncol = 4)
  for (i in 1:data$N) {
    for (j in 1:4) {
      v_rna_mat[i, j] <- samples.row[[sprintf("v_rna[%d,%d]", i, j)]]
    }
  }
  
  L <- matrix(0, 4, 4)
  for (r in 1:4) {
    for (c in 1:r) {
      L[r, c] <- samples.row[[sprintf("L_chol_v_rna[%d,%d]", r, c)]]
    }
  }
  inv_Sigma <- L%*%t(L)
  log_det_prec <- 2*sum(log(diag(L)))
  
  log_like <- 0
  for (idx in 1:data$N_total) {
    id <- data$id[idx]
    P1 <- exp(v_rna_mat[id, 1])
    lambda1 <- v_rna_mat[id, 2]
    P2 <- exp(v_rna_mat[id, 3])
    lambda2 <- v_rna_mat[id, 4] + gamma_rna*data$cd4[idx]
    mu <- log10(P1*exp(-lambda1*data$time[idx]) + P2*exp(-lambda2*data$time[idx]))
    pdf_i <- SKLPDF(data$y[idx], mu, sigma_rna_res, data$p0)
    cdf_i <- SKLCDF(data$y[idx], mu, sigma_rna_res, data$p0)
    like_i <- pdf_i^data$censor[idx]*cdf_i^(1 - data$censor[idx])
    log_like <- log_like + log(like_i)
  }
  
  half_t_scale <- sqrt(1/0.5)
  log_prior <- 0
  log_prior <- log_prior + LogHalfT(sigma_rna_res, 0, half_t_scale, 3)
  for (b in beta_rna) {
    log_prior <- log_prior + dnorm(b, 0, 1/sqrt(0.001), log = TRUE)
  }
  log_prior <- log_prior + dnorm(gamma_rna, 0, 1/sqrt(0.001), log = TRUE)
  for (r in 1:4) {
    log_prior <- log_prior + LogHalfT(L[r, r], 0, half_t_scale, 3)
    if (r > 1) {
      for (c in 1:(r - 1)) {
        log_prior <- log_prior + dnorm(L[r, c], 0, 1/sqrt(0.001), log = TRUE)
      }
    }
  }
  dim_v <- 4
  for (i in 1:data$N) {
    diff <- v_rna_mat[i, ] - beta_rna
    quad <- diff%*%inv_Sigma%*%diff
    log_prior <- log_prior + (-0.5*dim_v*log(2*pi) + 0.5*log_det_prec - 0.5*quad[1, 1])
  }
  log_like + log_prior
}

CalcMu <- function(b1, b2, b3, b4, g, time, cd4_val) {
  P1 <- exp(b1)
  P2 <- exp(b3)
  lam1 <- b2
  lam2 <- b4 + g*cd4_val
  log10(P1*exp(-lam1*time) + P2*exp(-lam2*time))
}

PopSamples <- function(mcmc_mat, times,
                       cd4_intercept = 2.25,
                       cd4_slope = 0.001,
                       cd4_vec = NULL,
                       prob = 0.95) {
  if (!is.null(cd4_vec)) {
    stopifnot(length(cd4_vec) == length(times))
    cd4_ref <- cd4_vec
  } else {
    cd4_ref <- cd4_intercept + cd4_slope*times
  }
  
  one_mu <- function(t, cd4_t) {
    CalcMu(
      b1 = mcmc_mat[, "beta_rna[1]"],
      b2 = mcmc_mat[, "beta_rna[2]"],
      b3 = mcmc_mat[, "beta_rna[3]"],
      b4 = mcmc_mat[, "beta_rna[4]"],
      g = mcmc_mat[, "gamma_rna"],
      time = t,
      cd4_val = cd4_t
    )
  }
  
  mu_mat <- vapply(
    seq_along(times),
    function(k) one_mu(times[k], cd4_ref[k]),
    numeric(nrow(mcmc_mat))
  )
  
  alpha <- (1 - prob)/2
  lower_q <- alpha
  upper_q <- 1 - alpha
  
  data.frame(
    time = times,
    mu_median = apply(mu_mat, 2, median),
    mu_lower = apply(mu_mat, 2, quantile, lower_q),
    mu_upper = apply(mu_mat, 2, quantile, upper_q)
  )
}

actg315 <- actg315raw
actg315$CD4 <- actg315$CD4/100
actg315$RNA <- 10^(actg315$log10.RNA)
actg315$threshold <- ifelse(actg315$RNA <= 100, 0, 1)
actg315$log10.RNA.censored <- ifelse(actg315$RNA <= 100, 2, actg315$log10.RNA)

myThemePlot <- theme(
  text = element_text(size = 21),
  panel.grid = element_blank(),
  panel.background = element_blank(),
  axis.line = element_line(color = "black"),
  plot.title = element_blank(),
  legend.position = "none"
)

MyColors <- colorRampPalette(c("red", "darkgrey", "darkblue"))(length(unique(actg315$Patid)))

RNAPlot <- ggplot(
  actg315,
  aes(Day, log10.RNA.censored, group = Patid, colour = factor(Patid))
) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = MyColors) +
  scale_x_continuous(breaks = seq(0, max(actg315$Day), by = 21)) +
  labs(x = "Day", y = expression(log[10] ~ RNA ~ Copies/mL)) +
  myThemePlot

pdf("Manuscript/Output/ACTG315_Viral_Load.pdf", width = 7, height = 6)
print(RNAPlot)
dev.off()

Data <- list(
  N = length(unique(actg315$Patid)),
  N_total = nrow(actg315),
  id = actg315$Patid,
  time = actg315$Day,
  cd4 = actg315$CD4,
  ones = rep(1, nrow(actg315)),
  C = 1E100,
  y = actg315$log10.RNA.censored,
  censor = actg315$threshold
)

UncensoredIDX <- which(Data$censor == 1)
ObsUncensored <- Data$y[UncensoredIDX]
times <- seq(0, 196, 1)

n_cens <- sum(Data$censor == 0)
pct_cens <- 100*n_cens/length(Data$censor)

cat("Censored observations:", n_cens, sprintf("(%.1f%%)\n", pct_cens))

####################################
### Skew exponential power model ###
####################################

SEPModelCode <- "
  model {
    for (r in 1:4) {
      L_chol_v_rna[r, r] ~ dt(0, 0.5, 3)T(0, )
      for (c in 1:(r - 1)) {
        L_chol_v_rna[r, c] ~ dnorm(0, 0.001)
      }
      for (c in (r + 1):4) {
        L_chol_v_rna[r, c] <- 0
      }
    }

    for (r in 1:4) {
      for (c in 1:4) {
        inv_Sigma_v_rna[r, c] <- inprod(L_chol_v_rna[r, 1:4], L_chol_v_rna[c, 1:4])
      }
    }

    for (i in 1:N) {
      v_rna[i, 1:4] ~ dmnorm(beta_rna[1:4], inv_Sigma_v_rna[, ])
    }

    K_1 <- pow(kappa_left, -1/kappa_left)/(2*exp(loggam(1 + 1/kappa_left)))
    K_2 <- pow(kappa_right, -1/kappa_right)/(2*exp(loggam(1 + 1/kappa_right)))

    for (i in 1:N_total) {
      log_P1[i] <- v_rna[id[i], 1]
      lambda1[i] <- v_rna[id[i], 2]
      log_P2[i] <- v_rna[id[i], 3]
      lambda2[i] <- v_rna[id[i], 4] + gamma_rna*cd4[i]

      log(P1[i]) <- log_P1[i]
      log(P2[i]) <- log_P2[i]

      mu[i] <- log(P1[i]*exp(-lambda1[i]*time[i]) + P2[i]*exp(-lambda2[i]*time[i]))/log(10)

      delta[i] <- step(y[i] - mu[i])
      left_term[i] <- pow((mu[i] - y[i])/(2*p0*sigma_rna_resid*K_1), kappa_left)
      right_term[i] <- pow((y[i] - mu[i])/(2*(1 - p0)*sigma_rna_resid*K_2), kappa_right)

      pdf_left[i] <- (1/sigma_rna_resid)*exp(-(1/kappa_left)*left_term[i])*(1 - delta[i])
      pdf_right[i] <- (1/sigma_rna_resid)*exp(-(1/kappa_right)*right_term[i])*delta[i]
      pdf[i] <- pdf_left[i] + pdf_right[i]

      a_left[i] <- (1/kappa_left)*left_term[i]
      a_right[i] <- (1/kappa_right)*right_term[i]
      G_left[i] <- pgamma(a_left[i],  1/kappa_left,  1)
      G_right[i] <- pgamma(a_right[i], 1/kappa_right, 1)

      cdf_left[i] <- p0 + (-G_left[i]*p0)
      cdf_right[i] <- p0 + (1 - p0)*G_right[i]
      cdf[i] <- cdf_left[i]*(1 - delta[i]) + cdf_right[i]*delta[i]

      like[i] <- pow(pdf[i], censor[i])*pow(cdf[i], 1 - censor[i])
      p[i] <- like[i]/C
      ones[i] ~ dbern(p[i])
    }

    for (j in 1:4) {
      beta_rna[j] ~ dnorm(0, 0.001)
    }

    gamma_rna ~ dnorm(0, 0.001)
    sigma_rna_resid ~ dt(0, 0.5, 3)T(0, )
    kappa_left ~ dt(0, 0.5, 3)T(0, )
    kappa_right ~ dt(0, 0.5, 3)T(0, )
  }
"

SEPModelPrimPar <- c(
  "beta_rna",
  "gamma_rna",
  "sigma_rna_resid",
  "L_chol_v_rna",
  "kappa_left",
  "kappa_right"
)

SEPModelRanNuiP <- c("v_rna")

##########################
### Skew Laplace model ###
##########################

SKLModelCode <- "
  model {
    for (r in 1:4) {
      L_chol_v_rna[r, r] ~ dt(0, 0.5, 3)T(0, )
      for (c in 1:(r - 1)) {
        L_chol_v_rna[r, c] ~ dnorm(0, 0.001)
      }
      for (c in (r + 1):4) {
        L_chol_v_rna[r, c] <- 0
      }
    }

    for (r in 1:4) {
      for (c in 1:4) {
        inv_Sigma_v_rna[r, c] <- inprod(L_chol_v_rna[r, 1:4], L_chol_v_rna[c, 1:4])
      }
    }

    for (i in 1:N) {
      v_rna[i, 1:4] ~ dmnorm(beta_rna[1:4], inv_Sigma_v_rna[, ])
    }

    for (i in 1:N_total) {
      log_P1[i] <- v_rna[id[i], 1]
      lambda1[i] <- v_rna[id[i], 2]
      log_P2[i] <- v_rna[id[i], 3]
      lambda2[i] <- v_rna[id[i], 4] + gamma_rna*cd4[i]

      log(P1[i]) <- log_P1[i]
      log(P2[i]) <- log_P2[i]

      mu[i] <- log(P1[i]*exp(-lambda1[i]*time[i]) + P2[i]*exp(-lambda2[i]*time[i]))/log(10)

      delta[i] <- step(y[i] - mu[i])
      pdf_left[i] <- (2*p0*(1 - p0)/sigma_rna_resid)*
                     exp( 2*(y[i] - mu[i])*(1 - p0)/sigma_rna_resid)*
                     (1 - delta[i])
      pdf_right[i] <- (2*p0*(1 - p0)/sigma_rna_resid)*
                      exp(-2*p0*(y[i] - mu[i])/sigma_rna_resid)*
                      delta[i]
      pdf[i] <- pdf_left[i] + pdf_right[i]

      cdf_left[i] <- p0*exp(2*(y[i] - mu[i])*(1 - p0)/sigma_rna_resid)
      cdf_right[i] <- 1 - (1 - p0)*exp(-2*p0*(y[i] - mu[i])/sigma_rna_resid)
      cdf[i] <- cdf_left[i]*(1 - delta[i]) + cdf_right[i]*delta[i]

      like[i] <- pow(pdf[i], censor[i])*pow(cdf[i], 1 - censor[i])
      p[i] <- like[i]/C
      ones[i] ~ dbern(p[i])
    }

    for (j in 1:4) {
      beta_rna[j] ~ dnorm(0, 0.001)
    }

    gamma_rna ~ dnorm(0, 0.001)
    sigma_rna_resid ~ dt(0, 0.5, 3)T(0, )
  }
"

SKLModelPrimPar <- c(
  "beta_rna",
  "gamma_rna",
  "sigma_rna_resid",
  "L_chol_v_rna"
)

SKLModelRanNuiP <- c("v_rna")

###########################
### Run quantile models ###
###########################

.qr_fit_file <- function(p0) {
  sprintf("Manuscript/Output/QR_fit_q_%s.rds", formatC(p0, format = "f", digits = 2))
}

RunQRModel <- function(p0, RunFresh = TRUE, QuickRun = FALSE, StartingVal, LDiagInit = diag(4)) {
  fpath <- .qr_fit_file(p0)
  
  if (!RunFresh && file.exists(fpath)) {
    obj <- readRDS(fpath)
    if (!is.na(obj$SEPBridgeLML) && !is.na(obj$SKLBridgeLML)) {
      message("Loaded complete fit for q = ", p0)
      return(obj)
    }
    message("Continuing unfinished fit for q = ", p0)
    SEPMCMCSamples <- obj$SEPMCMCSamples
    SKLMCMCSamples <- obj$SKLMCMCSamples
  } else {
    SEPMCMCSamples <- SKLMCMCSamples <- NULL
    if (!RunFresh) {
      message("Saved fit not found – running model instead")
    }
  }
  
  LRawInit <- LDiagInit
  LRawInit[upper.tri(LRawInit)] <- NA
  
  Inits <- replicate(
    NCores,
    list(
      v_rna = matrix(rep(StartingVal, Data$N), nrow = Data$N, byrow = TRUE),
      beta_rna = StartingVal,
      gamma_rna = 0,
      sigma_rna_resid = 5,
      kappa_left = 2,
      kappa_right = 2,
      L_chol_v_rna = LRawInit,
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = sample.int(1e5, 1)
    ),
    simplify = FALSE
  )
  
  burn <- if (QuickRun) 1e3 else 2e4
  thin <- if (QuickRun) 1 else 35
  draws <- if (QuickRun) 1e3 else 3e3
  
  dir.create(dirname(fpath), recursive = TRUE, showWarnings = FALSE)
  
  if (is.null(SEPMCMCSamples)) {
    SEPModelSample <- run.jags(
      model = SEPModelCode,
      data = c(p0 = p0, Data),
      inits = Inits,
      monitor = c(SEPModelPrimPar, SEPModelRanNuiP),
      n.chains = NCores, burnin = burn, thin = thin, sample = draws,
      summarise = FALSE, method = "parallel",
      modules = "glm", factories = "bugs::MNormal sampler off"
    )
    SEPMCMCSamples <- as.mcmc.list(SEPModelSample)
    saveRDS(list(SEPMCMCSamples = SEPMCMCSamples), fpath)
    message("Saved SEP MCMC to ", fpath)
  }
  
  if (is.null(SKLMCMCSamples)) {
    SKLModelSample <- run.jags(
      model = SKLModelCode,
      data = c(p0 = p0, Data),
      inits = Inits,
      monitor = c(SKLModelPrimPar, SKLModelRanNuiP),
      n.chains = NCores, burnin = burn, thin = thin, sample = draws,
      summarise = FALSE, method = "parallel",
      modules = "glm", factories = "bugs::MNormal sampler off"
    )
    SKLMCMCSamples <- as.mcmc.list(SKLModelSample)
    saveRDS(list(SEPMCMCSamples = SEPMCMCSamples, SKLMCMCSamples = SKLMCMCSamples), fpath)
    message("Saved SEP + SKL MCMC to ", fpath)
  }
  
  safe_bridge <- function(expr) {
    tryCatch(expr, error = function(e) {
      message("Bridge sampling failed: ", e$message)
      NA_real_
    })
  }
  
  build_lb <- function(nms, pos) {
    lb <- rep(-Inf, length(nms))
    names(lb) <- nms
    lb[intersect(pos, nms)] <- 0
    lb
  }
  
  make_ub <- function(lb) {
    ub <- rep(Inf, length(lb))
    names(ub) <- names(lb)
    ub
  }
  
  pos_SEP <- c("sigma_rna_resid", "kappa_left", "kappa_right", sprintf("L_chol_v_rna[%d,%d]", 1:4, 1:4))
  SEP_lb <- build_lb(colnames(as.matrix(SEPMCMCSamples)), pos_SEP)
  SEP_ub <- make_ub(SEP_lb)
  
  SEP_logml <- safe_bridge(
    bridge_sampler(
      samples = as.matrix(SEPMCMCSamples),
      data = c(p0 = p0, Data),
      log_posterior = SEPLogPost,
      lb = SEP_lb, ub = SEP_ub,
      method = "normal", maxiter = 50000,
      packages = c("stats", "bridgesampling"),
      varlist = c("Data", "SEPLogPost", "SEPPDF", "SEPCDF", "KEP", "LogHalfT"),
      cores = 7
    )$logml
  )
  
  pos_SKL <- c("sigma_rna_resid", sprintf("L_chol_v_rna[%d,%d]", 1:4, 1:4))
  SKL_lb <- build_lb(colnames(as.matrix(SKLMCMCSamples)), pos_SKL)
  SKL_ub <- make_ub(SKL_lb)
  
  SKL_logml <- safe_bridge(
    bridge_sampler(
      samples = as.matrix(SKLMCMCSamples),
      data = c(p0 = p0, Data),
      log_posterior = SKLLogPost,
      lb = SKL_lb, ub = SKL_ub,
      method = "warp3", maxiter = 50000,
      packages = c("stats", "bridgesampling"),
      varlist = c("Data", "SKLLogPost", "SKLPDF", "SKLCDF", "LogHalfT"),
      cores = 7
    )$logml
  )
  
  make_summary <- function(mcmc_list, drop_re = TRUE) {
    if (drop_re) {
      mcmc_list <- lapply(
        mcmc_list,
        function(ch) ch[, !grepl("^v_rna\\[", varnames(ch)), drop = FALSE]
      )
      mcmc_list <- as.mcmc.list(mcmc_list)
    }
    
    mat <- as.matrix(mcmc_list)
    
    psrf <- tryCatch(
      gelman.diag(mcmc_list, autoburnin = FALSE, multivariate = FALSE)$psrf,
      error = function(e) {
        matrix(NA_real_,
               nrow = ncol(mat), ncol = 2,
               dimnames = list(colnames(mat), c("psrf", "upper"))
        )
      }
    )
    
    data.frame(
      Parameter = colnames(mat),
      Median = apply(mat, 2, median),
      Lower95 = apply(mat, 2, quantile, 0.025),
      Upper95 = apply(mat, 2, quantile, 0.975),
      PSRF = psrf[, 1],
      PSRF_Upper = psrf[, 2],
      row.names = NULL,
      check.names = FALSE
    )
  }
  
  SEP_Summary <- make_summary(SEPMCMCSamples)
  SKL_Summary <- make_summary(SKLMCMCSamples)
  
  out <- list(
    SEPBridgeLML = SEP_logml,
    SKLBridgeLML = SKL_logml,
    SEPMCMCSamples = SEPMCMCSamples,
    SKLMCMCSamples = SKLMCMCSamples,
    SEPPosterior = SEP_Summary,
    SKLPosterior = SKL_Summary
  )
  
  saveRDS(out, fpath)
  message("Final fit saved to ", fpath)
  out
}

RunQR10Model <- RunQRModel(
  p0 = 0.10, RunFresh = FALSE, QuickRun = FALSE,
  StartingVal = c(9, 0.45, 4.5, 0.1),
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR10Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR10Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR25Model <- RunQRModel(
  p0 = 0.25, RunFresh = FALSE, QuickRun = FALSE,
  StartingVal = c(12.5, 0.35, 6.5, 0.05),
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR25Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR25Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR50Model <- RunQRModel(
  p0 = 0.50, RunFresh = FALSE, QuickRun = FALSE,
  StartingVal = c(12.5, 0.35, 6.5, 0.05),
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR50Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR50Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR75Model <- RunQRModel(
  p0 = 0.75, RunFresh = FALSE, QuickRun = FALSE,
  StartingVal = c(13.5, 0.35, 7.5, 0.05),
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR75Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR75Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR90Model <- RunQRModel(
  p0 = 0.90, RunFresh = FALSE, QuickRun = FALSE,
  StartingVal = c(14.5, 0.35, 9.5, 0.05),
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR90Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR90Model$SKLPosterior$PSRF, na.rm = TRUE)

#######################
### Residual checks ###
#######################

MakeQQData <- function(p0, Samples, model_lab, dist = c("SEP", "SKL"), Verbose = FALSE) {
  dist <- match.arg(dist)
  LogMsg <- function(...) if (isTRUE(Verbose)) message("[MakeQQData] ", paste0(...))
  
  PostMat <- do.call(rbind, lapply(Samples, as.matrix))
  NDraws <- nrow(PostMat)
  
  NObs <- Data$N_total
  NSubj_model <- Data$N
  
  RawId <- Data$id
  if (is.factor(RawId)) RawId <- as.character(RawId)
  RawId <- as.integer(RawId)
  
  UniqueIds <- sort(unique(RawId))
  MapIdx <- match(RawId, UniqueIds)
  NSubj <- length(UniqueIds)
  
  UncensoredIdx <- which(Data$censor == 1)
  ObsUncensored <- Data$y[UncensoredIdx]
  
  BuildLmat <- function(k) {
    Lmat <- matrix(0, nrow = 4, ncol = 4)
    for (r in 1:4) {
      for (c in 1:r) {
        nm <- sprintf("L_chol_v_rna[%d,%d]", r, c)
        Lmat[r, c] <- PostMat[k, nm]
      }
    }
    Lmat
  }
  
  SimMatrix <- matrix(NA_real_, nrow = length(UncensoredIdx), ncol = NDraws)
  
  for (k in 1:NDraws) {
    
    BetaVec <- c(
      PostMat[k, "beta_rna[1]"],
      PostMat[k, "beta_rna[2]"],
      PostMat[k, "beta_rna[3]"],
      PostMat[k, "beta_rna[4]"]
    )
    GammaVal <- PostMat[k, "gamma_rna"]
    SigmaVal <- PostMat[k, "sigma_rna_resid"]
    
    Lmat <- BuildLmat(k)
    PrecMat <- Lmat%*%t(Lmat)
    CovMat <- solve(PrecMat)
    
    SubjEffects <- rmvnorm(n = NSubj, mean = BetaVec, sigma = CovMat)
    
    P1Vec <- exp(SubjEffects[MapIdx, 1])
    Lambda1Vec <- SubjEffects[MapIdx, 2]
    P2Vec <- exp(SubjEffects[MapIdx, 3])
    Lambda2BaseVec <- SubjEffects[MapIdx, 4]
    Lambda2Vec <- Lambda2BaseVec + GammaVal*Data$cd4
    
    MuAll <- log10(
      P1Vec*exp(-Lambda1Vec*Data$time) +
        P2Vec*exp(-Lambda2Vec*Data$time)
    )
    
    if (dist == "SEP") {
      KappaLeft <- PostMat[k, "kappa_left"]
      KappaRight <- PostMat[k, "kappa_right"]
      
      YSimAll <- SEPRandom(
        n = NObs,
        mu = MuAll,
        sigma = rep(SigmaVal, NObs),
        kappa1 = rep(KappaLeft, NObs),
        kappa2 = rep(KappaRight, NObs),
        p0 = p0
      )
      
    } else {
      YSimAll <- SKLRandom(
        n = NObs,
        mu = MuAll,
        sigma = rep(SigmaVal, NObs),
        p0 = p0
      )
    }
    
    SimMatrix[, k] <- YSimAll[UncensoredIdx]
  }
  
  DharmaRes <- createDHARMa(
    simulatedResponse = SimMatrix,
    observedResponse = ObsUncensored,
    integerResponse = FALSE,
    fittedPredictedResponse = apply(SimMatrix, 1, median)
  )
  
  OutDf <- data.frame(
    Expected = seq(0, 1, length.out = length(ObsUncensored)),
    Observed = sort(residuals(DharmaRes)),
    Model = model_lab
  )
  
  OutDf
}

###################################################
### Posterior estimates and 95 % BCIs over time ###
###################################################

PEBCIResidPlots <- function(p0,
                            SEPMCMCSamples,
                            SKLMCMCSamples,
                            Times = times,
                            cd4_ref = median(Data$cd4),
                            qq_width = 7,
                            qq_height = 6) {
  # Combine chains to matrices
  SEP_mat <- do.call(rbind, lapply(SEPMCMCSamples, as.matrix))
  SKL_mat <- do.call(rbind, lapply(SKLMCMCSamples, as.matrix))
  
  # Population bands
  SEP_band <- PopSamples(SEP_mat, Times, cd4_ref)
  SKL_band <- PopSamples(SKL_mat, Times, cd4_ref)
  
  ModelLevels <- c("SKL-QMM", "SEP-QMM")
  
  # Profile plot
  pdf(sprintf("Manuscript/Output/ACTG315_SEP_SKL_quantile_profile_q_%s.pdf", p0),
      width = qq_width, height = qq_height
  )
  
  print(
    ggplot() +
      geom_ribbon(
        data = SEP_band,
        aes(x = time, ymin = mu_lower, ymax = mu_upper, fill = "SEP-QMM"),
        alpha = 0.30, colour = "#0000EE", linewidth = 0.6, linetype = "dashed"
      ) +
      geom_line(
        data = SEP_band,
        aes(x = time, y = mu_median, colour = "SEP-QMM"),
        linewidth = 1, linetype = "dashed"
      ) +
      geom_ribbon(
        data = SKL_band,
        aes(x = time, ymin = mu_lower, ymax = mu_upper, fill = "SKL-QMM"),
        alpha = 0.30, colour = "#CB4E00", linewidth = 0.6
      ) +
      geom_line(
        data = SKL_band,
        aes(x = time, y = mu_median, colour = "SKL-QMM"),
        linewidth = 1
      ) +
      scale_fill_manual(
        name = "Model",
        limits = ModelLevels,
        values = c("SKL-QMM" = "#CB4E00", "SEP-QMM" = "#0000EE")
      ) +
      scale_color_manual(
        name = "Model",
        limits = ModelLevels,
        values = c("SKL-QMM" = "#CB4E00", "SEP-QMM" = "#0000EE")
      ) +
      scale_x_continuous(breaks = seq(0, max(SEP_band$time, SKL_band$time), by = 14)) +
      labs(x = "Day", y = expression(log[10] ~ RNA ~ Copies/mL)) +
      theme_bw(base_size = 22) +
      theme(
        panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.line.y.right = element_blank(),
        axis.line.x.top = element_blank(),
        legend.position = "bottom",
        axis.text.x = element_text(size = 14)
      ) +
      guides(fill = guide_legend(order = 1), colour = guide_legend(order = 1))
  )
  
  dev.off()
  
  # QQ data
  df_SEP <- MakeQQData(p0, SEPMCMCSamples, "SEP-QMM", "SEP")
  df_SKL <- MakeQQData(p0, SKLMCMCSamples, "SKL-QMM", "SKL")
  qq_df <- rbind(df_SKL, df_SEP)
  qq_df$Model <- factor(qq_df$Model, levels = ModelLevels)
  
  qq_plot <- ggplot(
    qq_df,
    aes(x = Expected, y = Observed, colour = Model, linetype = Model)
  ) +
    geom_abline(intercept = 0, slope = 1) +
    geom_line(linewidth = 0.9) +
    scale_colour_manual(
      limits = ModelLevels,
      values = c("SKL-QMM" = "#CB4E00", "SEP-QMM" = "#0000EE"),
      name = "Model"
    ) +
    scale_linetype_manual(
      limits = ModelLevels,
      values = c("SKL-QMM" = "solid", "SEP-QMM" = "solid"),
      name = "Model"
    ) +
    labs(x = "Expected residual", y = "Observed residual") +
    theme_bw(base_size = 22) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.line.y.right = element_blank(),
      axis.line.x.top = element_blank(),
      legend.position = "bottom"
    )
  
  ggsave(sprintf("Manuscript/Output/ACTG315_QQ_overlay_q_%s.pdf", p0),
         qq_plot,
         width = qq_width, height = qq_height
  )
}

PEBCIResidPlots(0.10, RunQR10Model$SEPMCMCSamples, RunQR10Model$SKLMCMCSamples)
PEBCIResidPlots(0.25, RunQR25Model$SEPMCMCSamples, RunQR25Model$SKLMCMCSamples)
PEBCIResidPlots(0.50, RunQR50Model$SEPMCMCSamples, RunQR50Model$SKLMCMCSamples)
PEBCIResidPlots(0.75, RunQR75Model$SEPMCMCSamples, RunQR75Model$SKLMCMCSamples)
PEBCIResidPlots(0.90, RunQR90Model$SEPMCMCSamples, RunQR90Model$SKLMCMCSamples)

###########################
### Posterior summaries ###
###########################

ExtractSummaries <- function(MCMCList, quantileVal, modelName) {
  quantString <- sprintf("%.2f", quantileVal)
  allPars <- varnames(MCMCList)
  keepMask <- !grepl("^v_rna\\[", allPars)
  keepPars <- allPars[keepMask]
  
  allChains <- do.call(rbind, MCMCList)
  subMCMC <- lapply(MCMCList, \(ch) ch[, keepPars, drop = FALSE])
  subMCMC <- as.mcmc.list(subMCMC)
  
  gelOut <- gelman.diag(subMCMC, autoburnin = FALSE, multivariate = FALSE)
  
  data.frame(
    Model = modelName,
    Quantile = quantString,
    ParameterName = keepPars,
    Median = apply(allChains[, keepPars, drop = FALSE], 2, median),
    Lower95 = apply(allChains[, keepPars, drop = FALSE], 2, quantile, 0.025),
    Upper95 = apply(allChains[, keepPars, drop = FALSE], 2, quantile, 0.975),
    PSRFPointEst = gelOut$psrf[, 1],
    PSRFUpperCI = gelOut$psrf[, 2],
    row.names = NULL
  )
}

AllSummariesSEP <- rbind(
  ExtractSummaries(RunQR10Model$SEPMCMCSamples, 0.10, "SEP"),
  ExtractSummaries(RunQR25Model$SEPMCMCSamples, 0.25, "SEP"),
  ExtractSummaries(RunQR50Model$SEPMCMCSamples, 0.50, "SEP"),
  ExtractSummaries(RunQR75Model$SEPMCMCSamples, 0.75, "SEP"),
  ExtractSummaries(RunQR90Model$SEPMCMCSamples, 0.90, "SEP")
)

AllSummariesSKL <- rbind(
  ExtractSummaries(RunQR10Model$SKLMCMCSamples, 0.10, "SKL"),
  ExtractSummaries(RunQR25Model$SKLMCMCSamples, 0.25, "SKL"),
  ExtractSummaries(RunQR50Model$SKLMCMCSamples, 0.50, "SKL"),
  ExtractSummaries(RunQR75Model$SKLMCMCSamples, 0.75, "SKL"),
  ExtractSummaries(RunQR90Model$SKLMCMCSamples, 0.90, "SKL")
)

AllSummaries <- rbind(AllSummariesSEP, AllSummariesSKL)

AllSummaries$Median3 <- formatC(AllSummaries$Median, format = "f", digits = 3)
AllSummaries$Lower95_3 <- formatC(AllSummaries$Lower95, format = "f", digits = 3)
AllSummaries$Upper95_3 <- formatC(AllSummaries$Upper95, format = "f", digits = 3)

AllSummaries <- AllSummaries[!is.nan(AllSummaries$PSRFPointEst), ]

AllSummaries$CI95Left <- paste0("[", AllSummaries$Lower95_3, ";")
AllSummaries$CI95Right <- paste0(AllSummaries$Upper95_3, "]")

ParamToLatex <- function(paramName) {
  lookup <- c(
    "beta_rna\\[1\\]" = "$\\beta_{1}$",
    "beta_rna\\[2\\]" = "$\\beta_{2}$",
    "beta_rna\\[3\\]" = "$\\beta_{3}$",
    "beta_rna\\[4\\]" = "$\\beta_{4}$",
    "gamma_rna" = "$\\gamma$",
    "sigma_rna_resid" = "$\\sigma$",
    "kappa_left" = "$\\kappa_{1}$",
    "kappa_right" = "$\\kappa_{2}$"
  )
  
  for (pat in names(lookup)) {
    if (grepl(pat, paramName)) {
      return(lookup[pat])
    }
  }
  
  if (grepl("^L_chol_v_[a-z]+\\[[0-9]+,[0-9]+\\]$", paramName)) {
    return(
      sub(
        "^L_chol_v_[a-z]+\\[([0-9]+),([0-9]+)\\]$",
        "$L_{v,\\1\\2}$",
        paramName
      )
    )
  }
  
  paramName
}

AllSummaries$LatexLabel <- sapply(AllSummaries$ParameterName, ParamToLatex)

FinalForPaper <- AllSummaries[, c(
  "Model", "Quantile", "LatexLabel",
  "Median3", "CI95Left", "CI95Right"
)]

WideDF <- FinalForPaper %>%
  pivot_wider(
    id_cols = c(Quantile, LatexLabel),
    names_from = Model,
    values_from = c(Median3, CI95Left, CI95Right),
    values_fn = function(x) x[1]
  ) %>%
  mutate(BlankColumn = "") %>%
  select(
    Quantile,
    LatexLabel,
    Median_SKL = Median3_SKL,
    CI95Left_SKL = CI95Left_SKL,
    CI95Right_SKL = CI95Right_SKL,
    BlankColumn,
    Median_SEP = Median3_SEP,
    CI95Left_SEP = CI95Left_SEP,
    CI95Right_SEP = CI95Right_SEP
  ) %>%
  group_by(Quantile) %>%
  mutate(Quantile = ifelse(row_number() == 1, Quantile, "")) %>%
  ungroup()

print(WideDF)

WideDF_xt <- xtable(WideDF)

print(
  WideDF_xt,
  file = "Manuscript/Output/ACTG315_Posterior_Summaries.tex",
  include.rownames = FALSE,
  include.colnames = FALSE,
  sanitize.text.function = identity
)

#########################
### Beta coefficients ###
#########################

PlotData <- AllSummaries %>%
  filter(grepl("beta_rna\\[[0-9]+\\]|gamma_rna", ParameterName)) %>%
  mutate(
    X = case_when(
      ParameterName == "gamma_rna" ~ "italic(gamma)",
      TRUE ~ sub(
        pattern = "beta_rna\\[([0-9]+)\\]",
        replacement = "italic(beta)[\\1]",
        x = ParameterName
      )
    ),
    QuantileFactor = factor(
      Quantile,
      levels = c("0.10", "0.25", "0.50", "0.75", "0.90")
    ),
    Model = factor(
      Model,
      levels = c("SKL", "SEP"),
      labels = c("SKL-QMM", "SEP-QMM")
    )
  )

RefData <- PlotData %>%
  group_by(X) %>%
  summarize(
    y_min = min(Lower95, na.rm = TRUE),
    y_max = max(Upper95, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(ZeroVal = ifelse(y_min < 0 & y_max > 0, 0, NA_real_))

PlotBetaGamma <- ggplot(
  PlotData,
  aes(
    x = QuantileFactor,
    y = Median,
    color = Model,
    linetype = Model,
    group = Model
  )
) +
  geom_pointrange(
    aes(ymin = Lower95, ymax = Upper95),
    size = 1.2,
    linewidth = 0.9,
    position = position_dodge(width = 0.5)
  ) +
  facet_wrap(~X, scales = "free_y", labeller = label_parsed) +
  labs(
    x = "Quantile",
    y = "Estimate",
    color = "Model",
    linetype = "Model"
  ) +
  scale_color_manual(values = c("SKL-QMM" = "red", "SEP-QMM" = "blue")) +
  scale_linetype_manual(values = c("SKL-QMM" = "solid", "SEP-QMM" = "solid")) +
  theme_minimal(base_size = 10) +
  theme(
    axis.text = element_text(size = 22),
    axis.title = element_text(size = 25),
    legend.title = element_text(size = 25),
    legend.text = element_text(size = 25),
    strip.text = element_text(size = 28),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 2),
    legend.position = "bottom"
  ) +
  geom_hline(
    data = RefData,
    mapping = aes(yintercept = ZeroVal),
    color = "gray30",
    linetype = "dashed",
    linewidth = 0.8,
    na.rm = TRUE
  )

print(PlotBetaGamma)

ggsave(
  "Manuscript/Output/ACTG315_Coefficients.pdf",
  PlotBetaGamma,
  width = 22,
  height = 12
)

quantiles <- c(0.10, 0.25, 0.50, 0.75, 0.90)

models <- list(
  RunQR10Model,
  RunQR25Model,
  RunQR50Model,
  RunQR75Model,
  RunQR90Model
)

BridgeLML_tbl <- data.frame(
  Quantile = quantiles,
  SKL = sapply(models, `[[`, "SKLBridgeLML"),
  SEP = sapply(models, `[[`, "SEPBridgeLML")
)

BridgeLML_tbl$SKL <- round(BridgeLML_tbl$SKL, 2)
BridgeLML_tbl$SEP <- round(BridgeLML_tbl$SEP, 2)

library(xtable)

print(
  xtable(BridgeLML_tbl, digits = c(0, 2, 2, 2)),
  file = "Manuscript/Output/ACTG315_BridgeLML.tex",
  include.rownames = FALSE
)