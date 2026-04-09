library(lme4)
library(ggplot2)
library(rjags)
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
setwd("C:/Users/divan.burger/OneDrive - Cytel/Research/Survival Quantile Regression")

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

RunQRModel <- function(p0,
                       RunFresh = TRUE,
                       QuickRun = FALSE,
                       StartingBeta,
                       StartingSigma = 5,
                       StartingKappa1,
                       StartingKappa2,
                       LDiagInit = diag(4)) {
  RunStartTime <- Sys.time()
  
  fpath <- .qr_fit_file(p0)
  
  SepFitSeconds <- NA_real_
  SklFitSeconds <- NA_real_
  SepBridgeSeconds <- NA_real_
  SklBridgeSeconds <- NA_real_
  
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
      message("Saved fit not found - running model instead")
    }
  }
  
  LRawInit <- LDiagInit
  LRawInit[upper.tri(LRawInit)] <- NA
  
  Inits <- replicate(
    NCores,
    list(
      v_rna = matrix(rep(StartingBeta, Data$N), nrow = Data$N, byrow = TRUE),
      beta_rna = StartingBeta,
      gamma_rna = 0,
      sigma_rna_resid = StartingSigma,
      kappa_left = StartingKappa1,
      kappa_right = StartingKappa2,
      L_chol_v_rna = LRawInit,
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = sample.int(1e5, 1)
    ),
    simplify = FALSE
  )
  
  burn <- if (QuickRun) 1e2 else 2e4
  thin <- if (QuickRun) 1 else 35
  draws <- if (QuickRun) 1e2 else 3e3
  
  dir.create(dirname(fpath), recursive = TRUE, showWarnings = FALSE)
  
  if (is.null(SEPMCMCSamples)) {
    SepFitSeconds <- system.time({
      SEPModelSample <- run.jags(
        model = SEPModelCode,
        data = c(p0 = p0, Data),
        inits = Inits,
        monitor = c(SEPModelPrimPar, SEPModelRanNuiP),
        n.chains = NCores, burnin = burn, thin = thin, sample = draws,
        summarise = FALSE, method = "parallel",
        modules = "glm", factories = "bugs::MNormal sampler off"
      )
    })[["elapsed"]]
    
    SEPMCMCSamples <- as.mcmc.list(SEPModelSample)
    
    saveRDS(list(SEPMCMCSamples = SEPMCMCSamples), fpath)
    message("Saved SEP MCMC to ", fpath)
  }
  
  if (is.null(SKLMCMCSamples)) {
    SklFitSeconds <- system.time({
      SKLModelSample <- run.jags(
        model = SKLModelCode,
        data = c(p0 = p0, Data),
        inits = Inits,
        monitor = c(SKLModelPrimPar, SKLModelRanNuiP),
        n.chains = NCores, burnin = burn, thin = thin, sample = draws,
        summarise = FALSE, method = "parallel",
        modules = "glm", factories = "bugs::MNormal sampler off"
      )
    })[["elapsed"]]
    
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
  
  SepBridgeSeconds <- system.time({
    SEP_logml <- safe_bridge(
      bridge_sampler(
        samples = as.matrix(SEPMCMCSamples),
        data = c(p0 = p0, Data),
        log_posterior = SEPLogPost,
        lb = SEP_lb, ub = SEP_ub,
        method = "normal", maxiter = 1000,
        packages = c("stats", "bridgesampling"),
        varlist = c("Data", "SEPLogPost", "SEPPDF", "SEPCDF", "KEP", "LogHalfT"),
        cores = 7
      )$logml
    )
  })[["elapsed"]]
  
  pos_SKL <- c("sigma_rna_resid", sprintf("L_chol_v_rna[%d,%d]", 1:4, 1:4))
  SKL_lb <- build_lb(colnames(as.matrix(SKLMCMCSamples)), pos_SKL)
  SKL_ub <- make_ub(SKL_lb)
  
  SklBridgeSeconds <- system.time({
    SKL_logml <- safe_bridge(
      bridge_sampler(
        samples = as.matrix(SKLMCMCSamples),
        data = c(p0 = p0, Data),
        log_posterior = SKLLogPost,
        lb = SKL_lb, ub = SKL_ub,
        method = "warp3", maxiter = 1000,
        packages = c("stats", "bridgesampling"),
        varlist = c("Data", "SKLLogPost", "SKLPDF", "SKLCDF", "LogHalfT"),
        cores = 7
      )$logml
    )
  })[["elapsed"]]
  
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
        matrix(
          NA_real_,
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
  
  TotalSeconds <- as.numeric(difftime(Sys.time(), RunStartTime, units = "secs"))
  
  out <- list(
    SEPBridgeLML = SEP_logml,
    SKLBridgeLML = SKL_logml,
    SEPMCMCSamples = SEPMCMCSamples,
    SKLMCMCSamples = SKLMCMCSamples,
    SEPPosterior = SEP_Summary,
    SKLPosterior = SKL_Summary,
    RuntimeSeconds = list(
      SepFitSeconds = SepFitSeconds,
      SklFitSeconds = SklFitSeconds,
      SepBridgeSeconds = SepBridgeSeconds,
      SklBridgeSeconds = SklBridgeSeconds,
      TotalSeconds = TotalSeconds
    )
  )
  
  saveRDS(out, fpath)
  message("Final fit saved to ", fpath)
  
  out
}

RunQR10Model <- RunQRModel(
  p0 = 0.10, RunFresh = FALSE, QuickRun = FALSE,
  StartingBeta = c(9, 0.45, 4.5, 0.1),
  StartingKappa1 = 2, StartingKappa2 = 2, StartingSigma = 1,
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR10Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR10Model$SKLPosterior$PSRF, na.rm = TRUE)

Rt <- RunQR10Model$RuntimeSeconds
cat("SEP MCMC (min):", round(Rt$SepFitSeconds/60, 2), "\n")
cat("SKL MCMC (min):", round(Rt$SklFitSeconds/60, 2), "\n")
cat("SEP bridge (min):", round(Rt$SepBridgeSeconds/60, 2), "\n")
cat("SKL bridge (min):", round(Rt$SklBridgeSeconds/60, 2), "\n")
cat("Total (min):", round(Rt$TotalSeconds/60, 2), "\n")

RunQR25Model <- RunQRModel(
  p0 = 0.25, RunFresh = FALSE, QuickRun = FALSE,
  StartingBeta = c(12.5, 0.35, 6.5, 0.05),
  StartingKappa1 = 0.5, StartingKappa2 = 0.9,
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR25Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR25Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR50Model <- RunQRModel(
  p0 = 0.50, RunFresh = FALSE, QuickRun = FALSE,
  StartingBeta = c(12.5, 0.35, 6.5, 0.05),
  StartingKappa1 = 0.9, StartingKappa2 = 0.7,
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR50Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR50Model$SKLPosterior$PSRF, na.rm = TRUE)

Rt <- RunQR50Model$RuntimeSeconds
cat("SEP MCMC (min):", round(Rt$SepFitSeconds/60, 2), "\n")
cat("SKL MCMC (min):", round(Rt$SklFitSeconds/60, 2), "\n")
cat("SEP bridge (min):", round(Rt$SepBridgeSeconds/60, 2), "\n")
cat("SKL bridge (min):", round(Rt$SklBridgeSeconds/60, 2), "\n")
cat("Total (min):", round(Rt$TotalSeconds/60, 2), "\n")

RunQR75Model <- RunQRModel(
  p0 = 0.75, RunFresh = FALSE, QuickRun = FALSE,
  StartingBeta = c(13.5, 0.35, 7.5, 0.05),
  StartingKappa1 = 2, StartingKappa2 = 2, StartingSigma = 1,
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR75Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR75Model$SKLPosterior$PSRF, na.rm = TRUE)

RunQR90Model <- RunQRModel(
  p0 = 0.90, RunFresh = FALSE, QuickRun = FALSE,
  StartingBeta = c(14.5, 0.35, 9.5, 0.05),
  StartingKappa1 = 2, StartingKappa2 = 2, StartingSigma = 2,
  LDiagInit = diag(c(1.5, 15, 0.8, 25))
)
max(RunQR90Model$SEPPosterior$PSRF, na.rm = TRUE)
max(RunQR90Model$SKLPosterior$PSRF, na.rm = TRUE)

#########################
### Quantile crossing ###
#########################

QuantileLevels <- c(0.10, 0.25, 0.50, 0.75, 0.90)
QuantileNames <- sprintf("%.2f", QuantileLevels)

RunByQuantile <- list(
  "0.10" = RunQR10Model,
  "0.25" = RunQR25Model,
  "0.50" = RunQR50Model,
  "0.75" = RunQR75Model,
  "0.90" = RunQR90Model
)

TimeVec <- times
Cd4VecConst <- rep(median(Data$cd4), length(TimeVec))

GetPosteriorParamMatrix <- function(RunObj, ModelKey) {
  Samples <- if (ModelKey == "SEP") RunObj$SEPMCMCSamples else RunObj$SKLMCMCSamples
  if (is.null(Samples)) stop("Missing MCMC samples for ", ModelKey, ".", call. = FALSE)
  
  KeepCols <- c("beta_rna[1]", "beta_rna[2]", "beta_rna[3]", "beta_rna[4]", "gamma_rna")
  
  MatList <- lapply(Samples, function(Ch) {
    Mat <- as.matrix(Ch)
    Missing <- setdiff(KeepCols, colnames(Mat))
    if (length(Missing) > 0) stop("Posterior samples missing columns: ", paste(Missing, collapse = ", "), call. = FALSE)
    Mat[, KeepCols, drop = FALSE]
  })
  
  do.call(rbind, MatList)
}

ComputeMedianCurve <- function(ParamMat, TimeVec, Cd4Vec) {
  B1 <- ParamMat[, "beta_rna[1]"]
  B2 <- ParamMat[, "beta_rna[2]"]
  B3 <- ParamMat[, "beta_rna[3]"]
  B4 <- ParamMat[, "beta_rna[4]"]
  G <- ParamMat[, "gamma_rna"]
  
  MuMat <- vapply(
    seq_along(TimeVec),
    function(k) CalcMu(B1, B2, B3, B4, G, time = TimeVec[k], cd4_val = Cd4Vec[k]),
    numeric(nrow(ParamMat))
  )
  
  apply(MuMat, 2, median)
}

GetMedianCurvesByQuantile <- function(RunByQuantile, ModelKey, TimeVec, Cd4Vec) {
  Curves <- lapply(QuantileNames, function(Qn) {
    ParamMat <- GetPosteriorParamMatrix(RunByQuantile[[Qn]], ModelKey)
    ComputeMedianCurve(ParamMat, TimeVec, Cd4Vec)
  })
  names(Curves) <- QuantileNames
  Curves
}

BuildDeltaDfMedianOnly <- function(MedianCurves, ModelLabel, TimeVec) {
  Pairs <- list(
    c("0.10", "0.25"),
    c("0.25", "0.50"),
    c("0.50", "0.75"),
    c("0.75", "0.90")
  )
  
  do.call(rbind, lapply(Pairs, function(Pair) {
    Low <- Pair[1]
    High <- Pair[2]
    Delta <- MedianCurves[[High]] - MedianCurves[[Low]]
    
    data.frame(
      time = TimeVec,
      Delta = Delta,
      Model = ModelLabel,
      Pair = paste0(Low, " vs ", High),
      row.names = NULL
    )
  }))
}

PlotDeltaMedianOnly <- function(DeltaDf, PdfFile, Eps = 0.0, Width = 12, Height = 7) {
  dir.create(dirname(PdfFile), recursive = TRUE, showWarnings = FALSE)
  
  P <- ggplot(DeltaDf, aes(x = time, y = Delta)) +
    geom_line(linewidth = 0.9) +
    geom_hline(yintercept = -Eps, linetype = "dashed") +
    facet_grid(Model ~ Pair) +
    scale_x_continuous(breaks = seq(0, max(DeltaDf$time), by = 28)) +
    labs(x = "Day", y = expression(Delta(t) == Q[pH](t) - Q[pL](t))) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = "none"
    )
  
  ggsave(PdfFile, P, width = Width, height = Height)
  P
}

SepMedianCurves <- GetMedianCurvesByQuantile(RunByQuantile, "SEP", TimeVec, Cd4VecConst)
SklMedianCurves <- GetMedianCurvesByQuantile(RunByQuantile, "SKL", TimeVec, Cd4VecConst)

DeltaDf <- rbind(
  BuildDeltaDfMedianOnly(SepMedianCurves, "SEP-QMM", TimeVec),
  BuildDeltaDfMedianOnly(SklMedianCurves, "SKL-QMM", TimeVec)
)

DeltaDf$Model <- factor(DeltaDf$Model, levels = c("SKL-QMM", "SEP-QMM"))

PlotDeltaMedianOnly(
  DeltaDf,
  PdfFile = "Manuscript/Output/ACTG315_QuantileCrossing_Delta_MedianOnly_Eps000.pdf",
  Eps = 0.0,
  Width = 12,
  Height = 7
)

## CFVG-style rearranged plot
BuildBandsByQuantile <- function(RunByQuantile, ModelKey, TimeVec, Cd4Vec, Prob = 0.95) {
  Bands <- lapply(QuantileNames, function(Qn) {
    ParamMat <- GetPosteriorParamMatrix(RunByQuantile[[Qn]], ModelKey)
    PopSamples(ParamMat, TimeVec, cd4_vec = Cd4Vec, prob = Prob)
  })
  names(Bands) <- QuantileNames
  Bands
}

PlotAllQuantilesBands <- function(Bands, PdfFile, Width = 9, Height = 6.5) {
  dir.create(dirname(PdfFile), recursive = TRUE, showWarnings = FALSE)
  
  PlotDf <- do.call(rbind, lapply(QuantileNames, function(Qn) {
    Df <- Bands[[Qn]]
    data.frame(
      time = Df$time,
      mu_median = Df$mu_median,
      mu_lower = Df$mu_lower,
      mu_upper = Df$mu_upper,
      Quantile = Qn
    )
  }))
  
  PlotDf$Quantile <- factor(PlotDf$Quantile, levels = QuantileNames)
  
  P <- ggplot(PlotDf, aes(x = time, y = mu_median, colour = Quantile, linetype = Quantile)) +
    geom_ribbon(aes(ymin = mu_lower, ymax = mu_upper, fill = Quantile), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1) +
    scale_x_continuous(breaks = seq(0, max(PlotDf$time), by = 14)) +
    labs(x = "Day", y = expression(log[10] ~ RNA ~ Copies/mL)) +
    theme_bw(base_size = 21) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.line.y.right = element_blank(),
      axis.line.x.top = element_blank(),
      legend.position = "bottom"
    )
  
  ggsave(PdfFile, P, width = Width, height = Height)
  P
}

RearrangeAtTime <- function(QuantileLevels, ValuesAtQuantiles, UGrid = seq(0.01, 0.99, by = 0.01)) {
  stopifnot(length(QuantileLevels) == length(ValuesAtQuantiles))
  Interp <- approx(QuantileLevels, ValuesAtQuantiles, xout = UGrid, rule = 2)$y
  RearrangedGrid <- sort(Interp)
  approx(UGrid, RearrangedGrid, xout = QuantileLevels, rule = 2)$y
}

RearrangeBandsCfvg <- function(BandsRaw,
                               QuantileLevels,
                               UGrid = seq(0.01, 0.99, by = 0.01),
                               EnsureNested = TRUE) {
  QuantileNames <- sprintf("%.2f", QuantileLevels)
  stopifnot(all(QuantileNames %in% names(BandsRaw)))
  
  TimeVec2 <- BandsRaw[[QuantileNames[1]]]$time
  HasSameTime <- all(vapply(QuantileNames, function(Qn) all(BandsRaw[[Qn]]$time == TimeVec2), logical(1)))
  if (!HasSameTime) stop("BandsRaw time grids are not identical across quantiles.", call. = FALSE)
  
  NTime <- length(TimeVec2)
  NQ <- length(QuantileLevels)
  
  MedianMat <- do.call(cbind, lapply(QuantileNames, function(Qn) BandsRaw[[Qn]]$mu_median))
  LowerMat <- do.call(cbind, lapply(QuantileNames, function(Qn) BandsRaw[[Qn]]$mu_lower))
  UpperMat <- do.call(cbind, lapply(QuantileNames, function(Qn) BandsRaw[[Qn]]$mu_upper))
  
  MedianOut <- matrix(NA_real_, nrow = NTime, ncol = NQ)
  LowerOut <- matrix(NA_real_, nrow = NTime, ncol = NQ)
  UpperOut <- matrix(NA_real_, nrow = NTime, ncol = NQ)
  
  for (Tidx in seq_len(NTime)) {
    MedianOut[Tidx, ] <- RearrangeAtTime(QuantileLevels, MedianMat[Tidx, ], UGrid = UGrid)
    LowerOut[Tidx, ] <- RearrangeAtTime(QuantileLevels, LowerMat[Tidx, ], UGrid = UGrid)
    UpperOut[Tidx, ] <- RearrangeAtTime(QuantileLevels, UpperMat[Tidx, ], UGrid = UGrid)
  }
  
  if (isTRUE(EnsureNested)) {
    LowerOut <- pmin(LowerOut, MedianOut)
    UpperOut <- pmax(UpperOut, MedianOut)
  }
  
  Out <- lapply(seq_len(NQ), function(j) {
    data.frame(
      time = TimeVec2,
      mu_median = MedianOut[, j],
      mu_lower = LowerOut[, j],
      mu_upper = UpperOut[, j]
    )
  })
  names(Out) <- QuantileNames
  Out
}

SepBandsRaw <- BuildBandsByQuantile(RunByQuantile, "SEP", TimeVec, Cd4VecConst, Prob = 0.95)
SklBandsRaw <- BuildBandsByQuantile(RunByQuantile, "SKL", TimeVec, Cd4VecConst, Prob = 0.95)

SepBandsCfvg <- RearrangeBandsCfvg(SepBandsRaw, QuantileLevels)
SklBandsCfvg <- RearrangeBandsCfvg(SklBandsRaw, QuantileLevels)

PlotAllQuantilesBands(SepBandsCfvg, "Manuscript/Output/ACTG315_SEP_AllQuantiles_CFVG_RearrangedBands.pdf")
PlotAllQuantilesBands(SklBandsCfvg, "Manuscript/Output/ACTG315_SKL_AllQuantiles_CFVG_RearrangedBands.pdf")

BuildRawReOverlayDf <- function(SepBandsRaw, SepBandsRe, SklBandsRaw, SklBandsRe, QuantileNames) {
  BindOne <- function(Bands, ModelLabel, VersionLabel) {
    do.call(rbind, lapply(QuantileNames, function(Qn) {
      Df <- Bands[[Qn]]
      data.frame(
        Time = Df$time,
        MuMedian = Df$mu_median,
        MuLower = Df$mu_lower,
        MuUpper = Df$mu_upper,
        Quantile = Qn,
        Model = ModelLabel,
        Version = VersionLabel,
        row.names = NULL
      )
    }))
  }
  
  PlotDf <- rbind(
    BindOne(SepBandsRaw, "SEP-QMM", "Raw"),
    BindOne(SepBandsRe,  "SEP-QMM", "Rearranged"),
    BindOne(SklBandsRaw, "SKL-QMM", "Raw"),
    BindOne(SklBandsRe,  "SKL-QMM", "Rearranged")
  )
  
  PlotDf$Quantile <- factor(PlotDf$Quantile, levels = QuantileNames)
  PlotDf$Model <- factor(PlotDf$Model, levels = c("SKL-QMM", "SEP-QMM"))
  PlotDf$Version <- factor(PlotDf$Version, levels = c("Raw", "Rearranged"))
  
  PlotDf
}

PlotRawVsRearrangedOverlayPanels <- function(SepBandsRaw, SepBandsRe, SklBandsRaw, SklBandsRe,
                                             QuantileNames,
                                             PdfFile = "Manuscript/Output/ACTG315_Raw_vs_Rearranged_Overlay_ByModelQuantile.pdf",
                                             ShowRibbon = TRUE,
                                             Width = 16.25, Height = 8.2) {
  dir.create(dirname(PdfFile), recursive = TRUE, showWarnings = FALSE)
  
  PlotDf <- BuildRawReOverlayDf(SepBandsRaw, SepBandsRe, SklBandsRaw, SklBandsRe, QuantileNames)
  
  P <- ggplot(PlotDf, aes(x = Time, y = MuMedian, linetype = Version))
  
  if (isTRUE(ShowRibbon)) {
    P <- P + geom_ribbon(
      aes(ymin = MuLower, ymax = MuUpper, fill = Version),
      alpha = 0.30, colour = NA
    )
  }
  
  P <- P +
    geom_line(linewidth = 0.9) +
    facet_grid(Model ~ Quantile) +
    scale_x_continuous(breaks = seq(0, max(PlotDf$Time), by = 28)) +
    scale_fill_manual(
      values = c("Raw" = "#9ECAE1", "Rearranged" = "#A1D99B")
    ) +
    scale_linetype_manual(
      values = c("Raw" = "solid", "Rearranged" = "dashed")
    ) +
    labs(
      x = "Day",
      y = expression(log[10] ~ RNA ~ Copies/mL),
      linetype = "Version",
      fill = "Version"
    ) +
    theme_bw(base_size = 16) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.line.y.right = element_blank(),
      axis.line.x.top = element_blank(),
      strip.text = element_text(size = 12),
      axis.text.x = element_text(size = 12),
      legend.position = "bottom",
      legend.key.width = grid::unit(1.0, "cm"),
      legend.key.height = grid::unit(0.7, "cm")
    )
  
  ggsave(PdfFile, P, width = Width, height = Height)
  P
}

PlotRawVsRearrangedOverlayPanels(
  SepBandsRaw = SepBandsRaw,
  SepBandsRe = SepBandsCfvg,
  SklBandsRaw = SklBandsRaw,
  SklBandsRe = SklBandsCfvg,
  QuantileNames = QuantileNames,
  PdfFile = "Manuscript/Output/ACTG315_Raw_vs_Rearranged_Overlay_ByModelQuantile.pdf",
  ShowRibbon = TRUE
)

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

PlotQuantileProfileFromBands <- function(QuantileName, SepBand, SklBand, PdfFile,
                                         XBreakBy = 14, XTextSize = 14,
                                         Width = 7, Height = 6) {
  ModelLevels <- c("SKL-QMM", "SEP-QMM")
  
  pdf(PdfFile, width = Width, height = Height)
  
  print(
    ggplot() +
      geom_ribbon(
        data = SepBand,
        aes(x = time, ymin = mu_lower, ymax = mu_upper, fill = "SEP-QMM"),
        alpha = 0.30, colour = "#0000EE", linewidth = 0.6, linetype = "dashed"
      ) +
      geom_line(
        data = SepBand,
        aes(x = time, y = mu_median, colour = "SEP-QMM"),
        linewidth = 1, linetype = "dashed"
      ) +
      geom_ribbon(
        data = SklBand,
        aes(x = time, ymin = mu_lower, ymax = mu_upper, fill = "SKL-QMM"),
        alpha = 0.30, colour = "#CB4E00", linewidth = 0.6
      ) +
      geom_line(
        data = SklBand,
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
      scale_x_continuous(breaks = seq(0, max(SepBand$time, SklBand$time), by = XBreakBy)) +
      labs(x = "Day", y = expression(log[10] ~ RNA ~ Copies/mL)) +
      theme_bw(base_size = 22) +
      theme(
        panel.grid = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(colour = "black"),
        axis.line.y.right = element_blank(),
        axis.line.x.top = element_blank(),
        legend.position = "bottom",
        axis.text.x = element_text(size = XTextSize)
      ) +
      guides(fill = guide_legend(order = 1), colour = guide_legend(order = 1))
  )
  
  dev.off()
  
  invisible(TRUE)
}

BuildProfileBandsFromRuns <- function(RunByQuantile, QuantileNames, ModelKey,
                                      Times, Cd4Intercept, Cd4Slope = 0.001,
                                      Prob = 0.95) {
  Bands <- lapply(QuantileNames, function(Qn) {
    ParamMat <- GetPosteriorParamMatrix(RunByQuantile[[Qn]], ModelKey)
    PopSamples(
      ParamMat,
      Times,
      cd4_intercept = Cd4Intercept,
      cd4_slope = Cd4Slope,
      prob = Prob
    )
  })
  names(Bands) <- QuantileNames
  Bands
}

GenerateProfilePlotSets <- function(RunByQuantile, QuantileLevels, QuantileNames,
                                    Times = times,
                                    Cd4Intercept = median(Data$cd4),
                                    Cd4Slope = 0.001,
                                    Prob = 0.95,
                                    Width = 7,
                                    Height = 6,
                                    XBreakBy = 14,
                                    XTextSize = 14) {
  dir.create("Manuscript/Output", recursive = TRUE, showWarnings = FALSE)
  
  SepBandsRaw <- BuildProfileBandsFromRuns(
    RunByQuantile = RunByQuantile,
    QuantileNames = QuantileNames,
    ModelKey = "SEP",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  SklBandsRaw <- BuildProfileBandsFromRuns(
    RunByQuantile = RunByQuantile,
    QuantileNames = QuantileNames,
    ModelKey = "SKL",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  SepBandsRe <- RearrangeBandsCfvg(SepBandsRaw, QuantileLevels, UGrid = seq(0.01, 0.99, by = 0.01))
  SklBandsRe <- RearrangeBandsCfvg(SklBandsRaw, QuantileLevels, UGrid = seq(0.01, 0.99, by = 0.01))
  
  for (Qn in QuantileNames) {
    PlotQuantileProfileFromBands(
      QuantileName = Qn,
      SepBand = SepBandsRaw[[Qn]],
      SklBand = SklBandsRaw[[Qn]],
      PdfFile = sprintf("Manuscript/Output/ACTG315_SEP_SKL_quantile_profile_q_%s.pdf", Qn),
      XBreakBy = XBreakBy,
      XTextSize = XTextSize,
      Width = Width,
      Height = Height
    )
    
    PlotQuantileProfileFromBands(
      QuantileName = Qn,
      SepBand = SepBandsRe[[Qn]],
      SklBand = SklBandsRe[[Qn]],
      PdfFile = sprintf("Manuscript/Output/ACTG315_SEP_SKL_quantile_profile_rearranged_q_%s.pdf", Qn),
      XBreakBy = XBreakBy,
      XTextSize = XTextSize,
      Width = Width,
      Height = Height
    )
  }
  
  invisible(list(
    SepBandsRaw = SepBandsRaw,
    SklBandsRaw = SklBandsRaw,
    SepBandsRe = SepBandsRe,
    SklBandsRe = SklBandsRe
  ))
}

#########################
### QQ residual plots ###
#########################

PEBCIResidPlots <- function(p0,
                            SEPMCMCSamples,
                            SKLMCMCSamples,
                            qq_width = 7,
                            qq_height = 6) {
  ModelLevels <- c("SKL-QMM", "SEP-QMM")
  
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
  
  ggsave(
    sprintf("Manuscript/Output/ACTG315_QQ_overlay_q_%s.pdf", sprintf("%.2f", p0)),
    qq_plot,
    width = qq_width,
    height = qq_height
  )
  
  invisible(TRUE)
}

#########################################################
### Run profile plots (raw + rearranged) and QQ plots ###
#########################################################

GenerateProfilePlotSets(
  RunByQuantile = RunByQuantile,
  QuantileLevels = QuantileLevels,
  QuantileNames = QuantileNames,
  Times = times,
  Cd4Intercept = median(Data$cd4),
  Cd4Slope = 0.001,
  Prob = 0.95,
  Width = 7,
  Height = 6,
  XBreakBy = 14,
  XTextSize = 14
)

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

print(
  xtable(BridgeLML_tbl, digits = c(0, 2, 2, 2)),
  file = "Manuscript/Output/ACTG315_BridgeLML.tex",
  include.rownames = FALSE
)

##################################
### Prior sensitivity analysis ###
##################################

SEPModelCodeSens <- "
  model {

    # Matrix generalized half-t prior (Huang-Wand) on precision:

    for (d in 1:4) {
      PsiDiag[d] ~ dgamma(0.5, 1/pow(50, 2))
    }

    for (r in 1:4) {
      for (c in 1:4) {
        Psi[r, c] <- equals(r, c)*PsiDiag[r]
        Rmat[r, c] <- 4*Psi[r, c]
      }
    }

    inv_Sigma_v_rna[1:4, 1:4] ~ dwish(Rmat[, ], 4 + 1)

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

    # Larger-scale half-t for sigma (scale 5 => precision 1/25 = 0.04)
    sigma_rna_resid ~ dt(0, 1/pow(5, 2), 3)T(0, )

    # Uniform priors for kappa
    kappa_left ~ dunif(0.01, 3)
    kappa_right ~ dunif(0.01, 3)
  }
"

SKLModelCodeSens <- "
  model {

    for (d in 1:4) {
      PsiDiag[d] ~ dgamma(0.5, 1/pow(50, 2))
    }

    for (r in 1:4) {
      for (c in 1:4) {
        Psi[r, c] <- equals(r, c)*PsiDiag[r]
        Rmat[r, c] <- 4*Psi[r, c]
      }
    }

    inv_Sigma_v_rna[1:4, 1:4] ~ dwish(Rmat[, ], 4 + 1)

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

    sigma_rna_resid ~ dt(0, 1/pow(5, 2), 3)T(0, )
  }
"

QrSensFitFile <- function(P0) {
  sprintf("Manuscript/Output/QR_fit_q_%s_PriorSens.rds", formatC(P0, format = "f", digits = 2))
}

RunQRPriorSens <- function(P0, RunFresh = FALSE, QuickRun = FALSE, StartingBeta, InvSigmaInit = diag(1, 4)) {
  Fpath <- QrSensFitFile(P0)
  
  if (!RunFresh && file.exists(Fpath)) {
    Obj <- readRDS(Fpath)
    if (!is.null(Obj$SEPMcmc) && !is.null(Obj$SKLMcmc)) {
      message("Loaded prior-sensitivity fit for q = ", P0)
      return(Obj)
    }
  }
  
  Burn <- if (QuickRun) 1000 else 20000
  Thin <- if (QuickRun) 1 else 35
  Draws <- if (QuickRun) 1000 else 3000
  
  MakeInits <- function(ModelKey) {
    Base <- list(
      v_rna = matrix(rep(StartingBeta, Data$N), nrow = Data$N, byrow = TRUE),
      beta_rna = StartingBeta,
      gamma_rna = 0,
      sigma_rna_resid = 1,
      inv_Sigma_v_rna = InvSigmaInit,
      PsiDiag = rep(1, 4),
      .RNG.name = "base::Mersenne-Twister",
      .RNG.seed = sample.int(1e7, 1)
    )
    if (ModelKey == "SEP") {
      Base$kappa_left <- 1
      Base$kappa_right <- 1
    }
    Base
  }
  
  InitsSep <- replicate(NCores, MakeInits("SEP"), simplify = FALSE)
  InitsSkl <- replicate(NCores, MakeInits("SKL"), simplify = FALSE)
  
  SepFit <- run.jags(
    model = SEPModelCodeSens,
    data = c(p0 = P0, Data),
    inits = InitsSep,
    monitor = c("beta_rna", "gamma_rna", "sigma_rna_resid", "kappa_left", "kappa_right"),
    n.chains = NCores, burnin = Burn, thin = Thin, sample = Draws,
    summarise = FALSE, method = "parallel",
    modules = "glm", factories = "bugs::MNormal sampler off"
  )
  
  SklFit <- run.jags(
    model = SKLModelCodeSens,
    data = c(p0 = P0, Data),
    inits = InitsSkl,
    monitor = c("beta_rna", "gamma_rna", "sigma_rna_resid"),
    n.chains = NCores, burnin = Burn, thin = Thin, sample = Draws,
    summarise = FALSE, method = "parallel",
    modules = "glm", factories = "bugs::MNormal sampler off"
  )
  
  Out <- list(
    P0 = P0,
    SEPMcmc = as.mcmc.list(SepFit),
    SKLMcmc = as.mcmc.list(SklFit)
  )
  
  saveRDS(Out, Fpath)
  message("Saved prior-sensitivity fit to ", Fpath)
  Out
}

StartMap <- list(
  "0.10" = c(9, 0.45, 4.5, 0.1),
  "0.25" = c(12.5, 0.35, 6.5, 0.05),
  "0.50" = c(12.5, 0.35, 6.5, 0.05),
  "0.75" = c(13.5, 0.35, 7.5, 0.05),
  "0.90" = c(14.5, 0.35, 9.5, 0.05)
)

SensRuns <- lapply(QuantileLevels, function(P0) {
  Qn <- sprintf("%.2f", P0)
  RunQRPriorSens(P0 = P0, RunFresh = FALSE, QuickRun = FALSE, StartingBeta = StartMap[[Qn]])
})
names(SensRuns) <- sprintf("%.2f", QuantileLevels)

ExtractSummariesSelected <- function(McmcList, QuantileVal, ModelName, PriorName) {
  QuantString <- sprintf("%.2f", QuantileVal)
  
  AllPars <- varnames(McmcList)
  KeepMask <- grepl("^beta_rna\\[", AllPars) |
    AllPars == "gamma_rna" |
    AllPars == "sigma_rna_resid" |
    AllPars == "kappa_left" |
    AllPars == "kappa_right"
  
  KeepPars <- AllPars[KeepMask]
  
  AllChains <- do.call(rbind, McmcList)
  
  Out <- data.frame(
    Model = ModelName,
    Prior = PriorName,
    Quantile = QuantString,
    ParameterName = KeepPars,
    Median = apply(AllChains[, KeepPars, drop = FALSE], 2, median),
    Lower95 = apply(AllChains[, KeepPars, drop = FALSE], 2, quantile, 0.025),
    Upper95 = apply(AllChains[, KeepPars, drop = FALSE], 2, quantile, 0.975),
    row.names = NULL
  )
  
  Out
}

ParamToLatex <- function(ParamName) {
  Lookup <- c(
    "beta_rna\\[1\\]" = "$\\beta_{1}$",
    "beta_rna\\[2\\]" = "$\\beta_{2}$",
    "beta_rna\\[3\\]" = "$\\beta_{3}$",
    "beta_rna\\[4\\]" = "$\\beta_{4}$",
    "gamma_rna" = "$\\gamma$",
    "sigma_rna_resid" = "$\\sigma$",
    "kappa_left" = "$\\kappa_{1}$",
    "kappa_right" = "$\\kappa_{2}$"
  )
  
  for (Pat in names(Lookup)) {
    if (grepl(Pat, ParamName)) return(Lookup[[Pat]])
  }
  
  ParamName
}

BuildPriorSensTable <- function(BaseRunsByQuantile, SensRunsByQuantile, QuantileLevels) {
  
  BaseSummaries <- do.call(rbind, lapply(QuantileLevels, function(P0) {
    Qn <- sprintf("%.2f", P0)
    BaseObj <- BaseRunsByQuantile[[Qn]]
    
    rbind(
      ExtractSummariesSelected(BaseObj$SKLMCMCSamples, P0, "SKL", "Base"),
      ExtractSummariesSelected(BaseObj$SEPMCMCSamples, P0, "SEP", "Base")
    )
  }))
  
  SensSummaries <- do.call(rbind, lapply(QuantileLevels, function(P0) {
    Qn <- sprintf("%.2f", P0)
    SensObj <- SensRunsByQuantile[[Qn]]
    
    rbind(
      ExtractSummariesSelected(SensObj$SKLMcmc, P0, "SKL", "Sens"),
      ExtractSummariesSelected(SensObj$SEPMcmc, P0, "SEP", "Sens")
    )
  }))
  
  AllSummaries <- rbind(BaseSummaries, SensSummaries)
  AllSummaries$LatexLabel <- vapply(AllSummaries$ParameterName, ParamToLatex, character(1))
  
  AllSummaries$Median3 <- formatC(AllSummaries$Median, format = "f", digits = 3)
  AllSummaries$Lower95_3 <- formatC(AllSummaries$Lower95, format = "f", digits = 3)
  AllSummaries$Upper95_3 <- formatC(AllSummaries$Upper95, format = "f", digits = 3)
  
  AllSummaries$CI95Left <- paste0("[", AllSummaries$Lower95_3, ";")
  AllSummaries$CI95Right <- paste0(AllSummaries$Upper95_3, "]")
  
  Keep <- AllSummaries[, c("Model", "Prior", "Quantile", "LatexLabel", "Median3", "CI95Left", "CI95Right")]
  
  Wide <- Keep %>%
    tidyr::pivot_wider(
      id_cols = c(Quantile, LatexLabel),
      names_from = c(Model, Prior),
      values_from = c(Median3, CI95Left, CI95Right),
      values_fn = function(x) x[1]
    ) %>%
    dplyr::mutate(
      BlankSkL = "",
      BlankModel = "",
      BlankSep = ""
    ) %>%
    dplyr::select(
      Quantile,
      LatexLabel,
      
      Median_SKL_Base = Median3_SKL_Base,
      CI95Left_SKL_Base = CI95Left_SKL_Base,
      CI95Right_SKL_Base = CI95Right_SKL_Base,
      
      BlankSkL,
      
      Median_SKL_Sens = Median3_SKL_Sens,
      CI95Left_SKL_Sens = CI95Left_SKL_Sens,
      CI95Right_SKL_Sens = CI95Right_SKL_Sens,
      
      BlankModel,
      
      Median_SEP_Base = Median3_SEP_Base,
      CI95Left_SEP_Base = CI95Left_SEP_Base,
      CI95Right_SEP_Base = CI95Right_SEP_Base,
      
      BlankSep,
      
      Median_SEP_Sens = Median3_SEP_Sens,
      CI95Left_SEP_Sens = CI95Left_SEP_Sens,
      CI95Right_SEP_Sens = CI95Right_SEP_Sens
    ) %>%
    dplyr::group_by(Quantile) %>%
    dplyr::mutate(Quantile = ifelse(dplyr::row_number() == 1, Quantile, "")) %>%
    dplyr::ungroup()
  
  Wide
}

BaseRunsByQuantile <- list(
  "0.10" = RunQR10Model,
  "0.25" = RunQR25Model,
  "0.50" = RunQR50Model,
  "0.75" = RunQR75Model,
  "0.90" = RunQR90Model
)

PriorSensWide <- BuildPriorSensTable(BaseRunsByQuantile, SensRuns, QuantileLevels)

PriorSensXt <- xtable(PriorSensWide)

print(
  PriorSensXt,
  file = "Manuscript/Output/ACTG315_Posterior_Summaries_PriorSensitivity.tex",
  include.rownames = FALSE,
  include.colnames = FALSE,
  sanitize.text.function = identity
)

## ============================================================
## Primary vs sensitivity overlays for the RAW profile plots
## ============================================================

GetPosteriorParamMatrixOverlay <- function(RunObj, ModelKey) {
  SampleNames <- if (ModelKey == "SEP") {
    c("SEPMCMCSamples", "SEPMcmc")
  } else {
    c("SKLMCMCSamples", "SKLMcmc")
  }
  
  FoundNames <- SampleNames[vapply(
    SampleNames,
    function(Name) !is.null(RunObj[[Name]]),
    logical(1)
  )]
  
  if (length(FoundNames) == 0) {
    stop("Missing MCMC samples for ", ModelKey, ".", call. = FALSE)
  }
  
  Samples <- RunObj[[FoundNames[1]]]
  KeepCols <- c(
    "beta_rna[1]",
    "beta_rna[2]",
    "beta_rna[3]",
    "beta_rna[4]",
    "gamma_rna"
  )
  
  MatList <- lapply(Samples, function(Chain) {
    Mat <- as.matrix(Chain)
    MissingCols <- setdiff(KeepCols, colnames(Mat))
    
    if (length(MissingCols) > 0) {
      stop(
        "Posterior samples missing columns: ",
        paste(MissingCols, collapse = ", "),
        call. = FALSE
      )
    }
    
    Mat[, KeepCols, drop = FALSE]
  })
  
  do.call(rbind, MatList)
}

BuildProfileBandsOverlay <- function(RunByQuantile,
                                     QuantileNames,
                                     ModelKey,
                                     Times,
                                     Cd4Intercept = median(Data$cd4),
                                     Cd4Slope = 0.001,
                                     Prob = 0.95) {
  Bands <- lapply(QuantileNames, function(QuantileName) {
    ParamMat <- GetPosteriorParamMatrixOverlay(
      RunObj = RunByQuantile[[QuantileName]],
      ModelKey = ModelKey
    )
    
    PopSamples(
      mcmc_mat = ParamMat,
      times = Times,
      cd4_intercept = Cd4Intercept,
      cd4_slope = Cd4Slope,
      prob = Prob
    )
  })
  
  names(Bands) <- QuantileNames
  Bands
}

BuildPrimarySensitivityOverlayData <- function(PrimaryRuns,
                                               SensitivityRuns,
                                               QuantileNames,
                                               Times = times,
                                               Cd4Intercept = median(Data$cd4),
                                               Cd4Slope = 0.001,
                                               Prob = 0.95) {
  PrimarySklBands <- BuildProfileBandsOverlay(
    RunByQuantile = PrimaryRuns,
    QuantileNames = QuantileNames,
    ModelKey = "SKL",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  SensitivitySklBands <- BuildProfileBandsOverlay(
    RunByQuantile = SensitivityRuns,
    QuantileNames = QuantileNames,
    ModelKey = "SKL",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  PrimarySepBands <- BuildProfileBandsOverlay(
    RunByQuantile = PrimaryRuns,
    QuantileNames = QuantileNames,
    ModelKey = "SEP",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  SensitivitySepBands <- BuildProfileBandsOverlay(
    RunByQuantile = SensitivityRuns,
    QuantileNames = QuantileNames,
    ModelKey = "SEP",
    Times = Times,
    Cd4Intercept = Cd4Intercept,
    Cd4Slope = Cd4Slope,
    Prob = Prob
  )
  
  BindBands <- function(Bands, ModelLabel, AnalysisLabel) {
    do.call(rbind, lapply(QuantileNames, function(QuantileName) {
      BandDf <- Bands[[QuantileName]]
      
      data.frame(
        Time = BandDf$time,
        MuMedian = BandDf$mu_median,
        MuLower = BandDf$mu_lower,
        MuUpper = BandDf$mu_upper,
        Quantile = QuantileName,
        Model = ModelLabel,
        Analysis = AnalysisLabel,
        row.names = NULL
      )
    }))
  }
  
  OverlayDf <- rbind(
    BindBands(PrimarySklBands, "SKL-QMM", "Primary"),
    BindBands(SensitivitySklBands, "SKL-QMM", "Sensitivity"),
    BindBands(PrimarySepBands, "SEP-QMM", "Primary"),
    BindBands(SensitivitySepBands, "SEP-QMM", "Sensitivity")
  )
  
  OverlayDf$Quantile <- factor(OverlayDf$Quantile, levels = QuantileNames)
  OverlayDf$Model <- factor(OverlayDf$Model, levels = c("SKL-QMM", "SEP-QMM"))
  OverlayDf$Analysis <- factor(OverlayDf$Analysis, levels = c("Primary", "Sensitivity"))
  
  invisible(list(
    OverlayDf = OverlayDf,
    PrimarySklBands = PrimarySklBands,
    SensitivitySklBands = SensitivitySklBands,
    PrimarySepBands = PrimarySepBands,
    SensitivitySepBands = SensitivitySepBands
  ))
}

ProfileColors <- c(
  "Primary" = "#6A3D9A",
  "Sensitivity" = "#E66101"
)

ProfileLineTypes <- c(
  "Primary" = "solid",
  "Sensitivity" = "dashed"
)

PlotPrimarySensitivityByQuantile <- function(OverlayDf,
                                             QuantileName,
                                             PdfFile,
                                             Width = 10.5,
                                             Height = 5.2,
                                             XBreakBy = 14,
                                             XTextSize = 12) {
  PlotDf <- OverlayDf[OverlayDf$Quantile == QuantileName, , drop = FALSE]
  
  dir.create(dirname(PdfFile), recursive = TRUE, showWarnings = FALSE)
  
  PlotObj <- ggplot() +
    geom_ribbon(
      data = PlotDf,
      aes(
        x = Time,
        ymin = MuLower,
        ymax = MuUpper,
        group = Analysis,
        fill = Analysis,
        colour = Analysis,
        linetype = Analysis
      ),
      alpha = 0.18,
      linewidth = 0.45
    ) +
    geom_line(
      data = PlotDf,
      aes(
        x = Time,
        y = MuMedian,
        group = Analysis,
        colour = Analysis,
        linetype = Analysis
      ),
      linewidth = 0.80
    ) +
    facet_wrap(~Model, nrow = 1) +
    scale_fill_manual(
      name = "Analysis",
      values = ProfileColors
    ) +
    scale_color_manual(
      name = "Analysis",
      values = ProfileColors
    ) +
    scale_linetype_manual(
      name = "Analysis",
      values = ProfileLineTypes
    ) +
    scale_x_continuous(breaks = seq(0, max(PlotDf$Time), by = XBreakBy)) +
    labs(
      x = "Day",
      y = expression(log[10] ~ RNA ~ Copies/mL)
    ) +
    theme_bw(base_size = 18) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.line.y.right = element_blank(),
      axis.line.x.top = element_blank(),
      strip.text = element_text(size = 14),
      axis.text.x = element_text(size = XTextSize),
      legend.position = "bottom"
    ) +
    guides(
      fill = guide_legend(order = 1),
      colour = guide_legend(order = 1),
      linetype = guide_legend(order = 1)
    )
  
  ggsave(PdfFile, PlotObj, width = Width, height = Height)
  
  PlotObj
}

PlotPrimarySensitivitySinglePanel <- function(OverlayDf,
                                              QuantileName,
                                              ModelLabel,
                                              PdfFile,
                                              Width = 7,
                                              Height = 6,
                                              XBreakBy = 14,
                                              XTextSize = 14) {
  PlotDf <- OverlayDf[
    OverlayDf$Quantile == QuantileName &
      OverlayDf$Model == ModelLabel,
    ,
    drop = FALSE
  ]
  
  dir.create(dirname(PdfFile), recursive = TRUE, showWarnings = FALSE)
  
  PlotObj <- ggplot() +
    geom_ribbon(
      data = PlotDf,
      aes(
        x = Time,
        ymin = MuLower,
        ymax = MuUpper,
        group = Analysis,
        fill = Analysis,
        colour = Analysis,
        linetype = Analysis
      ),
      alpha = 0.18,
      linewidth = 0.45
    ) +
    geom_line(
      data = PlotDf,
      aes(
        x = Time,
        y = MuMedian,
        group = Analysis,
        colour = Analysis,
        linetype = Analysis
      ),
      linewidth = 0.80
    ) +
    scale_fill_manual(
      name = "Analysis",
      values = ProfileColors
    ) +
    scale_color_manual(
      name = "Analysis",
      values = ProfileColors
    ) +
    scale_linetype_manual(
      name = "Analysis",
      values = ProfileLineTypes
    ) +
    scale_x_continuous(breaks = seq(0, max(PlotDf$Time), by = XBreakBy)) +
    labs(
      x = "Day",
      y = expression(log[10] ~ RNA ~ Copies/mL)
    ) +
    theme_bw(base_size = 22) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(colour = "black"),
      axis.line.y.right = element_blank(),
      axis.line.x.top = element_blank(),
      axis.text.x = element_text(size = XTextSize),
      legend.position = "bottom"
    ) +
    guides(
      fill = guide_legend(order = 1),
      colour = guide_legend(order = 1),
      linetype = guide_legend(order = 1)
    )
  
  ggsave(PdfFile, PlotObj, width = Width, height = Height)
  
  PlotObj
}
for (QuantileName in QuantileNames) {
  PlotPrimarySensitivityByQuantile(
    OverlayDf = PrimarySensitivityProfiles$OverlayDf,
    QuantileName = QuantileName,
    PdfFile = sprintf(
      "Manuscript/Output/ACTG315_Primary_vs_Sensitivity_profile_q_%s.pdf",
      QuantileName
    ),
    Width = 10.5,
    Height = 5.2,
    XBreakBy = 14,
    XTextSize = 12
  )
}

for (QuantileName in QuantileNames) {
  for (ModelLabel in c("SKL-QMM", "SEP-QMM")) {
    ModelTag <- if (ModelLabel == "SKL-QMM") "SKL" else "SEP"
    
    PlotPrimarySensitivitySinglePanel(
      OverlayDf = PrimarySensitivityProfiles$OverlayDf,
      QuantileName = QuantileName,
      ModelLabel = ModelLabel,
      PdfFile = sprintf(
        "Manuscript/Output/ACTG315_%s_Primary_vs_Sensitivity_profile_q_%s.pdf",
        ModelTag,
        QuantileName
      ),
      Width = 7,
      Height = 6,
      XBreakBy = 14,
      XTextSize = 14
    )
  }
}

PrimarySensitivityProfiles <- BuildPrimarySensitivityOverlayData(
  PrimaryRuns = RunByQuantile,
  SensitivityRuns = SensRuns,
  QuantileNames = QuantileNames,
  Times = times,
  Cd4Intercept = median(Data$cd4),
  Cd4Slope = 0.001,
  Prob = 0.95
)

for (QuantileName in QuantileNames) {
  PlotPrimarySensitivityByQuantile(
    OverlayDf = PrimarySensitivityProfiles$OverlayDf,
    QuantileName = QuantileName,
    PdfFile = sprintf(
      "Manuscript/Output/ACTG315_Primary_vs_Sensitivity_profile_q_%s.pdf",
      QuantileName
    ),
    Width = 10.5,
    Height = 5.2,
    XBreakBy = 14,
    XTextSize = 12
  )
}

for (QuantileName in QuantileNames) {
  for (ModelLabel in c("SKL-QMM", "SEP-QMM")) {
    ModelTag <- if (ModelLabel == "SKL-QMM") "SKL" else "SEP"
    
    PlotPrimarySensitivitySinglePanel(
      OverlayDf = PrimarySensitivityProfiles$OverlayDf,
      QuantileName = QuantileName,
      ModelLabel = ModelLabel,
      PdfFile = sprintf(
        "Manuscript/Output/ACTG315_%s_Primary_vs_Sensitivity_profile_q_%s.pdf",
        ModelTag,
        QuantileName
      ),
      Width = 7,
      Height = 6,
      XBreakBy = 14,
      XTextSize = 14
    )
  }
}
