# partly derived from Kruschke 2015
diagnostic.summary <- function(codaMCMClist, HDImass = 0.95, gelman_diag = TRUE,
                               gelman_diag_multivariate = TRUE) {
  parameterNames = varnames(codaMCMClist)
  mcmcMat = as.matrix(codaMCMClist,chains=TRUE)
  summaryInfo = NULL
  for ( parName in parameterNames ) {
    summaryInfo = rbind( summaryInfo , summarizePost( mcmcMat[,parName], credMass = HDImass ) )
    thisRowName = parName
    rownames(summaryInfo)[NROW(summaryInfo)] = thisRowName
  }
  summaryInfo_df <- as.data.frame(summaryInfo)
  if(gelman_diag == TRUE) {
    psrf_df <- as.data.frame((gelman.diag(codaMCMClist, multivariate = gelman_diag_multivariate))$psrf)
    colnames(psrf_df) <- c("PSRF Point est.", "PSRF Upper C.I.")
    diagnostic_summary <- cbind(psrf_df, summaryInfo_df)
  }  else {
    diagnostic_summary <- summaryInfo_df
  }
}

# simplified version of a similar function in Kruschke 2015
summarizePost = function( paramSampleVec , credMass=0.95 ) {
  paramSampleVec <- na.omit(paramSampleVec)
  meanParam = mean( paramSampleVec )
  medianParam = median( paramSampleVec )
  dres = density( paramSampleVec )
  modeParam = dres$x[which.max(dres$y)]
  mcmcEffSz = tryCatch({
    es <- round(effectiveSize(paramSampleVec), 1)
    unname(es)
  }, error = function(e) NA)

  MCSE = if (!is.na(mcmcEffSz)) sd(paramSampleVec)/sqrt(mcmcEffSz) else NA

  hdiLim = tryCatch({
    HDIofMCMC(paramSampleVec, credMass = credMass)
  }, error = function(e) c(NA, NA))
  return( c( Mean=meanParam , Median=medianParam , Mode=modeParam ,
             ESS=mcmcEffSz , MCSE = MCSE,
             HDImass=credMass , HDIlow=hdiLim[1] , HDIhigh=hdiLim[2]) )
}

# simplified version of a similar function in Kruschke 2015
HDIofMCMC = function( sampleVec , credMass=0.95 ) {
  # Computes highest density interval from a sample of representative values,
  #   estimated as shortest credible interval.
  # Arguments:
  #   sampleVec
  #     is a vector of representative values from a probability distribution.
  #   credMass
  #     is a scalar between 0 and 1, indicating the mass within the credible
  #     interval that is to be estimated.
  # Value:
  #   HDIlim is a vector containing the limits of the HDI
  sortedPts = sort( sampleVec )
  ciIdxInc = ceiling( credMass * length( sortedPts ) )
  nCIs = length( sortedPts ) - ciIdxInc
  ciWidth = rep( 0 , nCIs )
  for ( i in 1:nCIs ) {
    ciWidth[ i ] = sortedPts[ i + ciIdxInc ] - sortedPts[ i ]
  }
  HDImin = sortedPts[ which.min( ciWidth ) ]
  HDImax = sortedPts[ which.min( ciWidth ) + ciIdxInc ]
  HDIlim = c( HDImin , HDImax )
  return( HDIlim )
}

# summarizing and comparing age estimates to true age
age.estimate.summarize <- function(x,
                                   known_age,
                                   chosen_mean,
                                   age_identifier = "age.s",
                                   HDIhigh = NULL,
                                   HDIlow = NULL,
                                   HDImass = 0.95,
                                   gelman_diag = TRUE,
                                   gelman_diag_multivariate = F) {
  age_identifier_grep <- ifelse(age_identifier == "age.s", "^age.s\\[", "^age.s_c")
  x_mcmc_list <- as.mcmc.list(x)
  x_diag <- diagnostic.summary(x_mcmc_list,
                               HDImass = HDImass,
                               gelman_diag = gelman_diag,
                               gelman_diag_multivariate = gelman_diag_multivariate)
  x_diag_red <- x_diag[grep(age_identifier_grep,rownames(x_diag)),]
  x_mcmcMat = as.matrix(x_mcmc_list, chains=TRUE)

  estimated_age <- x_diag_red[,chosen_mean]
  Residual_model  <-  lm((known_age - estimated_age) ~ known_age)

  corrPearson <- cor.test(estimated_age,known_age, method="pearson")

  ages <- x_mcmcMat[,grep(age_identifier_grep,colnames(x_mcmcMat))]
  tmnlp_res <- tmnlp(known_age, ages)
  crps_res <- mean(scoringRules::crps_sample(known_age, t(ages)) )

  age_estimation <- data.frame(Mean_estimated = mean(estimated_age),
                               Bias = mean(estimated_age - known_age),
                               corrPearson = corrPearson$estimate,
                               corr_p = corrPearson$p.value,
                               Residual_age_slope = Residual_model$coefficients[2],
                               Inaccuracy = mean(abs(estimated_age - known_age)),
                               RMSE = Metrics::rmse(known_age, estimated_age),
                               TMNLP = tmnlp_res,
                               CRPS = crps_res)
  if (length(HDIhigh) > 0 & length(HDIlow) > 0) {
    HDIhigh <- x_diag_red[,HDIhigh]
    HDIlow <- x_diag_red[,HDIlow]
    age_estimation$Coverage <- sum(ifelse(known_age >= HDIlow - 0.05 &
                                            known_age <= HDIhigh + 0.05, 1, 0)) / length(known_age) * 100
    age_estimation$HDI_Diff_median <- stats::quantile(HDIhigh - HDIlow, probs = c(0.5))
    age_estimation$HDI_Diff_quant_025 <- stats::quantile(HDIhigh - HDIlow, probs = c( 0.025))
    age_estimation$HDI_Diff_quant_975 <- stats::quantile(HDIhigh - HDIlow, probs = c(0.975))
  } else {
    age_estimation$Coverage <- NA
    age_estimation$HDI_Diff_median <- NA
    age_estimation$HDI_Diff_quant_025 <- NA
    age_estimation$HDI_Diff_quant_975 <- NA
  }

  return(age_estimation)
}


# generating "the mean value of the negative log posterior evaluated at the known ages of the test observations"
# idea deriving from https://github.com/ElaineYChu/fs_mcp_us/blob/f5a54a74959442fd68647c7cba983cac62ed23cc/mcp_model_performance.R#L162C12-L162C46
tmnlp <- function(x, mcmcMat) { # x = true age, mcmcMat = output from coda MCMC
  val_vec <- c()
  x_length <- length(x)
  for (i in 1: x_length) {
    age_dens <- density(mcmcMat[i,], n= 512 * 8)
    vec_i <- approx(age_dens$x , age_dens$y, xout = x[i])$y
    val_vec <- c(val_vec, log(vec_i))
  }
  tmnlp <- round(-sum(val_vec, na.rm=T) / x_length, 4)
  return(tmnlp)
}


# this function generates starting values for the Gompertz distribution
# if the starting age is not 15
gomp.a0 <- function(
    sampling = 100000,
    b_min = 0.02,
    b_max = 0.1,
    minimum_age = 15) {

  # we do not want too much overhead so no computation if the default age of 15 is true
  if (minimum_age == 15) {
    fit_coeff <- c(-66.77, -2.324914, 0.0823)
  } else {
    null_age <- minimum_age - 15

    ind_df <- data.frame(b = runif(n = sampling, min = b_min, max = b_max)) |>
      dplyr::mutate(a = exp(rnorm(dplyr::n(), (-66.77 * (b - 0.0718) - 7.119), sqrt(0.0823) ))) |>
      dplyr::mutate(a0 = a * exp(b * null_age))

    fit <- lm(log(a0) ~ b, data = ind_df)
    rse <- sum(fit$residuals**2)/fit$df.residual # without squaring
    fit_coeff <- c(fit$coefficients[2], fit$coefficients[1], rse )
    fit_coeff <- unname(fit_coeff)
  }
  return(fit_coeff)
}

# function for computation of the correlation matrix from Cholesky factor
extract_corr_from_cholesky <- function(samples, param_name = "Ustar", n_methods) {
  # samples: your MCMC samples from nimble
  # param_name: name of the Cholesky factor (default = "Ustar")
  # n_methods: dimension of the correlation matrix (e.g., 5 if 5 variables)
  samples_Ustar <- samples[,grep(paste0("^", param_name, "\\["), colnames(samples))]

  # Get number of posterior draws
  n_samples <- dim(samples_Ustar)[1]

  # Create array to hold correlation matrices
  corr_array <- array(NA, dim = c(n_methods, n_methods, n_samples))

  for (s in 1:n_samples) {
    # Extract Cholesky sample
    L <- matrix(samples_Ustar[s, ], nrow = n_methods, byrow = FALSE)
    # Reconstruct correlation matrix
    corr_array[,,s] <- crossprod(L)
  }

  # Compute posterior mean correlation matrix
  corr_mean <- apply(corr_array, c(1,2), mean)

  return(corr_mean)
}

# function for plotting 2 x 2 plots
bay.ta.plot <- function(x,
                        age_identifier = "age.s",
                        known_age, mean_choice
) {
  x$chosen_mean <- x[,mean_choice]
  age_identifier_grep <- ifelse(age_identifier == "age.s", "^age.s\\[", "^age.s_c")
  x_red <- x[grep(age_identifier_grep,rownames(x)),]
  x_red$known_age <- known_age
  known_age_density <- density(x_red$known_age, bw = 5)
  known_age_density_df <- data.frame(x = known_age_density$x, y = known_age_density$y)

  x_length <- length(known_age)
  x_ordered <- x_red[order(x_red$known_age),]
  x_ordered$id <- c(1:x_length)

  alpha <- x['a','chosen_mean']
  beta <- x['b','chosen_mean']
  alpha_mean <- x['a',"Mean"]
  beta_mean <- x['b',"Mean"]

  plot1 <- ggplot(x_ordered, aes(x = id)) +
    geom_errorbar(aes(ymin=HDIlow, ymax=HDIhigh, color= known_age > HDIlow - 0.05 &
                        known_age < HDIhigh + 0.05), lwd = 0.5 ,width = 0) +
    geom_point(aes(y=known_age), shape = 3, colour = "black") +
    theme(axis.text.x=element_blank(),
          axis.ticks.x=element_blank()) +
    scale_colour_manual(name = 'Age in range',
                        values = setNames(c('chartreuse4','coral2'),c(T, F))) +
    xlab("\nIndividuals ordered by known age-at-death") +
    ylab("HDIlow to HDIhigh, known age-at-death\n") +
    theme_light()

  plot2 <- ggplot() +
    geom_line(data = known_age_density_df,
              aes(x = x, y = y, col = "density of actual ages\n(bw = 5)\n")) +
    xlim(15, 100) +
    geom_function(fun = function(x) flexsurv::dgompertz(x - 15,
                                                        beta_mean, alpha_mean),
                  aes(col = "Gompertz parameters\nfrom estimates")) +
    theme_light() +
    xlab("age-at-death") +
    ylab("Density\n") +
    scale_colour_manual(values = c("red","black")) +
    theme( legend.title = element_blank(),
           legend.spacing.y = unit(1.0, 'cm')) +
    guides(fill = guide_legend(byrow = F))

  plot3 <- ggplot (x_ordered, aes(x = known_age, y = chosen_mean)) +
    geom_point(shape = 21) + xlim(15,95) + ylim(15,95) +
    geom_smooth(method='lm', formula= y~x) + theme_light() +
    xlab("\nknown age-at-death") +
    ylab(paste0(mean_choice, " of estimated age-at-death\n")) +
    geom_abline(slope = 1, intercept = 0, linetype = 3)

  plot4 <- ggplot(x_ordered, aes(x=known_age, y = ( known_age - chosen_mean))) +
    geom_point(shape = 21) + geom_smooth(method='lm', formula= y~x) +
    geom_hline(yintercept = 0, linetype = 3) + theme_light() +
    xlab("\nknown age-at-death") + ylab("Residual\n")

  plot_result <- ggpubr::ggarrange( plot1, plot2, plot3, plot4,nrow = 2, ncol = 2)

  return(plot_result)
}

# max. diagnostics values
bay.ta.diagnostics <- function(x) {
  result <- data.frame(PSRF_max = max(x$`PSRF Point est.`[which(x$MCSE > 0)]),
                       PSRF_upper_max = max(x$`PSRF Upper C.I.`[which(x$MCSE > 0)]),
                       ESS_min = min(x$ESS[which(x$MCSE > 0)]
                       ))
  return(result)
}

# function for sequential output of cumulative binomial test
exact_binom_test <- function(MCMC_list, HDImass = 0.95, known_age,
                             age_identifier = "age.s") {
  result_df <- data.frame()
  age_identifier_grep <- ifelse(age_identifier == "age.s",
                                "^age.s\\[", "^age.s_c")
  for (i in HDImass) {
    MCMC_diag  <-  diagnostic.summary(MCMC_list, HDImass = i,
                                      gelman_diag = T,
                                      gelman_diag_multivariate = F)
    MCMC_diag_age <- MCMC_diag[grep(age_identifier_grep,rownames(MCMC_diag)),]
    MCMC_diag_age$known_age <- known_age

    MCMC_diag_age$in_HDI <- MCMC_diag_age$known_age >= MCMC_diag_age$HDIlow &
      MCMC_diag_age$known_age <= MCMC_diag_age$HDIhigh
    n_total <- nrow(MCMC_diag_age)
    n_in <- sum(MCMC_diag_age$in_HDI)

    # Binomial test: is observed coverage significantly different from i?
    binom_coverage <- binom.test(n_in, n_total, p = i)
    binom_result <- data.frame(coverage = i, n_in = n_in,
                               perc = unname(binom_coverage$estimate),
                               CI_low = binom_coverage$conf.int[1],
                               CI_up = binom_coverage$conf.int[2],
                               p_value = binom_coverage$p.value)
    result_df <- rbind(result_df,binom_result)
  }
  return(result_df)
}
