# with ta.estim.interval c. 200000 thinning steps with 25000 saved steps (file size!), takes c. 1000 hours

if ( runNewMCMC ) {
  set.seed(7208)
  allmales_sample_200_old_age_res <- ta.estim.interval(
    method = as.matrix(allmale_sample_200_old_age$suchey),
    parameters = c("b", "a", "M", "beta0", "beta",
                   "thresh", "thresh_age_log", "thresh_age", "age.s"),
    runjagsMethod ="parallel", # rjags
    thinSteps = 16000, #16000
    numSavedSteps = 50000
  )
  save(allmales_sample_200_old_age_res, file = file.path(".", saveFileDir, "allmale_sample_200_old_age_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "allmale_sample_200_old_age_res.Rdata"))
}

estimate_quality_allmales_200_old_age <- age.estimate.summarize( x = allmales_sample_200_old_age_res,
                                              HDImass = 0.95,
                                              known_age = allmale_sample_200_old_age$age,
                                              chosen_mean = "Mode",
                                              HDIhigh = "HDIhigh",
                                              HDIlow = "HDIlow")
estimate_quality_allmales_200_old_age <- t(estimate_quality_allmales_200_old_age[,c(1:9)])
colnames(estimate_quality_allmales_200_old_age) <- "allmales_200_old_age"

estimate_quality_allmales_200_old_age_mean <-
  age.estimate.summarize( x = allmales_sample_200_old_age_res,
                          HDImass = 0.95,
                          known_age = allmale_sample_200_old_age$age,
                          chosen_mean = "Mean",
                          HDIhigh = "HDIhigh",
                          HDIlow = "HDIlow")
estimate_quality_allmales_200_old_age_mean <-
  t(estimate_quality_allmales_200_old_age_mean[,c(2:11)]) %>% round(.,2)
colnames(estimate_quality_allmales_200_old_age_mean) <- "Gof measures"

allmales_sample_200_old_age_res_diag <- diagnostic.summary(allmales_sample_200_old_age_res,
                                                           HDImass = 0.95, gelman_diag_multivariate = F)

# thresholds
allmale200_old_age_thresh_estim <-
  allmales_sample_200_old_age_res_diag[which(substring(rownames(allmales_sample_200_old_age_res_diag),
                                               1, 11) == "thresh_age["),c(5,9,10)]
# exact binomial test
allmales_200_old_age_binom_test <- exact_binom_test(allmales_sample_200_old_age_res,
               HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
               allmale_sample_200_old_age$age) %>% round(.,3)
