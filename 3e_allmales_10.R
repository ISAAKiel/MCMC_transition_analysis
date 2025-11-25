if ( runNewMCMC ) {
  set.seed(1233)
  allmales_sample_10_res <- ta.estim.interval(
    method = as.matrix(allmale_sample_10$suchey),
    parameters = c("b", "a", "M", "beta0", "beta",
                   "thresh_age_log", "thresh_age", "age.s"),
    runjagsMethod = "parallel",
    thinSteps = 10000,
    numSavedSteps = 400000
  )
  save(allmales_sample_10_res, file = file.path(".", saveFileDir, "allmales_sample_10_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "allmales_sample_10_res.Rdata"))
}
estimate_quality_allmales_10 <- age.estimate.summarize( x = allmales_sample_10_res,
                                                                 HDImass = 0.95,
                                                                 known_age = allmale_sample_10$age,
                                                                 chosen_mean = "Mode",
                                                                 HDIhigh = "HDIhigh",
                                                                 HDIlow = "HDIlow")
estimate_quality_allmales_10 <- t(estimate_quality_allmales_10[,c(1:9)])
colnames(estimate_quality_allmales_10) <- "allmales_10"

allmales_sample_10_res_diag <- diagnostic.summary(allmales_sample_10_res,
                                                  HDImass = 0.95,
                                                  gelman_diag_multivariate = F)
# exact binomial test
allmales_sample_10_binom_test <- exact_binom_test(allmales_sample_10_res,
               HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
               allmale_sample_10$age) %>% round(.,3)
