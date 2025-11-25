if ( runNewMCMC ) {
  set.seed(5672)
  allmales_sample_100_res <- ta.estim.interval(
    method = as.matrix(allmale_sample_100$suchey),
    parameters = c("b", "a", "M", "beta0", "beta",
                   "thresh", "thresh_age_log", "thresh_age", "age.s"),
    runjagsMethod ="parallel", # rjags parallel
    thinSteps = 3000, ##2500 = 250 min
    numSavedSteps = 100000 # 100000
  )
  save(allmales_sample_100_res, file = file.path(".", saveFileDir, "allmales_sample_100_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "allmales_sample_100_res.Rdata"))
}
estimate_quality_allmales_100 <- age.estimate.summarize( x = allmales_sample_100_res,
                                                        HDImass = 0.95,
                                                        known_age = allmale_sample_100$age,
                                                        chosen_mean = "Mode",
                                                        HDIhigh = "HDIhigh",
                                                        HDIlow = "HDIlow")
estimate_quality_allmales_100 <- t(estimate_quality_allmales_100[,c(1:9)])
colnames(estimate_quality_allmales_100) <- "allmales_100"

allmales_sample_100_res_diag <- diagnostic.summary(allmales_sample_100_res,
                                                   HDImass = 0.95, gelman_diag_multivariate = F)

# exact binomial test
allmales_sample_100_binom_test <- exact_binom_test(allmales_sample_100_res,
               HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
               allmale_sample_100$age) %>% round(.,3)
