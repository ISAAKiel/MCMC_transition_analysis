if ( runNewMCMC ) {
  set.seed(4010)
  spitalfields_miss_4_res <- ta.estim.interval(
      method = spitalfields_miss_4,
      parameters = c("b", "a", "M", "beta0", "beta", "thresh",
                     "thresh_age", "age.s"),
      runjagsMethod ="parallel",
      minimum_age = 15,
      maximum_age = 100,
      thinSteps = 10000,#10000
      numSavedSteps = 50000,
      silent.jags = F,
      silent.runjags = F)

  save(spitalfields_miss_4_res,
       file = file.path(".", saveFileDir, "spitalfields_miss_4_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "spitalfields_miss_4_res.Rdata"))
}

spitalfields_miss_4_res_list = as.mcmc.list( spitalfields_miss_4_res )
spitalfields_miss_4_res_diag <- diagnostic.summary(spitalfields_miss_4_res_list,
                                            HDImass = 0.95, gelman_diag = T,
                                            gelman_diag_multivariate = F)

spitalfields_miss_4_estimate_quality <-
  age.estimate.summarize( x = spitalfields_miss_4_res_list,
                          HDImass = 0.95,
                          known_age = spitalfields$Age,
                          chosen_mean = "Mode",
                          HDIhigh = "HDIhigh",
                          HDIlow = "HDIlow")

spitalfields_miss_4_binom_test <- exact_binom_test(spitalfields_miss_4_res_list,
                                                   HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
                                                   known_age = spitalfields$Age) %>% round(.,3)
