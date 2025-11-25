if ( runNewMCMC ) {
  set.seed(7611)
  camsad10_res <- ta.estim.interval(
    method = camsad_sample_200_plus1[,sample_traits[1:sample_vec[2]]],
    parameters = c("b", "a", "M", "beta0", "beta", "thresh", "thresh_age", "age.s"),
    runjagsMethod ="parallel", # parallel rjags
    minimum_age = 19,
    maximum_age = 100,
    thinSteps = 5000,
    numSavedSteps = 20000,
    silent.jags = F,
    silent.runjags = F)

  save(camsad10_res, file = file.path(".", saveFileDir, "camsad10_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "camsad10_res.Rdata"))
}
camsad10_res_list = as.mcmc.list( camsad10_res )
camsad10_res_diag <- diagnostic.summary(camsad10_res_list,
                                        HDImass = 0.95, gelman_diag = T,
                                        gelman_diag_multivariate = F)

camsad10_quality <- age.estimate.summarize(camsad10_res_list,
                                           age_identifier = "age.s",
                                           known_age = camsad_sample_200$AGE,
                                           chosen_mean = "Mode",
                                           HDIhigh = "HDIhigh",
                                           HDIlow = "HDIlow")
