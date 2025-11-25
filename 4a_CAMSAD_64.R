if ( runNewMCMC ) {
  set.seed(173)
  camsad64_res <- ta.estim.interval(
    method = camsad_sample_200_plus1,
    minimum_age = 19,
    maximum_age = 100,
    error_sd = 7.5,
    #error_coeff = 0.1,
    parameters = c( "b", "a", "M",
                    "beta0", "beta",
                    "thresh", "thresh_age",
                    "age.s", "age.s_c"),
    runjagsMethod ="parallel", #parallel, # rjags
    thinSteps = 5000,
    numSavedSteps = 20000,
  )
  save(camsad64_res, file = file.path(".", saveFileDir, "camsad64_res.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "camsad64_res.Rdata"))
}

camsad_res_list = as.mcmc.list( camsad64_res )
camsad_res_diag <- diagnostic.summary(camsad_res_list,
     HDImass = 0.95, gelman_diag = T, gelman_diag_multivariate = F)

# without calibration
estimate_quality_ages <- age.estimate.summarize(camsad_res_list,
                                                age_identifier = "age.s",
                                                known_age = camsad_sample_200$AGE,
                                                chosen_mean = "Mode",
                                                HDIhigh = "HDIhigh",
                                                HDIlow = "HDIlow")
# with calibration
estimate_quality_ages_c <- age.estimate.summarize(camsad_res_list,
                                                  age_identifier = "age.s_c",
                                                known_age = camsad_sample_200$AGE,
                                                chosen_mean = "Mode",
                                                HDIhigh = "HDIhigh",
                                                HDIlow = "HDIlow")

camsad_res_diag_red_ages_c <- camsad_res_diag[grep("^age.s_c",rownames(camsad_res_diag)),]
camsad_res_diag_red_ages_c$known_age <- camsad_sample_200$AGE

# generate plot for calibrated ages
camsad_res_diag_red_ages_c <- camsad_res_diag_red_ages_c[order(camsad_res_diag_red_ages_c$known_age),]
camsad_res_diag_red_ages_c$id <- c(1:200)

camsad64_cal_plot <- camsad_res_diag_red_ages_c %>%
  ggplot(., aes(x = id)) +
  geom_errorbar(aes(ymin=HDIlow, ymax=HDIhigh, color= known_age > HDIlow - 0.05 &
                      known_age < HDIhigh + 0.05), lwd = 0.5 ,width = 0) +
  geom_point(aes(y=known_age), shape = 3, colour = "black") +
  theme(axis.text.x=element_blank(),
        axis.ticks.x=element_blank()) +
  scale_colour_manual(name = 'Age in range', values = setNames(c('chartreuse4','coral2'),c(T, F))) +
  xlab("\nIndividuals ordered by known age-at-death") +
  ylab("HDIlow to HDIhigh, known age-at-death\n") +
  theme_light()

camsad64_cal_binom_test <-
  exact_binom_test(camsad_res_list, age_identifier = "age.s_c",
                   HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
                   camsad_sample_200$AGE) %>% round(.,3)
