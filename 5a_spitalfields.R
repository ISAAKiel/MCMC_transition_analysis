if ( runNewMCMC ) {
  # first run
  spitalfields_res <- bay.ta(
    algorithm = "mnorm",
    cluster_n = 4,
    seed = 1335,
    method = as.matrix(spitalfields[,c(2:6)]),
    parameters = c("b", "a", "M", "beta0", "beta",
                   "thresh_age_log", "thresh_age", "age.s", "Ustar"),
    thinSteps = 100000,
    numSteps = 500000000
  )
  save(spitalfields_res, file = file.path(".", saveFileDir,
                                          "spitalfields_res_run1.Rdata"))
    # second run
  spitalfields_res2 <- bay.ta(
    algorithm = "mnorm",
    cluster_n = 4,
    seed = 2335,
    method = as.matrix(spitalfields[,c(2:6)]),
    parameters = c("b", "a", "M", "beta0", "beta",
                   "thresh_age_log", "thresh_age", "age.s", "Ustar"),
    thinSteps = 100000,
    numSteps = 500000000
  )
  save(spitalfields_res, file = file.path(".", saveFileDir,
                                          "spitalfields_res_run2.Rdata"))
} else {
  load(file = file.path(".", saveFileDir, "spitalfields_res_run2.Rdata"))
  spitalfields_res2 <- spitalfields_res
  load(file = file.path(".", saveFileDir, "spitalfields_res_run1.Rdata"))
}
for (i in 1:4) {
  spitalfields_res[[i]] <- mcmc(rbind(spitalfields_res[[i]], spitalfields_res2[[i]]))
}
spitalfields_res_list = as.mcmc.list( spitalfields_res )
spitalfields_res_diag <- diagnostic.summary(spitalfields_res_list,
                                            HDImass = 0.95, gelman_diag = T,
                                            gelman_diag_multivariate = F)

spitalfields_estimate_quality <-
  age.estimate.summarize( x = spitalfields_res_list,
                        HDImass = 0.95,
                        known_age = spitalfields$Age,
                        chosen_mean = "Mode",
                        HDIhigh = "HDIhigh",
                        HDIlow = "HDIlow")
spitalfields_estimate_quality_mean <-
  age.estimate.summarize( x = spitalfields_res_list,
                          HDImass = 0.95,
                          known_age = spitalfields$Age,
                          chosen_mean = "Mean",
                          HDIhigh = "HDIhigh",
                          HDIlow = "HDIlow")[,-c(1, 12, 13)] %>% t(.) %>%
  round(.,2)
colnames(spitalfields_estimate_quality_mean) <- "Gof measures"

#thresholds
thresh_estim <-
  spitalfields_res_diag[which(substring(rownames(spitalfields_res_diag),
                                        1, 11) == "thresh_age["),c(5)]
thresh_estim[thresh_estim < 0] <- NA
thresh_estim_mat <- thresh_estim %>% matrix(., 5,4)

#correlation matrix with published values by Buckberry + Chamberlain
mean_corr <-
  extract_corr_from_cholesky(samples = as.matrix(spitalfields_res_list,
                                                 chains=TRUE), n_methods = 5)
cor_mat <- round(mean_corr, 3)
cor_mat[upper.tri(cor_mat)] <- c(0.381, 0.136, 0.138, 0.217, 0.316,
                                 0.104, 0.040, 0.169, 0.038, 0.059)
spitalfields_cor_mat_df <- data.frame(cor_mat)
colnames(spitalfields_cor_mat_df) <- c("TO", "ST", "MI", "MA", "AP")
rownames(spitalfields_cor_mat_df) <- c("TO", "ST", "MI", "MA", "AP")

spitalfields_res_diag_red <-
  spitalfields_res_diag[grep("^age.s\\[",rownames(spitalfields_res_diag)),]
spitalfields_res_diag_red$known_age <- spitalfields$Age

# plot for showing estimated ages in relation to HDIs
spitalfields_HDIs_plot <- ggplot(spitalfields_res_diag_red, aes(x = Mode, y = HDIhigh - HDIlow)) +
  geom_point(shape = 21) + theme_light() + xlab("Estimated age (mode)") +
  ylab("Highest density interval") +
  theme(axis.title.y = element_text(margin = margin(t = 0, r = 15, b = 0, l = 0))) +
  theme(axis.title.x = element_text(margin = margin(t = 10, r = 0, b = 0, l = 0)))

spitalfields_mnorm_binom_test <- exact_binom_test(spitalfields_res_list,
               HDImass = c(seq(0.1, 0.9, 0.1), 0.95),
               known_age = spitalfields$Age) %>% round(.,3)
