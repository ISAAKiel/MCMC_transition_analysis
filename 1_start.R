require(pacman) || install.packages("pacman")
pacman::p_load(coda, dplyr, flexsurv, ggplot2, ggpubr, MASS, Metrics, nimble,
               parallel, rjags, runjags, scoringRules, tidyr, rvest, stringr)

options(dplyr.summarise.inform = FALSE)
source("./functions/bayes_helper.R")
source("./2_process_data.R")
source("./functions/bay_ta_jags.R")
source("./functions/bay_ta_nimble_norm.R")
source("./functions/bay_ta_nimble_mnorm.R")
source("./functions/bay_ta_nimble.R")
source("./functions/gompertz_nimble.R")

# N.B.! Next, specify whether to run new MCMC analyses or to re-load previously
# run and saved MCMC results. When runNewMCMC=TRUE then the MCMC chains are run
# anew. When runNewMCMC=!TRUE (NOT TRUE) then the MCMC chains from the
# previous run are used. Because all MCMC processes are seeded, they should give
# the same results every time they are run.
# By using previously saved chains, all processes (i.e., knit) are much faster.

runNewMCMC = !TRUE

# Specify filename prefix for saved files and create a folder if needed:
saveFileDir = "preprocessed_files"
dir.create(file.path(".", saveFileDir), showWarnings = FALSE )

# Figure 1
source("./1a_figure_1.R")
figure_1
# Save the finished map object
ggsave(
  filename = "Figure_01_latent_trait.pdf",
  width = 8, height = 5,
  plot = figure_1,
  device = cairo_pdf,
  path = "images"
)

## Allmales (Konigsberg et al. 2008)
source("./3a_allmales_200.R") # can take a minute
source("./3b_allmales_100.R") # can take a minute
source("./3c_allmales_50.R") # can take a minute
source("./3d_allmales_25.R") # can take a minute
source("./3e_allmales_10.R") # can take a minute
source("./3f_allmales_200_old_age.R") # can take a minute
source("./3g_allmales_SB_binomial.R")

allmales_sample_200_res_diag # for Suppl.
allmales_sample_100_res_diag # for Suppl.
allmales_sample_50_res_diag # for Suppl.
allmales_sample_25_res_diag # for Suppl.
allmales_sample_10_res_diag # for Suppl.
allmales_sample_200_old_age_res_diag # for Suppl.

rbind(bay.ta.diagnostics(allmales_sample_200_res_diag),
      bay.ta.diagnostics(allmales_sample_100_res_diag),
      bay.ta.diagnostics(allmales_sample_50_res_diag),
      bay.ta.diagnostics(allmales_sample_25_res_diag),
      bay.ta.diagnostics(allmales_sample_10_res_diag),
      bay.ta.diagnostics(allmales_sample_200_old_age_res_diag)
      ) %>%
  t(.) %>%
  round(.,3) %>%
  as.data.frame %>%
  setNames(., c("sample 200", "sample 100", "sample 50", "sample 25",
                        "sample 10", "lower mortality"))  ->
  allmales_diagnostics # for Suppl.

# allmales_df
cbind(estimate_quality_allmales_200,
      estimate_quality_allmales_100,
      estimate_quality_allmales_50,
      estimate_quality_allmales_25,
      estimate_quality_allmales_10,
      estimate_quality_allmales_200_old_age) %>%
  .[-1,] %>%
  round(.,2) %>%
  data.frame(.) %>%
  setNames(., c("sample 200", "sample 100", "sample 50", "sample 25",
                "sample 10", "lower mortality")) %>%
  write.table(., file = file.path("images", "Table_01_allmales.txt"),
              quote = FALSE, sep = "\t")

# plot standardized 2 x 2 plot, function in bayes_helper.R
allmale_plot_200 <- bay.ta.plot(allmales_sample_200_res_diag,
                                known_age = allmale_sample_200$age,
                                mean_choice = "Mode")
ggsave(
  filename = "Figure_03_allmales.pdf",
  width = 12, height = 8,
  plot = allmale_plot_200,
  device = cairo_pdf,
  path = "images"
)

# with mean instead of mode
estimate_quality_allmales_200_mean # for Suppl.
allmale_plot_200_mean <- bay.ta.plot(allmales_sample_200_res_diag, # for Suppl.
                                known_age = allmale_sample_200$age,
                                mean_choice = "Mean")

# thresholds: allmale200_thresh
cbind(allmale200_thresh_known,
      allmale200_thresh_estim) %>%
  round(.,1) %>%
  setNames(., c("known_age", "estimated_age", "HDI_low", "HDI_high" )) %>%
  write.table(.,
            file = file.path("images", "Table_02_allmales_thresholds.txt"),
            quote = FALSE, sep = "\t")

# exact binom tests
allmales_sample_10_binom_test # for Suppl.
allmales_sample_25_binom_test # for Suppl.
allmales_sample_50_binom_test # for Suppl.
allmales_sample_100_binom_test # for Suppl.
allmales_sample_200_binom_test # for Suppl.

# exact binomial tests for original and Bayesian age ranges for S-B method
allmales_sb # for Suppl.

allmales_200_old_age_binom_test
write.table(allmales_200_old_age_binom_test,
            file = file.path("images",
                             "Table_03_allmales_200_old_age_binom_test.txt"),
            quote = FALSE, sep = "\t")

# allmale old age

# plot standardized 2 x 2 plot, function in bayes_helper.R
allmale_plot_200_old_age <- bay.ta.plot(allmales_sample_200_old_age_res_diag,
                                        known_age = allmale_sample_200_old_age$age,
                                        mean_choice = "Mode")
# Save the finished map object
ggsave(
  filename = "Figure_04_allmales_old_age.pdf",
  width = 12, height = 8,
  plot = allmale_plot_200_old_age,
  device = cairo_pdf,
  path = "images"
)

# with mean instead of mode
estimate_quality_allmales_200_old_age_mean # for Suppl.
allmale_plot_200_old_age_mean <-
  bay.ta.plot(allmales_sample_200_old_age_res_diag, # for Suppl.
              known_age = allmale_sample_200_old_age$age,
              mean_choice = "Mean")


##### CAMSAD
source("./4a_CAMSAD_64.R") # can take a minutes
source("./4b_CAMSAD_05.R") # can take a minutes
source("./4c_CAMSAD_10.R") # can take a minutes
source("./4d_CAMSAD_15.R") # can take a minutes
source("./4e_CAMSAD_25.R") # can take a minutes
source("./4f_CAMSAD_40.R") # can take a minutes

# summarized diagnostics
rbind(
      bay.ta.diagnostics(camsad05_res_diag),
      bay.ta.diagnostics(camsad10_res_diag),
      bay.ta.diagnostics(camsad15_res_diag),
      bay.ta.diagnostics(camsad25_res_diag),
      bay.ta.diagnostics(camsad40_res_diag),
      bay.ta.diagnostics(camsad_res_diag)
) %>%
  t(.) %>%
  round(.,3) %>%
  as.data.frame %>%
  setNames(., c("5 traits", "10 traits", "15 traits",
                "25 traits", "40 traits", "64 traits"))  ->
  camsad_diagnostics # for Suppl.

camsad_res_diag # for Suppl.
camsad05_res_diag # for Suppl.
camsad10_res_diag # for Suppl.
camsad15_res_diag # for Suppl.
camsad25_res_diag # for Suppl.
camsad40_res_diag # for Suppl.

# Accuracy measures: camsad_table
rbind(camsad05_quality,
      camsad10_quality,
      camsad15_quality,
      camsad25_quality,
      camsad40_quality,
      estimate_quality_ages,
      estimate_quality_ages_c
      ) %>%
  t(.) %>%
  .[-1,] %>%
  round(.,2) %>%
  data.frame(.) %>%
  setNames(., c("5 traits", "10 traits", "15 traits",
                 "25 traits", "40 traits", "64 traits (uncal)",
                 "64 traits (cal)")) %>%
  write.table(., file = file.path("images", "Table_04_CAMSAD.txt"),
              quote = FALSE, sep = "\t")

camsad64_plot <- bay.ta.plot(camsad_res_diag,
                                 known_age = camsad_sample_200$AGE,
                                 mean_choice = "Mode")
ggsave(
  filename = "Figure_05_CAMSAD64.pdf",
  width = 12, height = 8,
  plot = camsad64_plot,
  device = cairo_pdf,
  path = "images"
)

camsad64_cal_plot
ggsave(
  filename = "Figure_06_CAMSAD64_cal.pdf",
  width = 6, height = 4,
  plot = camsad64_cal_plot,
  device = cairo_pdf,
  path = "images"
)

# exact binomial tests for calibrated values
camsad64_cal_binom_test # for Suppl.


###### Spitalfields
source("./5a_spitalfields.R") # can take a minute
source("./5b_spitalfields_miss_1.R") # can take a minute
source("./5c_spitalfields_miss_2.R") # can take a minute
source("./5d_spitalfields_miss_3.R") # can take a minute
source("./5e_spitalfields_miss_4.R") # can take a minute

rbind(bay.ta.diagnostics(spitalfields_res_diag),
      bay.ta.diagnostics(spitalfields_miss_1_res_diag),
      bay.ta.diagnostics(spitalfields_miss_2_res_diag),
      bay.ta.diagnostics(spitalfields_miss_3_res_diag),
      bay.ta.diagnostics(spitalfields_miss_4_res_diag)
) %>%
  t(.) %>%
  round(.,3) %>%
  as.data.frame %>%
  setNames(., c("full set", "20% missing", #"30% missing",
                "40% missing",
                "50% missing"))  ->
  spitalfields_diagnostics # for Suppl.

spitalfields_res_diag # for Suppl.
spitalfields_miss_1_res_diag  # for Suppl.
spitalfields_miss_2_res_diag  # for Suppl.
spitalfields_miss_3_res_diag  # for Suppl.
spitalfields_miss_4_res_diag  # for Suppl.

# quality of estimates
rbind(spitalfields_estimate_quality,
      spitalfields_miss_1_estimate_quality,
      spitalfields_miss_2_estimate_quality,
      spitalfields_miss_3_estimate_quality,
      spitalfields_miss_4_estimate_quality) %>% t(.) %>%
  .[-1,] %>%
  round(.,2) %>%
  data.frame(.) %>%
  setNames(., c("full set", "20% missing", #"30% missing",
                "40% missing",
                "50% missing")) %>%
  write.table(., file = file.path("images", "Table_05_Spitalfields.txt"),
              quote = FALSE, sep = "\t")

spitalfields_plot <- bay.ta.plot(spitalfields_res_diag,
                                 known_age = spitalfields$Age,
                                 mean_choice = "Mode")
ggsave(
  filename = "Figure_07_Spitalfields.pdf",
  width = 12, height = 8,
  plot = spitalfields_plot,
  device = cairo_pdf,
  path = "images"
)

# mean instead of mode
spitalfields_estimate_quality_mean # for Suppl.
spitalfields_plot_mean <- bay.ta.plot(spitalfields_res_diag, # for Suppl.
                                 known_age = spitalfields$Age,
                                 mean_choice = "Mean")

spitalfields_mnorm_binom_test
write.table(spitalfields_mnorm_binom_test,
            file = file.path("images", "Table_06_Spitalfields_binom_test.txt"),
            quote = FALSE, sep = "\t")

# missing traits in spitalfields data
spitalfields_levels # for Suppl.
spitalfields_miss_20_levels # for Suppl.
spitalfields_miss_30_levels # for Suppl.
spitalfields_miss_40_levels # for Suppl.
spitalfields_miss_50_levels # for Suppl.

spitalfields_miss_1_binom_test # for Suppl.
spitalfields_miss_2_binom_test # for Suppl.
spitalfields_miss_3_binom_test # for Suppl.
spitalfields_miss_4_binom_test # for Suppl.

# thresholds: spitalfields_thresholds
cbind(spitalfields_thresh,
      thresh_estim_mat) %>%
  round(.,1) %>%
  cbind(c("TO","ST", "MI","MA","AP"),.) %>%
  as.data.frame(.) %>%
  setNames(.,c("trait",
               paste0(seq(1,4),"|",seq(2,5), " def."),
               paste0(seq(1,4),"|",seq(2,5)," est."))) %>%
  .[, c(1,2,6,3,7,4,8,5,9)] %>%
  write.table(.,
            file = file.path("images", "Table_07_Spitalfields.txt"),
            quote = FALSE, sep = "\t")
