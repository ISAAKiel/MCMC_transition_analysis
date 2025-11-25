# exact binomial test for original Allmales data-set as well as that for
# low mortality, Bayesian ranges after Godde/Hens 2025
sb_ranges <- data.frame(suchey = c(1,2,3,4,5,6),
                        age_beg = c(15, 19, 21, 23, 27, 34),
                        age_end = c(23, 34, 46, 57, 66, 86))
sb_ranges_bayes <- data.frame(suchey = c(1,2,3,4,5,6),
                              age_beg_bayes = c(18, 18, 18, 20.33, 28.08, 37.59),
                              age_end_bayes = c(27.8, 33.67, 38.85, 51.39, 65.82, 89.2))
allmale_sample_200_old_age_merge <- merge(allmale_sample_200_old_age, sb_ranges)
allmale_sample_200_old_age_merge <- merge(allmale_sample_200_old_age_merge, sb_ranges_bayes)

allmale_sample_200_merge <- merge(allmale_sample_200, sb_ranges)
allmale_sample_200_merge <- merge(allmale_sample_200_merge, sb_ranges_bayes)

n_total <- nrow(allmale_sample_200_old_age_merge)
allmales_sb <- data.frame()

# original data-set
allmale_sample_200_merge$in_HDI <-
  allmale_sample_200_merge$age >=
  allmale_sample_200_merge$age_beg &
  allmale_sample_200_merge$age <=
  allmale_sample_200_merge$age_end

n_in <- sum(allmale_sample_200_merge$in_HDI)

binom_coverage <- binom.test(n_in, n_total, p = 0.95)
binom_result <- data.frame(dataset = "high mortality, S-B", n_in = n_in,
                           perc = unname(binom_coverage$estimate),
                           CI_low = binom_coverage$conf.int[1],
                           CI_up = binom_coverage$conf.int[2],
                           p_value = binom_coverage$p.value)

allmales_sb <- rbind(allmales_sb,binom_result)
allmale_sample_200_merge$in_HDI <-
  allmale_sample_200_merge$age >=
  allmale_sample_200_merge$age_beg_bayes &
  allmale_sample_200_merge$age <=
  allmale_sample_200_merge$age_end_bayes

n_in <- sum(allmale_sample_200_merge$in_HDI)

binom_coverage <- binom.test(n_in, n_total, p = 0.95)
binom_result <- data.frame(dataset = "high mortality, bayes", n_in = n_in,
                           perc = unname(binom_coverage$estimate),
                           CI_low = binom_coverage$conf.int[1],
                           CI_up = binom_coverage$conf.int[2],
                           p_value = binom_coverage$p.value)
allmales_sb <- rbind(allmales_sb,binom_result)

# low mortality
allmale_sample_200_old_age_merge$in_HDI <-
  allmale_sample_200_old_age_merge$age >=
  allmale_sample_200_old_age_merge$age_beg &
  allmale_sample_200_old_age_merge$age <=
  allmale_sample_200_old_age_merge$age_end

n_in <- sum(allmale_sample_200_old_age_merge$in_HDI)

binom_coverage <- binom.test(n_in, n_total, p = 0.95)
binom_result <- data.frame(dataset = "low mortality, S-B", n_in = n_in,
                           perc = unname(binom_coverage$estimate),
                           CI_low = binom_coverage$conf.int[1],
                           CI_up = binom_coverage$conf.int[2],
                           p_value = binom_coverage$p.value)

allmales_sb <- rbind(allmales_sb,binom_result)


allmale_sample_200_old_age_merge$in_HDI <-
  allmale_sample_200_old_age_merge$age >=
  allmale_sample_200_old_age_merge$age_beg_bayes &
  allmale_sample_200_old_age_merge$age <=
  allmale_sample_200_old_age_merge$age_end_bayes

n_in <- sum(allmale_sample_200_old_age_merge$in_HDI)

binom_coverage <- binom.test(n_in, n_total, p = 0.95)
binom_result <- data.frame(dataset = "low mortality, bayes", n_in = n_in,
                           perc = unname(binom_coverage$estimate),
                           CI_low = binom_coverage$conf.int[1],
                           CI_up = binom_coverage$conf.int[2],
                           p_value = binom_coverage$p.value)
allmales_sb <- rbind(allmales_sb,binom_result)

