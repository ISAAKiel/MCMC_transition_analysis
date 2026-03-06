### Allmales

# read-in data from Konigsberg et al. 2008 from Konigsberg's website

allmales_page <- rvest::read_html("http://faculty.las.illinois.edu/lylek/JFS08/JFS08.htm")
allmales_full_text <- rvest::html_text(allmales_page)
pattern <- "(?s)# Start marking here(.*?)# End marking here"
allmales_extracted <- stringr::str_match(allmales_full_text, pattern)[,2]
allmales_cleaned <- gsub("\r\n", "\n", allmales_extracted)
allmales_cleaned <- trimws(allmales_cleaned, which = "both")
eval(parse(text = allmales_cleaned))

set.seed(31319)
# draw random samples from allmale_select to see effect on reduced sample size
sample_size <- c(200, 100, 50, 25, 10)
for(i in sample_size) assign(paste0("allmale_sample_", i),
                             data.frame(allmale2[sample(nrow(allmale2), i),]))

# compute density of known age-at-death for plot for 200 individuals
allmale_sample_200_density <- density(allmale_sample_200$age, bw = 5)
allmale_sample_200_density_df <- data.frame(x = allmale_sample_200_density$x, y = allmale_sample_200_density$y)

# compute thresholds for traits in relation to known age-at-death
allmale200_or <- MASS::polr(as.factor(suchey) ~ log(age), data = allmale_sample_200, method = "probit")
allmale200_thresh_known <- exp(allmale200_or$zeta / allmale200_or$coefficients)


# draw sample with higher mortality to see effect on age distribution and coverage
set.seed(9813)
allmale_sample_200_old_age <- data.frame()
gomp_b <- 0.05
gomp_a <- exp(-66.77 * (gomp_b - 0.0718) - 7.119)
n <- 0
sampled <- NULL
while (n < 200) {
  age_ind <- flexsurv::rgompertz(1, gomp_b, gomp_a) + 15
  allmale2_select <- sample(nrow(allmale2), 1)
  if (!(allmale2_select %in% sampled) ) {
    if(age_ind - 1 < allmale2$age[allmale2_select] &
       age_ind + 1 > allmale2$age[allmale2_select])
    {
      allmale_sample_200_old_age <- rbind(allmale_sample_200_old_age, allmale2[allmale2_select,])
      n <- n + 1
      sampled <- c(sampled, allmale2_select)
    }
  }
}

# compute density of known age-at-death for plot for 200 individuals with old age
allmale_sample_200_old_age_density <- density(allmale_sample_200_old_age$age, bw = 5)
allmale_sample_200_old_age_density_df <- data.frame(x = allmale_sample_200_old_age_density$x, y = allmale_sample_200_old_age_density$y)

# compute thresholds for traits in relation to known age-at-death with old age
allmale_sample_200_old_age_or <- MASS::polr(as.factor(suchey) ~ log(age), data = allmale_sample_200_old_age, method = "probit")
allmale_sample_200_old_age_thresh_known <- exp(allmale_sample_200_old_age_or$zeta / allmale_sample_200_old_age_or$coefficients)


### CAMSAD
# read in the DRNNAGE data from github

download.file(
  "https://raw.githubusercontent.com/dsnavega/DRNNAGE/master/data/CAMSAD.rda",
  destfile = "./data/CAMSAD.rda",
  mode = "wb"
)
load("./data/CAMSAD.rda")

# draw random sample with specific mortality from CAMSAD
set.seed(9101)
camsad_sample_200 <- data.frame()
gomp_b <- 0.035
gomp_a <- exp(-66.77 * (gomp_b - 0.0718) - 7.119)
n <- 0
sampled <- NULL
while (n < 200) {
  age_ind <- flexsurv::rgompertz(1, gomp_b, gomp_a) + 15
  camsad_select <- sample(nrow(CAMSAD), 1)
  if (!(camsad_select %in% sampled) ) {
    if(age_ind - 1 < CAMSAD$AGE[camsad_select] &
       age_ind + 1 > CAMSAD$AGE[camsad_select])
    {
      camsad_sample_200 <- rbind(camsad_sample_200, CAMSAD[camsad_select,])
      n <- n + 1
      sampled <- c(sampled, camsad_select)
    }
  }
}
camsad_sample_200_plus1 <- as.matrix(camsad_sample_200[,-c(1:3)] + 1)

# compute density of CAMSAD data
CAMSAD_density <- density(camsad_sample_200$AGE, bw = 5)
CAMSAD_density_df <- data.frame(x = CAMSAD_density$x, y = CAMSAD_density$y)

# prepare samples for reduced number of traits
set.seed(5131)
traits_n <- ncol(camsad_sample_200_plus1)
sample_traits <- sample(ncol(camsad_sample_200_plus1), traits_n)
sample_vec <- c(5, 10, 15, 25, 40)


### Spitalfields

# Buckberry data from Spitalfields from Konigsberg's website
spitalfields <- read.csv("http://faculty.las.illinois.edu/lylek/Oxford/Buckberry.csv")

# compute density of known age-at-death for plot
spitalfields_density <- density(spitalfields$Age, bw = 5)
spitalfields_density_df <- data.frame(x = spitalfields_density$x, y = spitalfields_density$y)

# compute thresholds for traits in relation to known age-at-death
spitalfields_thresh <- matrix(NA,5,4)
for (i in 1:5) {
spitalfields_or <- MASS::polr(as.factor(spitalfields[,i+1]) ~ log(Age), data = spitalfields, method = "probit")
thresh_vec  <- as.numeric(exp(spitalfields_or$zeta / spitalfields_or$coefficients))
spitalfields_thresh[i,] <- if (length(thresh_vec) < 4) c(thresh_vec, rep(NA, 4 - length(thresh_vec))) else thresh_vec
}

# create matrices from Spitalfields data where values are missing
set.seed(294)  #set.seed(294)
spitalfields_sample <- c(1,2,3,4)
for (j in 1:4){
  spitalfields_miss <-  as.matrix(spitalfields[,c(2:6)])
  for(i in 1:180) {
    naInd<- sample(5, sample.int(j, 1))
    spitalfields_miss[i,naInd]<- NA
  }
  assign(paste0("spitalfields_miss_", j), spitalfields_miss)
}
spitalfields_levels <- spitalfields[,2:6] %>%
  tidyr::pivot_longer(cols = everything()) %>%
  count(name,value) %>%
  tidyr::pivot_wider(names_from = value,values_from = n) %>%
  as.data.frame(.) %>% cbind("NA" = rep(NA, 5))
spitalfields_miss_20_levels <- spitalfields_miss_1 %>% as.data.frame(.) %>%
  tidyr::pivot_longer(cols = everything()) %>%
  count(name,value) %>%
  tidyr::pivot_wider(names_from = value,values_from = n) %>%
  as.data.frame(.) %>% .[,c(1,2,3,4,6,7,5)]
spitalfields_miss_30_levels <- spitalfields_miss_2 %>% as.data.frame(.) %>%
  tidyr::pivot_longer(cols = everything()) %>%
  count(name,value) %>%
  tidyr::pivot_wider(names_from = value,values_from = n) %>%
  as.data.frame(.) %>% .[,c(1,2,3,4,6,7,5)]
spitalfields_miss_40_levels <- spitalfields_miss_3 %>% as.data.frame(.) %>%
  tidyr::pivot_longer(cols = everything()) %>%
  count(name,value) %>%
  tidyr::pivot_wider(names_from = value,values_from = n) %>%
  as.data.frame(.) %>% .[,c(1,2,3,4,6,7,5)]
spitalfields_miss_50_levels <- spitalfields_miss_4 %>% as.data.frame(.) %>%
  tidyr::pivot_longer(cols = everything()) %>%
  count(name,value) %>%
  tidyr::pivot_wider(names_from = value,values_from = n) %>%
  as.data.frame(.) %>% .[,c(1,2,3,4,6,7,5)]
