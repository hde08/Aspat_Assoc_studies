library(lme4)
library(dplyr)

# ══════════════════════════════════════════════════════════════════════════════
# Equivalence of repeated measures vs weighted colony means for GWAS
# NDVI at +6C, site_sample fixed, within-site tank temperature removed
# ══════════════════════════════════════════════════════════════════════════════
set.seed(42)

sites     <- read.csv("Site_characteristics.csv") |>
  dplyr::select(Site.name, MMM = MMM.)

holdtemps <- read.csv("Seasim_holdtemps.csv")

ndvi_raw <- read.csv("hyperspecdata_2023_12_04.csv") |>
  left_join(holdtemps |> dplyr::select(Site_year_tank, meanTemp_hold_corr),
            by = "Site_year_tank", suffix = c("", ".y")) |>
  dplyr::select(-ends_with(".y")) |>
  left_join(read.csv("full_iPAM_data_2023_12_04.csv") |>
              distinct(Site, Site.name),
            by = "Site") |>
  left_join(sites, by = "Site.name", suffix = c("", ".z")) |>
  dplyr::select(-ends_with(".z")) |>
  filter(!is.na(MedNDVI)) |>
  dplyr::mutate(
    Site_sample = paste0(Site, "_", SampleYear),
    Colony      = paste0(Site_sample, "_", Genotype)
  )

# ── Data ──────────────────────────────────────────────────────────────────────

d <- ndvi_raw |>
  filter(Treatment == "+6C") |>
  group_by(Site_sample) |>
  mutate(temp_within_site = meanTemp_hold_corr -
           mean(meanTemp_hold_corr, na.rm = TRUE)) |>
  ungroup()

# ── 1. Repeatability: fixed site, within-site temperature ────────────────────

fit_rep      <- lmer(MedNDVI ~ Site_sample + temp_within_site + (1|Colony),
                     data = d)
vc           <- as.data.frame(VarCorr(fit_rep))
sigma2_col   <- vc$vcov[vc$grp == "Colony"]
sigma2_resid <- vc$vcov[vc$grp == "Residual"]
sigma2_P     <- sigma2_col + sigma2_resid
t_rep        <- sigma2_col / sigma2_P

cat(sprintf("Repeatability t = %.3f  sigma2_P = %.5f\n", t_rep, sigma2_P))

# ── 2. Simulate SNP ───────────────────────────────────────────────────────────

maf=0.3
colonies <- unique(d$Colony)
n_col    <- length(colonies)
snp_df   <- data.frame(Colony = colonies, SNP = rbinom(n_col,2,maf))
d        <- left_join(d, snp_df, by = "Colony")

# ── 3. Method 1: repeated measures ───────────────────────────────────────────
# this is the 'full model' - the answer we'd get with x3 records per colony
# 
fit1 <- lmer(MedNDVI ~ Site_sample + temp_within_site + SNP + (1|Colony),
             data = d)
b1   <- fixef(fit1)["SNP"]
se1  <- sqrt(vcov(fit1)["SNP", "SNP"])

cat(sprintf("\nMethod 1 (repeated measures):   beta = %.5f  SE = %.5f\n",
            b1, se1))

# now 2-stage analysis
# ── Stage 1 ───────────────────────────────────────────────────────────────────

fit_stage1 <- lm(MedNDVI ~ Site_sample + temp_within_site + Colony,
                 data = d)
coefs <- coef(fit_stage1)
mu    <- coefs["(Intercept)"]

# Site effects
site_coefs <- coefs[grepl("^Site_sample", names(coefs)) &
                      !grepl("temp_within_site", names(coefs))]
site_df <- data.frame(
  Site_sample = gsub("^Site_sample", "", names(site_coefs)),
  site_effect = unname(site_coefs)
) |>
  bind_rows(data.frame(
    Site_sample = setdiff(unique(d$Site_sample),
                          gsub("^Site_sample", "", names(site_coefs))),
    site_effect = 0))

# Colony effects (NA = reference colony within site, set to 0)
col_coefs <- coefs[grepl("^Colony", names(coefs))]
col_df_fx <- data.frame(
  Colony        = gsub("^Colony", "", names(col_coefs)),
  colony_effect = ifelse(is.na(unname(col_coefs)), 0, unname(col_coefs))
) |>
  bind_rows(data.frame(
    Colony        = setdiff(unique(d$Colony),
                            gsub("^Colony", "", names(col_coefs))),
    colony_effect = 0))

# ── BLUE = mu + site + colony ─────────────────────────────────────────────────
# note, BLUE can either be mu + site + colony OR mu + colony doesn't matter
# however, site is always in 2nd stage, as colony effects nested within site
# otherwise residual variance is messed up & model not equivalent to above
#
n_per_col <- d |>
  group_by(Colony) |>
  summarise(n = n(), .groups = "drop")

blue_df <- col_df_fx |>
  left_join(d |> distinct(Colony, Site_sample), by = "Colony") |>
  left_join(site_df, by = "Site_sample") |>
  mutate(BLUE = mu + site_effect + colony_effect) |>
  left_join(n_per_col, by = "Colony") |>
  mutate(n_eff  = n / (1 + (n - 1) * t_rep),
         weight = n_eff) |>
  left_join(snp_df, by = "Colony")

# ── Stage 2 ───────────────────────────────────────────────────────────────────
# fit the weighted model on the BLUE
#
fit2 <- lm(BLUE ~ Site_sample + SNP, weights = weight, data = blue_df)
b2   <- coef(fit2)["SNP"]
se2  <- sqrt(vcov(fit2)["SNP", "SNP"])

cat(sprintf("Method 2: beta = %.5f  SE = %.5f\n", b2, se2))
cat(sprintf("sigma2_e = %.5f  (sigma2_P = %.5f  ratio = %.3f)\n",
            summary(fit2)$sigma^2, sigma2_P,
            summary(fit2)$sigma^2 / sigma2_P))
cat(sprintf("Beta ratio = %.4f\n", b2 / b1))
cat(sprintf("SE ratio   = %.4f\n", se2 / se1))

# we can see the same error/phenotypic variance as full model above
# also same estimates for SNP effect and s.e. as above full model
#