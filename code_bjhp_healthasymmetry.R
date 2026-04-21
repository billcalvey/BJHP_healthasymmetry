# -------------------------
# How do discrepancies between self-rated and physical health 
# predict self-reported overnight hospitalisations in later life?
# -------------------------

# -------------------------
# Objective Physical Health Factor Analysis
# -------------------------

# sex- and height-adjusted physical health scores

# peak expiratory flow
pef_adj <- resid(lm(pef_mean ~ sex + height, data = df))

# grip strength
grip_adj <- resid(lm(grip_mean ~ sex + height, data = df))

# gait speed 
walk_adj <- resid(lm(walk_mean ~ sex + height, data = df))

df$pef_adj <- pef_adj
df$grip_adj <- grip_adj
df$walk_adj <- walk_adj

#standardise scores
df$pef_std    <- scale(df$pef_adj)
df$grip_std    <- scale(df$grip_adj)
df$walk_std    <- -scale(df$walk_adj)
df$disease_std <- -scale(df$disease)

health_variables <- df[, c("pef_std", "grip_std", "walk_std", "disease_std")]

#factor analysis
fa_result <- fa(health_variables, nfactors = 1, scores = "regression")

df$latent_health <- fa_result$scores[, 1]

# Extract eigenvalues
eigenvalues <- fa_result$e.values
print("Eigenvalues:")
print(eigenvalues)

# Extract factor loadings
loadings <- fa_result$loadings
print("Factor Loadings:")
print(loadings)

# Calculate Cronbach's alpha
alpha_result <- alpha(health_vars)
print("Cronbach's Alpha:")
print(alpha_result$total$raw_alpha)

# Variance explained by the first factor
variance_explained <- (eigenvalues[1] / sum(eigenvalues)) * 100
print(paste("Variance explained by Factor 1:", round(variance_explained, 2), "%"))

print("Factor Analysis Summary:")
print(fa_result)

# -------------------------
# Health Asymmetry
# -------------------------

model <- lm(srh ~ ph, data = df)
df$healthasymmetry <- resid(model)

# -------------------------
# Zero-inflated negative binomial mixed-effects models
# -------------------------

library(GLMMadaptive)

# Standardise continuous variables
vars_z <- c("education", "age", "cesd", "time")
df[ paste0(vars_z, "_z") ] <- scale(df[vars_z])

# -------------------------
# Model 1: Subjective health
# -------------------------

fm1 <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + srh_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + srh_group,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

summary(fm1)
exp(confint(fm1))

z1 <- confint(fm1, parm = "zero_part")
exp(z1)

# -------------------------
# Model 2: Physical health
# -------------------------

fm2 <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + ph_group,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Model 3: SH and PH interaction
# -------------------------

fm3 <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + srh_group*ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + srh_group*ph_group,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Model 4: Health asymmetry
# -------------------------

fm4 <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Model 5: Asymmetry + covariates 
# -------------------------

fm5 <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry + srh_group + ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry + srh_group + ph_group,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Sensitivity: Nonlinear asymmetry
# -------------------------

fm_nl <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry + I(healthasymmetry^2) + srh_group + ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry I(healthasymmetry^2) + srh_group + ph_group,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Sensitivity: Age & sex interactions
# -------------------------

fm_int <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry*age + healthasymmetry*sex + srh_group + ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry*age + healthasymmetry*sex + srh_group + ph_group,
  random = ~ 1 | HHIDPN,
  data = df,
  family = zi.negative.binomial())

# -------------------------
# Sensitivity: Reverse Causality
# -------------------------

fm_rev <- mixed_model(
  fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry + srh_group + ph_group,
  zi_fixed = hospital_count ~ time_z + age_z + sex + education_z + marriage + cesd_z + medicare + healthasymmetry + srh_group + ph_group,
  random = ~ 1 | HHIDPN, 
  data = df_removed,
  family = zi.negative.binomial())
