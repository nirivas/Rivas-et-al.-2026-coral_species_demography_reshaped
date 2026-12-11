# =============================================================================
# Coral species demography reshaped after keystone herbivore loss
# Rivas N, James WR, Bautista V, Mercado-Molina AE, Santos RO
#
# Analysis code: Integral Projection Models (IPMs) for Porites astreoides and
# Diploria labyrinthiformis before (2021–2022) and after (2022–2023) the 2022
# Diadema antillarum die-off, Culebra, Puerto Rico.
#
# Does not include model comparisons or checks, only those used in publication.
#
# Figure and table numbers refer to the published article and its supplement.
# =============================================================================


# Load Packages -----------------------------------------------------------

library(tidyverse)
library(ipmr)
library(glmmTMB)
library(ggeffects)
library(ggpubr)
library(ggtext)
library(patchwork)


# Simulation switches -----------------------------------------------------

run_boot_porites <- FALSE   # P. astreoides bootstrap + counterfactual (1,000 reps)
run_boot_dlab    <- FALSE   # D. labyrinthiformis bootstrap (1,000 reps)
run_scenarios    <- FALSE   # disturbance scenarios (6 scenarios x 500 reps)


# Load DAta ---------------------------------------------------------------

df_porites = read_csv("data/df_porites.csv") |>
  mutate(transition = factor(transition, levels = c("t1", "t2")))

# number of individually tracked colonies 
n_distinct(df_porites$id)


# Porites -----------------------------------------------------------------

## Size Frequency Dist ------------------------------------------------------
## (Table 1 and Fig. S1 are assembled in the DLAB section, once both species
##  are loaded)


df_long = df_porites |>
  pivot_longer(cols = c(area1, area2),
               names_to = "area_type",
               values_to = "size") |>
  filter(size > 0)   # drop mortality-coded zeros

df_longt1 = df_long |>
  filter(transition == "t1")

df_longt2 = df_long |>
  filter(transition == "t2")


## Vital Rates -------------------------------------------------------------


### P Kernel ----------------------------------------------------------------


#### Survival ----------------------------------------------------------------
## Table S1 (survival, P. astreoides)

surv <- glmmTMB(survival ~ log_size * transition, family = "binomial",
                        data = df_porites)
summary(surv)


pred_survival <- ggpredict(surv, terms = c("log_size[all]", "transition"))
pred_survival_df <- as.data.frame(pred_survival)

pred_survival_df$group <- dplyr::recode(pred_survival_df$group,
                                        "t1" = "2021–2022",
                                        "t2" = "2022–2023")

# Fig. 2C
survival = ggplot(pred_survival_df,
                  aes(x = x,
                      y = predicted*100,
                      colour = group,
                      fill   = group)) +
  geom_ribbon(aes(ymin = conf.low*100, ymax = conf.high*100),
              alpha = 0.5,
              colour = NA) +
  geom_line(linewidth = 1) +
  scale_fill_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_colour_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_y_continuous(
    name   = "Predicted survival (%)",
    limits = c(65, 100)) +
  labs(x     = "Size at time t (log-transformed)",
       colour = "Transition",
       fill   = "Transition") +
  theme_classic()+
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        strip.text = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

survival


#### Growth  ------------------------------------------------------------
## Table S1 (growth, P. astreoides). Gaussian growth with size-dependent,

grow = glmmTMB(log_size_next ~ log_size * transition,
                  dispformula = ~ log_size + transition,
                  family = "gaussian",
                  data = df_porites)

summary(grow)

pred <- ggpredict(grow, terms = c("log_size", "transition"))
pred_df <- as.data.frame(pred)

pred_df$group <- dplyr::recode(pred_df$group,
                               "t1" = "2021–2022",
                               "t2" = "2022–2023")

# Fig. 2A
growth = ggplot(pred_df,
                aes(x = x,
                    y = predicted,
                    colour = group,
                    fill   = group)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.5,
              colour = NA) +
  geom_line(linewidth = 1) +
  scale_fill_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_colour_viridis_d(option = "H", begin = .2, end = 0.9) +
  theme_classic() +
  labs(x     = "Size at time t (log-transformed)",
       y     = "Size at time t + 1 \n (log-transformed)",
       colour = "Transition",
       fill   = "Transition") +
  theme_classic()+
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        strip.text = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

growth


### Fecundity ---------------------------------------------------------------

data1 = df_porites |>
  filter(transition == "t1")
data2 = df_porites |>
  filter(transition == "t2")

# recruits: colonies < 4 cm2 at t + 1 not observed at t
recr_data <- subset(data1, action == "born" & area2 < 4)
recr_data2 <- subset(data2, action == "born" & area2 < 4)
obs_t1 <- nrow(recr_data)
obs_t2 <- nrow(recr_data2)

# recruit size range across both transitions (Methods: 0.15–3.98 cm², mean 1.92, n = 939)
recr_all <- bind_rows(recr_data, recr_data2)
c(n    = nrow(recr_all),
  min  = min(recr_all$area2),
  max  = max(recr_all$area2),
  mean = mean(recr_all$area2))


# Reproductive probability: refit of Soong & Lang (1992) Table VI
# AS PUBLISHED

soong_lang <- tibble(
  class_lo = c(   0,    4,   15,   60,  250, 1000),
  class_hi = c(   4,   15,   60,  250, 1000, 4000),
  n        = c(   4,   12,   26,   47,   55,   11),
  pct_fert = c(   0,    9,   19,   79,   94,  100)   
)



soong_lang <- soong_lang |>
  mutate(
    fertile  = round(n * pct_fert / 100),            # derived count
    lo_eff   = ifelse(class_lo == 0, 1, class_lo),
    midpoint = sqrt(lo_eff * class_hi),
    log_area = log(midpoint),
    prop     = fertile / n
  )

soong_lang


# Table S2 (reproductive probability intercept and slope)
sl_glm <- glm(cbind(fertile, n - fertile) ~ log_area,
              family = binomial, data = soong_lang)

summary(sl_glm)

coef(sl_glm)


beta_hat  <- unname(coef(sl_glm)["log_area"])
int_hat   <- unname(coef(sl_glm)["(Intercept)"])
ci_wald   <- confint.default(sl_glm)["log_area", ]   # NOT confint(), which profiles
x50       <- exp(-int_hat / beta_hat)

c(intercept = int_hat,
  slope     = beta_hat,
  slope_lo  = ci_wald[1],
  slope_hi  = ci_wald[2],
  x50_cm2   = x50,
  deviance  = deviance(sl_glm),
  df_resid  = df.residual(sl_glm))



BETA_REPRO <- unname(coef(sl_glm)["log_area"])
.ci        <- confint.default(sl_glm)["log_area", ]
BETA_LO    <- unname(.ci[1])
BETA_HI    <- unname(.ci[2])
GAMMA_FEC    <- 1.0
#Mcguire et al., 1998
TARGET_PFERT <- 0.61

# 70 cm² size-at-maturity (Chornesky & Peters 1987; McGuire 1998). In the
# kernel the logistic curve is centred on this size; the refit's own midpoint
# (Z50_LIT, Table S2) is reported for reference.
Z50_REPRO <- log(70)
Z50_LIT <- unname(-coef(sl_glm)["(Intercept)"] / coef(sl_glm)["log_area"])
exp(Z50_LIT)   # 60.52 cm²

p_repro <- function(z, p_max, beta = BETA_REPRO, z50 = Z50_REPRO) {
  p_max * plogis(beta * (z - z50))
}

repro_weight <- function(z, p_max, beta = BETA_REPRO, z50 = Z50_REPRO,
                         gamma = GAMMA_FEC) {
  p_repro(z, p_max, beta, z50) * exp(gamma * z)
}

z1 <- data1$log_size[is.finite(data1$log_size)]
z2 <- data2$log_size[is.finite(data2$log_size)]
adults1 <- z1[z1 >= Z50_REPRO]



# ceiling calibrated so mean predicted probability across adults = 61% (McGuire 1998)
p_max <- TARGET_PFERT / mean(plogis(BETA_REPRO * (adults1 - Z50_REPRO)))
stopifnot(p_max <= 1)

w1 <- repro_weight(z1, p_max)
w2 <- repro_weight(z2, p_max)

# psi: recruits per unit size-weighted reproductive output (Table S2)
psi_t1  <- obs_t1 / sum(w1)     # calibrated on t1
psi_t2f <- obs_t2 / sum(w2)     # refit on t2  (FITTED design)

c(p_max = p_max, psi_t1 = psi_t1, psi_t2_fitted = psi_t2f,
  ratio = psi_t1 / psi_t2f)

# pre-die-off recruitment rate applied to the post-die-off population (Results: ~741)
pred_t2 <- psi_t1 * sum(w2)

tibble(observed_t1   = obs_t1,
       observed_t2   = obs_t2,
       predicted_t2  = pred_t2)


# Fig. 2E: probability of reproduction
repro_curve <- tibble(
  log_size = seq(min(c(z1, z2), na.rm = TRUE), max(c(z1, z2), na.rm = TRUE), length.out = 300)
)
repro_curve$p <- p_repro(repro_curve$log_size, p_max)

rug_height <- 0.03
adults_df <- bind_rows(
  tibble(log_size = z1[z1 >= Z50_REPRO], transition = "2021–2022"),
  tibble(log_size = z2[z2 >= Z50_REPRO], transition = "2022–2023")
)
adults_df$y_base <- ifelse(adults_df$transition == "2021–2022", -0.02, -0.06)
adults_df$y_top  <- adults_df$y_base + rug_height

repro_prob_plot <- ggplot() +
  geom_segment(data = adults_df,
               aes(x = log_size, xend = log_size, y = y_base, yend = y_top,
                   colour = transition),
               alpha = 0.6, linewidth = 0.4) +
  geom_line(data = repro_curve, aes(x = log_size, y = p), linewidth = 1) +
  geom_vline(xintercept = Z50_REPRO, linetype = 3) +
  scale_colour_viridis_d(option = "H", begin = .2, end = .9) +
  scale_y_continuous(name = "Predicted probability \n of reproduction",
                     limits = c(-0.09, 1),
                     breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  coord_cartesian(clip = "off") +
  labs(x = "Size at time t (log-transformed)",
       colour = "Observed adult colonies") +
  theme_classic() +
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

repro_prob_plot


# Fig. 2F: observed vs predicted recruits
recruit_compare <- tibble(
  transition = factor(c("2021–2022\n(observed)", "2022–2023\n(observed)",
                        "2022–2023\n(predicted from\n2021–2022 rate)"),
                      levels = c("2021–2022\n(observed)", "2022–2023\n(observed)",
                                 "2022–2023\n(predicted from\n2021–2022 rate)")),
  recruits = c(obs_t1, obs_t2, pred_t2)
)


pal <- viridis::viridis(3, option = "H", begin = .2, end = .9)
pal_swapped <- setNames(pal[c(1, 3, 2)], levels(recruit_compare$transition))

recruit_plot <- ggplot(recruit_compare, aes(x = transition, y = recruits, fill = transition)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = pal_swapped, guide = "none") +
  labs(x = NULL, y = "Number of recruits") +
  theme_classic() +
  theme(axis.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14))

recruit_plot


## Parameters --------------------------------------------------------------

fe_su <- fixef(surv)$cond
fe_gr <- fixef(grow)$cond
fe_gd <- fixef(grow)$disp

par_list_t1 <- list(
  su_int       = unname(fe_su["(Intercept)"]),
  su_z         = unname(fe_su["log_size"]),
  gr_int       = unname(fe_gr["(Intercept)"]),
  gr_z         = unname(fe_gr["log_size"]),
  gr_logsd_int = unname(fe_gd["(Intercept)"]),
  gr_logsd_z   = unname(fe_gd["log_size"]),
  psi          = psi_t1,
  recr_mu      = mean(recr_data$log_size_next),
  recr_sd      = sd(recr_data$log_size_next),

  p_max      = p_max,
  beta_repro = BETA_REPRO,
  z50_repro  = Z50_REPRO,
  gamma_fec  = GAMMA_FEC
)

par_list_t2 <- list(
  su_int       = unname(fe_su["(Intercept)"] + fe_su["transitiont2"]),
  su_z         = unname(fe_su["log_size"]    + fe_su["log_size:transitiont2"]),
  gr_int       = unname(fe_gr["(Intercept)"] + fe_gr["transitiont2"]),
  gr_z         = unname(fe_gr["log_size"]    + fe_gr["log_size:transitiont2"]),
  gr_logsd_int = unname(fe_gd["(Intercept)"] + fe_gd["transitiont2"]),
  gr_logsd_z   = unname(fe_gd["log_size"]),      # shared slope, no interaction
  psi          = psi_t2f,                        # FITTED design
  recr_mu      = mean(recr_data2$log_size_next),
  recr_sd      = sd(recr_data2$log_size_next),

  p_max      = p_max,
  beta_repro = BETA_REPRO,
  z50_repro  = Z50_REPRO,
  gamma_fec  = GAMMA_FEC
)


L <- min(c(df_porites$log_size, df_porites$log_size_next), na.rm = TRUE) * 1.2
U <- max(c(df_porites$log_size, df_porites$log_size_next), na.rm = TRUE) * 1.2


## IPM ---------------------------------------------------------------------


### Deterministic -----------------------------------------------------------

build_ipm_det <- function(pars,
                          mesh  = n_mesh,
                          lower = L,
                          upper = U,
                          iters = 500) {

  init_ipm(sim_gen = "simple", di_dd = "di", det_stoch = "det") |>

    define_kernel(
      name    = "P",
      family  = "CC",
      formula = s * g,

      s     = plogis(su_int + su_z * z_1),
      gr_mu = gr_int + gr_z * z_1,
      gr_sd = exp(gr_logsd_int + gr_logsd_z * z_1),
      g     = dnorm(z_2, gr_mu, gr_sd),

      data_list     = pars,
      states        = list(c("z")),
      uses_par_sets = FALSE,
      evict_cor     = TRUE,
      evict_fun     = truncated_distributions("norm", target = "g")
    ) |>

    define_kernel(
      name    = "F",
      family  = "CC",
      formula = f_r * f_fec * f_d,

      # graded reproductive probability, ceiling at p_max (Soong & Lang 1992)
      f_r   = p_max * plogis(beta_repro * (z_1 - z50_repro)),
      f_fec = psi * exp(gamma_fec * z_1),
      f_d   = dnorm(z_2, recr_mu, recr_sd),

      data_list     = pars,
      states        = list(c("z")),
      uses_par_sets = FALSE,
      evict_cor     = TRUE,
      evict_fun     = truncated_distributions("norm", target = "f_d")
    ) |>

    define_impl(
      make_impl_args_list(
        kernel_names = c("P", "F"),
        int_rule     = rep("midpoint", 2),
        state_start  = rep("z", 2),
        state_end    = rep("z", 2)
      )
    ) |>

    define_domains(z = c(lower, upper, mesh)) |>
    define_pop_state(n_z = rep(1 / mesh, mesh)) |>

    make_ipm(iterate            = TRUE,
             iterations         = iters,
             normalize_pop_size = TRUE,
             return_main_env    = TRUE)}

det_t1 <- build_ipm_det(par_list_t1, mesh = 200)

is_conv_to_asymptotic(det_t1, tol = 1e-9)

lambda(det_t1)


det_t2 <- build_ipm_det(par_list_t2, mesh = 200)

is_conv_to_asymptotic(det_t2, tol = 1e-9)

lambda(det_t2)



lambda(det_t1)
lambda(det_t2)




#### Sensitivity -------------------------------------------------------------
## Sensitivity is computed as the basis for elasticity (not reported on its own).
## iterations; the P. astreoides values in the paper use this 200-iteration version.

# sensitivity
sens <- function(ipm_obj, d_z) {
  w <- right_ev(ipm_obj, iterations=200)[[1]]
  v <- left_ev(ipm_obj, iterations = 200)[[1]]
  return(
    outer(v, w) / sum(v * w * d_z)
  )
}


mesh_info <- int_mesh(det_t1)
mesh_info2 <- int_mesh(det_t2)


#### Elasticity --------------------------------------------------------------
## Fig. S2A–B (plotted in the Supplementary figures section)


##### T1 ----------------------------------------------------------------------
elas <- function(ipm_obj, d_z) {
  K <- make_iter_kernel(ipm_obj)$mega_matrix
  sensitivity <- sens(ipm_obj, d_z)
  lamb <- ipmr::lambda(ipm_obj)
  out <- sensitivity * (K / d_z) / lamb
  return(out)
}

elas_mat <- elas(det_t1, mesh_info$d_z)
class(elas_mat) <- c("ipmr_matrix", class(elas_mat))

##### T2 ----------------------------------------------------------------------
elas_mat2 <- elas(det_t2, mesh_info$d_z)
class(elas_mat2) <- c("ipmr_matrix", class(elas_mat2))


#### Fecundity share of elasticity -------------------------------------------

# region of the domain where F is non-negligible (z >= reproductive threshold)
F_mat_t1 <- det_t1$sub_kernels$F
F_mat_t2 <- det_t2$sub_kernels$F

# "meaningfully nonzero" = above 1% of that period's peak F value,
thresh_t1 <- 0.01 * max(F_mat_t1)
thresh_t2 <- 0.01 * max(F_mat_t2)

f_mask_t1 <- F_mat_t1 > thresh_t1
f_mask_t2 <- F_mat_t2 > thresh_t2

f_elas_t1 <- sum(elas_mat[f_mask_t1])  / sum(elas_mat)
f_elas_t2 <- sum(elas_mat2[f_mask_t2]) / sum(elas_mat2)

c(f_elas_t1 = f_elas_t1, f_elas_t2 = f_elas_t2)



#### Lambda Bootstrap --------------------------------------------------------
## Parametric bootstrap of lambda (1,000 reps) plus the recruitment-fixed
## counterfactual (lam_pred). post-die-off growth and survival with the
## pre-die-off recruitment scaling constant (psi).

lam_from_pars <- function(p, mesh = 200, iters = 100) {
  ip <- build_ipm_det(p, mesh = mesh, iters = iters)
  if (!isTRUE(is_conv_to_asymptotic(ip, tol = 1e-8))) return(NA_real_)
  unname(lambda(ip))
}


## ---- sanity check: the two builders agree before bootstrapping -------------
## build_ipm_det (used here) vs build_ipm + kseq (used for the 1.036 run)

lam_from_pars(par_list_t1)                       # expect ~1.076
lam_from_pars(par_list_t2)                       # expect ~1.002

p_pred_det     <- par_list_t2
p_pred_det$psi <- nrow(recr_data) / sum(repro_weight(z1, p_max))
lam_from_pars(p_pred_det)                        # expect ~1.036

## also confirm par_list_t2$psi matches its own definition
par_list_t2$psi
nrow(recr_data2) / sum(repro_weight(z2, p_max))


## ---- bootstrap -------------------------------------------------------------

B <- 1000
set.seed(1234)

# one draw per replicate from each fitted model's sampling distribution
beta_su <- MASS::mvrnorm(B, fixef(surv)$cond, vcov(surv)$cond)
beta_gr <- MASS::mvrnorm(B, fixef(grow)$cond, vcov(grow)$cond)
beta_gd <- MASS::mvrnorm(B, fixef(grow)$disp, vcov(grow)$disp)

n1 <- nrow(recr_data);  n2 <- nrow(recr_data2)
w1 <- repro_weight(z1, p_max);  w2 <- repro_weight(z2, p_max)
sw1 <- sum(w1);  sw2 <- sum(w2)

if (run_boot_porites) {

  boot <- tibble(rep = 1:B,
                 lam_t1   = NA_real_,
                 lam_t2   = NA_real_,
                 lam_pred = NA_real_)

  for (b in 1:B) {

    p1 <- par_list_t1
    p2 <- par_list_t2

    p1$su_int <- beta_su[b, "(Intercept)"]
    p1$su_z   <- beta_su[b, "log_size"]
    p2$su_int <- p1$su_int + beta_su[b, "transitiont2"]
    p2$su_z   <- p1$su_z   + beta_su[b, "log_size:transitiont2"]

    p1$gr_int <- beta_gr[b, "(Intercept)"]
    p1$gr_z   <- beta_gr[b, "log_size"]
    p2$gr_int <- p1$gr_int + beta_gr[b, "transitiont2"]
    p2$gr_z   <- p1$gr_z   + beta_gr[b, "log_size:transitiont2"]

    p1$gr_logsd_int <- beta_gd[b, "(Intercept)"]
    p1$gr_logsd_z   <- beta_gd[b, "log_size"]
    p2$gr_logsd_int <- p1$gr_logsd_int + beta_gd[b, "transitiont2"]
    p2$gr_logsd_z   <- p1$gr_logsd_z

    p1$psi <- rpois(1, n1) / sw1
    p2$psi <- rpois(1, n2) / sw2

    s1 <- sample(recr_data$log_size_next,  n1, replace = TRUE)
    s2 <- sample(recr_data2$log_size_next, n2, replace = TRUE)
    p1$recr_mu <- mean(s1); p1$recr_sd <- sd(s1)
    p2$recr_mu <- mean(s2); p2$recr_sd <- sd(s2)

    # counterfactual: t2 growth and survival, t1 recruitment efficiency.
    # built from p2 so recruit size distribution stays at t2, matching the
    # deterministic run which overwrote psi only. Consumes no RNG, so
    # lam_t1 and lam_t2 reproduce exactly under the same seed.
    p_pred     <- p2
    p_pred$psi <- p1$psi

    boot$lam_t1[b]   <- lam_from_pars(p1)
    boot$lam_t2[b]   <- lam_from_pars(p2)
    boot$lam_pred[b] <- lam_from_pars(p_pred)

    if (b %% 200 == 0) cat(b, "\n")
  }

  boot <- boot |>
    mutate(diff      = lam_t1 - lam_t2,
           diff_gs   = lam_t1 - lam_pred,     # growth + survival component
           diff_recr = lam_pred - lam_t2)     # recruitment component

  saveRDS(boot, "boot_lambda_1000.rds")
}

boot <- readRDS("boot_lambda_1000.rds")


## ---- summaries -------------------------------------------------------------
## Results: lambda t1 / t2 and Δλ; counterfactual λ = 1.036 and its components

boot |>
  summarise(across(c(lam_t1, lam_pred, lam_t2, diff, diff_gs, diff_recr),
                   list(med = ~ quantile(.x, .5,   na.rm = TRUE),
                        lo  = ~ quantile(.x, .025, na.rm = TRUE),
                        hi  = ~ quantile(.x, .975, na.rm = TRUE)))) |>
  pivot_longer(everything(),
               names_to = c("quantity", ".value"),
               names_pattern = "(.*)_(med|lo|hi)")

c(pr_t1_declining   = mean(boot$lam_t1   < 1, na.rm = TRUE),
  pr_t2_declining   = mean(boot$lam_t2   < 1, na.rm = TRUE),
  pr_pred_declining = mean(boot$lam_pred < 1, na.rm = TRUE),
  pr_no_decline     = mean(boot$diff     < 0, na.rm = TRUE),
  pr_gs_positive    = mean(boot$diff_gs   > 0, na.rm = TRUE),
  pr_recr_positive  = mean(boot$diff_recr > 0, na.rm = TRUE))

# proportional split of the total decline, with interval
quantile(boot$diff_gs / boot$diff, c(.025, .5, .975), na.rm = TRUE)

sum(is.na(boot$lam_t1)); sum(is.na(boot$lam_t2)); sum(is.na(boot$lam_pred))


## ---- projections (Fig. 2G) -------------------------------------------------

start_year <- 2025
n_years <- 51
years <- start_year:(start_year + n_years - 1)
N0 <- 150

lam_t1_vals <- boot$lam_t1[!is.na(boot$lam_t1)]
lam_t2_vals <- boot$lam_t2[!is.na(boot$lam_t2)]

traj_t1 <- tibble(
  sim_id     = rep(seq_along(lam_t1_vals), each = n_years),
  year       = rep(years, times = length(lam_t1_vals)),
  N          = N0 * rep(lam_t1_vals, each = n_years) ^ rep(0:(n_years - 1), times = length(lam_t1_vals)),
  transition = "2021–2022"
)

traj_t2 <- tibble(
  sim_id     = rep(seq_along(lam_t2_vals), each = n_years),
  year       = rep(years, times = length(lam_t2_vals)),
  N          = N0 * rep(lam_t2_vals, each = n_years) ^ rep(0:(n_years - 1), times = length(lam_t2_vals)),
  transition = "2022–2023"
)

sim_fixed <- bind_rows(traj_t1, traj_t2) |>
  mutate(transition = factor(transition, levels = c("2021–2022", "2022–2023")))

f2a_fixed <- ggplot(sim_fixed, aes(x = year, y = N,
                                   group = interaction(transition, sim_id),
                                   color = transition)) +
  geom_line(alpha = .04, linewidth = 0.3) +
  labs(x = "Year", y = "Population size", color = "Transition") +
  stat_summary(aes(group = transition), fun = mean, geom = "line", linewidth = 1.2) +
  scale_color_viridis_d(option = "H", begin = .2, end = 0.9) +
  theme_classic() +
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

f2a_fixed

#### Generation time ---------------------------------------------------------
## Results: R0 9.594 -> 1.097; generation time 30.75 -> 50.61 years

R_nought<-function(ipm_obj) {
  Pm<-ipm_obj$sub_kernels$P
  Fm<-ipm_obj$sub_kernels$F
  I <-diag(dim(Pm)[1])
  N <-solve(I-Pm)
  R <-Fm %*%N
  return( Re(eigen(R)$values)[1]
  )
}

# Generation Time function: How many years to replace themselves demographically

gen_time<-function(ipm_obj) {
  lamb <-unname(lambda(ipm_obj))
  r_nought <-R_nought(ipm_obj)
  return(log(r_nought)/log(lamb))
}


R_nought(det_t1)
R_nought(det_t2)
gen_time(det_t1)
gen_time(det_t2)



### Stochastic  ----------------------------------------------------------


#### Parameters --------------------------------------------------------------



all_params <- list(

  # ---- t1: pre-die-off (reference level)
  su_int_t1       = unname(fe_su["(Intercept)"]),
  su_z_t1         = unname(fe_su["log_size"]),
  gr_int_t1       = unname(fe_gr["(Intercept)"]),
  gr_z_t1         = unname(fe_gr["log_size"]),
  gr_logsd_int_t1 = unname(fe_gd["(Intercept)"]),
  gr_logsd_z_t1   = unname(fe_gd["log_size"]),
  psi_t1          = psi_t1,
  recr_mu_t1      = mean(recr_data$log_size_next),
  recr_sd_t1      = sd(recr_data$log_size_next),

  # ---- t2: post-die-off (reference + contrast)
  su_int_t2       = unname(fe_su["(Intercept)"] + fe_su["transitiont2"]),
  su_z_t2         = unname(fe_su["log_size"]    + fe_su["log_size:transitiont2"]),
  gr_int_t2       = unname(fe_gr["(Intercept)"] + fe_gr["transitiont2"]),
  gr_z_t2         = unname(fe_gr["log_size"]    + fe_gr["log_size:transitiont2"]),
  gr_logsd_int_t2 = unname(fe_gd["(Intercept)"] + fe_gd["transitiont2"]),
  gr_logsd_z_t2   = unname(fe_gd["log_size"]),
  psi_t2          = psi_t2f,                        # FITTED design
  recr_mu_t2      = mean(recr_data2$log_size_next),
  recr_sd_t2      = sd(recr_data2$log_size_next),

  # ---- shared literature shape parameters
  p_max      = p_max,
  beta_repro = BETA_REPRO,
  z50_repro  = Z50_REPRO,
  gamma_fec  = GAMMA_FEC
)

stopifnot(all(lengths(all_params) == 1))


# default mesh size for the builders below
n_mesh <- 500


build_ipm <- function(pars, kseq, iters,
                       mesh  = n_mesh,
                       lower = L,
                       upper = U) {

  init_ipm(sim_gen = "simple", di_dd = "di",
           det_stoch = "stoch", kern_param = "kern") |>

    define_kernel(
      name    = "P_period",
      family  = "CC",
      formula = s_period * g_period,

      s_period     = plogis(su_int_period + su_z_period * z_1),
      gr_mu_period = gr_int_period + gr_z_period * z_1,
      gr_sd_period = exp(gr_logsd_int_period + gr_logsd_z_period * z_1),
      g_period     = dnorm(z_2, gr_mu_period, gr_sd_period),

      data_list       = pars,
      states          = list(c("z")),
      uses_par_sets   = TRUE,
      par_set_indices = list(period = c("t1", "t2")),
      evict_cor       = TRUE,
      evict_fun       = truncated_distributions("norm", target = "g_period")
    ) |>

    define_kernel(
      name    = "F_period",
      family  = "CC",
      formula = f_r * f_fec_period * f_d_period,

      f_r          = p_max * plogis(beta_repro * (z_1 - z50_repro)),
      f_fec_period = psi_period * exp(gamma_fec * z_1),
      f_d_period   = dnorm(z_2, recr_mu_period, recr_sd_period),

      data_list       = pars,
      states          = list(c("z")),
      uses_par_sets   = TRUE,
      par_set_indices = list(period = c("t1", "t2")),
      evict_cor       = TRUE,
      evict_fun       = truncated_distributions("norm", target = "f_d_period")
    ) |>

    define_impl(
      make_impl_args_list(
        kernel_names = c("P_period", "F_period"),
        int_rule     = rep("midpoint", 2),
        state_start  = rep("z", 2),
        state_end    = rep("z", 2)
      )
    ) |>

    define_domains(z = c(lower, upper, mesh)) |>
    define_pop_state(n_z = rep(1 / mesh, mesh)) |>

    make_ipm(iterate            = TRUE,
             iterations         = iters,
             kernel_seq         = kseq,
             normalize_pop_size = TRUE)
}


#### Counterfactual (point estimate) ------------------------------------------
## Recruitment scaling constant held at its pre-die-off value, growth and
## survival at their post-die-off estimates (Results: λ = 1.036)

all_params_pred        <- all_params
all_params_pred$psi_t2 <- psi_t1
ipm_t2_pred = build_ipm(all_params_pred, kseq = rep("t2", 1000), iters = 1000, mesh = 200)
lambda(ipm_t2_pred, burn_in = 0.1, log = FALSE)


# same call as the counterfactual, but unmodified params
ipm_t2_check <- build_ipm(all_params, kseq = rep("t2", 1000), iters = 1000, mesh = 200)
lambda(ipm_t2_check, burn_in = 0.1, log = FALSE)      # expect ~1.002

ipm_t1_check <- build_ipm(all_params, kseq = rep("t1", 1000), iters = 1000, mesh = 200)
lambda(ipm_t1_check, burn_in = 0.1, log = FALSE)      # expect ~1.076

is_conv_to_asymptotic(ipm_t1_check, tol = 1e-9)



#### Disturbance scenarios ----------------------------------------------------
## Fig. 3: disturbance probability (2.5%, 15%) x duration (2, 5, 15 years),
## 50 years, 500 replicates, initialized at the pre-die-off stable size distribution

stable_state <- right_ev(det_t1, iterations = 200)[[1]]
stable_state <- stable_state / sum(stable_state)   # normalize to match rep(1/mesh, mesh) convention

build_ipm <- function(pars, kseq, iters,
                      mesh  = n_mesh,
                      lower = L,
                      upper = U,
                      init_vec = stable_state) {

  init_ipm(sim_gen = "simple", di_dd = "di",
           det_stoch = "stoch", kern_param = "kern") |>
    define_kernel(
      name = "P_period", family = "CC", formula = s_period * g_period,
      s_period     = plogis(su_int_period + su_z_period * z_1),
      gr_mu_period = gr_int_period + gr_z_period * z_1,
      gr_sd_period = exp(gr_logsd_int_period + gr_logsd_z_period * z_1),
      g_period     = dnorm(z_2, gr_mu_period, gr_sd_period),
      data_list = pars, states = list(c("z")), uses_par_sets = TRUE,
      par_set_indices = list(period = c("t1", "t2")),
      evict_cor = TRUE, evict_fun = truncated_distributions("norm", target = "g_period")
    ) |>
    define_kernel(
      name = "F_period", family = "CC", formula = f_r * f_fec_period * f_d_period,
      f_r          = p_max * plogis(beta_repro * (z_1 - z50_repro)),
      f_fec_period = psi_period * exp(gamma_fec * z_1),
      f_d_period   = dnorm(z_2, recr_mu_period, recr_sd_period),
      data_list = pars, states = list(c("z")), uses_par_sets = TRUE,
      par_set_indices = list(period = c("t1", "t2")),
      evict_cor = TRUE, evict_fun = truncated_distributions("norm", target = "f_d_period")
    ) |>
    define_impl(make_impl_args_list(
      kernel_names = c("P_period", "F_period"),
      int_rule = rep("midpoint", 2), state_start = rep("z", 2), state_end = rep("z", 2)
    )) |>
    define_domains(z = c(lower, upper, mesh)) |>
    define_pop_state(n_z = init_vec) |>
    make_ipm(iterate = TRUE, iterations = iters, kernel_seq = kseq, normalize_pop_size = TRUE)
}
simulate_disturbance_seq <- function(years, p_disturb, duration) {
  seq_out <- rep("t1", years)
  yr <- 1
  while (yr <= years) {
    if (runif(1) < p_disturb) {
      end_yr <- min(yr + duration - 1, years)
      seq_out[yr:end_yr] <- "t2"
      yr <- end_yr + 1
    } else {
      yr <- yr + 1
    }
  }
  seq_out
}

n_years <- 50
n_reps  <- 500   # replicates per scenario

scenario_grid <- expand.grid(p_disturb = c(0.025, 0.15), duration = c(2, 5, 15))

traj_list <- vector("list", nrow(scenario_grid) * n_reps)
idx <- 1
set.seed(1234)

total_iters <- nrow(scenario_grid) * n_reps

if (run_scenarios) {

  for (g in seq_len(nrow(scenario_grid))) {
    p <- scenario_grid$p_disturb[g]
    d <- scenario_grid$duration[g]

    for (r in seq_len(n_reps)) {
      kseq <- simulate_disturbance_seq(n_years, p, d)
      ip <- build_ipm(all_params, kseq = kseq, iters = n_years, mesh = 200)
      lam_seq <- lambda(ip, type_lambda = "all", log = FALSE)
      rel_pop <- c(1, cumprod(lam_seq))   # prepend year-0 baseline of 1

      traj_list[[idx]] <- tibble(year = 2026:(2026 + n_years),
                                 rel_pop = rel_pop, rep = r,
                                 p_disturb = p, duration = d)

      if (idx %% 100 == 0) {
        cat(sprintf("%d / %d  (p_disturb = %.3f, duration = %d, rep = %d)\n",
                    idx, total_iters, p, d, r))
      }

      idx <- idx + 1
    }
  }

  saveRDS(traj_list, "traj_list.rds")
}

traj_list <- readRDS("traj_list.rds")

traj_df <- bind_rows(traj_list) |>
  mutate(freq_label = factor(p_disturb, levels = c(0.025, 0.15),
                             labels = c("Low Frequency (2.5%)", "High Frequency (15%)")),
         dur_label  = factor(duration, levels = c(2, 5, 15),
                             labels = c("2 years", "5 years", "15 years")))

traj_median <- traj_df |>
  group_by(year, freq_label, dur_label) |>
  summarise(rel_pop_med = median(rel_pop), .groups = "drop")


# Fig. 3
p_2yr_low <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.025, duration == 2),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "Low Frequency (2.5%)", dur_label == "2 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = "Relative population size", title = "2 years", tag = "A)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

p_2yr_high <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.15, duration == 2),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "High Frequency (15%)", dur_label == "2 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = NULL, title = "2 years", tag = "B)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

p_5yr_low <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.025, duration == 5),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "Low Frequency (2.5%)", dur_label == "5 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = "Relative population size", title = "5 years", tag = "C)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

p_5yr_high <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.15, duration == 5),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "High Frequency (15%)", dur_label == "5 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = NULL, title = "5 years", tag = "D)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

p_15yr_low <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.025, duration == 15),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "Low Frequency (2.5%)", dur_label == "15 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = "Relative population size", title = "15 years", tag = "E)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

p_15yr_high <- ggplot() +
  geom_line(data = filter(traj_df, p_disturb == 0.15, duration == 15),
            aes(x = year, y = rel_pop, group = rep),
            colour = "#A6CEE3", alpha = 0.08, linewidth = 0.3) +
  geom_line(data = filter(traj_median, freq_label == "High Frequency (15%)", dur_label == "15 years"),
            aes(x = year, y = rel_pop_med), colour = "black", linewidth = 1) +
  geom_hline(yintercept = 1, linetype = 2, colour = "red") +
  labs(x = "Year", y = NULL, title = "15 years", tag = "F)") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 13),
        plot.tag = element_text(size = 13, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"))

header_low <- ggplot() +
  annotate("text", x = 0, y = 0, label = "Low Frequency (2.5%)", fontface = "bold", size = 5) +
  theme_void() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8))

header_high <- ggplot() +
  annotate("text", x = 0, y = 0, label = "High Frequency (15%)", fontface = "bold", size = 5) +
  theme_void() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8))

scenario_plot_final <-
  (header_low | header_high) /
  (p_2yr_low  | p_2yr_high) /
  (p_5yr_low  | p_5yr_high) /
  (p_15yr_low | p_15yr_high) +
  plot_layout(heights = c(0.12, 1, 1, 1))

scenario_plot_final

# ggsave("figures/scenario_plot_final.png", scenario_plot_final, width = 8, height = 10, dpi = 300)


# Option A: mean of each replicate's own realized geometric growth rate
# (average across the ensemble of individual 50-year trajectories)
scenario_lambda_mean <- traj_df |>
  filter(year == max(year)) |>
  mutate(geom_lambda = rel_pop^(1/50)) |>
  group_by(freq_label, dur_label) |>
  summarise(mean_lambda = mean(geom_lambda), .groups = "drop")

scenario_lambda_mean


# DLAB --------------------------------------------------------------------

df_diploria = read_csv("data/df_diploria.csv") |>
  mutate(transition = factor(transition, levels = c("t1", "t2")))

n_distinct(df_diploria$id)


## Size frequency Dist -----------------------------------------------------

t2021_Idlab <-df_diploria %>% filter(period == "2021")
t2023_Idlab <- df_diploria %>% filter(period == "2023")

both_dlab <- bind_rows(t2021_Idlab, t2023_Idlab) |>
  dplyr::select(-period)

df_long_dlab = both_dlab |>
  pivot_longer(cols = c(area1, area2),
               names_to = "area_type",
               values_to = "size") |>
  filter(size > 0)   # drop mortality-coded zeros — a dead colony has no "size"

df_long_dlabt1 = df_long_dlab |>
  filter(transition == "t1")

df_long_dlabt2 = df_long_dlab |>
  filter(transition == "t2")


## Table 1 (both species) ----------------------------------------------------

# --- Combine species into one long-format table ---
df_long_all <- bind_rows(
  df_porites  |> mutate(species = "P. astreoides"),
  df_diploria |> mutate(species = "D. labyrinthiformis")
) |>
  pivot_longer(cols = c(area1, area2),
               names_to = "area_type",
               values_to = "size") |>
  filter(size > 0)   # drop mortality- and newborn  zeros

# --- Mean / median size, previous (area1) vs next (area2), per species x transition ---
size_summary <- df_long_all |>
  group_by(species, transition, area_type) |>
  summarise(mean_size   = mean(size, na.rm = TRUE),
            median_size = median(size, na.rm = TRUE),
            .groups = "drop") |>
  pivot_wider(names_from  = area_type,
              values_from = c(mean_size, median_size),
              names_glue  = "{.value}_{area_type}")

# --- KS test: size at t (area1) vs size at t+1 (area2), per species x transition ---
ks_summary <- df_long_all |>
  group_by(species, transition) |>
  summarise(ks_p = ks.test(size[area_type == "area1"],
                           size[area_type == "area2"])$p.value,
            .groups = "drop")

# --- Recruit counts: colonies < 4 cm2 at t+1 not present at t, per species x transition ---
recruit_summary <- bind_rows(
  df_porites  |> mutate(species = "P. astreoides"),
  df_diploria |> mutate(species = "D. labyrinthiformis")
) |>
  group_by(species, transition) |>
  summarise(recruits = sum(action == "born" & area2 < 4, na.rm = TRUE),
            .groups = "drop")

# --- Assemble Table 1 ---
table1 <- recruit_summary |>
  left_join(size_summary, by = c("species", "transition")) |>
  left_join(ks_summary,   by = c("species", "transition")) |>
  mutate(transition = recode(transition,
                             t1 = "Pre: 2021–2022",
                             t2 = "Post: 2022–2023")) |>
  select(species, transition, recruits,
         mean_prev   = mean_size_area1,
         mean_next   = mean_size_area2,
         median_prev = median_size_area1,
         median_next = median_size_area2,
         ks_p)

table1


## Fig. S1: cumulative size distributions -----------------------------------

# ---- A: P. astreoides 2021–2022 ----
pa_ecdf1 <- ggplot(df_longt1, aes(x = log(size), colour = area_type)) +
  stat_ecdf(linewidth = 0.8) +
  geom_vline(xintercept = log(4), linetype = "dashed", colour = "grey50") +
  annotate("richtext", x = log(0.12), y = 0.70, label = "**KS, *p* = 0.003**",
           hjust = 0, size = 5.5, fill = NA, label.color = NA) +
  scale_colour_manual(values = c(area1 = "#2166AC", area2 = "#B2182B"),
                      labels = c("t", "t + 1")) +
  scale_x_continuous(breaks = log(c(1, 10, 100, 1000)),
                     labels = c("1", "10", "100", "1,000")) +
  coord_cartesian(xlim = log(c(0.1, 1500))) +
  guides(colour = guide_legend(override.aes = list(linewidth = 2.5))) +
  labs(title = "2021 – 2022", x = "Colony size (cm², log scale)",
       y = "Cumulative proportion", colour = "Time") +
  theme_classic() +
  theme(plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
        axis.title   = element_text(size = 16, face = "bold"),
        axis.text    = element_text(size = 14),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text  = element_text(size = 16),
        legend.key.width = unit(1.5, "cm"))

# ---- B: P. astreoides 2022–2023 ----
pa_ecdf2 <- ggplot(df_longt2, aes(x = log(size), colour = area_type)) +
  stat_ecdf(linewidth = 0.8) +
  geom_vline(xintercept = log(4), linetype = "dashed", colour = "grey50") +
  annotate("richtext", x = log(0.12), y = 0.70, label = "**KS, *p* < 0.001**",
           hjust = 0, size = 5.5, fill = NA, label.color = NA) +
  scale_colour_manual(values = c(area1 = "#2166AC", area2 = "#B2182B"),
                      labels = c("t", "t + 1")) +
  scale_x_continuous(breaks = log(c(1, 10, 100, 1000)),
                     labels = c("1", "10", "100", "1,000")) +
  coord_cartesian(xlim = log(c(0.1, 1500))) +
  guides(colour = guide_legend(override.aes = list(linewidth = 2.5))) +
  labs(title = "2022 – 2023", x = "Colony size (cm², log scale)",
       y = "Cumulative proportion", colour = "Time") +
  theme_classic() +
  theme(plot.title   = element_text(size = 18, face = "bold", hjust = 0.5),
        axis.title   = element_text(size = 16, face = "bold"),
        axis.text    = element_text(size = 14),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text  = element_text(size = 16),
        legend.key.width = unit(1.5, "cm"))

# ---- C: D. labyrinthiformis 2021–2022 ----
pa_ecdf1_d <- ggplot(df_long_dlabt1, aes(x = log(size), colour = area_type)) +
  stat_ecdf(linewidth = 0.8) +
  annotate("richtext", x = log(0.12), y = 0.70, label = "**KS, *p* = 0.433**",
           hjust = 0, size = 5.5, fill = NA, label.color = NA) +
  scale_colour_manual(values = c(area1 = "#2166AC", area2 = "#B2182B"),
                      labels = c("t", "t + 1")) +
  scale_x_continuous(breaks = log(c(1, 10, 100, 1000)),
                     labels = c("1", "10", "100", "1,000")) +
  coord_cartesian(xlim = log(c(0.1, 1500))) +
  guides(colour = guide_legend(override.aes = list(linewidth = 2.5))) +
  labs(x = "Colony size (cm², log scale)", y = "Cumulative proportion", colour = "Time") +
  theme_classic() +
  theme(axis.title   = element_text(size = 16, face = "bold"),
        axis.text    = element_text(size = 14),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text  = element_text(size = 16),
        legend.key.width = unit(1.5, "cm"))

# ---- D: D. labyrinthiformis 2022–2023 ----
pa_ecdf2_d <- ggplot(df_long_dlabt2, aes(x = log(size), colour = area_type)) +
  stat_ecdf(linewidth = 0.8) +
  annotate("richtext", x = log(0.12), y = 0.70, label = "**KS, *p* = 0.997**",
           hjust = 0, size = 5.5, fill = NA, label.color = NA) +
  scale_colour_manual(values = c(area1 = "#2166AC", area2 = "#B2182B"),
                      labels = c("t", "t + 1")) +
  scale_x_continuous(breaks = log(c(1, 10, 100, 1000)),
                     labels = c("1", "10", "100", "1,000")) +
  coord_cartesian(xlim = log(c(0.1, 1500))) +
  guides(colour = guide_legend(override.aes = list(linewidth = 2.5))) +
  labs(x = "Colony size (cm², log scale)", y = "Cumulative proportion", colour = "Time") +
  theme_classic() +
  theme(axis.title   = element_text(size = 16, face = "bold"),
        axis.text    = element_text(size = 14),
        legend.title = element_text(size = 18, face = "bold"),
        legend.text  = element_text(size = 16),
        legend.key.width = unit(1.5, "cm"))

ggarrange(pa_ecdf1, pa_ecdf2, pa_ecdf1_d, pa_ecdf2_d, ncol = 2, nrow = 2,
          labels = c("A", "B", "C", "D"), font.label = list(size = 18),
          common.legend = TRUE, legend = "bottom")

# ggsave('figures/SFD.png', units = 'in', width = 15, height = 12, dpi = 600)


## Vital Rates -------------------------------------------------------------


### P Kernel ----------------------------------------------------------------


#### Survival ----------------------------------------------------------------
## Table S1 (survival, D. labyrinthiformis)

surv_dlab <- glmmTMB(survival ~ log_size * transition, family = "binomial",
                     data = df_diploria)
summary(surv_dlab)


pred_survival_dlab <- ggpredict(surv_dlab, terms = c("log_size[all]", "transition"))
pred_survival_df_dlab <- as.data.frame(pred_survival_dlab)

pred_survival_df_dlab$group <- dplyr::recode(pred_survival_df_dlab$group,
                                             "t1" = "2021–2022",
                                             "t2" = "2022–2023")

# Fig. 2D
survival_dlab = ggplot(pred_survival_df_dlab,
                       aes(x = x,
                           y = predicted*100,
                           colour = group,
                           fill   = group)) +
  geom_ribbon(aes(ymin = conf.low*100, ymax = conf.high*100),
              alpha = 0.5,
              colour = NA) +
  geom_line(linewidth = 1) +
  scale_fill_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_colour_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_y_continuous(
    name   = "Predicted survival (%)",
    limits = c(0, 100)) +
  labs(x     = "Size at time t (log-transformed)",
       colour = "Transition",
       fill   = "Transition") +
  theme_classic()+
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        strip.text = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

survival_dlab


#### Growth  ------------------------------------------------------------
## Table S1 (growth, D. labyrinthiformis)

grow_dlab = glmmTMB(log_size_next ~ log_size * transition,
                    dispformula = ~ log_size + transition,
                    family = "gaussian",
                    data = df_diploria)

summary(grow_dlab)

pred_dlab <- ggpredict(grow_dlab, terms = c("log_size", "transition"))
pred_df_dlab <- as.data.frame(pred_dlab)

pred_df_dlab$group <- dplyr::recode(pred_df_dlab$group,
                                    "t1" = "2021–2022",
                                    "t2" = "2022–2023")

# Fig. 2B
growth_dlab = ggplot(pred_df_dlab,
                     aes(x = x,
                         y = predicted,
                         colour = group,
                         fill   = group)) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high),
              alpha = 0.5,
              colour = NA) +
  geom_line(linewidth = 1) +
  scale_fill_viridis_d(option = "H", begin = .2, end = 0.9) +
  scale_colour_viridis_d(option = "H", begin = .2, end = 0.9) +
  theme_classic() +
  labs(x     = "Size at time t (log-transformed)",
       y     = "Size at time t + 1 \n (log-transformed)",
       colour = "Transition",
       fill   = "Transition") +
  theme_classic()+
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        strip.text = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

growth_dlab


## Parameters --------------------------------------------------------------

fe_su_dlab <- fixef(surv_dlab)$cond
fe_gr_dlab <- fixef(grow_dlab)$cond
fe_gd_dlab <- fixef(grow_dlab)$disp

par_list_t1_dlab <- list(
  su_int       = unname(fe_su_dlab["(Intercept)"]),
  su_z         = unname(fe_su_dlab["log_size"]),
  gr_int       = unname(fe_gr_dlab["(Intercept)"]),
  gr_z         = unname(fe_gr_dlab["log_size"]),
  gr_logsd_int = unname(fe_gd_dlab["(Intercept)"]),
  gr_logsd_z   = unname(fe_gd_dlab["log_size"]))

par_list_t2_dlab <- list(
  su_int       = unname(fe_su_dlab["(Intercept)"] + fe_su_dlab["transitiont2"]),
  su_z         = unname(fe_su_dlab["log_size"]    + fe_su_dlab["log_size:transitiont2"]),
  gr_int       = unname(fe_gr_dlab["(Intercept)"] + fe_gr_dlab["transitiont2"]),
  gr_z         = unname(fe_gr_dlab["log_size"]    + fe_gr_dlab["log_size:transitiont2"]),
  gr_logsd_int = unname(fe_gd_dlab["(Intercept)"] + fe_gd_dlab["transitiont2"]),
  gr_logsd_z   = unname(fe_gd_dlab["log_size"]))


L_dlab <- min(c(df_diploria$log_size, df_diploria$log_size_next), na.rm = TRUE) * 0.8
U_dlab <- max(c(df_diploria$log_size, df_diploria$log_size_next), na.rm = TRUE) * 0.8


## IPM ---------------------------------------------------------------------
## No recruitment was observed for D. labyrinthiformis, so the IPM has a P
## kernel only.


### Deterministic -----------------------------------------------------------

build_ipm_det_dlab <- function(pars,
                               mesh  = n_mesh,
                               lower = L_dlab,
                               upper = U_dlab,
                               iters = 500) {

  init_ipm(sim_gen = "simple", di_dd = "di", det_stoch = "det") |>

    define_kernel(
      name    = "P",
      family  = "CC",
      formula = s * g,

      s     = plogis(su_int + su_z * z_1),
      gr_mu = gr_int + gr_z * z_1,
      gr_sd = exp(gr_logsd_int + gr_logsd_z * z_1),
      g     = dnorm(z_2, gr_mu, gr_sd),

      data_list     = pars,
      states        = list(c("z")),
      uses_par_sets = FALSE,
      evict_cor     = TRUE,
      evict_fun     = truncated_distributions("norm", target = "g")
    ) |>

    define_impl(
      make_impl_args_list(
        kernel_names = c("P"),
        int_rule     = rep("midpoint"),
        state_start  = rep("z"),
        state_end    = rep("z")
      )
    ) |>

    define_domains(z = c(lower, upper, mesh)) |>
    define_pop_state(n_z = rep(1 / mesh, mesh)) |>

    make_ipm(iterate            = TRUE,
             iterations         = iters,
             normalize_pop_size = TRUE,
             return_main_env    = TRUE)}

det_t1_dlab <- build_ipm_det_dlab(par_list_t1_dlab, mesh = 200)

is_conv_to_asymptotic(det_t1_dlab, tol = 1e-9)

lambda(det_t1_dlab)


det_t2_dlab <- build_ipm_det_dlab(par_list_t2_dlab, mesh = 200)

is_conv_to_asymptotic(det_t2_dlab, tol = 1e-9)

lambda(det_t2_dlab)



lambda(det_t1_dlab)
lambda(det_t2_dlab)



#### Sensitivity -------------------------------------------------------------


# sensitivity
sens <- function(ipm_obj, d_z) {
  w <- right_ev(ipm_obj, iterations=500)[[1]]
  v <- left_ev(ipm_obj, iterations = 500)[[1]]
  return(
    outer(v, w) / sum(v * w * d_z)
  )
}


mesh_info_dlab <- int_mesh(det_t1_dlab)
mesh_info2_dlab <- int_mesh(det_t2_dlab)


#### Elasticity --------------------------------------------------------------
## Fig. S3A–B (plotted in the Supplementary figures section)


##### T1 ----------------------------------------------------------------------
elas <- function(ipm_obj, d_z) {
  K <- make_iter_kernel(ipm_obj)$mega_matrix
  sensitivity <- sens(ipm_obj, d_z)
  lamb <- ipmr::lambda(ipm_obj)
  out <- sensitivity * (K / d_z) / lamb
  return(out)
}

elas_mat_dlab <- elas(det_t1_dlab, mesh_info_dlab$d_z)
class(elas_mat_dlab) <- c("ipmr_matrix", class(elas_mat_dlab))

##### T2 ----------------------------------------------------------------------
elas_mat2_dlab <- elas(det_t2_dlab, mesh_info2_dlab$d_z)
class(elas_mat2_dlab) <- c("ipmr_matrix", class(elas_mat2_dlab))


#### Top 5% of elasticity values ----------------------------------------------


top5_t1 <- which(elas_mat_dlab  >= quantile(elas_mat_dlab,  0.95), arr.ind = TRUE)
top5_t2 <- which(elas_mat2_dlab >= quantile(elas_mat2_dlab, 0.95), arr.ind = TRUE)

mesh_n <- 200
h_dlab <- (U_dlab - L_dlab) / mesh_n
meshpts_dlab <- L_dlab + (seq_len(mesh_n) - 0.5) * h_dlab

range(meshpts_dlab[top5_t1[, 1]])   # size(t) range, top-5% elasticity, T1
range(meshpts_dlab[top5_t1[, 2]])   # size(t+1) range, top-5% elasticity, T1

range(meshpts_dlab[top5_t2[, 1]])   # size(t) range, top-5% elasticity, T2
range(meshpts_dlab[top5_t2[, 2]])   # size(t+1) range, top-5% elasticity, T2

exp(range(meshpts_dlab[top5_t1[, 1]]))   # T1 size(t):   [1]  25.1  178.4
exp(range(meshpts_dlab[top5_t1[, 2]]))   # T1 size(t+1): [1]  32.0  182.2
exp(range(meshpts_dlab[top5_t2[, 1]]))   # T2 size(t):   [1]  52.0  213.9
exp(range(meshpts_dlab[top5_t2[, 2]]))   # T2 size(t+1): [1]  55.2  213.9


#### Lambda Bootstrap --------------------------------------------------------


lam_from_pars_dlab <- function(p, mesh = 200, iters = 700) {
  ip <- build_ipm_det_dlab(p, mesh = mesh, iters = iters)
  if (!isTRUE(is_conv_to_asymptotic(ip, tol = 1e-8))) return(NA_real_)
  unname(lambda(ip))
}


B <- 1000
set.seed(1234)

# one draw per replicate from each fitted model's sampling distribution
beta_su_dlab <- MASS::mvrnorm(B, fixef(surv_dlab)$cond, vcov(surv_dlab)$cond)
beta_gr_dlab <- MASS::mvrnorm(B, fixef(grow_dlab)$cond, vcov(grow_dlab)$cond)
beta_gd_dlab <- MASS::mvrnorm(B, fixef(grow_dlab)$disp, vcov(grow_dlab)$disp)


if (run_boot_dlab) {

  boot_dlab <- tibble(rep = 1:B, lam_t1 = NA_real_, lam_t2 = NA_real_)

  for (b in 1:B) {

    p1 <- par_list_t1_dlab
    p2 <- par_list_t2_dlab

    p1$su_int <- beta_su_dlab[b, "(Intercept)"]
    p1$su_z   <- beta_su_dlab[b, "log_size"]
    p2$su_int <- p1$su_int + beta_su_dlab[b, "transitiont2"]
    p2$su_z   <- p1$su_z   + beta_su_dlab[b, "log_size:transitiont2"]

    p1$gr_int <- beta_gr_dlab[b, "(Intercept)"]
    p1$gr_z   <- beta_gr_dlab[b, "log_size"]
    p2$gr_int <- p1$gr_int + beta_gr_dlab[b, "transitiont2"]
    p2$gr_z   <- p1$gr_z   + beta_gr_dlab[b, "log_size:transitiont2"]

    p1$gr_logsd_int <- beta_gd_dlab[b, "(Intercept)"]
    p1$gr_logsd_z   <- beta_gd_dlab[b, "log_size"]
    p2$gr_logsd_int <- p1$gr_logsd_int + beta_gd_dlab[b, "transitiont2"]
    p2$gr_logsd_z   <- p1$gr_logsd_z


    boot_dlab$lam_t1[b] <- lam_from_pars_dlab(p1)
    boot_dlab$lam_t2[b] <- lam_from_pars_dlab(p2)

    if (b %% 200 == 0) cat(b, "\n")}

  saveRDS(boot_dlab, "boot_lambda_1000_dlab.rds")
}

boot_dlab <- readRDS("boot_lambda_1000_dlab.rds")

boot_dlab <- boot_dlab |> mutate(diff = lam_t1 - lam_t2)

boot_dlab |>
  summarise(across(c(lam_t1, lam_t2, diff),
                   list(med = ~ quantile(.x, .5),
                        lo  = ~ quantile(.x, .025),
                        hi  = ~ quantile(.x, .975)))) |>
  pivot_longer(everything(),
               names_to = c("quantity", ".value"),
               names_pattern = "(.*)_(med|lo|hi)")

colSums(is.na(boot_dlab))

c(pr_t1_declining = mean(boot_dlab$lam_t1 < 1),
  pr_t2_declining = mean(boot_dlab$lam_t2 < 1),
  pr_no_decline   = mean(boot_dlab$diff  < 0))


## ---- projections (Fig. 2H) -------------------------------------------------

n_years <- 51
years <- start_year:(start_year + n_years - 1)

lam_t1_dlab_vals <- boot_dlab$lam_t1[!is.na(boot_dlab$lam_t1)]
lam_t2_dlab_vals <- boot_dlab$lam_t2[!is.na(boot_dlab$lam_t2)]

traj_t1_dlab <- tibble(
  sim_id     = rep(seq_along(lam_t1_dlab_vals), each = n_years),
  year       = rep(years, times = length(lam_t1_dlab_vals)),
  N          = N0 * rep(lam_t1_dlab_vals, each = n_years) ^ rep(0:(n_years - 1), times = length(lam_t1_dlab_vals)),
  transition = "2021–2022"
)

traj_t2_dlab <- tibble(
  sim_id     = rep(seq_along(lam_t2_dlab_vals), each = n_years),
  year       = rep(years, times = length(lam_t2_dlab_vals)),
  N          = N0 * rep(lam_t2_dlab_vals, each = n_years) ^ rep(0:(n_years - 1), times = length(lam_t2_dlab_vals)),
  transition = "2022–2023"
)

sim_fixed_dlab <- bind_rows(traj_t1_dlab, traj_t2_dlab) |>
  mutate(transition = factor(transition, levels = c("2021–2022", "2022–2023")))

f2b_fixed <- ggplot(sim_fixed_dlab, aes(x = year, y = N,
                                        group = interaction(transition, sim_id),
                                        color = transition)) +
  geom_line(alpha = .04, linewidth = 0.3) +
  labs(x = "Year", y = "Population size", color = "Transition") +
  stat_summary(aes(group = transition), fun = mean, geom = "line", linewidth = 1.2) +
  scale_color_viridis_d(option = "H", begin = .2, end = 0.9) +
  theme_classic() +
  theme(axis.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 16, face = "bold"),
        axis.text  = element_text(size = 14),
        legend.text = element_text(size = 12))

f2b_fixed



### Quasi Extinction --------------------------------------------------------
## CIs apply log(0.01)/log(λ) to the 95% bootstrap limits of λ; the upper

quasi_extinction_time <- function(lambda_val, threshold = 0.01) {
  log(threshold) / log(lambda_val)
}

t_extinct_t1_dlab <- quasi_extinction_time(unname(lambda(det_t1_dlab)))
t_extinct_t2_dlab <- quasi_extinction_time(unname(lambda(det_t2_dlab)))

c(t_extinct_t1 = t_extinct_t1_dlab, t_extinct_t2 = t_extinct_t2_dlab)

rev(quasi_extinction_time(quantile(boot_dlab$lam_t1, c(.025, .975), na.rm = TRUE)))   # T1 95% CI
rev(quasi_extinction_time(quantile(boot_dlab$lam_t2, c(.025, .975), na.rm = TRUE)))   # T2 95% CI


### Recruitment needed for stability ------------------------------------------

# pooled Porites recruit size distribution (both transitions combined)
recr_mu_por_all <- mean(c(recr_data$log_size_next, recr_data2$log_size_next))
recr_sd_por_all <- sd(c(recr_data$log_size_next, recr_data2$log_size_next))

build_ipm_det_dlab_with_F <- function(pars, recr_rate, recr_mu, recr_sd,
                                      mesh = n_mesh, lower = L_dlab, upper = U_dlab,
                                      iters = 500) {
  pars$recr_rate <- recr_rate
  pars$recr_mu   <- recr_mu
  pars$recr_sd   <- recr_sd

  init_ipm(sim_gen = "simple", di_dd = "di", det_stoch = "det") |>
    define_kernel(
      name = "P", family = "CC", formula = s * g,
      s     = plogis(su_int + su_z * z_1),
      gr_mu = gr_int + gr_z * z_1,
      gr_sd = exp(gr_logsd_int + gr_logsd_z * z_1),
      g     = dnorm(z_2, gr_mu, gr_sd),
      data_list = pars, states = list(c("z")), uses_par_sets = FALSE,
      evict_cor = TRUE, evict_fun = truncated_distributions("norm", target = "g")
    ) |>
    define_kernel(
      name = "F", family = "CC", formula = recr_rate * f_d,
      f_d = dnorm(z_2, recr_mu, recr_sd),
      data_list = pars, states = list(c("z")), uses_par_sets = FALSE,
      evict_cor = TRUE, evict_fun = truncated_distributions("norm", target = "f_d")
    ) |>
    define_impl(make_impl_args_list(
      kernel_names = c("P", "F"), int_rule = rep("midpoint", 2),
      state_start = rep("z", 2), state_end = rep("z", 2)
    )) |>
    define_domains(z = c(lower, upper, mesh)) |>
    define_pop_state(n_z = rep(1 / mesh, mesh)) |>
    make_ipm(iterate = TRUE, iterations = iters, normalize_pop_size = TRUE, return_main_env = TRUE)
}

find_recr_rate <- function(pars, recr_mu, recr_sd, interval = c(0, 5)) {
  uniroot(function(r) {
    ip <- build_ipm_det_dlab_with_F(pars, recr_rate = r, recr_mu = recr_mu, recr_sd = recr_sd)
    unname(lambda(ip)) - 1
  }, interval = interval)$root
}

recr_needed_t1 <- find_recr_rate(par_list_t1_dlab, recr_mu_por_all, recr_sd_por_all)
recr_needed_t2 <- find_recr_rate(par_list_t2_dlab, recr_mu_por_all, recr_sd_por_all)

c(recr_needed_t1 = recr_needed_t1, recr_needed_t2 = recr_needed_t2)


n_dlab_t1 <- sum(df_diploria$transition == "t1" & !is.na(df_diploria$area1))
n_dlab_t2 <- sum(df_diploria$transition == "t2" & !is.na(df_diploria$area1))

total_recruits_t1 <- recr_needed_t1 * n_dlab_t1
total_recruits_t2 <- recr_needed_t2 * n_dlab_t2

c(n_dlab_t1 = n_dlab_t1, n_dlab_t2 = n_dlab_t2,
  total_recruits_t1 = total_recruits_t1, total_recruits_t2 = total_recruits_t2)


# Mesh Sensitivity ####

mesh_sizes <- c(10, 25, 50, 75, 100, 200, 500, 1000, 2000)

mesh_sens_por_t1 <- sapply(mesh_sizes, function(m) {
  ip <- build_ipm_det(par_list_t1, mesh = m)
  unname(lambda(ip))
})

mesh_sens_por_t2 <- sapply(mesh_sizes, function(m) {
  ip <- build_ipm_det(par_list_t2, mesh = m)
  unname(lambda(ip))
})

mesh_sens_dlab_t1 <- sapply(mesh_sizes, function(m) {
  ip <- build_ipm_det_dlab(par_list_t1_dlab, mesh = m)
  unname(lambda(ip))
})

mesh_sens_dlab_t2 <- sapply(mesh_sizes, function(m) {
  ip <- build_ipm_det_dlab(par_list_t2_dlab, mesh = m)
  unname(lambda(ip))
})

mesh_sens <- tibble(
  mesh    = rep(mesh_sizes, 4),
  lambda  = c(mesh_sens_por_t1, mesh_sens_por_t2, mesh_sens_dlab_t1, mesh_sens_dlab_t2),
  species = rep(c("P. astreoides", "P. astreoides", "D. labyrinthiformis", "D. labyrinthiformis"), each = length(mesh_sizes)),
  transition = rep(c("2021–2022", "2022–2023", "2021–2022", "2022–2023"), each = length(mesh_sizes))
)

mesh_sens


# Plots -------------------------------------------------------------------


## Figure 2 ----------------------------------------------------------------
## A–B growth, C–D survival, E reproduction probability, F recruits,
## G–H bootstrap population projections

ggarrange(growth, growth_dlab,
          survival, survival_dlab,
          repro_prob_plot, recruit_plot,
          f2a_fixed, f2b_fixed,
          nrow= 4, ncol = 2,
          labels = c("A)", "B)", "C)", "D)", "E)", "F)", "G)", "H)"),
          common.legend = TRUE, legend = "bottom")

# ggsave('figures/Figure2.png', units = 'in', width = 16, height = 16, dpi = 600)


## Figure 3 ----------------------------------------------------------------

scenario_plot_final


## Supplementary Figures S2 and S3: elasticity and kernels -----------------

## ---- helper: turn a kernel/elasticity matrix into a long df on the log-size mesh ----
mat_to_df <- function(mat, sizes) {
  mat <- as.matrix(mat)
  expand.grid(row = seq_len(nrow(mat)), col = seq_len(ncol(mat))) |>
    dplyr::mutate(
      value   = as.vector(mat),
      size_t  = sizes[col],   # columns = size at t
      size_t1 = sizes[row]    # rows    = size at t+1
    )
}

### Fig. S2: P. astreoides ---------------------------------------------------

## ---- log-size mesh points ----
mesh_n_por  <- 200
h_por       <- (U - L) / mesh_n_por
meshpts_por <- L + (seq_len(mesh_n_por) - 0.5) * h_por

breaks_por <- round(seq(L, U, length.out = 6), 2)

## ---- kernel objects ----
K  <- make_iter_kernel(det_t1)
K2 <- make_iter_kernel(det_t2)

## ---- data frames ----
df_elas1 <- mat_to_df(elas_mat,             meshpts_por)
df_elas2 <- mat_to_df(elas_mat2,            meshpts_por)
df_P1    <- mat_to_df(det_t1$sub_kernels$P, meshpts_por)
df_P2    <- mat_to_df(det_t2$sub_kernels$P, meshpts_por)
df_F1    <- mat_to_df(det_t1$sub_kernels$F, meshpts_por)
df_F2    <- mat_to_df(det_t2$sub_kernels$F, meshpts_por)
df_K1    <- mat_to_df(K$mega_matrix,        meshpts_por)
df_K2    <- mat_to_df(K2$mega_matrix,       meshpts_por)

## ---- shared color limits within each row ----
lim_elas <- range(c(df_elas1$value, df_elas2$value))
lim_P    <- range(c(df_P1$value,    df_P2$value))
lim_F    <- range(c(df_F1$value,    df_F2$value))
lim_K    <- range(c(df_K1$value,    df_K2$value))

## ================== A) K Elasticity, Transition 1 ==================

p_A <- ggplot(df_elas1, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_elas, name = "Elasticity") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "K Elasticity Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== B) K Elasticity, Transition 2 ==================

p_B <- ggplot(df_elas2, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_elas, name = "Elasticity") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "K Elasticity Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== C) P Kernel, Transition 1 ==================

p_C <- ggplot(df_P1, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_P, name = "Density") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "P Kernel Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== D) P Kernel, Transition 2 ==================

p_D <- ggplot(df_P2, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_P, name = "Density") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "P Kernel Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== E) F Kernel, Transition 1 ==================

p_E <- ggplot(df_F1, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_F, name = "Value") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "F Kernel Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== F) F Kernel, Transition 2 ==================

p_F <- ggplot(df_F2, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_F, name = "Value") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "F Kernel Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== G) K Kernel, Transition 1 ==================

p_G <- ggplot(df_K1, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_K, name = "Value") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "K Kernel Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== H) K Kernel, Transition 2 ==================

p_H <- ggplot(df_K2, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_K, name = "Value") +
  scale_x_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  scale_y_continuous(breaks = breaks_por, labels = round(breaks_por, 1)) +
  labs(x = "Size (t) \n log-transformed", y = "Size (t + 1) \n log-transformed",
       title = "K Kernel Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== Assemble ==================

row_elas <- ggarrange(p_A, p_B, common.legend = TRUE, legend = "right", labels = c("A)", "B)"))
row_P    <- ggarrange(p_C, p_D, common.legend = TRUE, legend = "right", labels = c("C)", "D)"))
row_F    <- ggarrange(p_E, p_F, common.legend = TRUE, legend = "right", labels = c("E)", "F)"))
row_K    <- ggarrange(p_G, p_H, common.legend = TRUE, legend = "right", labels = c("G)", "H)"))

ggarrange(row_elas, row_P, row_F, row_K, nrow = 4)

# ggsave('figures/Kernel_panel_Porites.png', units = 'in', width = 14, height = 20, dpi = 600)


### Fig. S3: D. labyrinthiformis ---------------------------------------------

## ---- log-size mesh points, D. labyrinthiformis ----
mesh_n        <- 200
h_dlab        <- (U_dlab - L_dlab) / mesh_n
meshpts_dlab  <- L_dlab + (seq_len(mesh_n) - 0.5) * h_dlab
breaks_dlab   <- round(seq(L_dlab, U_dlab, length.out = 6), 2)

## ---- data frames ----
df_elas1_dlab <- mat_to_df(elas_mat_dlab,             meshpts_dlab)
df_elas2_dlab <- mat_to_df(elas_mat2_dlab,            meshpts_dlab)
df_P1_dlab    <- mat_to_df(det_t1_dlab$sub_kernels$P, meshpts_dlab)
df_P2_dlab    <- mat_to_df(det_t2_dlab$sub_kernels$P, meshpts_dlab)

## ---- shared color limits within each row ----
lim_elas_dlab <- range(c(df_elas1_dlab$value, df_elas2_dlab$value))
lim_P_dlab    <- range(c(df_P1_dlab$value,    df_P2_dlab$value))

## ================== A) K Elasticity, Transition 1 ==================

p_A_dlab <- ggplot(df_elas1_dlab, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_elas_dlab, name = "Elasticity") +
  scale_x_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  scale_y_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  labs(x = "Size (t)\nlog-transformed", y = "Size (t + 1)\nlog-transformed",
       title = "K Elasticity Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== B) K Elasticity, Transition 2 ==================

p_B_dlab <- ggplot(df_elas2_dlab, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_elas_dlab, name = "Elasticity") +
  scale_x_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  scale_y_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  labs(x = "Size (t)\nlog-transformed", y = "Size (t + 1)\nlog-transformed",
       title = "K Elasticity Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== C) P Kernel, Transition 1 ==================

p_C_dlab <- ggplot(df_P1_dlab, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_P_dlab, name = "Density") +
  scale_x_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  scale_y_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  labs(x = "Size (t)\nlog-transformed", y = "Size (t + 1)\nlog-transformed",
       title = "P Kernel Transition 1") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== D) P Kernel, Transition 2 ==================

p_D_dlab <- ggplot(df_P2_dlab, aes(x = size_t, y = size_t1, fill = value)) +
  geom_raster(interpolate = TRUE) +
  geom_contour(aes(z = value), colour = "black", linewidth = 0.25, bins = 6) +
  scale_fill_viridis_c(option = "H", limits = lim_P_dlab, name = "Density") +
  scale_x_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  scale_y_continuous(breaks = breaks_dlab, labels = round(breaks_dlab, 1)) +
  labs(x = "Size (t)\nlog-transformed", y = "Size (t + 1)\nlog-transformed",
       title = "P Kernel Transition 2") +
  theme_classic() +
  theme(plot.title    = element_text(size = 16, face = "bold"),
        axis.title    = element_text(size = 14, face = "bold"),
        axis.text     = element_text(size = 12),
        legend.title  = element_text(size = 14, face = "bold"),
        legend.text   = element_text(size = 12))

## ================== Assemble ==================

row_elas_dlab <- ggarrange(p_A_dlab, p_B_dlab, common.legend = TRUE, legend = "right",
                           labels = c("A)", "B)"))
row_P_dlab    <- ggarrange(p_C_dlab, p_D_dlab, common.legend = TRUE, legend = "right",
                           labels = c("C)", "D)"))

kernel_panel_dlab <- ggarrange(row_elas_dlab, row_P_dlab, nrow = 2)

kernel_panel_dlab

# ggsave('figures/Kernel_panel_Dlab.png',
#        plot = kernel_panel_dlab, units = 'in', width = 11, height = 10, dpi = 600)
