library(readxl)
library(dplyr)
library(janitor)
library(lme4)
library(clubSandwich)
library(emmeans)
library(broom.mixed)
library(performance)
library(gtsummary)
library(mice)
library(miceadds)
library(mediation)
library(DiagrammeR)

dat <- read_xlsx("data/data.xlsx", sheet = "tidydata") %>%
  clean_names() %>%
  mutate(
    intervention = factor(intervention, levels = c(2, 1), labels = c("Control", "Intervention")),
    trt = as.integer(intervention == "Intervention"),
    province = factor(province, levels = c(1, 2, 3), labels = c("Sichuan", "Shanxi", "Gansu")),
    cluster = as.factor(cluster),
    age_group = factor(age_group, levels = c(1, 2, 3, 4, 5, 6), labels = c("35-39", "40-44", "45-49", "50-54", "55-59", "60-64")),
    area = factor(area, levels = c(1, 2), labels = c("Rural", "Urban")),
    marri = factor(marri, levels = c(1, 2), labels = c("single", "married")),
    edu = factor(edu, levels = c(1, 2), labels = c("middle lower", "middle and high")),
    income = factor(income, levels = c(1, 2), labels = c("2000 and lower", "2000 higher")),
    no_dis = factor(no_dis, levels = c(1, 0), labels = c("no dis", "with dis")),
    occupation = factor(occupation, levels = c(1, 2), labels = c("no employed", "employed")),
    know_cc = factor(know_cc, levels = c(1, 2), labels = c("yes", "no")),
    sc_uptake = as.integer(sc_uptake),
    screening_behavior = ifelse(sc_uptake == 1, 1L, 0L)
  )

model_vars <- c(
  "screening_behavior", "intervention", "trt", "province", "cluster",
  "age_group", "area", "marri", "edu", "income",
  "no_dis", "occupation", "know_cc"
)
stopifnot(all(model_vars %in% names(dat)))

dat_model <- dat %>%
  dplyr::select(all_of(model_vars)) %>%
  droplevels()

stopifnot(
  !anyNA(dat_model),
  all(dat_model$screening_behavior %in% c(0L, 1L)),
  all(tapply(dat_model$intervention, dat_model$cluster, function(x) length(unique(x))) == 1)
)

table1 <- dat %>%
  dplyr::select(intervention, age_group, province, area, marri, edu, income, no_dis, occupation, know_cc) %>%
  tbl_summary(by = intervention) %>%
  add_overall() %>%
  add_p()
print(table1)

if ("age" %in% names(dat)) {
  age_summary <- dat %>%
    group_by(intervention) %>%
    summarise(mean_age = mean(age, na.rm = TRUE), sd_age = sd(age, na.rm = TRUE), .groups = "drop")
  age_overall <- data.frame(
    intervention = "Total",
    mean_age = mean(dat$age, na.rm = TRUE),
    sd_age = sd(dat$age, na.rm = TRUE)
  )
  print(rbind(age_overall, as.data.frame(age_summary)), row.names = FALSE)
}

calc_desc <- function(df, group_var = NULL) {
  if (is.null(group_var)) {
    n_int <- sum(df$intervention == "Intervention")
    e_int <- sum(df$intervention == "Intervention" & df$screening_behavior == 1L)
    n_ctl <- sum(df$intervention == "Control")
    e_ctl <- sum(df$intervention == "Control" & df$screening_behavior == 1L)
    return(data.frame(
      Subgroup = "Overall",
      Intervention_n_N = sprintf("%d/%d (%.1f%%)", e_int, n_int, 100 * e_int / n_int),
      Control_n_N = sprintf("%d/%d (%.1f%%)", e_ctl, n_ctl, 100 * e_ctl / n_ctl),
      Crude_RD_pp = round(100 * (e_int / n_int - e_ctl / n_ctl), 2)
    ))
  }
  g <- df[[group_var]]
  do.call(rbind, lapply(levels(g), function(lv) {
    sub_df <- df[g == lv, ]
    n_int <- sum(sub_df$intervention == "Intervention")
    e_int <- sum(sub_df$intervention == "Intervention" & sub_df$screening_behavior == 1L)
    n_ctl <- sum(sub_df$intervention == "Control")
    e_ctl <- sum(sub_df$intervention == "Control" & sub_df$screening_behavior == 1L)
    data.frame(
      Subgroup = lv,
      Intervention_n_N = sprintf("%d/%d (%.1f%%)", e_int, n_int, 100 * e_int / n_int),
      Control_n_N = sprintf("%d/%d (%.1f%%)", e_ctl, n_ctl, 100 * e_ctl / n_ctl),
      Crude_RD_pp = round(100 * (e_int / n_int - e_ctl / n_ctl), 2)
    )
  }))
}

print(calc_desc(dat_model), row.names = FALSE)
print(calc_desc(dat_model, "province"), row.names = FALSE)
print(calc_desc(dat_model, "edu"), row.names = FALSE)
print(calc_desc(dat_model, "income"), row.names = FALSE)

m_rd_all <- lm(screening_behavior ~ trt + province, data = dat_model)
V_rd_all <- vcovCR(m_rd_all, cluster = dat_model$cluster, type = "CR2")
ci_rd_all <- conf_int(m_rd_all, vcov = V_rd_all, test = "Satterthwaite", level = 0.95)
ct_rd_all <- coef_test(m_rd_all, vcov = V_rd_all, test = "Satterthwaite")
res_rd_all <- data.frame(
  Stratum = "Overall",
  RD_pp = round(ci_rd_all["trt", "beta"] * 100, 2),
  CI_L_pp = round(ci_rd_all["trt", "CI_L"] * 100, 2),
  CI_U_pp = round(ci_rd_all["trt", "CI_U"] * 100, 2),
  df_Satt = round(ct_rd_all["trt", "df_Satt"], 2),
  p_Satt = round(ct_rd_all["trt", "p_Satt"], 4)
)
print(res_rd_all, row.names = FALSE)

m_rr_all <- glm(screening_behavior ~ trt + province, data = dat_model, family = poisson(link = "log"))
V_rr_all <- vcovCR(m_rr_all, cluster = dat_model$cluster, type = "CR2")
ci_rr_all <- conf_int(m_rr_all, vcov = V_rr_all, test = "Satterthwaite", level = 0.95)
ct_rr_all <- coef_test(m_rr_all, vcov = V_rr_all, test = "Satterthwaite")
res_rr_all <- data.frame(
  Stratum = "Overall",
  RR = round(exp(ci_rr_all["trt", "beta"]), 2),
  CI_L = round(exp(ci_rr_all["trt", "CI_L"]), 2),
  CI_U = round(exp(ci_rr_all["trt", "CI_U"]), 2),
  df_Satt = round(ct_rr_all["trt", "df_Satt"], 2),
  p_Satt = round(ct_rr_all["trt", "p_Satt"], 4)
)
print(res_rr_all, row.names = FALSE)

res_prov_cr2 <- do.call(rbind, lapply(levels(dat_model$province), function(pv) {
  sub_df <- dat_model[dat_model$province == pv, ]
  sub_df$cluster <- droplevels(sub_df$cluster)

  m_rd <- lm(screening_behavior ~ trt, data = sub_df)
  V_rd <- vcovCR(m_rd, cluster = sub_df$cluster, type = "CR2")
  ci_rd <- conf_int(m_rd, vcov = V_rd, test = "Satterthwaite", level = 0.95)
  ct_rd <- coef_test(m_rd, vcov = V_rd, test = "Satterthwaite")

  m_rr <- glm(screening_behavior ~ trt, data = sub_df, family = poisson(link = "log"))
  V_rr <- vcovCR(m_rr, cluster = sub_df$cluster, type = "CR2")
  ci_rr <- conf_int(m_rr, vcov = V_rr, test = "Satterthwaite", level = 0.95)
  ct_rr <- coef_test(m_rr, vcov = V_rr, test = "Satterthwaite")

  data.frame(
    Province = pv,
    RD_pp = round(ci_rd["trt", "beta"] * 100, 2),
    RD_CI_L = round(ci_rd["trt", "CI_L"] * 100, 2),
    RD_CI_U = round(ci_rd["trt", "CI_U"] * 100, 2),
    RD_p = round(ct_rd["trt", "p_Satt"], 4),
    RR = round(exp(ci_rr["trt", "beta"]), 2),
    RR_CI_L = round(exp(ci_rr["trt", "CI_L"]), 2),
    RR_CI_U = round(exp(ci_rr["trt", "CI_U"]), 2),
    RR_p = round(ct_rr["trt", "p_Satt"], 4)
  )
}))
print(res_prov_cr2, row.names = FALSE)

m_rd_prov_int <- lm(screening_behavior ~ trt * province, data = dat_model)
V_rd_prov_int <- vcovCR(m_rd_prov_int, cluster = dat_model$cluster, type = "CR2")
wald_prov_rd <- Wald_test(
  m_rd_prov_int,
  constraints = constrain_zero("^trt:province", reg_ex = TRUE),
  vcov = V_rd_prov_int,
  test = "HTZ"
)
print(wald_prov_rd)

ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 200000))

table_crude <- dat_model %>%
  dplyr::select(screening_behavior, intervention, age_group, area, marri, edu, income, no_dis, occupation, know_cc, province, cluster) %>%
  tbl_uvregression(
    method = glmer,
    y = screening_behavior,
    formula = "{y} ~ {x} + (1 | cluster)",
    method.args = list(family = binomial(link = "logit"), control = ctrl),
    exponentiate = TRUE,
    hide_n = TRUE
  )
print(table_crude)

model_A <- glmer(
  screening_behavior ~
    intervention + province +
    age_group + area + marri + edu + income +
    no_dis + occupation + know_cc +
    (1 | cluster),
  data = dat_model,
  family = binomial(link = "logit"),
  control = ctrl
)
summary(model_A)
performance::icc(model_A)
tidy_model_A <- tidy(model_A, exponentiate = TRUE, conf.int = TRUE)
print(tidy_model_A)

model_prov_int <- glmer(
  screening_behavior ~
    intervention * province +
    age_group + area + marri + edu + income +
    no_dis + occupation + know_cc +
    (1 | cluster),
  data = dat_model,
  family = binomial(link = "logit"),
  control = ctrl
)
isSingular(model_prov_int, tol = 1e-4)
print(anova(model_A, model_prov_int, test = "Chisq"))
emm_prov <- emmeans(model_prov_int, ~ intervention | province)
prov_OR <- as.data.frame(summary(
  contrast(emm_prov, method = list("Intervention vs Control" = c(-1, 1))),
  type = "response", infer = c(TRUE, TRUE), adjust = "none"
))
print(prov_OR)

dat_no_shanxi <- dat_model %>%
  filter(province != "Shanxi") %>%
  droplevels()

model_sens_no_shanxi <- glmer(
  screening_behavior ~
    intervention + province +
    age_group + area + marri + edu + income +
    no_dis + occupation + know_cc +
    (1 | cluster),
  data = dat_no_shanxi,
  family = binomial(link = "logit"),
  control = ctrl
)
summary(model_sens_no_shanxi)
performance::icc(model_sens_no_shanxi)
tidy_sens_no_shanxi <- tidy(model_sens_no_shanxi, exponentiate = TRUE, conf.int = TRUE)
print(tidy_sens_no_shanxi)

model_B <- glmer(
  screening_behavior ~
    intervention +
    age_group + area + marri + edu + income +
    no_dis + occupation + know_cc +
    (1 | province/cluster),
  data = dat_model,
  family = binomial(link = "logit"),
  control = ctrl
)
summary(model_B)
performance::icc(model_B)
tidy_model_B <- tidy(model_B, exponentiate = TRUE, conf.int = TRUE)
print(tidy_model_B)

run_cr2_interaction <- function(df, mod_var) {
  f_sub <- as.formula(paste0("screening_behavior ~ ", mod_var, " + ", mod_var, ":trt + province"))
  m_sub <- lm(f_sub, data = df)
  V_sub <- vcovCR(m_sub, cluster = df$cluster, type = "CR2")
  ci_sub <- conf_int(m_sub, vcov = V_sub, test = "Satterthwaite", level = 0.95)
  ct_sub <- coef_test(m_sub, vcov = V_sub, test = "Satterthwaite")
  idx_sub <- grep(":trt$", rownames(ci_sub))
  out_sub <- data.frame(
    Term = rownames(ci_sub)[idx_sub],
    RD_pp = round(ci_sub$beta[idx_sub] * 100, 2),
    CI_L_pp = round(ci_sub$CI_L[idx_sub] * 100, 2),
    CI_U_pp = round(ci_sub$CI_U[idx_sub] * 100, 2),
    df_Satt = round(ct_sub$df_Satt[idx_sub], 2),
    p_Satt = round(ct_sub$p_Satt[idx_sub], 4)
  )

  f_int <- as.formula(paste0("screening_behavior ~ trt * ", mod_var, " + province"))
  m_int <- lm(f_int, data = df)
  V_int <- vcovCR(m_int, cluster = df$cluster, type = "CR2")
  ci_int <- conf_int(m_int, vcov = V_int, test = "Satterthwaite", level = 0.95)
  ct_int <- coef_test(m_int, vcov = V_int, test = "Satterthwaite")
  idx_int <- grep("^trt:", rownames(ci_int))
  out_int <- data.frame(
    Interaction_Term = rownames(ci_int)[idx_int],
    Diff_RD_pp = round(ci_int$beta[idx_int] * 100, 2),
    CI_L_pp = round(ci_int$CI_L[idx_int] * 100, 2),
    CI_U_pp = round(ci_int$CI_U[idx_int] * 100, 2),
    df_Satt = round(ct_int$df_Satt[idx_int], 2),
    p_interaction = round(ct_int$p_Satt[idx_int], 4)
  )

  list(subgroup_RD = out_sub, interaction_RD = out_int)
}

res_edu_rd <- run_cr2_interaction(dat_model, "edu")
print(res_edu_rd$subgroup_RD, row.names = FALSE)
print(res_edu_rd$interaction_RD, row.names = FALSE)

res_inc_rd <- run_cr2_interaction(dat_model, "income")
print(res_inc_rd$subgroup_RD, row.names = FALSE)
print(res_inc_rd$interaction_RD, row.names = FALSE)

model_edu_int <- glmer(
  screening_behavior ~
    intervention * edu + province +
    age_group + area + marri + income +
    no_dis + occupation + know_cc +
    (1 | cluster),
  data = dat_model,
  family = binomial(link = "logit"),
  control = ctrl
)
isSingular(model_edu_int, tol = 1e-4)
print(anova(model_A, model_edu_int, test = "Chisq"))
emm_edu <- emmeans(model_edu_int, ~ intervention | edu)
edu_OR <- as.data.frame(summary(
  contrast(emm_edu, method = list("Intervention vs Control" = c(-1, 1))),
  type = "response", infer = c(TRUE, TRUE), adjust = "none"
))
print(edu_OR)

model_income_int <- glmer(
  screening_behavior ~
    intervention * income + province +
    age_group + area + marri + edu +
    no_dis + occupation + know_cc +
    (1 | cluster),
  data = dat_model,
  family = binomial(link = "logit"),
  control = ctrl
)
isSingular(model_income_int, tol = 1e-4)
print(anova(model_A, model_income_int, test = "Chisq"))
emm_inc <- emmeans(model_income_int, ~ intervention | income)
inc_OR <- as.data.frame(summary(
  contrast(emm_inc, method = list("Intervention vs Control" = c(-1, 1))),
  type = "response", infer = c(TRUE, TRUE), adjust = "none"
))
print(inc_OR)

dat_int <- dat %>%
  filter(intervention == "Intervention") %>%
  mutate(
    oe_num = as.numeric(oe),
    cluster_id = as.integer(droplevels(cluster)),
    post_complete = factor(
      ifelse(!is.na(suscept2) & !is.na(sever2) & !is.na(benefit2) & !is.na(barriers2), "Completers", "Non-completers"),
      levels = c("Non-completers", "Completers")
    )
  ) %>%
  droplevels()

table_s4_mar <- dat_int %>%
  dplyr::select(post_complete, age_group, marri, know_cc, province) %>%
  tbl_summary(by = post_complete) %>%
  add_p()
print(table_s4_mar)

dat_imp_input <- dat_int %>%
  dplyr::select(
    screening_behavior, oe_num, suscept2, sever2, benefit2, barriers2,
    age_group, area, marri, edu, income, no_dis, occupation, know_cc,
    province, cluster_id
  )

meth <- make.method(dat_imp_input)
meth[] <- ""
meth[c("suscept2", "sever2", "benefit2", "barriers2")] <- "2l.pmm"

pred <- make.predictorMatrix(dat_imp_input)
pred[, "cluster_id"] <- -2
pred["cluster_id", ] <- 0
diag(pred) <- 0

imp_hbm <- mice(
  dat_imp_input,
  m = 20,
  method = meth,
  predictorMatrix = pred,
  maxit = 10,
  seed = 2024,
  printFlag = FALSE
)

run_parallel_mediation <- function(df_med) {
  df_med$cluster_factor <- factor(df_med$cluster_id)
  mod_m1 <- lmer(suscept2 ~ oe_num + age_group + area + edu + income + province + (1 | cluster_factor), data = df_med)
  mod_m2 <- lmer(sever2 ~ oe_num + age_group + area + edu + income + province + (1 | cluster_factor), data = df_med)
  mod_m3 <- lmer(benefit2 ~ oe_num + age_group + area + edu + income + province + (1 | cluster_factor), data = df_med)
  mod_m4 <- lmer(barriers2 ~ oe_num + age_group + area + edu + income + province + (1 | cluster_factor), data = df_med)
  mod_y <- glmer(
    screening_behavior ~ oe_num + suscept2 + sever2 + benefit2 + barriers2 +
      age_group + area + edu + income + province + (1 | cluster_factor),
    data = df_med,
    family = binomial(link = "logit"),
    control = ctrl
  )

  med_suscept <- mediate(mod_m1, mod_y, treat = "oe_num", mediator = "suscept2", control.value = 0, treat.value = 0.8, sims = 500)
  med_sever <- mediate(mod_m2, mod_y, treat = "oe_num", mediator = "sever2", control.value = 0, treat.value = 0.8, sims = 500)
  med_benefit <- mediate(mod_m3, mod_y, treat = "oe_num", mediator = "benefit2", control.value = 0, treat.value = 0.8, sims = 500)
  med_barrier <- mediate(mod_m4, mod_y, treat = "oe_num", mediator = "barriers2", control.value = 0, treat.value = 0.8, sims = 500)

  list(
    suscept = med_suscept,
    sever = med_sever,
    benefit = med_benefit,
    barrier = med_barrier
  )
}

pool_acme <- function(med_list, path_name) {
  est <- sapply(med_list, function(x) x[[path_name]]$d0)
  within_var <- sapply(med_list, function(x) var(x[[path_name]]$d0.sims))
  m_imp <- length(est)
  q_bar <- mean(est)
  u_bar <- mean(within_var)
  b_var <- var(est)
  t_var <- u_bar + (1 + 1 / m_imp) * b_var
  se <- sqrt(t_var)
  ci_l <- q_bar - 1.96 * se
  ci_u <- q_bar + 1.96 * se
  p_val <- 2 * pnorm(-abs(q_bar / se))
  data.frame(
    Mediator = path_name,
    ACME = round(q_bar, 3),
    CI_L = round(ci_l, 3),
    CI_U = round(ci_u, 3),
    P_value = round(p_val, 4)
  )
}

set.seed(2024)
med_imp_list <- lapply(seq_len(imp_hbm$m), function(i) {
  run_parallel_mediation(complete(imp_hbm, action = i))
})

med_pooled_table <- do.call(rbind, lapply(c("suscept", "sever", "benefit", "barrier"), function(p) {
  pool_acme(med_imp_list, p)
}))
med_pooled_table$Relative_Contribution_pct <- round(100 * med_pooled_table$ACME / sum(med_pooled_table$ACME), 2)
print(med_pooled_table, row.names = FALSE)

ade_est <- sapply(med_imp_list, function(x) x$suscept$z0)
ade_var <- sapply(med_imp_list, function(x) var(x$suscept$z0.sims))
ade_q <- mean(ade_est)
ade_se <- sqrt(mean(ade_var) + (1 + 1 / length(ade_est)) * var(ade_est))
ade_p <- 2 * pnorm(-abs(ade_q / ade_se))
print(data.frame(ADE = round(ade_q, 3), SE = round(ade_se, 3), P_value = round(ade_p, 4)), row.names = FALSE)

grViz("
digraph parallel_mediation {
  graph [rankdir = LR, nodesep = 0.5, ranksep = 2.0]
  node [shape = box, style = 'rounded,filled', fontname = 'Helvetica',
        fontsize = 12, color = 'darkslategray', fillcolor = 'aliceblue', penwidth = 1.2]
  X  [label = 'Digital Engagement Dose\n(0% to 80% Video Completion)']
  Y  [label = 'Cervical Cancer\nScreening Uptake']
  M1 [label = 'Perceived Susceptibility\nACME = 0.207*** (43.2%)']
  M2 [label = 'Perceived Severity\nACME = 0.144** (30.1%)']
  M3 [label = 'Perceived Benefits\nACME = 0.101*** (21.1%)']
  M4 [label = 'Perceived Barriers\nACME = 0.026* (5.5%)']
  edge [color = 'slategray', penwidth = 1.5, fontname = 'Helvetica', fontsize = 10]
  X -> M1
  X -> M2
  X -> M3
  X -> M4
  M1 -> Y
  M2 -> Y
  M3 -> Y
  M4 -> Y
  X -> Y [style = dashed, color = 'gray', fontcolor = 'gray40', penwidth = 1.0,
          label = ' Average Direct Effect\n(ADE = -0.058, ns)  ']
}
")
