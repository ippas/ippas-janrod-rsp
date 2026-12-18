# =============================================================================
# Probabilistic Reversal Learning (PRL) in rats -- 16-group variant
# =============================================================================
# Same pipeline as PRL_szczury_Posit_AI.R, but EVERY phase is split into the
# full 16-cell design Phenotype x Stress x Treatment (as in phases C and D),
# including the pre-manipulation phases A and B.
#
# CAVEAT: in phases A and B the stress / treatment manipulations have not yet
# been applied, so splitting on them groups animals by their EVENTUAL assignment.
# Differences across those groups in phases A/B therefore reflect baseline /
# randomization, not manipulation effects -- interpret accordingly.
#
# PART A  Bayesian hierarchical fits, one per group (sections 1-6).
# PART B  Summary bar charts, one per cohort x phase (section 7).
# PART C  Type II factorial ANOVA + TukeyHSD per phase, citalopram (sections 8-9).
#
# All outputs use a distinct "_16g" naming / directory so this variant never
# overwrites the main-pipeline results.
#
# Groups fitted: citalopram A/B/C/D + sertraline A/B/C = 16 x 7 = 112.
# =============================================================================

library(dplyr)
library(tidyr)
library(writexl)
library(stringr)
library(ggplot2)
library(svglite)
library(rstan)
library(parallel)

# =============================================================================
# PART A -- Bayesian hierarchical fits
# =============================================================================
# Model (prl_fictitious4.stan): four valence-split learning rates with the two
# counterfactual rates reparameterized as fractions kappa in [0, 1] of the two
# factual rates, plus an inverse temperature beta:
#   alpha_gain, alpha_loss                      factual (chosen) rates
#   kappa_gain, kappa_loss                      counterfactual fractions
#   alpha_fic_gain = kappa_gain * alpha_gain    derived non-chosen rate
#   alpha_fic_loss = kappa_loss * alpha_loss    derived non-chosen rate
#   beta                                        inverse temperature

# --- Settings ----------------------------------------------------------------
trial_file    <- "PRL_szczury_cit_sert_extracted.rds"
stan_file     <- "prl_fictitious4.stan"
fit_dir       <- "hb_fic4k_groups_16g"           # distinct dir (one RDS per group)
combined_rds  <- "hb_fic4k_group_fits_16g_combined.rds"
combined_xlsx <- "hb_fic4k_group_fits_16g.xlsx"
params_xlsx   <- "PRL_szczury_4rate_kappa_parameters_16g.xlsx"

N_WORKERS    <- 20                               # cores used by the first pass
BASE_NITER   <- 4000                             # iterations per chain
BASE_NWARMUP <- 1000                             # warmup per chain
dir.create(fit_dir, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Trial-level data and grouping (16 cells in EVERY phase)
# -----------------------------------------------------------------------------
# Lever_pressed = choice (1/2); Reward = outcome (1/0). Stress casing is unified
# so labels are consistent. Every phase is split on Phenotype x Stress x
# Treatment, giving 16 groups per cohort per phase.
pheno_levels <- c("Pro-manic", "Irritable", "Dysthymic", "Pro-depressive")

trials_bayes <- readRDS(trial_file) |>
  mutate(Stress = str_to_title(Stress),
         Phase  = str_sub(Experiment, -1)) |>
  filter(Phase %in% c("A", "B", "C", "D")) |>
  mutate(group = paste(stado, Experiment, Phenotype, Stress, Treatment, sep = " | "))

# Fit the largest groups first for better dynamic load balancing.
group_order <- trials_bayes |> count(group, sort = TRUE) |> pull(group)

# -----------------------------------------------------------------------------
# 2. Model setup and per-group helpers
# -----------------------------------------------------------------------------
prl_model <- rstan::stan_model(stan_file)

keep_pars <- c("mu_alpha_gain", "mu_alpha_loss", "mu_kappa_gain", "mu_kappa_loss",
               "mu_alpha_fic_gain", "mu_alpha_fic_loss", "mu_beta", "sigma",
               "alpha_gain", "alpha_loss", "kappa_gain", "kappa_loss",
               "alpha_fic_gain", "alpha_fic_loss", "beta", "log_lik")

safe_name  <- function(g) gsub("[^A-Za-z0-9]+", "_", g)
fit_file   <- function(g) file.path(fit_dir, paste0(safe_name(g), ".rds"))
fit_exists <- function(g) file.exists(fit_file(g))

# Build the padded N x T Stan data for one group. Unused trailing cells are
# choice = -1 / outcome = 0 and are never read (the model loops only to Tsubj).
make_standata <- function(gd) {
  gd <- gd |>
    arrange(Rat, Start_date, Start_time, Trial) |>
    transmute(subjID = Rat, choice = as.integer(Lever_pressed),
              outcome = as.numeric(Reward))
  subjs <- unique(gd$subjID); N <- length(subjs)
  Tsubj <- as.integer(table(factor(gd$subjID, levels = subjs))); Tmax <- max(Tsubj)
  choice <- matrix(-1L, N, Tmax); outcome <- matrix(0, N, Tmax)
  for (i in seq_len(N)) {
    r <- gd[gd$subjID == subjs[i], ]
    choice[i,  seq_len(nrow(r))] <- r$choice
    outcome[i, seq_len(nrow(r))] <- r$outcome
  }
  list(subjs = subjs,
       standata = list(N = N, T = Tmax, Tsubj = Tsubj, choice = choice, outcome = outcome))
}

# Fit one group and save its result. First pass: cores = 1 (chains sequential)
# so many groups run at once; refit pass: one group with chains in parallel.
fit_one_group <- function(g, nchain = 4, cores = 1, adapt_delta = 0.95,
                          max_treedepth = 10, seed = 1000, force = FALSE) {
  out_file <- fit_file(g)
  if (!force && file.exists(out_file)) return(paste("skip:", g))

  res <- tryCatch({
    gd   <- trials_bayes[trials_bayes$group == g, ]
    sdat <- make_standata(gd)
    fit  <- sampling(prl_model, data = sdat$standata,
                     chains = nchain, iter = BASE_NITER, warmup = BASE_NWARMUP,
                     cores = cores, pars = keep_pars, init = "random",
                     refresh = 0, seed = seed,
                     control = list(adapt_delta = adapt_delta,
                                    max_treedepth = max_treedepth))

    smry    <- rstan::summary(fit)$summary
    ci_cols <- c("mean", "sd", "2.5%", "25%", "50%", "75%", "97.5%", "n_eff", "Rhat")

    grp_rows <- c("mu_alpha_gain", "mu_alpha_loss", "mu_kappa_gain", "mu_kappa_loss",
                  "mu_alpha_fic_gain", "mu_alpha_fic_loss", "mu_beta",
                  paste0("sigma[", 1:5, "]"))
    group_pars <- as.data.frame(smry[grp_rows, ci_cols, drop = FALSE])
    group_pars$parameter <- grp_rows

    sub_names <- c("alpha_gain", "alpha_loss", "kappa_gain", "kappa_loss",
                   "alpha_fic_gain", "alpha_fic_loss", "beta")
    sub_rows <- paste0(rep(sub_names, each = length(sdat$subjs)),
                       "[", rep(seq_along(sdat$subjs), times = length(sub_names)), "]")
    subject_pars <- as.data.frame(smry[sub_rows, ci_cols, drop = FALSE])
    subject_pars$parameter <- rep(sub_names, each = length(sdat$subjs))
    subject_pars$Rat       <- rep(sdat$subjs, times = length(sub_names))

    diagnostics <- list(
      max_Rhat = max(smry[, "Rhat"], na.rm = TRUE),
      min_neff = min(smry[, "n_eff"], na.rm = TRUE),
      n_divergent = sum(vapply(get_sampler_params(fit, inc_warmup = FALSE),
                               function(x) sum(x[, "divergent__"]), numeric(1))),
      n_subj = sdat$standata$N, Tmax = sdat$standata$T, n_trials = nrow(gd),
      nchain = nchain, adapt_delta = adapt_delta)

    # Every group is a single Phenotype x Stress x Treatment cell, so row 1 holds
    # all design factors.
    meta <- data.frame(
      drug       = gd$drug[1],
      stado      = gd$stado[1],
      Experiment = gd$Experiment[1],
      Phenotype  = gd$Phenotype[1],
      Stress     = gd$Stress[1],
      Treatment  = gd$Treatment[1],
      stringsAsFactors = FALSE)

    saveRDS(list(group = g, meta = meta, subjs = sdat$subjs,
                 group_pars = group_pars, subject_pars = subject_pars,
                 diagnostics = diagnostics,
                 log_lik = rstan::extract(fit, pars = "log_lik")$log_lik),
            out_file)
    sprintf("done: %s | maxRhat %.3f | div %d",
            g, diagnostics$max_Rhat, diagnostics$n_divergent)
  }, error = function(e) paste("ERROR:", g, "-", conditionMessage(e)))

  cat(res, "\n")
  res
}

# -----------------------------------------------------------------------------
# 3. First pass: fit every group in resumable, time-boxed waves
# -----------------------------------------------------------------------------
# Each group is saved as soon as it finishes, so the pass is fully resumable: we
# stop launching new waves once BUDGET_HOURS of wall time has elapsed. Re-run
# run_first_pass() to continue. A wave blocks until its slowest group finishes.
BUDGET_HOURS <- 1

run_first_pass <- function(groups, budget_hours = BUDGET_HOURS) {
  start   <- Sys.time()
  elapsed <- function() as.numeric(difftime(Sys.time(), start, units = "hours"))
  repeat {
    pending <- groups[!vapply(groups, fit_exists, logical(1))]
    if (!length(pending)) { cat("All groups fitted.\n"); break }
    if (elapsed() >= budget_hours) {
      cat(sprintf("Budget %.1f h reached; %d groups remain -- re-run to continue.\n",
                  budget_hours, length(pending)))
      break
    }
    wave <- head(pending, N_WORKERS)
    cat(sprintf("[%.2f h] fitting %d groups (%d remaining)\n",
                elapsed(), length(wave), length(pending)))
    invisible(mclapply(
      wave,
      function(g) fit_one_group(g, nchain = 4, cores = 1,
                                seed = 1000 + match(g, group_order)),
      mc.cores = N_WORKERS, mc.preschedule = FALSE))
  }
}

run_first_pass(group_order)

# The refit pass, assembly, figures and statistics only run once every group is
# on disk. If the first pass ended early (budget reached), re-run to continue.
pending_after <- group_order[!vapply(group_order, fit_exists, logical(1))]
if (length(pending_after)) {
  cat(sprintf("First pass incomplete: %d group(s) remain -- re-run to continue.\n",
              length(pending_after)))
} else {

# -----------------------------------------------------------------------------
# 4. Refit non-converged groups
# -----------------------------------------------------------------------------
read_diag <- function() {
  files <- list.files(fit_dir, pattern = "\\.rds$", full.names = TRUE)
  bind_rows(lapply(files, function(f) {
    r <- readRDS(f)
    tibble(group = r$group, max_Rhat = r$diagnostics$max_Rhat,
           n_divergent = r$diagnostics$n_divergent)
  }))
}
flagged <- read_diag() |>
  filter(max_Rhat > 1.05 | n_divergent > 10) |>
  pull(group)
for (g in flagged) {
  fit_one_group(g, nchain = 6, cores = 6, adapt_delta = 0.99,
                max_treedepth = 12, seed = 7788 + match(g, flagged), force = TRUE)
}

# -----------------------------------------------------------------------------
# 5. Assemble and save combined outputs
# -----------------------------------------------------------------------------
res_all <- lapply(list.files(fit_dir, pattern = "\\.rds$", full.names = TRUE), readRDS)

group_level <- bind_rows(lapply(res_all, function(r)
  cbind(r$meta, r$group_pars, row.names = NULL)))
subject_level <- bind_rows(lapply(res_all, function(r)
  cbind(r$meta[rep(1, nrow(r$subject_pars)), ], r$subject_pars, row.names = NULL)))
bayes_diagnostics <- bind_rows(lapply(res_all, function(r)
  cbind(r$meta, as.data.frame(r$diagnostics), row.names = NULL)))

saveRDS(list(group_level = group_level, subject_level = subject_level,
             diagnostics = bayes_diagnostics), combined_rds)
write_xlsx(list(group_level = group_level, subject_level = subject_level,
                diagnostics = bayes_diagnostics), combined_xlsx)

cat("\nBayesian fits complete:", nrow(bayes_diagnostics), "groups | max R-hat",
    round(max(bayes_diagnostics$max_Rhat), 3), "| groups still R-hat>1.05:",
    sum(bayes_diagnostics$max_Rhat > 1.05), "\n")

# -----------------------------------------------------------------------------
# 6. Export every fitted parameter with 95% credible intervals
# -----------------------------------------------------------------------------
tidy_ci <- function(df) {
  df |>
    rename(ci_low = `2.5%`, ci_median = `50%`, ci_high = `97.5%`) |>
    select(any_of(c("drug", "stado", "Experiment", "Phenotype", "Stress",
                    "Treatment", "Rat", "parameter", "mean", "sd",
                    "ci_low", "ci_median", "ci_high", "n_eff", "Rhat")))
}
write_xlsx(
  list(group_parameters   = tidy_ci(group_level),
       subject_parameters = tidy_ci(subject_level),
       diagnostics        = bayes_diagnostics),
  params_xlsx)
cat("Wrote", params_xlsx, "(group- and subject-level parameters + 95% CIs)\n")

# =============================================================================
# PART B -- Summary figures (section 7)
# =============================================================================
# One bar chart per cohort x phase (citalopram A-D, sertraline A-C: seven
# figures), each PDF + SVG. Because every phase now has the same 16-cell design,
# all figures use the same layout: x-axis = phenotype, fill = phenotype x
# treatment (light Vehicle / dark Drug), dodged by stress x treatment, with
# stress drawn as the bar outline. Bars = mean of per-rat posterior means;
# whiskers = +/- 1 SEM; dots = individual rats. The four learning-rate panels
# share a fixed 0-1 y-axis; beta keeps a free scale.

fig_dir       <- "figures_16g"
fig_data_xlsx <- "PRL_szczury_figure_data_16g.xlsx"
dir.create(fig_dir, showWarnings = FALSE)

param_levels <- c(
  alpha_gain     = "alpha_gain\n(chosen, reward)",
  alpha_loss     = "alpha_loss\n(chosen, no reward)",
  alpha_fic_gain = "alpha_fic_gain\n(unchosen, reward)",
  alpha_fic_loss = "alpha_fic_loss\n(unchosen, no reward)",
  beta           = "beta\n(inverse temp)")

# Phenotype = hue, treatment = shade (light Vehicle / dark Drug).
pal <- c(
  "Pro-manic - Vehicle"      = "#F4A6A6", "Pro-manic - Drug"      = "#B4161B",
  "Irritable - Vehicle"      = "#F8CB8C", "Irritable - Drug"      = "#D07E00",
  "Dysthymic - Vehicle"      = "#A9CCE8", "Dysthymic - Drug"      = "#1F6FB2",
  "Pro-depressive - Vehicle" = "#AED8AE", "Pro-depressive - Drug" = "#2E8B3D")
stress_outline <- c("Handled" = "grey65", "Stressed" = "black")

# Per-rat values: one row per rat x parameter, design factors as ordered factors.
fig_data <- readRDS(combined_rds)$subject_level |>
  as_tibble() |>
  filter(parameter %in% names(param_levels)) |>
  mutate(
    Study      = if_else(drug == "citalopram", "Citalopram", "Sertraline"),
    Phase      = str_sub(Experiment, -1),
    Phenotype  = factor(Phenotype, levels = pheno_levels),
    Stress     = factor(Stress, levels = c("Handled", "Stressed")),
    Arm        = factor(if_else(Treatment == "Veh", "Vehicle", "Drug"),
                        levels = c("Vehicle", "Drug")),
    param_code = parameter,
    parameter  = factor(param_levels[parameter], levels = param_levels),
    pheno_arm  = factor(paste(Phenotype, Arm, sep = " - "), levels = names(pal))) |>
  filter(Phase %in% c("A", "B", "C", "D"))

# Per-group mean and SEM of the per-rat posterior means (bar height and whiskers).
fig_summary <- fig_data |>
  group_by(Study, Phase, parameter, param_code, Stress, Phenotype, Arm, pheno_arm) |>
  summarise(n = dplyr::n(), avg = mean(mean), sem = sd(mean) / sqrt(dplyr::n()),
            .groups = "drop") |>
  mutate(lo = avg - sem, hi = avg + sem)

# Pins the four alpha panels to a 0-1 y-axis (beta keeps its free scale).
blank_lims <- tibble(
  parameter = factor(rep(param_levels[1:4], each = 2), levels = param_levels),
  Phenotype = factor("Pro-manic", levels = pheno_levels),
  y = rep(c(0, 1), times = 4))

# Build one figure. Bars ordered Handled-Vehicle, Handled-Drug, Stressed-Vehicle,
# Stressed-Drug so vehicle/drug sit together within each stress level.
make_img <- function(study, phase) {
  dodge <- position_dodge(width = 0.8)
  ss <- filter(fig_summary, Study == study, Phase == phase)
  pp <- filter(fig_data,    Study == study, Phase == phase)

  lev <- c("Handled - Vehicle", "Handled - Drug", "Stressed - Vehicle", "Stressed - Drug")
  key <- function(d) factor(paste(d$Stress, d$Arm, sep = " - "), levels = lev)
  ss$grpk <- key(ss); pp$grpk <- key(pp)
  ngroups <- nrow(distinct(filter(ss, parameter == param_levels[1]),
                           Phenotype, Stress, Arm))

  ggplot(ss, aes(Phenotype, avg, fill = pheno_arm, group = grpk)) +
    geom_col(aes(color = Stress), position = dodge,
             width = 0.7, alpha = 0.9, linewidth = 0.6) +
    # individual per-rat posterior means (shape 21 so fill matches the bars)
    geom_point(data = pp, aes(Phenotype, mean, fill = pheno_arm, group = grpk),
               shape = 21, color = "grey20", stroke = 0.2,
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               size = 1.5, alpha = 0.9, inherit.aes = FALSE) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = dodge,
                  width = 0.3, linewidth = 0.5, color = "grey20") +
    geom_blank(data = blank_lims, aes(Phenotype, y), inherit.aes = FALSE) +
    scale_fill_manual(values = pal, name = "Phenotype - Treatment",
                      guide = guide_legend(nrow = 2)) +
    scale_color_manual(values = stress_outline, name = "Stress",
                       guide = guide_legend(override.aes = list(fill = "white"))) +
    facet_wrap(~parameter, scales = "free_y", nrow = 2) +
    labs(x = NULL, y = "Per-rat posterior mean",
         title = paste0(study, " - Phase ", phase, " (", ngroups, " groups)"),
         subtitle = "bar = mean; whiskers = +/- 1 SEM; dots = individual rats") +
    theme_classic(base_size = 12) +
    theme(
      legend.position   = "top",
      axis.text.x       = element_text(angle = 20, hjust = 1),
      axis.line         = element_line(linewidth = 0.5, colour = "black"),
      axis.ticks        = element_line(colour = "black"),
      axis.ticks.length = unit(4, "pt"),
      strip.background  = element_blank(),
      strip.text        = element_text(face = "bold"))
}

# Citalopram has phases A-D, sertraline A-C. All figures are 16 bars wide.
study_phases <- list(Citalopram = c("A", "B", "C", "D"),
                     Sertraline = c("A", "B", "C"))
n_figs <- 0
for (study in names(study_phases)) {
  for (phase in study_phases[[study]]) {
    plot <- make_img(study, phase)
    stem <- file.path(fig_dir, sprintf("params_%s_phase%s", tolower(study), phase))
    for (ext in c("pdf", "svg"))
      ggsave(paste0(stem, ".", ext), plot, width = 12, height = 7)
    n_figs <- n_figs + 1
  }
}

write_xlsx(
  list(
    figure_data = fig_data |>
      transmute(Study, Phase, Phenotype, Stress, Treatment, Arm, Rat,
                parameter = param_code, mean,
                ci_low = `2.5%`, ci_high = `97.5%`, sd, n_eff, Rhat),
    mean_sem = fig_summary |>
      transmute(Study, Phase, Phenotype, Stress, Arm,
                parameter = param_code, n, mean = avg, sem, lo, hi)),
  fig_data_xlsx)
cat("Wrote", n_figs, "figures (PDF + SVG) to", fig_dir, "/ and", fig_data_xlsx, "\n")

# =============================================================================
# PART C -- Frequentist analysis of the citalopram posterior means
# =============================================================================
# Citalopram only. Every phase now uses the full three-way factorial model
# (Phenotype x Stress x Treatment) followed by TukeyHSD. See the caveat at the
# top of this file: in phases A/B the stress/treatment splits describe the
# eventual assignment, not an applied manipulation.
#
# ASSUMPTIONS: each ANOVA reports Shapiro (residual normality) and Fligner
# (variance homogeneity) p-values. Where these are < 0.05 the parametric
# assumptions are violated; a rank-based alternative (e.g. Scheirer-Ray-Hare)
# would be more defensible there.

anova_xlsx <- "PRL_citalopram_parametric_ANOVA_16g.xlsx"
tukey_xlsx <- "PRL_citalopram_TukeyHSD_16g.xlsx"

pars <- c("alpha_gain", "alpha_loss", "alpha_fic_gain", "alpha_fic_loss", "beta")

sl <- readRDS(combined_rds)$subject_level |>
  as_tibble() |>
  filter(drug == "citalopram", parameter %in% pars) |>
  mutate(
    Phase     = str_sub(Experiment, -1),
    Phenotype = factor(Phenotype, pheno_levels),
    Stress    = factor(Stress, c("Handled", "Stressed")),
    Treatment = factor(if_else(Treatment == "Veh", "Vehicle", "Cit"), c("Vehicle", "Cit")),
    parameter = factor(parameter, pars),
    value     = mean)

stars <- function(p) as.character(cut(p, c(-Inf, .001, .01, .05, .1, Inf),
                                      c("***", "**", "*", ".", "")))

# -----------------------------------------------------------------------------
# 8. Type II factorial ANOVA per phase (three-way in every phase)
# -----------------------------------------------------------------------------
# Type II sums of squares via nested model comparison: each term is tested
# against the model holding all terms that do not contain it. peta2 = partial
# eta-squared; shapiro_p / fligner_p check the full model.
type2 <- function(df, factors) {
  ft <- attr(terms(reformulate(paste(factors, collapse = "*"))), "term.labels")
  tv <- strsplit(ft, ":")
  mfull  <- lm(reformulate(ft, "value"), df)
  ss_res <- sum(residuals(mfull)^2)
  shp <- tryCatch(shapiro.test(residuals(mfull))$p.value, error = function(e) NA)
  flg <- tryCatch(fligner.test(value ~ interaction(df[factors]), df)$p.value,
                  error = function(e) NA)
  res <- bind_rows(lapply(seq_along(ft), function(i) {
    ti <- tv[[i]]
    contains <- vapply(tv, function(tj) all(ti %in% tj), logical(1))
    base <- ft[!contains]
    f0 <- if (length(base)) reformulate(base, "value") else value ~ 1
    a  <- anova(lm(f0, df), lm(reformulate(c(base, ft[i]), "value"), df))
    ss <- a$`Sum of Sq`[2]
    tibble(term = ft[i], df = a$Df[2], `F` = a$F[2], p = a$`Pr(>F)`[2],
           peta2 = ss / (ss + ss_res))
  }))
  res$shapiro_p <- shp; res$fligner_p <- flg; res
}

# Run every parameter for one phase, Holm-adjusting p across parameters per term.
run_phase <- function(ph, factors) {
  sl |>
    filter(Phase == ph) |>
    group_by(parameter) |>
    group_modify(~type2(.x, factors)) |>
    ungroup() |>
    group_by(term) |>
    mutate(p_holm = p.adjust(p, "holm")) |>
    ungroup()
}

three_way <- c("Phenotype", "Stress", "Treatment")
statA <- run_phase("A", three_way)
statB <- run_phase("B", three_way)
statC <- run_phase("C", three_way)
statD <- run_phase("D", three_way)

fmt_anova <- function(d) {
  d |>
    mutate(across(c(`F`, peta2, shapiro_p, fligner_p), ~signif(., 3)),
           p = signif(p, 3), p_holm = signif(p_holm, 3), sig = stars(p_holm))
}
write_xlsx(
  list(phaseA_3way = fmt_anova(statA),
       phaseB_3way = fmt_anova(statB),
       phaseC_3way = fmt_anova(statC),
       phaseD_3way = fmt_anova(statD)),
  anova_xlsx)
cat("Wrote", anova_xlsx, "(Type II factorial ANOVA + assumption checks)\n")

# -----------------------------------------------------------------------------
# 9. TukeyHSD post-hoc comparisons per phase
# -----------------------------------------------------------------------------
tukey_phase <- function(ph, factors) {
  rhs <- paste(factors, collapse = "*")
  sl |>
    filter(Phase == ph) |>
    group_by(parameter) |>
    group_modify(~{
      fit <- aov(reformulate(rhs, "value"), data = droplevels(.x))
      th  <- TukeyHSD(fit)
      bind_rows(lapply(names(th), function(term) {
        m <- as.data.frame(th[[term]])
        tibble(term = term, comparison = rownames(m),
               diff = m$diff, lwr = m$lwr, upr = m$upr, p_adj = m$`p adj`)
      }))
    }) |>
    ungroup()
}

tukA <- tukey_phase("A", three_way)
tukB <- tukey_phase("B", three_way)
tukC <- tukey_phase("C", three_way)
tukD <- tukey_phase("D", three_way)

fmt_tukey <- function(d) {
  d |>
    mutate(across(c(diff, lwr, upr), ~signif(., 3)),
           p_adj = signif(p_adj, 3), sig = stars(p_adj))
}
write_xlsx(
  list(phaseA = fmt_tukey(tukA),
       phaseB = fmt_tukey(tukB),
       phaseC = fmt_tukey(tukC),
       phaseD = fmt_tukey(tukD)),
  tukey_xlsx)
cat("Wrote", tukey_xlsx, "(TukeyHSD post-hoc comparisons)\n")

}  # end: refit + assembly + figures + stats (runs only when first pass complete)
# =============================================================================
