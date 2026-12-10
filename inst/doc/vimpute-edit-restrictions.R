## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", eval = FALSE)

## ----example-data-------------------------------------------------------------
# library(VIM)
# data(lse_synthetic, package = "VIM")
# cols <- c("turnover_total", "turnover_domestic", "turnover_exports", "onace_section")
# business <- lse_synthetic[seq_len(100), cols]
# business[cols[1:3]] <- lapply(business[cols[1:3]], as.numeric)
# business$turnover_total[1:10] <- NA_real_
# business$turnover_domestic[5:15] <- NA_real_
# business$turnover_exports[8:18] <- NA_real_
# final_rules <- validate::validator(
#   accounting = turnover_total == turnover_domestic + turnover_exports,
#   turnover_total >= 0,
#   turnover_domestic >= 0,
#   turnover_exports >= 0
# )

## ----ranger-------------------------------------------------------------------
# rf <- vimpute(business, method = "ranger", edit_rules = final_rules,
#   learner_params = list(ranger = list(num.trees = 100L)),
#   sequential = FALSE, uncert = "none", seed = 1)

## ----xgboost------------------------------------------------------------------
# boost <- vimpute(business, method = "xgboost", edit_rules = final_rules,
#   learner_params = list(xgboost = list(nrounds = 30L)),
#   sequential = TRUE, nseq = 3L, uncert = "none", seed = 1)

## ----tabicl-------------------------------------------------------------------
# tab <- vimpute(business, method = "tabicl2", edit_rules = final_rules,
#   learner_params = list(tabicl2 = list(finetune = FALSE, device = "cpu")),
#   sequential = FALSE, uncert = "none", seed = 1)

## ----mixed--------------------------------------------------------------------
# model_rules <- validate::validator(turnover_total >= 0)
# mixed <- vimpute(business,
#   method = list(turnover_total = "restricted", turnover_domestic = "ranger",
#                 turnover_exports = "tabicl2"),
#   learner_params = list(
#     turnover_total = list(rules = model_rules),
#     turnover_domestic = list(num.trees = 100L),
#     turnover_exports = list(device = "cpu", finetune = FALSE)),
#   edit_rules = final_rules,
#   edit_control = vimpute_edit_control(weights = "scaled"),
#   sequential = TRUE, nseq = 3L, uncert = "none", seed = 1)

## ----minimal-example, message=FALSE, warning=FALSE----------------------------
# library(VIM)
# 
# small_data <- data.frame(
#   y = c(1, 2, NA),
#   x = c(1, 2, 3)
# )
# 
# rules <- validate::validator(y >= 4)
# 
# small_imp <- vimpute(
#   small_data,
#   method = list(y = "restricted"),
#   pmm = FALSE,
#   sequential = FALSE,
#   learner_params = list(
#     restricted = list(
#       rules = rules,
#       save_optimization_problem = TRUE
#     )
#   )
# )
# 
# small_imp

## ----minimal-check------------------------------------------------------------
# all(validate::values(validate::confront(
#   small_imp[small_imp$y_imp, , drop = FALSE], rules
# )))
# 
# names(attr(small_imp, "restricted_optimization_problems"))

## ----independent-rules--------------------------------------------------------
# d <- data.frame(y = c(1, 2, NA_real_), x = c(1, 2, 3))
# model_rules <- validate::validator(y >= 4)
# final_rules <- validate::validator(if (x > 2) y <= 3)
# result <- vimpute(d, method = "restricted",
#   learner_params = list(restricted = list(rules = model_rules,
#     save_optimization_problem = TRUE)),
#   edit_rules = final_rules,
#   edit_control = list(save_optimization_problem = TRUE),
#   sequential = FALSE, uncert = "none")

## ----interval-rules, message=FALSE, warning=FALSE-----------------------------
# set.seed(42)
# n <- 100L
# 
# bounded_data <- data.frame(
#   x1 = stats::runif(n, 0, 10),
#   x2 = stats::runif(n, -2, 2)
# )
# bounded_data$amount <- 20 + 1.5 * bounded_data$x1 - 0.75 * bounded_data$x2
# bounded_data$lower <- bounded_data$amount - 0.5
# bounded_data$upper <- bounded_data$amount + 0.5
# bounded_data <- bounded_data[, c("amount", "x1", "x2", "lower", "upper")]
# 
# missing_idx <- sample.int(n, 20L)
# bounded_missing <- bounded_data
# bounded_missing$amount[missing_idx] <- NA_real_
# 
# bounded_rules <- validate::validator(
#   amount >= lower,
#   amount <= upper,
#   amount >= 0,
#   lower <= upper
# )
# 
# bounded_imp <- vimpute(
#   bounded_missing,
#   method = list(amount = "restricted"),
#   pmm = FALSE,
#   sequential = FALSE,
#   edit_rules = bounded_rules,
#   learner_params = list(amount = list(rules = bounded_rules))
# )
# 
# head(bounded_imp[bounded_imp$amount_imp, c("amount", "lower", "upper")])

## ----interval-check-----------------------------------------------------------
# completed <- as.data.frame(bounded_imp)[, names(bounded_data), drop = FALSE]
# 
# sum(bounded_imp$amount_imp)
# all(validate::values(validate::confront(completed, bounded_rules)))

## ----conditional-rules, message=FALSE, warning=FALSE--------------------------
# categorical_data <- bounded_missing
# categorical_data$c1 <- factor(rep(c("A", "B", "C"), length.out = n))
# categorical_data$c2 <- factor(rep(c("B", "C", "A"), length.out = n))
# categorical_data$c3 <- factor(rep(c("C", "A", "B"), length.out = n))
# 
# conditional_rules <- validate::validator(
#   amount >= lower,
#   amount <= upper,
#   amount >= 0,
#   lower <= upper,
#   (c1 == "A") + (c2 == "A") + (c3 == "A") <= 2,
#   if (c1 == "A") amount >= 2
# )
# 
# # The categorical count rule concerns only observed, fixed predictors.
# fixed_category_rules <- validate::validator(
#   (c1 == "A") + (c2 == "A") + (c3 == "A") <= 2
# )
# stopifnot(all(validate::values(validate::confront(
#   categorical_data, fixed_category_rules
# ))))
# conditional_final_rules <- validate::validator(
#   amount >= lower,
#   amount <= upper,
#   amount >= 0,
#   lower <= upper,
#   if (c1 == "A") amount >= 2
# )
# 
# categorical_imp <- vimpute(
#   categorical_data,
#   method = list(amount = "restricted"),
#   pmm = FALSE,
#   sequential = FALSE,
#   edit_rules = conditional_final_rules,
#   learner_params = list(amount = list(rules = conditional_rules))
# )
# 
# all(validate::values(validate::confront(categorical_imp, conditional_rules)))

## ----formula-control, message=FALSE, warning=FALSE----------------------------
# n_formula <- 80L
# formula_data <- data.frame(
#   y = 10 + 2 * seq_len(n_formula),
#   x_signal = seq_len(n_formula),
#   x_noise = 10 + 2 * seq_len(n_formula),
#   lower = 0,
#   upper = 200
# )
# 
# formula_missing_idx <- c(12L, 24L, 36L)
# expected_y <- formula_data$y[formula_missing_idx]
# formula_data$y[formula_missing_idx] <- NA_real_
# formula_data$x_noise[formula_missing_idx] <- -1000
# 
# formula_rules <- validate::validator(y >= lower, y <= upper, lower <= upper)
# 
# formula_imp <- vimpute(
#   formula_data,
#   method = list(y = "restricted"),
#   formula = list(y = y ~ x_signal),
#   pmm = FALSE,
#   sequential = FALSE,
#   edit_rules = formula_rules,
#   learner_params = list(y = list(rules = formula_rules))
# )
# 
# formula_imp[formula_missing_idx, c("y", "x_signal", "x_noise", "y_imp")]
# max(abs(formula_imp$y[formula_missing_idx] - expected_y))

## ----robust-restricted, message=FALSE, warning=FALSE--------------------------
# robust_rules <- validate::validator(y >= 0)
# 
# outlier_data <- data.frame(
#   x = 0:21,
#   y = 1 + 2 * (0:21)
# )
# outlier_data$y[21L] <- 500
# outlier_data$y[22L] <- NA_real_
# 
# ordinary_imp <- vimpute(
#   outlier_data,
#   method = list(y = "restricted"),
#   formula = list(y = y ~ x),
#   pmm = FALSE,
#   sequential = FALSE,
#   edit_rules = robust_rules,
#   learner_params = list(y = list(rules = robust_rules))
# )
# 
# robust_imp <- vimpute(
#   outlier_data,
#   method = list(y = "restricted"),
#   formula = list(y = y ~ x),
#   pmm = FALSE,
#   sequential = FALSE,
#   edit_rules = robust_rules,
#   learner_params = list(y = list(
#     rules = robust_rules,
#     robust = TRUE,
#     huber_k = 1.345
#   ))
# )
# 
# c(
#   ordinary = ordinary_imp$y[22L],
#   robust = robust_imp$y[22L],
#   expected_without_outlier = 43
# )

## ----lse-example, message=FALSE, warning=FALSE--------------------------------
# data("lse_synthetic", package = "VIM")
# data("lse_synthetic_rules", package = "VIM")
# 
# lse_rules <- validate::validator(.data = lse_synthetic_rules$edit)
# 
# numeric_cols <- c(
#   "persons_employed",
#   "employees_paid",
#   "self_employed",
#   "employees_male",
#   "employees_female",
#   "employees_blue_collar",
#   "employees_white_collar",
#   "apprentices",
#   "marginal_employees",
#   "turnover_total",
#   "turnover_domestic",
#   "turnover_exports",
#   "e_commerce_turnover",
#   "material_costs",
#   "purchased_services",
#   "rents_leasing",
#   "other_operating_expense",
#   "intermediate_consumption",
#   "gross_value_added",
#   "personnel_costs",
#   "wages_salaries",
#   "social_security_costs",
#   "other_personnel_costs",
#   "gross_operating_surplus",
#   "investments_tangible",
#   "investment_machinery",
#   "investment_buildings",
#   "investment_software"
# )
# 
# edit_cols <- c(
#   "reporting_year",
#   "onace_section",
#   "onace_group",
#   "nuts2",
#   "data_source",
#   "survey_mode",
#   "employment_size_class",
#   "turnover_size_class",
#   numeric_cols
# )
# 
# lse_complete <- lse_synthetic[seq_len(80L), edit_cols]
# 
# missing_map <- list(
#   turnover_total = c(2L, 15L),
#   intermediate_consumption = c(13L, 18L),
#   gross_value_added = c(24L, 31L),
#   personnel_costs = c(39L, 45L),
#   investments_tangible = c(52L, 60L)
# )
# 
# lse_missing <- lse_complete
# for (var in names(missing_map)) {
#   lse_missing[missing_map[[var]], var] <- NA_real_
# }
# 
# restricted_formulas <- setNames(
#   lapply(names(missing_map), function(var) {
#     stats::reformulate(setdiff(numeric_cols, var), response = var)
#   }),
#   names(missing_map)
# )
# 
# lse_imp <- vimpute(
#   lse_missing,
#   method = "restricted",
#   formula = restricted_formulas,
#   pmm = FALSE,
#   sequential = FALSE,
#   learner_params = list(
#     restricted = list(
#       rules = lse_rules,
#       save_optimization_problem = TRUE
#     )
#   )
# )
# 
# lse_completed <- as.data.frame(lse_imp)[, edit_cols, drop = FALSE]
# 
# sum(as.data.frame(lse_imp)[paste0(names(missing_map), "_imp")])
# all(validate::values(validate::confront(lse_completed, lse_rules)))
# sort(names(attr(lse_imp, "restricted_optimization_problems")))

## ----lse-linked-mask----------------------------------------------------------
# targets <- c("turnover_total", "intermediate_consumption", "personnel_costs")
# original <- lse_synthetic[seq_len(10000L), edit_cols]
# set.seed(20260630)
# rows <- sample.int(nrow(original), 600L)[seq_len(200L)]
# masked <- original
# masked[rows, targets] <- NA_real_

## ----lse-linked-restricted----------------------------------------------------
# fit_restricted <- function(per_observation) {
#   vimpute(
#     masked, method = "restricted", formula = restricted_formulas[targets],
#     pmm = FALSE, sequential = FALSE,
#     learner_params = list(restricted = list(
#       rules = lse_rules, per_observation = per_observation
#     ))
#   )
# }
# tryCatch(fit_restricted(FALSE), error = conditionMessage)
# row_fit <- fit_restricted(TRUE)

## ----lse-linked-ranger--------------------------------------------------------
# forest_fit <- vimpute(
#   masked, method = "ranger", edit_rules = lse_rules,
#   learner_params = list(ranger = list(num.trees = 15L, num.threads = 1L)),
#   pmm = FALSE, sequential = FALSE, seed = 8
# )

## ----lse-linked-checks--------------------------------------------------------
# for (fit in list(row_fit, forest_fit)) {
#   completed <- as.data.frame(fit)
#   for (v in targets) {
#     stopifnot(
#       identical(which(completed[[paste0(v, "_imp")]]), sort(rows)),
#       isTRUE(all.equal(completed[[v]][rows], original[[v]][rows], tolerance = 1e-7))
#     )
#   }
#   checks <- validate::values(validate::confront(completed[edit_cols], lse_rules))
#   stopifnot(identical(dim(checks), c(10000L, 92L)), all(checks))
# }

## ----control------------------------------------------------------------------
# control <- vimpute_edit_control(
#   weights = c(turnover_total = 1, turnover_domestic = 2, turnover_exports = 2),
#   tolerance = 1e-6, on_infeasible = "error",
#   save_optimization_problem = TRUE
# )

## ----multiple-imputation------------------------------------------------------
# mi <- vimpute(business, method = "ranger", edit_rules = validate::validator(
#     turnover_total == turnover_domestic + turnover_exports,
#     turnover_domestic >= 0, turnover_exports >= 0),
#   m = 5L, boot = TRUE, uncert = "normalerror", seed = 7)
# completed <- vim_complete(mi, 1)
# attr(completed, "edit_diagnostics")

## ----diagnostics--------------------------------------------------------------
# attr(result, "edit_diagnostics")
# attr(result, "edit_optimization_problems")[[1]][[1]]
# attr(result, "restricted_optimization_problems")

