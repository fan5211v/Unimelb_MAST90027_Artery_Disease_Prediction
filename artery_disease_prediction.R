# ======================================================================
# Artery Disease Prediction

# ======================================================================

# ======================================================================
# Task 0: Settings
# ======================================================================

# Libraries
library(nnet)

# Constants
set.seed(90027)
vars   = c("age", "gender", "diabetes", "ever_smoked", "pvd", "cvd")
groups = c("RA0_ITA0", "RA0_ITA1", "RA1_ITA0", "RA1_ITA1")
n_rep  = 20
n_fold = 5

# ======================================================================
# Task 1: Data Loading
# ======================================================================

# Each row is one patient. `ra` indicates medial calcification of the radial artery, and `ita` indicates intimal abnormality of the internal thoracic artery. The four groups are the combinations of the two outcomes.

load_data = function(path) {
  df = read.csv(path)
  df$group = factor(paste0("RA", df$ra, "_ITA", df$ita), levels = groups)
  return(df)
}

df = load_data("data/artery.csv")
str(df)
print(paste("Missing values:", sum(is.na(df))))

# ======================================================================
# Task 2: Exploration
# ======================================================================

# ---- Task 2.1: The four groups -----------------------------------------

tab_group = table(RA = df$ra, ITA = df$ita)
test_fisher = fisher.test(tab_group)

print(tab_group)
print(paste("Proportion of the largest group:", round(max(table(df$group)) / nrow(df), 3)))
print(paste("Odds ratio between RA and ITA:", round(test_fisher$estimate, 3)))
print(paste("95% CI:", round(test_fisher$conf.int[1], 3), "to", round(test_fisher$conf.int[2], 3)))
print(paste("Fisher's exact test p-value:", round(test_fisher$p.value, 3)))

# The two outcomes are not associated with each other, so there is no sign that one artery's disease tells us about the other. Only 14 patients have RA calcification, and the group `RA1_ITA0` has 4 patients.

# ---- Task 2.2: The explanatory variables in each group -----------------

tab_var = aggregate(df[, vars], by = list(group = df$group), FUN = mean)
tab_var$n = as.vector(table(df$group))
tab_var[, 2:7] = round(tab_var[, 2:7], 3)
tab_var[, "age"] = round(aggregate(age ~ group, df, mean)$age, 1)

print(tab_var)

plot_groups = function(df) {
  par(mfrow = c(1, 2))
  col_group = c("grey80", "lightblue", "orange", "tomato")

  barplot(table(df$group), col = col_group, main = "Patients in each group", ylab = "Number of patients", las = 1, cex.names = 0.7)
  boxplot(age ~ group, data = df, col = col_group, main = "Age in each group", xlab = "", ylab = "Age", las = 1, cex.axis = 0.7)
  par(mfrow = c(1, 1))
}

plot_groups(df)

# ======================================================================
# Task 3: Association with Each Outcome
# ======================================================================

# Because the two outcomes are not associated, we first model each of them with a logistic regression on the six variables. Note that there are only 14 events for `ra`, which is about two events per variable, so the estimates for `ra` are unstable.

calc_formula = function(y, vars) {
  if (length(vars) == 0) vars = "1"
  return(reformulate(vars, response = y))
}

fit_glm = function(y, vars, df) {
  return(suppressWarnings(glm(calc_formula(y, vars), family = binomial, data = df)))
}

fit_ra  = fit_glm("ra", vars, df)
fit_ita = fit_glm("ita", vars, df)

print(summary(fit_ra)$coefficients)
print(summary(fit_ita)$coefficients)

# ---- Task 3.1: Likelihood ratio tests ----------------------------------

calc_lrt = function(fit) {
  tab = drop1(fit, test = "LRT")[-1, ]
  return(data.frame(variable = rownames(tab), LRT = round(tab$LRT, 3), p = round(tab[, "Pr(>Chi)"], 4)))
}

lrt_ra  = calc_lrt(fit_ra)
lrt_ita = calc_lrt(fit_ita)

print(lrt_ra)
print(lrt_ita)

# ---- Task 3.2: Odds ratios ---------------------------------------------

# Age is measured in 10 years. The confidence intervals are based on the profile likelihood.

calc_or = function(fit) {
  coefs = coef(fit)[-1]
  cis   = suppressMessages(confint(fit))[-1, ]
  scale = ifelse(names(coefs) == "age", 10, 1)
  tab   = data.frame(OR = exp(coefs * scale), lower = exp(cis[, 1] * scale), upper = exp(cis[, 2] * scale))
  return(round(tab, 3))
}

or_ra  = calc_or(fit_ra)
or_ita = calc_or(fit_ita)

print(or_ra)
print(or_ita)

plot_or = function(or_ra, or_ita) {
  par(mfrow = c(1, 2), mar = c(4, 7, 3, 1))
  for (i in 1:2) {
    tab = list(or_ra, or_ita)[[i]]
    n   = nrow(tab)
    plot(tab$OR, n:1, log = "x", xlim = c(0.01, 100), ylim = c(0.5, n + 0.5), pch = 19, xaxt = "n", yaxt = "n",
         xlab = "Odds ratio (log scale)", ylab = "", main = c("RA medial calcification", "ITA intimal abnormality")[i])
    segments(tab$lower, n:1, tab$upper, n:1)
    abline(v = 1, lty = 2)
    axis(1, at = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100"))
    axis(2, at = n:1, labels = c("age (10 years)", rownames(tab)[-1]), las = 1)
  }
  par(mfrow = c(1, 1))
}

plot_or(or_ra, or_ita)

# For `ra`, age and diabetes are associated with calcification, and the other variables show nothing. For `ita`, no variable is significant at the 5% level, and the intervals are wide.

# ======================================================================
# Task 4: Prediction Methods
# ======================================================================

# We compare five ways to predict the group of a patient. All of them are scored on patients that were not used to fit them.
# - **Baseline:** Every patient gets the proportions of the four groups in the training data.
# - **Two logistic models:** Fit `ra` and `ita` separately and multiply the probabilities. This is justified by Task 2.1.
# - **Two logistic models with selection:** The same, but each model is reduced by backward selection with AIC.
# - **Multinomial model:** One model for the four groups.
# - **Multinomial model with selection:** The same, with backward selection with AIC.
# Selection is repeated inside every training set, otherwise the evaluation would be too optimistic.

calc_backward = function(fit_fun, vars) {
  best = AIC(fit_fun(vars))
  repeat {
    if (length(vars) == 0) break
    aics = sapply(vars, function(v) AIC(fit_fun(setdiff(vars, v))))
    if (min(aics) >= best) break
    best = min(aics)
    vars = setdiff(vars, vars[which.min(aics)])
  }
  return(vars)
}

fit_multi = function(vars, df) {
  return(multinom(calc_formula("group", vars), data = df, trace = FALSE, maxit = 500))
}

predict_baseline = function(train, test) {
  prob = matrix(rep(prop.table(table(train$group)), each = nrow(test)), nrow(test), 4)
  return(prob)
}

predict_logit = function(train, test, select) {
  vars_ra  = vars
  vars_ita = vars
  if (select) {
    vars_ra  = calc_backward(function(v) fit_glm("ra", v, train), vars)
    vars_ita = calc_backward(function(v) fit_glm("ita", v, train), vars)
  }
  p_ra  = predict(fit_glm("ra", vars_ra, train), test, type = "response")
  p_ita = predict(fit_glm("ita", vars_ita, train), test, type = "response")
  return(cbind((1 - p_ra) * (1 - p_ita), (1 - p_ra) * p_ita, p_ra * (1 - p_ita), p_ra * p_ita))
}

predict_multi = function(train, test, select) {
  vars_m = vars
  if (select) vars_m = calc_backward(function(v) fit_multi(v, train), vars)
  prob = predict(fit_multi(vars_m, train), test, type = "probs")
  return(matrix(prob, nrow = nrow(test)))
}

methods = list(
  "Baseline"                          = function(train, test) predict_baseline(train, test),
  "Two logistic models"               = function(train, test) predict_logit(train, test, FALSE),
  "Two logistic models + selection"   = function(train, test) predict_logit(train, test, TRUE),
  "Multinomial model"                 = function(train, test) predict_multi(train, test, FALSE),
  "Multinomial model + selection"     = function(train, test) predict_multi(train, test, TRUE)
)

# ---- Task 4.1: Evaluation measures -------------------------------------

# Accuracy is the proportion of patients whose most likely group is the true group. It is compared with the baseline, which always predicts the largest group. Because accuracy ignores how confident a prediction is, we also use the log loss (lower is better), with probabilities of at least 0.001. For each outcome we also report the area under the ROC curve (AUC), computed from the marginal probability of the outcome.

calc_folds = function(group, k) {
  folds = rep(NA, length(group))
  for (g in levels(group)) {
    idx        = which(group == g)
    idx        = idx[sample(length(idx))]
    folds[idx] = rep(sample(1:k), length.out = length(idx))
  }
  return(folds)
}

calc_auc = function(score, y) {
  n1 = sum(y == 1)
  n0 = sum(y == 0)
  return((sum(rank(score)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0))
}

calc_log_loss = function(prob, group) {
  p = pmax(prob[cbind(1:nrow(prob), as.integer(group))], 0.001)
  return(-mean(log(p)))
}

# ---- Task 4.2: Repeated cross validation -------------------------------

# Stratified 5-fold cross validation is repeated 20 times, because with 110 patients a single split depends heavily on the random choice.

calc_cv = function(method, df, n_rep, n_fold) {
  res  = data.frame()
  conf = matrix(0, 4, 4, dimnames = list(actual = groups, predicted = groups))
  for (r in 1:n_rep) {
    folds = calc_folds(df$group, n_fold)
    prob  = matrix(NA, nrow(df), 4)
    for (k in 1:n_fold) {
      prob[folds == k, ] = method(df[folds != k, ], df[folds == k, ])
    }
    pred = factor(groups[max.col(prob, ties.method = "first")], levels = groups)
    res  = rbind(res, data.frame(accuracy = mean(pred == df$group),
                                 log_loss = calc_log_loss(prob, df$group),
                                 auc_ra   = calc_auc(prob[, 3] + prob[, 4], df$ra),
                                 auc_ita  = calc_auc(prob[, 2] + prob[, 4], df$ita)))
    conf = conf + table(actual = df$group, predicted = pred)
  }
  return(list(res = res, conf = conf / n_rep))
}

cv = lapply(methods, calc_cv, df = df, n_rep = n_rep, n_fold = n_fold)

# ======================================================================
# Task 5: Comparison of the Methods
# ======================================================================

tab_cv = t(sapply(cv, function(x) colMeans(x$res)))
tab_sd = t(sapply(cv, function(x) apply(x$res, 2, sd)))

print(round(tab_cv, 3))
print(round(tab_sd, 3))

plot_cv = function(cv) {
  par(mfrow = c(1, 2), mar = c(4, 15, 3, 1))
  names_cv = rev(names(cv))
  col_cv   = rev(c("grey80", "lightblue", "lightblue", "orange", "orange"))

  boxplot(lapply(rev(cv), function(x) x$res$accuracy), horizontal = TRUE, names = names_cv, col = col_cv,
          las = 1, xlab = "Accuracy", main = "Accuracy")
  boxplot(lapply(rev(cv), function(x) x$res$log_loss), horizontal = TRUE, names = names_cv, col = col_cv,
          las = 1, xlab = "Log loss", main = "Log loss")
  par(mfrow = c(1, 1))
}

plot_cv(cv)

# ---- Task 5.1: Which groups are predicted ------------------------------

# The table shows the average number of patients in each (actual group, predicted group) pair over the 20 repetitions.

print(round(cv[["Two logistic models"]]$conf, 1))
print(round(cv[["Multinomial model"]]$conf, 1))

fit_pred   = predict_logit(df, df, FALSE)
pred_group = groups[max.col(fit_pred, ties.method = "first")]

print(table(factor(pred_group, levels = groups)))
print(paste("Highest probability of RA calcification:", round(max(fit_pred[, 3] + fit_pred[, 4]), 3)))
print(paste("Highest probability of an RA1 group:", round(max(fit_pred[, 3:4]), 3)))

# ---- Task 5.2: Apparent and cross validated AUC ------------------------

# The AUC of the two logistic models on the patients they were fitted to is much higher than the cross validated AUC, which shows how much of the association is lost when predicting new patients.

p_ra  = fit_pred[, 3] + fit_pred[, 4]
p_ita = fit_pred[, 2] + fit_pred[, 4]

tab_auc = data.frame(
  outcome   = c("RA calcification", "ITA abnormality"),
  apparent  = round(c(calc_auc(p_ra, df$ra), calc_auc(p_ita, df$ita)), 3),
  cross_val = round(unlist(tab_cv["Two logistic models", c("auc_ra", "auc_ita")]), 3),
  row.names = NULL
)

print(tab_auc)
