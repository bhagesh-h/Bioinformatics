#' ---
#' title: "Module 49 - Curves, qPCR and derived quantities"
#' output: html_notebook
#' ---
#'

#' # Module 49: Curves, qPCR and derived quantities
#'
#' **Curriculum link:** Topic 49, equations (49.1)-(49.6)
#' ([Topic 49](../../../docs/topics/topic-49-curves-qpcr-and-derived-quantities.md))
#' **Assumes:** `05`, `11`, `13`, `14`.
#' **Reading order:** step 25 of 74, about 105 minutes.
#'
#' **Next:** [Module 50 Time, rhythms and hidden states](50_time_series_and_hidden_states.nb.html).
#'

#' ## Where we are
#'
#' Three everyday lab calculations sit just outside the models so far.
#'
#' - A **dose-response curve** is S-shaped and flat at both ends, so neither
#'   a straight line (Module 11) nor a [GLM](../../../docs/terms/generalised-linear-model.md) (Module 13) fits it. Its key
#'   number, the dose that gives half the effect ($EC_{50}$), is a
#'   parameter *inside* a curve. We fit it the way Module 13 fitted GLMs:
#'   by a loop of [least-squares](../../../docs/terms/least-squares.md) steps.
#' - **qPCR** reports a cycle number, $C_t$, that sits on a log scale. The
#'   standard $\Delta\Delta C_t$ calculation is a difference of logs, and its
#'   statistics are simple once you see that; the common mistakes are
#'   counting wells instead of samples and assuming perfect efficiency.
#' - Many clinical variables are **computed from other measurements**: LDL
#'   cholesterol by the Friedewald formula, HOMA-IR from glucose and insulin,
#'   a protein "surrogate" predicted from [CpGs](../../../docs/terms/cpg.md). Each carries the errors of its
#'   inputs, which the delta method of Module 05 tracks.
#'

#' ## What you will learn
#'
#' | Statistics | R |
#' |---|---|
#' | the [four-parameter logistic](../../../docs/terms/four-parameter-logistic-curve.md) (Hill) curve and $EC_{50}$, eq. (49.1) | |
#' | fitting a curve by Gauss-Newton steps, eq. (49.2) | a numerical Jacobian; `stats::nls` as the reference |
#' | comparing $EC_{50}$ between drugs across independent experiments | |
#' | qPCR efficiency from a standard curve, eq. (49.3); $\Delta\Delta C_t$ and the Pfaffl ratio, eq. (49.4) | |
#' | technical versus biological replicates in qPCR | |
#' | error carried into derived variables (Friedewald LDL, HOMA-IR), eq. (49.5) | a [Monte Carlo](../../../docs/terms/monte-carlo-simulation.md) check of the delta method |
#' | a predicted surrogate used as a predictor: [shrunken](../../../docs/terms/shrinkage-and-empirical-bayes.md) slope and too-small SE, eq. (49.6) | a two-stage [bootstrap](../../../docs/terms/bootstrap.md) |

#' ## 0. Setup

#+ setup
course_root <- getwd()
while (!file.exists(file.path(course_root, "LICENSE")) &&
       dirname(course_root) != course_root) {
  course_root <- dirname(course_root)
}
source(file.path(course_root, "statsR", "course.R"), local = TRUE)
plots <- course$library("plots")                  # course library
models <- course$library("models")
estimation <- course$library("estimation")

course$setup("49_dose_response_and_qpcr")
set.seed(49)

#' ## 1. The dose-response curve
#'
#' Cells are treated with 8 doses of a drug, from 0.01 to 100 uM, in 3
#' replicate wells each, and viability is measured. The standard model is the
#' **four-parameter logistic** (4PL), also called the Hill curve (Ritz et al.
#' 2015) (eq. (49.1)):
#'
#' $$y = \text{bottom} + \frac{\text{top} - \text{bottom}}{1 + \left(x / EC_{50}\right)^{h}}$$
#'
#' where $x$ is the dose, "top" the response with no drug, "bottom" the
#' response at very high doses, $EC_{50}$ the dose halfway between them, and
#' $h$ the **Hill slope**, how steep the fall is. On a log-dose axis the
#' curve is a symmetric S centred at $\log EC_{50}$. We fit $\log_{10}
#' EC_{50}$ rather than $EC_{50}$ itself: it keeps the dose positive, and its
#' uncertainty is close to symmetric on the log scale, as doses are.

#+ curve_functions
# Saved in the course library as biostat/models.R
# The 4PL (Hill) dose-response curve, eq. (49.1).
four_parameter_logistic <- function(dose, bottom, top, log10_ec50, hill) {
  bottom + (top - bottom) / (1 + (dose / 10^log10_ec50)^hill)
}

# Least-squares fit of y = curve(x, parameters...) by Gauss-Newton steps
# (eq. (49.2)), halving any step that makes the fit worse. Returns the
# parameters, their standard errors, the residual SD and the path.
gauss_newton <- function(curve, x, y, start, max_steps = 100) {
  parameters <- start
  path <- rbind(start)
  fitted <- function(p) do.call(curve, c(list(x), as.list(p)))
  rss <- sum((y - fitted(parameters))^2)
  for (step in seq_len(max_steps)) {
    residuals <- y - fitted(parameters)
    jacobian <- sapply(seq_along(parameters), function(j) {
      nudge <- replace(numeric(length(parameters)), j, 1e-6)       # slope of the curve in parameter j
      (fitted(parameters + nudge) - fitted(parameters - nudge)) / 2e-6
    })
    move <- solve(t(jacobian) %*% jacobian, t(jacobian) %*% residuals)[, 1]
    size <- 1
    while (sum((y - fitted(parameters + size * move))^2) > rss && size > 1e-4) size <- size / 2
    parameters <- parameters + size * move
    path <- rbind(path, parameters)
    new_rss <- sum((y - fitted(parameters))^2)
    done <- abs(rss - new_rss) < 1e-12 * (1 + rss)
    rss <- new_rss
    if (done) break
  }
  sigma <- sqrt(rss / (length(y) - length(parameters)))
  list(parameters = parameters, se = sigma * sqrt(diag(solve(t(jacobian) %*% jacobian))),
       sigma = sigma, path = unname(path))
}

#' **How the fit works.** Near the current guess, the curve is almost a
#' straight line in its parameters. The **Jacobian** $\mathbf J$ holds the
#' slope of the curve in each parameter at each dose (we get it by nudging
#' each parameter up and down by a tiny amount). One least-squares step on
#' that straight line moves the parameters (eq. (49.2)):
#'
#' $$\boldsymbol\beta^{(t+1)} = \boldsymbol\beta^{(t)} + (\mathbf J^\top\mathbf J)^{-1}\mathbf J^\top\big(\mathbf y - f(\mathbf x, \boldsymbol\beta^{(t)})\big)$$
#'
#' where $f$ is the curve and $\mathbf y - f$ the current [residuals](../../../docs/terms/residual.md). It is
#' the same idea as IRLS in Module 13, and at the end the [standard errors](../../../docs/terms/standard-error.md) come
#' from $\hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$, as in Module 11 with
#' $\mathbf J$ in place of $\mathbf X$. `do.call(curve, c(list(x), as.list(p)))`
#' calls the curve with the doses and the parameters as separate arguments. A
#' sensible start matters: top and bottom at the largest and smallest
#' responses, $EC_{50}$ at the middle dose, and the Hill slope at 1.

#+ fig_dose_response
doses <- rep(10^seq(-2, 2, length.out = 8), each = 3)               # 8 doses x 3 wells
viability <- four_parameter_logistic(doses, 8, 100, 0.3, 1.2) + stats::rnorm(length(doses), 0, 5)
start <- c(bottom = min(viability), top = max(viability), log10_ec50 = stats::median(log10(doses)), hill = 1)
fit <- gauss_newton(four_parameter_logistic, doses, viability, start)
reference <- stats::nls(viability ~ four_parameter_logistic(doses, bottom, top, log10_ec50, hill),
                        start = as.list(fit$parameters))      # nls checks our optimum and SEs
course$show_table(data.frame(gauss_newton = fit$parameters, SE = fit$se, nls = stats::coef(reference),
                             nls_SE = summary(reference)$coefficients[, "Std. Error"]), digits = 4)
ec50 <- estimation$new_interval(10^fit$parameters[["log10_ec50"]], 10^(fit$parameters[["log10_ec50"]] - 1.96 * fit$se[3]),
                                10^(fit$parameters[["log10_ec50"]] + 1.96 * fit$se[3]))
cat(sprintf("EC50 = %s uM  (true 2.00);  Gauss-Newton steps: %d\n", estimation$interval_text(ec50), nrow(fit$path) - 1))

course$show_plot("dose_response", function() {
  grid <- 10^seq(-2.3, 2.3, length.out = 200)
  graphics::plot(doses, viability, log = "x", pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]],
                 xlab = "dose (uM, log scale)", ylab = "viability (%)", main = "A Hill curve: flat, a steep fall, flat")
  graphics::rect(ec50$low, -10, ec50$high, 120, col = grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.25), border = NA)
  graphics::abline(v = ec50$estimate, col = plots$PALETTE[["orange"]])
  graphics::lines(grid, do.call(four_parameter_logistic, c(list(grid), as.list(fit$parameters))),
                  col = plots$PALETTE[["blue"]], lwd = 2)
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = c(2, 8), legend = c("4PL fit", "95% interval for EC50"),
                   col = c(plots$PALETTE[["blue"]], grDevices::adjustcolor(plots$PALETTE[["orange"]], 0.25)))
}, width = 7, height = 4)

#' `stats::nls` is R's nonlinear least squares; it takes the model as a
#' formula and a list of starting values (here our answer, so it checks it).
#' **What you see.** Our Gauss-Newton loop and `nls` agree to three decimals.
#' The $EC_{50}$ interval is narrow because the doses span the whole fall of
#' the curve. If all doses sat on the top plateau, the data would say almost
#' nothing about $EC_{50}$, and the fit would struggle: dose range is part of
#' the design. Sebaugh (2011) asks for at least two doses beyond the bend at
#' each end of the curve.
#'

#' ## 2. Comparing two drugs: replicate the experiment, not the well
#'
#' Is drug B more potent than drug A? The three wells at each dose come from
#' the same plate, cells and day: they are **technical** replicates and show
#' only pipetting noise. Plates on different days differ more (cell
#' passage, reagent batch). The honest comparison repeats the whole
#' experiment, here 4 times per drug, fits a curve to each run, and compares
#' the 4 + 4 values of $\log_{10} EC_{50}$, which behave like ordinary
#' measurements (Module 07, Module 14).

#+ fig_two_drugs
one_run <- function(true_log_ec50) {       # one experiment: a day-to-day shift, then 8 doses x 3 wells
  y <- four_parameter_logistic(doses, 8, 100, true_log_ec50 + stats::rnorm(1, 0, 0.15), 1.2) +
    stats::rnorm(length(doses), 0, 5)
  gauss_newton(four_parameter_logistic, doses, y, c(bottom = min(y), top = max(y), log10_ec50 = 0, hill = 1))
}
runs <- list("drug A" = lapply(1:4, function(i) one_run(0.3)), "drug B" = lapply(1:4, function(i) one_run(0)))
log_ec50 <- lapply(runs, function(r) vapply(r, function(f) f$parameters[["log10_ec50"]], numeric(1)))
for (drug in names(log_ec50)) cat(sprintf("%s: log10 EC50 per run %s\n", drug, paste(round(log_ec50[[drug]], 3), collapse = " ")))
welch <- stats::t.test(log_ec50[["drug A"]], log_ec50[["drug B"]])
cat(sprintf("Welch t-test on log10 EC50 (4 runs per drug): p = %.4f;  EC50 ratio A/B = %.2f\n",
            welch$p.value, 10^(mean(log_ec50[["drug A"]]) - mean(log_ec50[["drug B"]]))))

course$show_plot("two_drugs", function() {
  grid <- 10^seq(-2.3, 2.3, length.out = 200)
  graphics::plot(NA, xlim = range(grid), ylim = c(0, 110), log = "x", xlab = "dose (uM, log scale)",
                 ylab = "viability (%)", main = "Four independent runs per drug")
  colours <- c("drug A" = plots$PALETTE[["blue"]], "drug B" = plots$PALETTE[["red"]])
  for (drug in names(runs)) for (r in runs[[drug]]) {
    graphics::lines(grid, do.call(four_parameter_logistic, c(list(grid), as.list(r$parameters))),
                    col = grDevices::adjustcolor(colours[[drug]], 0.7))
  }
  graphics::legend("topright", bty = "n", cex = 0.8, lwd = 2, col = colours, legend = names(colours))
}, width = 7, height = 4)

#' **What you see.** Each run gives its own curve, and the runs of the same
#' drug differ from day to day. B's curves tend to sit to the left (its true
#' $EC_{50}$ is half of A's), but with only 4 runs per drug the test is
#' weak and the [p-value](../../../docs/terms/p-value.md) may or may not fall below 0.05: that is the honest
#' uncertainty of 4 experiments. Treating all 96 wells as independent would
#' make the comparison look far more certain than it is, because wells within
#' a run share that run's shift (the [pseudoreplication](../../../docs/terms/pseudoreplication.md) of Foundations 1).
#' More runs, not more wells, would make the comparison sharper.
#'

#' ## 3. qPCR: efficiency and the $\Delta\Delta C_t$ method
#'
#' In qPCR the amount of product roughly doubles each cycle, and $C_t$ is
#' the cycle at which it crosses a threshold. More starting template means
#' an earlier crossing, so $C_t$ is a **log** of the amount, in base
#' $(1 + E)$, where $E$ is the **efficiency** (the fraction by which product
#' grows per cycle; $E = 1$ means perfect doubling). $E$ is measured with a
#' dilution series, a **standard curve**: regress $C_t$ on $\log_{10}$ of the
#' input amount (eq. (49.3)):
#'
#' $$C_t = a + s \log_{10}(\text{input}), \qquad E = 10^{-1/s} - 1$$
#'
#' where $s$ is the slope. Perfect doubling gives $s = -1/\log_{10} 2 =
#' -3.32$.
#'
#' To compare a target gene between treated and control samples, subtract a
#' reference gene's $C_t$ in each sample, then compare groups (Livak and
#' Schmittgen 2001; eq. (49.4)):
#'
#' $$\Delta C_t = C_t^{\text{target}} - C_t^{\text{ref}}, \qquad \Delta\Delta C_t = \overline{\Delta C_t}_{\text{treated}} - \overline{\Delta C_t}_{\text{control}}, \qquad \text{fold change} = 2^{-\Delta\Delta C_t}$$
#'
#' The [fold change](../../../docs/terms/fold-change-and-log-fold-change.md) assumes both genes double perfectly. With measured
#' efficiencies $E_t$ (target) and $E_r$ (reference) the **Pfaffl ratio**
#' (Pfaffl 2001) is
#'
#' $$\text{ratio} = \frac{(1 + E_t)^{\Delta C_t^{\text{target}}(\text{control} - \text{treated})}}{(1 + E_r)^{\Delta C_t^{\text{ref}}(\text{control} - \text{treated})}}$$
#'
#' where each exponent is the mean $C_t$ of control minus the mean $C_t$ of
#' treated, for that gene.

#+ qpcr_functions
# Saved in the course library as biostat/assay.R
# Slope of the standard curve and the efficiency E = 10^(-1/slope) - 1 (eq. (49.3)).
qpcr_efficiency <- function(log10_input, ct) {
  slope <- stats::coef(stats::lm(ct ~ log10_input))[[2]]
  c(slope = slope, efficiency = 10^(-1 / slope) - 1)
}

# Delta-delta Ct analysis on biological samples (eq. (49.4)). Each argument
# holds one Ct per biological sample (technical wells already averaged).
# Returns ddCt, its 95% interval from a Welch t-test on the dCt values, and
# the fold change 2^-ddCt with its interval.
delta_delta_ct <- function(target_treated, reference_treated, target_control, reference_control) {
  test <- stats::t.test(target_treated - reference_treated, target_control - reference_control)
  ddct <- unname(test$estimate[1] - test$estimate[2])
  list(ddCt = ddct, ddCt_interval = test$conf.int[1:2], p = test$p.value,
       fold_change = 2^-ddct, fold_change_interval = 2^-rev(test$conf.int[1:2]))
}

# Efficiency-corrected expression ratio (eq. (49.4)); each delta is the mean
# Ct of control minus the mean Ct of treated for that gene.
pfaffl_ratio <- function(efficiency_target, efficiency_reference, delta_target, delta_reference) {
  (1 + efficiency_target)^delta_target / (1 + efficiency_reference)^delta_reference
}

#' `stats::lm(ct ~ log10_input)` fits the standard-curve line; its second
#' coefficient is the slope. `test$conf.int` is the interval for the
#' difference in means that goes with the [t-test](../../../docs/terms/t-test.md). A standard curve for the
#' target gene (5 tenfold dilutions, 3 wells each, true efficiency 0.92),
#' then four control and four treated mice with 3 technical wells per gene:

#+ fig_qpcr
log10_input <- rep(0:4, each = 3)
standard_ct <- 35 - log10_input / log10(1.92) + stats::rnorm(length(log10_input), 0, 0.15)
target_curve <- qpcr_efficiency(log10_input, standard_ct)
cat(sprintf("standard curve slope %.3f (perfect doubling: -3.32);  efficiency %.3f\n",
            target_curve[["slope"]], target_curve[["efficiency"]]))

mouse_wells <- function(n_mice, fold, efficiency) {
  mouse_level <- stats::rnorm(n_mice, 0, 0.35)                  # biological variation, in log2 units
  reference <- 20 + stats::rnorm(n_mice, 0, 0.3)                 # reference gene Ct per mouse
  target <- 26 - (mouse_level + log2(fold)) / log2(1 + efficiency)
  wells <- function(ct) ct + matrix(stats::rnorm(n_mice * 3, 0, 0.12), n_mice)   # 3 technical wells each
  list(target = wells(target), reference = wells(reference))
}
control <- mouse_wells(4, 1, 0.92)
treated <- mouse_wells(4, 3, 0.92)
by_mouse <- delta_delta_ct(rowMeans(treated$target), rowMeans(treated$reference),
                           rowMeans(control$target), rowMeans(control$reference))
by_well <- delta_delta_ct(as.vector(treated$target), as.vector(treated$reference),
                          as.vector(control$target), as.vector(control$reference))
cat(sprintf("per mouse (n = 4 + 4):  fold change %.2f (%.2f to %.2f), p = %.4f\n", by_mouse$fold_change,
            by_mouse$fold_change_interval[1], by_mouse$fold_change_interval[2], by_mouse$p))
cat(sprintf("per well  (n = 12 + 12, wrong): fold change %.2f (%.2f to %.2f), p = %.2g\n", by_well$fold_change,
            by_well$fold_change_interval[1], by_well$fold_change_interval[2], by_well$p))
cat(sprintf("Pfaffl ratio with the measured efficiency: %.2f  (the delta-delta-Ct fold change assumes E = 1)\n",
            pfaffl_ratio(target_curve[["efficiency"]], 1, mean(control$target) - mean(treated$target),
                         mean(control$reference) - mean(treated$reference))))

course$show_plot("qpcr", function() {
  graphics::par(mfrow = c(1, 2))
  graphics::plot(log10_input, standard_ct, pch = 19, cex = 0.6, col = plots$PALETTE[["grey"]],
                 xlab = "log10 input amount", ylab = "Ct",
                 main = sprintf("Standard curve: efficiency %.2f", target_curve[["efficiency"]]))
  graphics::abline(stats::lm(standard_ct ~ log10_input), col = plots$PALETTE[["blue"]])
  dct <- list(control = control$target - control$reference, treated = treated$target - treated$reference)
  graphics::plot(NA, xlim = c(-0.5, 1.5), ylim = range(unlist(dct)), xaxt = "n", xlab = "",
                 ylab = "dCt (target minus reference)", main = "Wells cluster within each mouse")
  graphics::axis(1, at = 0:1, labels = names(dct))
  for (k in 1:2) for (mouse in 1:4) {
    x <- k - 1 + 0.1 * (mouse - 2.5)
    graphics::points(rep(x, 3), dct[[k]][mouse, ], pch = 19, cex = 0.5, col = plots$PALETTE[["grey"]])
    graphics::points(x, mean(dct[[k]][mouse, ]), pch = 21, cex = 1.8,
                     bg = c(plots$PALETTE[["blue"]], plots$PALETTE[["red"]])[k])
  }
}, width = 11, height = 4)

#' **What you see.** The standard curve's slope is flatter than -3.32, so the
#' efficiency is below 1. Right: the 3 wells of a mouse sit almost on top of
#' each other, while mice differ much more. The correct analysis has 4 + 4
#' samples; analysing 12 + 12 wells as if independent gives the same fold
#' change but a far narrower interval and a much smaller p-value, which are
#' false. (The MIQE guidelines, Bustin et al. 2009, list what a qPCR paper
#' must report, so that readers can judge such choices.) A lower $\Delta C_t$
#' means more target, which is why the fold change is $2^{-\Delta\Delta C_t}$.
#' Correcting for the real efficiency changes the fold change: with $E = 0.92$
#' each cycle is worth less than a doubling, so the Pfaffl ratio is smaller
#' than $2^{-\Delta\Delta C_t}$. Both still carry the sampling noise of 4 mice
#' per group, which is why neither lands exactly on the true fold change of 3.
#'

#' ### Example 1: Efficiency from a slope
#'
#' **Goal.** A standard curve has slope -3.6. What is the efficiency, and by
#' how much does a $\Delta\Delta C_t$ of -2 overstate the fold change if
#' perfect doubling is assumed?

#+ example_1
efficiency <- 10^(-1 / -3.6) - 1
cat(sprintf("efficiency %.3f;  fold change assuming doubling %.2f, with the real efficiency %.2f\n",
            efficiency, 2^2, (1 + efficiency)^2))

#' **What you see.** An efficiency of about 0.90, and a fold change of 3.59
#' instead of 4.
#'
#' **Why.** Each cycle multiplies the product by $1 + E$, so two cycles of
#' difference mean a ratio of $(1 + E)^2$, not $2^2$.
#'

#' ## 4. Derived variables carry the errors of their inputs
#'
#' Clinical studies often analyse quantities computed from other
#' measurements. Two common ones:
#'
#' - **Friedewald LDL** (mg/dL):
#'   $\text{LDL} = \text{TC} - \text{HDL} - \text{TG}/5$, from total
#'   cholesterol, HDL cholesterol and triglycerides. TG/5 estimates VLDL
#'   cholesterol (Friedewald et al. 1972). The formula is meant for TG below
#'   400 mg/dL, and the fixed 5 is already a poor fit at lower TG (Martin et
#'   al. 2013).
#' - **HOMA-IR**: glucose (mmol/L) $\times$ insulin (uU/mL) $/ 22.5$ (Matthews
#'   et al. 1985 introduced the HOMA model).
#'
#' Each input has measurement error. The delta method (eq. (5.10)) says how
#' much reaches the result (eq. (49.5)):
#'
#' $$\operatorname{Var}(\text{LDL}) \approx \sigma^2_{TC} + \sigma^2_{HDL} + \tfrac{1}{25}\sigma^2_{TG}, \qquad \text{CV}^2(\text{HOMA-IR}) \approx \text{CV}^2_{\text{glucose}} + \text{CV}^2_{\text{insulin}}$$
#'
#' where the $\sigma$ are the measurement SDs of the inputs (independent
#' errors assumed) and CV is the [coefficient of variation](../../../docs/terms/coefficient-of-variation.md), SD divided by the
#' mean. A sum or difference adds [variances](../../../docs/terms/variance.md); a product or ratio adds squared
#' relative errors. We check both formulas against a Monte Carlo simulation:
#' perturb the inputs many times and look at the spread of the result.

#+ delta_function
# Saved in the course library as biostat/estimation.R
# SD of f(values) when each input has an independent error with the given SD,
# by the delta method (eq. (5.10)), with a numerical gradient.
delta_method_sd <- function(f, values, sds, step = 1e-6) {
  gradient <- vapply(seq_along(values), function(j) {
    nudge <- replace(numeric(length(values)), j, step)
    (f(values + nudge) - f(values - nudge)) / (2 * step)
  }, numeric(1))
  sqrt(sum((gradient * sds)^2))
}

#+ derived
friedewald <- function(v) v[1] - v[2] - v[3] / 5        # TC, HDL, TG
homa_ir <- function(v) v[1] * v[2] / 22.5               # glucose, insulin
cases <- list(list("Friedewald LDL", friedewald, c(200, 50, 150), c(6, 3, 9)),
              list("HOMA-IR", homa_ir, c(5.5, 12), c(0.15, 1.2)))
course$show_table(do.call(rbind, lapply(cases, function(case) {
  draws <- replicate(20000, case[[2]](case[[3]] + stats::rnorm(length(case[[3]]), 0, case[[4]])))
  data.frame(variable = case[[1]], value = case[[2]](case[[3]]),
             delta_method_SD = delta_method_sd(case[[2]], case[[3]], case[[4]]), monte_carlo_SD = stats::sd(draws))
})), digits = 3)

#' **What you see.** The delta method and the simulation agree. LDL's SD is
#' larger than that of HDL or TG/5 alone, because the variances add. HOMA-IR's
#' relative error is about $\sqrt{0.027^2 + 0.10^2} \approx 0.10$, driven
#' almost entirely by insulin, the noisier input. Separately, a formula with a
#' fixed ratio such as TG/5 carries a *[bias](../../../docs/terms/bias.md)* where its assumption fails (high
#' TG), which no amount of repeat measurement removes; in 1.35 million lipid
#' profiles the true ratio varied a lot, and when Friedewald LDL was below 70
#' mg/dL, direct measurement agreed in only 40% of samples with TG of 200 to
#' 399 mg/dL (Martin et al. 2013).
#'

#' ### Example 2: The error of LDL relative to its size
#'
#' **Goal.** With the same measurement SDs as in section 4, compare the CV of
#' LDL when TC = 200, HDL = 50, TG = 150 with a patient whose TC = 150,
#' HDL = 70, TG = 150.

#+ example_2
for (values in list(c(200, 50, 150), c(150, 70, 150))) {
  sd_ldl <- delta_method_sd(friedewald, values, c(6, 3, 9))
  cat(sprintf("TC %.0f, HDL %.0f: LDL = %.0f, SD = %.1f, CV = %.1f%%\n", values[1], values[2],
              friedewald(values), sd_ldl, 100 * sd_ldl / friedewald(values)))
}

#' **What you see.** The SD is the same (about 7 mg/dL), but the CV of the
#' lower LDL is more than twice as large.
#'
#' **Why.** A difference keeps the absolute errors of its inputs while its own
#' value shrinks, so its relative error grows. Derived variables near zero
#' are the noisiest.
#'

#' ## 5. A predicted value used as a predictor
#'
#' Some studies predict a quantity they did not measure, then use the
#' prediction in a second model. GrimAge, for example, predicts plasma
#' proteins from methylation and then uses the predictions in a survival model
#' (Lu et al. 2019). The second model treats the predictions as if they were
#' measured exactly. Two things go wrong (eq. (49.6)):
#'
#' $$\mathbb E[\hat\beta_{\text{surrogate}}] \approx \beta \cdot \frac{\operatorname{Cov}(P, \hat S)}{\operatorname{Var}(\hat S)}$$
#'
#' where $P$ is the true protein, $\hat S$ its prediction and $\beta$ the true
#' effect of $P$ on the outcome. If the stage-one weights were fitted on a
#' small training set, $\hat S$ carries extra noise from those weights,
#' $\operatorname{Var}(\hat S)$ grows faster than its [covariance](../../../docs/terms/covariance.md) with $P$, and
#' the slope shrinks toward zero (the regression dilution of Topic 37).
#' Second, the naive standard error ignores that the weights themselves were
#' estimated. A **two-stage bootstrap** resamples both cohorts and refits both
#' stages, so the standard error includes both sources. Szpiro et al. (2011)
#' study the same problem for predicted air pollution, and also use a
#' bootstrap.

#+ fig_generated_regressor
two_stage <- function(train_cpgs, train_protein, main_cpgs, main_outcome) {
  weights <- qr.solve(cbind(1, train_cpgs), train_protein)                 # stage 1
  surrogate <- as.vector(cbind(1, main_cpgs) %*% weights)
  second <- models$linear_model(cbind(intercept = 1, surrogate = surrogate), main_outcome)   # stage 2
  c(slope = second$coef[2], naive_se = second$se[[2]])
}
true_weights <- stats::rnorm(20, 0, 0.3)
cohort <- function(n) {
  cpgs <- matrix(stats::rnorm(n * 20), n)
  protein <- as.vector(cpgs %*% true_weights) + stats::rnorm(n)
  list(cpgs = cpgs, protein = protein, outcome = 0.5 * protein + stats::rnorm(n))
}
train <- cohort(60)                 # small training cohort: protein measured
main <- cohort(400)                 # main cohort: protein not measured
estimate <- two_stage(train$cpgs, train$protein, main$cpgs, main$outcome)
measured <- models$linear_model(cbind(intercept = 1, protein = main$protein), main$outcome)
bootstrap_slopes <- replicate(500, {
  t_rows <- sample(60, replace = TRUE)
  m_rows <- sample(400, replace = TRUE)
  two_stage(train$cpgs[t_rows, ], train$protein[t_rows], main$cpgs[m_rows, ], main$outcome[m_rows])[["slope"]]
})
cat(sprintf("true effect 0.50;  using the measured protein: %.3f (SE %.3f)\n", measured$coef[2], measured$se[[2]]))
cat(sprintf("using the predicted protein: %.3f;  naive SE %.3f;  two-stage bootstrap SE %.3f\n",
            estimate[["slope"]], estimate[["naive_se"]], stats::sd(bootstrap_slopes)))

course$show_plot("generated_regressor", function() {
  graphics::hist(bootstrap_slopes, breaks = 30, col = plots$PALETTE[["light"]], border = "white",
                 xlim = range(bootstrap_slopes, 0.55), xlab = "slope of the outcome on the predicted protein",
                 ylab = "bootstrap samples", main = "Shrunken slope, and more uncertainty than the naive SE")
  graphics::rect(estimate[["slope"]] - 1.96 * estimate[["naive_se"]], 0, estimate[["slope"]] + 1.96 * estimate[["naive_se"]],
                 1000, col = grDevices::adjustcolor(plots$PALETTE[["red"]], 0.15), border = NA)
  graphics::abline(v = c(0.5, estimate[["slope"]]), lty = c(2, 1), col = c("black", plots$PALETTE[["red"]]))
  graphics::legend("topright", bty = "n", cex = 0.8, lty = c(2, 1, 1), lwd = c(1, 1, 8),
                   col = c("black", plots$PALETTE[["red"]], grDevices::adjustcolor(plots$PALETTE[["red"]], 0.15)),
                   legend = c("true effect", "estimate from the prediction", "naive 95% interval"))
}, width = 7, height = 4)

#' `sample(60, replace = TRUE)` draws 60 row numbers with replacement: one
#' bootstrap sample of the training cohort. **What you see.** With the
#' measured protein the slope is close to the true 0.5. With the prediction
#' from a 60-person training set it is clearly smaller, and the bootstrap
#' spread (which redoes the prediction each time) is wider than the naive
#' interval. Report effects of predicted variables with both caveats, and
#' get their uncertainty from a procedure that repeats both stages.
#'

#' ## What to take away
#'
#' 1. Fit dose-response data with the 4PL curve; estimate $\log EC_{50}$, and
#'    make sure the doses cover the whole fall.
#' 2. Nonlinear least squares is a loop of linear least-squares steps
#'    (Gauss-Newton), with standard errors from $\hat\sigma^2(\mathbf J^\top\mathbf J)^{-1}$.
#' 3. Compare potency across independent experiments, not wells.
#' 4. In qPCR, average technical wells, test $\Delta C_t$ across biological
#'    samples, and correct for efficiency when it is not close to 1.
#' 5. A derived variable carries the errors of its inputs: variances add for
#'    sums, squared CVs for products.
#' 6. A predicted variable used as a predictor gives a shrunken slope and a
#'    too-small naive SE; bootstrap both stages.
#'
#' ## Sources
#'
#' - Bustin SA, et al. (2009). The MIQE guidelines: minimum information for publication of quantitative real-time PCR experiments. *Clinical Chemistry* 55(4):611-622. [doi](https://doi.org/10.1373/clinchem.2008.112797)
#' - Friedewald WT, Levy RI, Fredrickson DS (1972). Estimation of the concentration of low-density lipoprotein cholesterol in plasma, without use of the preparative ultracentrifuge. *Clinical Chemistry* 18(6):499-502. [doi](https://doi.org/10.1093/clinchem/18.6.499)
#' - Livak KJ, Schmittgen TD (2001). Analysis of relative gene expression data using real-time quantitative PCR and the 2(-Delta Delta C(T)) method. *Methods* 25(4):402-408. [doi](https://doi.org/10.1006/meth.2001.1262)
#' - Lu AT, et al. (2019). DNA methylation GrimAge strongly predicts lifespan and healthspan. *Aging* 11(2):303-327. [doi](https://doi.org/10.18632/aging.101684)
#' - Martin SS, et al. (2013). Comparison of a novel method vs the Friedewald equation for estimating low-density lipoprotein cholesterol levels from the standard lipid profile. *JAMA* 310(19):2061-2068. [doi](https://doi.org/10.1001/jama.2013.280532)
#' - Matthews DR, et al. (1985). Homeostasis model assessment: insulin resistance and beta-cell function from fasting plasma glucose and insulin concentrations in man. *Diabetologia* 28(7):412-419. [doi](https://doi.org/10.1007/BF00280883)
#' - Pfaffl MW (2001). A new mathematical model for relative quantification in real-time RT-PCR. *Nucleic Acids Research* 29(9):e45. [doi](https://doi.org/10.1093/nar/29.9.e45)
#' - Ritz C, Baty F, Streibig JC, Gerhard D (2015). Dose-response analysis using R. *PLoS ONE* 10(12):e0146021. [doi](https://doi.org/10.1371/journal.pone.0146021)
#' - Sebaugh JL (2011). Guidelines for accurate EC50/IC50 estimation. *Pharmaceutical Statistics* 10(2):128-134. [doi](https://doi.org/10.1002/pst.426)
#' - Szpiro AA, Sheppard L, Lumley T (2011). Efficient measurement error correction with spatially misaligned data. *Biostatistics* 12(4):610-623. [doi](https://doi.org/10.1093/biostatistics/kxq083)
#'
#' **Next:** [Module 50 Time, rhythms and hidden states](50_time_series_and_hidden_states.nb.html).
