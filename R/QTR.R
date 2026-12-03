#' Estimate the Quantile Time Ratio (QTR)
#'
#' Estimate the treatment effect for time-to-event data under a generalized
#' log-logistic (GLL) survival model using a rate parameterization.
#'
#' @param x A data frame containing subject-level data.
#' @param AVAL Variable in the data with time-to-event analysis values.
#' @param TRTP The treatment variable in the data.
#' @param EVENT The event indicator variable in the data
#'   (1 = event, 0 = censored).
#' @param ref The reference treatment group.
#' @param shape Positive shape parameter of the distribution.
#'   If NULL, the parameter is estimated.
#' @param theta Non-negative additional parameter of the distribution.
#'   If NULL, the parameter is estimated.
#' @param alpha Significance level. The default is 0.05.
#'
#' @returns A data frame containing parameter estimates and confidence
#'   intervals. The reported parameters are:
#'   \itemize{
#'     \item QTR: Quantile time ratio (non-reference versus reference).
#'     \item `rate_<group>`: Rate parameter for each treatment group,
#'       where `group` is the corresponding treatment value
#'       (e.g., `rate_P` and `rate_A`).
#'     \item shape: Shape parameter.
#'     \item theta: Additional distribution parameter.
#'   }
#'   Confidence intervals are calculated using the asymptotic covariance
#'   matrix obtained from the observed Hessian. Confidence intervals for
#'   parameters supplied as fixed values are reported as `NA`.
#'
#' @details
#' The survival function is
#' \deqn{
#' S(t \mid \lambda, \text{shape}, \theta)
#' = \left[1 + \theta \lambda t^{\text{shape}}\right]^{-1/\theta}.
#' }
#'
#' The parameter \eqn{\lambda > 0} is the rate parameter.
#'
#' For treatment group \eqn{z}, the rate parameter is modeled as
#' \deqn{
#' \lambda_z = \exp(\gamma_0 + \gamma z),
#' }
#' where \eqn{z = 0} for the reference group and \eqn{z = 1} for the
#' non-reference group.
#'
#' Assuming a common shape and theta across treatment groups, the
#' quantile time ratio is constant across all quantile levels and equals
#' \deqn{
#' \mathrm{QTR}
#' = \left(\frac{\lambda_0}{\lambda_1}\right)^{1/\text{shape}}
#' = \exp\left(-\frac{\gamma}{\text{shape}}\right).
#' }
#'
#' A QTR greater than 1 indicates longer event times in the
#' non-reference treatment group.
#'
#' When \eqn{\theta = 0}, the survival function is defined by its limit:
#' \deqn{
#' S(t \mid \lambda, \text{shape}, 0)
#' = \exp\left(-\lambda t^{\text{shape}}\right).
#' }
#' This corresponds to the Weibull distribution with proportional hazards parametrization.
#'
#' When \eqn{\theta = 1}, the survival function corresponds to the
#' log-logistic distribution.
#'
#' The confidence interval for QTR is calculated on the log scale using
#' the delta method. Let \eqn{k = \text{shape}} and
#' \eqn{\eta = \log(k)}. Since
#' \deqn{\log(\mathrm{QTR}) = -\gamma/k,}
#' its variance is estimated by
#' \deqn{
#' \widehat{\mathrm{Var}}[\log(\widehat{\mathrm{QTR}})]
#' = \mathbf{g}^{\top}\widehat{\Sigma}\mathbf{g},
#' }
#' where \eqn{\widehat{\Sigma}} is the inverse observed Hessian for
#' the estimated model parameters and \eqn{\mathbf{g}} is the gradient
#' of \eqn{-\gamma/k} with respect to these parameters. The nonzero
#' gradient components are \eqn{-1/k} for \eqn{\gamma} and
#' \eqn{\gamma/k} for \eqn{\eta}, when shape is estimated.
#' The \eqn{100(1-\alpha)\%} confidence interval is
#' \deqn{
#' \exp\left[
#' \log(\widehat{\mathrm{QTR}})
#' \pm z_{1-\alpha/2}
#' \sqrt{\widehat{\mathrm{Var}}[\log(\widehat{\mathrm{QTR}})]}
#' \right].
#' }
#'
#' @export
#' @md
#' @seealso For density, distribution, quantile, hazard, cumulative hazard, survival odds, and random generation for the generalized log-logistic distribution, see [hce::GLL()].
#'
#' @examples
#' ## Example 1 - Simulate from a GLL distribution with shape = 0.85,
#' ## theta = 1.1, and two different rate parameters.
#'
#' set.seed(2026)
#' PADY <- 2
#' shape <- 0.85
#' theta <- 1.1
#' rate1 <- 0.1
#' rate2 <- 0.2
#' n <- 1000
#'
#' X1 <- rGLL(n = n, shape = shape, theta = theta, rate = rate1)
#' X2 <- rGLL(n = n, shape = shape, theta = theta, rate = rate2)
#' X <- c(X1, X2)
#' d <- data.frame(
#'   AVAL = pmin(X, PADY),
#'   EVENT = ifelse(X <= PADY, 1, 0),
#'   TRTP = rep(c("Active", "Control"), each = n)
#' )
#'
#' ## Reference = Control (rate2), treatment = Active (rate1)
#' true_QTR <- (rate2 / rate1)^(1 / shape)
#' QTR(
#'   x = d,
#'   AVAL = "AVAL",
#'   TRTP = "TRTP",
#'   EVENT = "EVENT",
#'   ref = "Control"
#' )
#' true_QTR

QTR <- function(x, AVAL, TRTP, EVENT, ref = NULL,
                shape = NULL, theta = NULL, alpha = 0.05) {
  
  if (length(alpha) != 1 || !is.numeric(alpha) ||
      !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number between 0 and 1.")
  }
  
  data <- as.data.frame(x)
  
  time_value <- data[[AVAL]]
  delta <- data[[EVENT]]
  treatment <- data[[TRTP]]
  
  if (!is.numeric(time_value) ||
      anyNA(time_value) ||
      any(!is.finite(time_value)) ||
      any(time_value <= 0) ||
      anyNA(delta) ||
      any(!delta %in% c(0, 1)) ||
      anyNA(treatment)) {
    stop(
      "Times in `AVAL` must be positive and finite; ",
      "`EVENT` must contain 0/1 values; ",
      "no values may be missing."
    )
  }
  
  if (length(unique(treatment)) != 2L) {
    stop("`TRTP` must contain exactly two treatment groups.")
  }
  
  if (is.null(ref)) ref <- unique(treatment)[1]
  
  if (length(ref) != 1 || is.na(ref) ||
      !ref %in% treatment) {
    stop("`ref` must identify a treatment group in the data.")
  }
  
  z <- as.numeric(treatment != ref)
  
  fix_shape <- !is.null(shape)
  fix_theta <- !is.null(theta)
  
  if (fix_shape &&
      (length(shape) != 1 || !is.numeric(shape) ||
       !is.finite(shape) || shape <= 0)) {
    stop("`shape` must be a positive finite scalar.")
  }
  
  if (fix_theta &&
      (length(theta) != 1 || !is.numeric(theta) ||
       !is.finite(theta) || theta < 0)) {
    stop("`theta` must be a non-negative finite scalar.")
  }
  
  log_time <- log(time_value)
  
  # Initial values for log-rate parameters.
  initial_shape <- if (fix_shape) shape else 1
  
  gamma0_init <- -initial_shape *
    log(stats::median(time_value[z == 0]))
  
  gamma1_init <- -initial_shape *
    log(stats::median(time_value[z == 1]))
  
  init <- c(
    gamma0 = gamma0_init,
    gamma = gamma1_init - gamma0_init
  )
  
  if (!fix_shape) {
    init <- c(init, log_shape = 0)
  }
  
  if (!fix_theta) {
    init <- c(init, log_theta = 0)
  }
  
  # Numerically stable log(1 + exp(x)).
  softplus <- function(x) {
    pmax(x, 0) + log1p(exp(-abs(x)))
  }
  
  neg_loglik <- function(par) {
    
    k <- 1
    
    gamma0 <- par[k]
    k <- k + 1
    
    gamma <- par[k]
    k <- k + 1
    
    shape_value <- if (fix_shape) shape else exp(par[k])
    
    if (!fix_shape) {
      k <- k + 1
    }
    
    theta_value <- if (fix_theta) theta else exp(par[k])
    
    if (!is.finite(shape_value) || shape_value <= 0 ||
        !is.finite(theta_value) || theta_value < 0) {
      return(Inf)
    }
    
    # log(lambda_z) = gamma0 + gamma * z
    log_rate <- gamma0 + gamma * z
    
    # log(lambda_z * t^shape)
    log_q <- log_rate + shape_value * log_time
    
    # Log-hazard numerator.
    log_h0 <- log(shape_value) +
      log_rate +
      (shape_value - 1) * log_time
    
    if (fix_theta && theta == 0) {
      
      # Weibull limit.
      if (any(log_q > log(.Machine$double.xmax))) {
        return(Inf)
      }
      
      q <- exp(log_q)
      
      ll <- delta * log_h0 - q
      
    } else {
      
      log_A <- softplus(log(theta_value) + log_q)
      
      ll <- delta * log_h0 -
        (1 / theta_value + delta) * log_A
    }
    
    if (any(!is.finite(ll))) {
      return(Inf)
    }
    
    -sum(ll)
  }
  
  fit <- stats::optim(
    par = init,
    fn = neg_loglik,
    method = "BFGS",
    hessian = TRUE
  )
  
  if (fit$convergence != 0) {
    warning(
      "Optimization did not converge; inspect the returned results."
    )
  }
  
  vcov <- tryCatch(
    solve(fit$hessian),
    error = function(e) NULL
  )
  
  if (is.null(vcov) ||
      any(!is.finite(vcov)) ||
      any(diag(vcov) < 0)) {
    stop(
      "Could not calculate parameter standard errors ",
      "from the Hessian."
    )
  }
  
  # Parameter indices.
  shape_index <- if (fix_shape) NA_integer_ else 3L
  
  theta_index <- if (fix_theta) {
    NA_integer_
  } else if (fix_shape) {
    3L
  } else {
    4L
  }
  
  # Extract parameter estimates.
  gamma0_hat <- fit$par[1]
  gamma_hat <- fit$par[2]
  
  shape_hat <- if (fix_shape) {
    shape
  } else {
    exp(fit$par[shape_index])
  }
  
  theta_hat <- if (fix_theta) {
    theta
  } else {
    exp(fit$par[theta_index])
  }
  
  # Treatment-specific rate parameters.
  rate_ref <- exp(gamma0_hat)
  rate_other <- exp(gamma0_hat + gamma_hat)
  
  # Actual treatment group labels.
  other <- unique(treatment[z == 1])[1]
  
  rate_names <- paste0(
    "rate_",
    c(as.character(ref), as.character(other))
  )
  
  # Quantile time ratio.
  log_QTR <- -gamma_hat / shape_hat
  QTR_hat <- exp(log_QTR)
  
  z_crit <- stats::qnorm(1 - alpha / 2)
  
  # Standard errors of the log-rate parameters.
  gamma0_se <- sqrt(vcov[1, 1])
  
  gamma1_se <- sqrt(
    vcov[1, 1] + vcov[2, 2] + 2 * vcov[1, 2]
  )
  
  # Delta-method standard error for log(QTR).
  #
  # log(QTR) = -gamma / shape
  #
  # Derivatives:
  # d log(QTR) / d gamma = -1 / shape
  #
  # d log(QTR) / d log(shape) = gamma / shape
  
  grad <- rep(0, length(fit$par))
  
  grad[2] <- -1 / shape_hat
  
  if (!fix_shape) {
    grad[shape_index] <- gamma_hat / shape_hat
  }
  
  var_log_QTR <- as.numeric(
    t(grad) %*% vcov %*% grad
  )
  
  if (!is.finite(var_log_QTR) || var_log_QTR < 0) {
    stop("Could not calculate the QTR standard error.")
  }
  
  se_log_QTR <- sqrt(var_log_QTR)
  
  result <- data.frame(
    PAR = c("QTR", rate_names, "shape", "theta"),
    
    EST = c(
      QTR_hat,
      rate_ref,
      rate_other,
      shape_hat,
      theta_hat
    ),
    
    LCL = c(
      exp(log_QTR - z_crit * se_log_QTR),
      exp(gamma0_hat - z_crit * gamma0_se),
      exp(gamma0_hat + gamma_hat - z_crit * gamma1_se),
      NA_real_,
      NA_real_
    ),
    
    UCL = c(
      exp(log_QTR + z_crit * se_log_QTR),
      exp(gamma0_hat + z_crit * gamma0_se),
      exp(gamma0_hat + gamma_hat + z_crit * gamma1_se),
      NA_real_,
      NA_real_
    )
  )
  
  # Shape confidence interval.
  if (!fix_shape) {
    
    shape_se_log <- sqrt(
      vcov[shape_index, shape_index]
    )
    
    result[
      result$PAR == "shape",
      c("LCL", "UCL")
    ] <- shape_hat * exp(
      c(-1, 1) * z_crit * shape_se_log
    )
  }
  
  # Theta confidence interval.
  if (!fix_theta) {
    
    theta_se_log <- sqrt(
      vcov[theta_index, theta_index]
    )
    
    result[
      result$PAR == "theta",
      c("LCL", "UCL")
    ] <- theta_hat * exp(
      c(-1, 1) * z_crit * theta_se_log
    )
  }
  
  row.names(result) <- NULL
  
  result
}