# Fast estimation for the simple case: one zoned cell against one unzoned cell, fixed coefficients.
# The conditional logit is then a logit without intercept on the differences zoned - unzoned. Draws, pairs and output
# files are those of discrete_choice.R. Models beyond this case (more alternatives, random coefficients, nests) need
# their own script; see METHOD_SCRIPTS in scow/utils.py.
if (Sys.getenv("SCOW_R_USE_RENV", "1") != "0") renv::load(quiet = TRUE)
suppressPackageStartupMessages({library(dplyr); library(readr); library(parallel)})
fast <- requireNamespace("fastglm", quietly = TRUE)  # otherwise glm.fit: same solution, slower

# Same arguments as discrete_choice.R: work_dir, datafile, num_runs, run name, number of integer variables, seed, variables
args <- commandArgs(trailingOnly = TRUE)
datafile <- args[2]; num_runs <- as.integer(args[3]); specif <- args[4]; integer_count <- as.integer(args[5]); seed <- as.integer(args[6])
terms <- args[-(1:6)]
stopifnot(num_runs > 0, integer_count >= 0, integer_count <= length(terms), !is.na(seed))
setwd(args[1])

data <- read_csv(sprintf("data/processed/dc_data_%s.csv", datafile), show_col_types = FALSE, col_select = all_of(unique(c("zoning", unlist(strsplit(terms, ":"))))))
data <- mutate(data, across(any_of(terms[seq_len(integer_count)]), as.integer))
X <- vapply(terms, function(term) as.numeric(Reduce(`*`, data[strsplit(term, ":")[[1]]])), numeric(nrow(data)))
stopifnot("missing values in the data" = all(is.finite(X)) && !anyNA(data$zoning))
zone_in <- X[data$zoning > 0, , drop = FALSE]
zone_out <- X[!data$zoning > 0, , drop = FALSE]
out_rows <- tibble(row = seq_len(nrow(zone_out)))
n <- nrow(zone_in); k <- length(terms)
if (nrow(zone_out) < n) stop(sprintf("Cannot draw %d unzoned alternatives from only %d rows.", n, nrow(zone_out)))
side <- rep(c(1, -1), length.out = n)  # every second pair is turned around: glm wants both outcomes, the likelihood stays the same

fit_draw <- function(j) {
  set.seed(seed + j)
  D <- zone_in - zone_out[slice_sample(out_rows, n = n, replace = FALSE)$row, , drop = FALSE]
  x <- D * side; y <- as.numeric(side > 0)
  fit <- suppressWarnings(if (fast) fastglm::fastglmPure(x, y, family = binomial(), method = 2L, tol = 1e-12, maxit = 100L)
    else glm.fit(x, y, family = binomial(), intercept = FALSE, control = list(epsilon = 1e-12, maxit = 100)))
  b <- unname(fit$coefficients)
  # Own check of the solution: log-likelihood still to gain, conditioning and size of the standard errors.
  eta <- drop(D %*% b); scale <- sqrt(colMeans(D^2)); Z <- sweep(D, 2, scale, "/")
  H <- crossprod(Z * sqrt(plogis(eta) * plogis(-eta))); g <- drop(crossprod(Z, plogis(-eta)))
  solvable <- isTRUE(fit$converged) && all(is.finite(c(b, H))) && rcond(H) > 1e-10
  se <- if (solvable) sqrt(diag(solve(H))) else rep(Inf, k)
  if (!solvable || max(se) > 50 || abs(sum(g * solve(H, g))) > 1e-8)
    stop(sprintf("draw %d has no reliable solution. Often a variable never (or always) occurs in zoned cells. Largest coefficient: %s", j, terms[which.max(abs(b * scale))]))
  list(coefficients = setNames(b, terms), se = se / scale, logLik = sum(plogis(eta, log.p = TRUE)), hessian = -H * tcrossprod(scale), converged = TRUE)
}
cores <- max(1L, min(8L, detectCores() %/% 2L, na.rm = TRUE))
models <- mclapply(seq_len(num_runs), fit_draw, mc.cores = cores)
bad <- !vapply(models, is.list, TRUE)
if (any(bad)) stop("Estimation stopped. First message: ", if (is.null(models[bad][[1]])) "a worker process was killed, probably for lack of memory" else models[bad][[1]])
names(models) <- seq_len(num_runs)

coefs <- bind_rows(lapply(models, function(m) tibble(term = terms, estimate = unname(m$coefficients), std.error = m$se)), .id = "mod") %>%
  mutate(statistic = estimate / std.error, p.value = 2 * pnorm(-abs(statistic)))
null <- -n * log(2)
stats <- tibble(mod = names(models), logLik = unname(vapply(models, `[[`, 1, "logLik")), null.logLik = null, AIC = 2 * k - 2 * logLik,
  BIC = round(k * log(n) - 2 * logLik, 4), r.squared = 1 - logLik / null, adj.r.squared = 1 - (logLik - k) / null, nobs = n)

dir.create("data/results", recursive = TRUE, showWarnings = FALSE)
# The method first, so that an interruption never leaves results without it.
jsonlite::write_json(list(artifact_key = datafile, run_name = specif, method = "paired_logit", num_runs = num_runs, successful_runs = length(models),
  seed = seed, integer_count = integer_count, variables = terms), sprintf("data/results/spatialdc_meta_%s_%s.json", datafile, specif), auto_unbox = TRUE)
write_csv(coefs, sprintf("data/results/spatialdc_coefs_%s_%s.csv", datafile, specif))
write_csv(stats, sprintf("data/results/spatialdc_loglik_%s_%s.csv", datafile, specif))
saveRDS(models, sprintf("data/results/spatialdc_models_%s_%s.rds", datafile, specif))
