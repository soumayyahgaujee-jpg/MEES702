causality_pred <-
function (y, cause = NULL, p = NULL, p.free = FALSE, lag.restrict = 0L, 
    lag.max = NULL, ic = TRUE, k = 2, B = 500L, test = 0.29999999999999999, 
    cl = 1L) 
{
    if (!is.null(lag.max) && any(lag.max < 1L)) {
        stop("lag.max must be positive integer(s).")
    }
    if (!is.null(p) && any(p < 1L)) {
        stop("p must be positive integer(s).")
    }
    bootparallel <- FALSE
    if (is.list(cl)) {
        bootparallel <- TRUE
        clStop <- FALSE
    }
    else {
        if (is.null(cl)) {
            cores <- parallel::detectCores()
        }
        else {
            cores <- cl
        }
        if (cores > 1) {
            bootparallel <- TRUE
            cl <- parallel::makeCluster(cores)
            clStop <- TRUE
        }
    }
    varnames <- colnames(y)
    if (length(varnames) != 2) 
        stop("y must have 2 columns")
    if (is.null(cause)) {
        cause <- varnames[2]
    }
    dep <- setdiff(varnames, cause)[1]
    n <- nrow(y)
    if (test < 1) {
        n_train <- round(n * (1 - test))
    }
    else {
        n_train <- n - test
    }
    n_test <- n - n_train
    if (ic) {
        if (is.null(p) && is.null(lag.max)) {
            stop("Please specify p or lag.max.")
        }
        if (!is.null(lag.max)) {
            if (length(lag.max) == 2) {
                p.free = TRUE
            }
            else {
                lag.max <- rep(lag.max[1], 2)
            }
            maxl <- max(lag.max)
            if (lag.restrict >= lag.max[2]) {
                warning("lag.restrict >= lag.max or lag.max[2]. Using lag.restrict = 0 instead.")
                lag.restrict <- 0
            }
            if (lag.restrict > 0) {
                lagX <- embed(y[1:n_train, cause], maxl + 1)[, 
                  -c(1:(lag.restrict + 1)), drop = FALSE]
            }
            else {
                lagX <- embed(y[1:n_train, cause], maxl + 1)[, 
                  -1, drop = FALSE]
            }
            lagY <- embed(y[1:n_train, dep], maxl + 1)
            if (p.free) {
                best.ic <- Inf
                for (p1 in 1:lag.max[1]) {
                  for (p2 in (lag.restrict + 1):lag.max[2]) {
                    fit <- stats::lm.fit(x = cbind(1, lagY[, 
                      2:(p1 + 1)], lagX[, 1:(p2 - lag.restrict), 
                      drop = FALSE]), y = lagY[, 1])
                    nfit <- length(fit$residuals)
                    edf <- nfit - fit$df.residual
                    RSS <- sum(fit$residuals^2, na.rm = TRUE)
                    dev <- nfit * log(RSS/nfit)
                    fit.ic <- dev + k * edf
                    if (fit.ic < best.ic) {
                      best.ic <- fit.ic
                      p <- c(p1, p2)
                    }
                  }
                }
            }
            else {
                IC <- sapply((lag.restrict + 1):lag.max[2], function(s) {
                  fit <- stats::lm.fit(x = cbind(1, lagY[, 2:(s + 
                    1)], lagX[, 1:(s - lag.restrict), drop = FALSE]), 
                    y = lagY[, 1])
                  nfit <- length(fit$residuals)
                  edf <- nfit - fit$df.residual
                  RSS <- sum(fit$residuals^2, na.rm = TRUE)
                  dev <- nfit * log(RSS/nfit)
                  dev + k * edf
                })
                p <- which.min(IC) + lag.restrict
            }
        }
    }
    if (length(p) == 2) {
        p.free = TRUE
    }
    else {
        p <- rep(p[1], 2)
    }
    maxp <- max(p)
    if (lag.restrict >= p[2]) {
        warning("lag.restrict >= p or p[2]. Using lag.restrict = 0 instead.")
        lag.restrict <- 0
    }
    if (lag.restrict > 0) {
        lagX <- embed(y[, cause], maxp + 1)[, -c(1:(lag.restrict + 
            1)), drop = FALSE]
    }
    else {
        lagX <- embed(y[, cause], maxp + 1)[, -1, drop = FALSE]
    }
    lagY <- embed(y[, dep], maxp + 1)
    n_actual <- nrow(lagY)
    FCST <- sapply(1:n_test - 1, function(i) {
        m_yx <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - 
            maxp + i), 2:(p[1] + 1), drop = FALSE], lagX[1:(n_train - 
            maxp + i), 1:(p[2] - lag.restrict), drop = FALSE]), 
            y = lagY[1:(n_train - maxp + i), 1, drop = FALSE])
        m_y <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - maxp + 
            i), 2:(p[1] + 1), drop = FALSE]), y = lagY[1:(n_train - 
            maxp + i), 1, drop = FALSE])
        c(m_yx$coefficients %*% c(1, lagY[(n_train - maxp + i + 
            1), 2:(p[1] + 1)], lagX[(n_train - maxp + i + 1), 
            1:(p[2] - lag.restrict)]), m_y$coefficients %*% c(1, 
            lagY[(n_train - maxp + i + 1), 2:(p[1] + 1)]))
    })
    efull <- y[(n_train + 1):n, dep] - FCST[1, ]
    eres <- y[(n_train + 1):n, dep] - FCST[2, ]
    OBS <- caustests(efull, eres)
    m_y <- stats::lm.fit(x = cbind(1, lagY[, 2:(p[1] + 1), drop = FALSE]), 
        y = lagY[, 1, drop = FALSE])
    m_y_fit <- m_y$fitted.values
    m_y_res <- m_y$residuals
    if (bootparallel) {
        BOOT0 <- parallel::parSapply(cl, X = 1:B, FUN = function(b) {
            dy_boot <- m_y_fit + sample(m_y_res, replace = TRUE)
            FCST <- sapply(1:n_test - 1, function(i) {
                m_yx <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - 
                  maxp + i), 2:(p[1] + 1), drop = FALSE], lagX[1:(n_train - 
                  maxp + i), 1:(p[2] - lag.restrict), drop = FALSE]), 
                  y = dy_boot[1:(n_train - maxp + i)])
                m_y <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - 
                  maxp + i), 2:(p[1] + 1), drop = FALSE]), y = dy_boot[1:(n_train - 
                  maxp + i)])
                c(m_yx$coefficients %*% c(1, lagY[(n_train - 
                  maxp + i + 1), 2:(p[1] + 1)], lagX[(n_train - 
                  maxp + i + 1), 1:(p[2] - lag.restrict)]), m_y$coefficients %*% 
                  c(1, lagY[(n_train - maxp + i + 1), 2:(p[1] + 
                    1)]))
            })
            efullb <- dy_boot[(n_train + 1):n - maxp] - FCST[1, 
                ]
            eresb <- dy_boot[(n_train + 1):n - maxp] - FCST[2, 
                ]
            caustests(efullb, eresb)
        })
        if (clStop) {
            parallel::stopCluster(cl)
        }
    }
    else {
        BOOT0 <- sapply(1:B, FUN = function(b) {
            dy_boot <- m_y_fit + sample(m_y_res, replace = TRUE)
            FCST <- sapply(1:n_test - 1, function(i) {
                m_yx <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - 
                  maxp + i), 2:(p[1] + 1), drop = FALSE], lagX[1:(n_train - 
                  maxp + i), 1:(p[2] - lag.restrict), drop = FALSE]), 
                  y = dy_boot[1:(n_train - maxp + i)])
                m_y <- stats::lm.fit(x = cbind(1, lagY[1:(n_train - 
                  maxp + i), 2:(p[1] + 1), drop = FALSE]), y = dy_boot[1:(n_train - 
                  maxp + i)])
                c(m_yx$coefficients %*% c(1, lagY[(n_train - 
                  maxp + i + 1), 2:(p[1] + 1)], lagX[(n_train - 
                  maxp + i + 1), 1:(p[2] - lag.restrict)]), m_y$coefficients %*% 
                  c(1, lagY[(n_train - maxp + i + 1), 2:(p[1] + 
                    1)]))
            })
            efullb <- dy_boot[(n_train + 1):n - maxp] - FCST[1, 
                ]
            eresb <- dy_boot[(n_train + 1):n - maxp] - FCST[2, 
                ]
            caustests(efullb, eresb)
        })
    }
    list(stat = data.frame(MSEt = c(OBS["MSEt"], (sum(BOOT0["MSEt", 
        ] <= OBS["MSEt"]) + 1)/(B + 1)), MSEcor = c(OBS["MSEcor"], 
        (sum(BOOT0["MSEcor", ] <= OBS["MSEcor"]) + 1)/(B + 1)), 
        OOSF = c(OBS["OOSF"], (sum(BOOT0["OOSF", ] >= OBS["OOSF"]) + 
            1)/(B + 1)), EN = c(OBS["EN"], (sum(BOOT0["EN", ] >= 
            OBS["EN"]) + 1)/(B + 1)), row.names = c("stat_obs", 
            "p_boot")), cause = cause, p = p)
}
