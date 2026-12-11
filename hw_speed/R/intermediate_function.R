# Intermediate optimization of causality_pred()
# Based on funtimes version 10.0.
#
# Optimization:
# Precompute predictor matrices outside the forecasting
# and bootstrap loops to reduce redundant allocations.
#
# The original statistical methodology is retained.

# Statistical helper from funtimes 10.0
caustests <- function(efull, eres) {

    dt <- efull^2 - eres^2
    mlmt <- lm(dt ~ 1)

    tmp1 <- efull - eres
    tmp2 <- efull + eres

    mlm <- lm(tmp1 ~ tmp2 - 1)

    P <- length(efull)
    L2full <- sum(efull^2)

    EN <- P * sum(eres^2 - eres * efull) / L2full
    OOSF <- -P * sum(dt) / L2full

    c(
        MSEt = summary(mlmt)$coefficients[3],
        MSEcor = summary(mlm)$coefficients[3],
        OOSF = OOSF,
        EN = EN
    )
}


causality_pred_intermediate <- function(
        y,
        cause = NULL,
        p = NULL,
        p.free = FALSE,
        lag.restrict = 0L,
        lag.max = NULL,
        ic = TRUE,
        k = 2,
        B = 500L,
        test = 0.3,
        cl = 1L
) {

    # Input validation
    if (!is.null(lag.max) && any(lag.max < 1L)) {
        stop("lag.max must be positive integer(s).")
    }

    if (!is.null(p) && any(p < 1L)) {
        stop("p must be positive integer(s).")
    }

    # Parallel configuration
    bootparallel <- FALSE

    if (is.list(cl)) {
        bootparallel <- TRUE
    } else {

        if (is.null(cl)) {
            cores <- parallel::detectCores()
        } else {
            cores <- cl
        }

        if (cores > 1) {
            bootparallel <- TRUE
            cl <- parallel::makeCluster(cores)

            on.exit(
                parallel::stopCluster(cl),
                add = TRUE
            )
        }
    }

    # Identify explanatory and dependent variables
    varnames <- colnames(y)

    if (length(varnames) != 2) {
        stop("y must have 2 columns")
    }

    if (is.null(cause)) {
        cause <- varnames[2]
    }

    dep <- setdiff(varnames, cause)[1]

    n <- nrow(y)

    # Training and testing sizes
    if (test < 1) {
        n_train <- round(n * (1 - test))
    } else {
        n_train <- n - test
    }

    n_test <- n - n_train

    # Information criterion and lag selection
    if (ic) {

        if (is.null(p) && is.null(lag.max)) {
            stop("Please specify p or lag.max.")
        }

        if (!is.null(lag.max)) {

            if (length(lag.max) == 2) {
                p.free <- TRUE
            } else {
                lag.max <- rep(lag.max[1], 2)
            }

            maxl <- max(lag.max)

            if (lag.restrict >= lag.max[2]) {
                warning(
                    paste0(
                        "lag.restrict >= lag.max or lag.max[2]. ",
                        "Using lag.restrict = 0 instead."
                    )
                )

                lag.restrict <- 0
            }

            if (lag.restrict > 0) {

                lagX <- embed(
                    y[1:n_train, cause],
                    maxl + 1
                )[, -c(1:(lag.restrict + 1)), drop = FALSE]

            } else {

                lagX <- embed(
                    y[1:n_train, cause],
                    maxl + 1
                )[, -1, drop = FALSE]
            }

            lagY <- embed(
                y[1:n_train, dep],
                maxl + 1
            )

            if (p.free) {

                best.ic <- Inf

                for (p1 in 1:lag.max[1]) {

                    for (p2 in (lag.restrict + 1):lag.max[2]) {

                        fit <- stats::lm.fit(
                            x = cbind(
                                1,
                                lagY[, 2:(p1 + 1)],
                                lagX[, 1:(p2 - lag.restrict),
                                     drop = FALSE]
                            ),
                            y = lagY[, 1]
                        )

                        nfit <- length(fit$residuals)
                        edf <- nfit - fit$df.residual
                        RSS <- sum(fit$residuals^2, na.rm = TRUE)
                        dev <- nfit * log(RSS / nfit)
                        fit.ic <- dev + k * edf

                        if (fit.ic < best.ic) {
                            best.ic <- fit.ic
                            p <- c(p1, p2)
                        }
                    }
                }

            } else {

                IC <- sapply(
                    (lag.restrict + 1):lag.max[2],
                    function(s) {

                        fit <- stats::lm.fit(
                            x = cbind(
                                1,
                                lagY[, 2:(s + 1)],
                                lagX[, 1:(s - lag.restrict),
                                     drop = FALSE]
                            ),
                            y = lagY[, 1]
                        )

                        nfit <- length(fit$residuals)
                        edf <- nfit - fit$df.residual
                        RSS <- sum(fit$residuals^2, na.rm = TRUE)
                        dev <- nfit * log(RSS / nfit)

                        dev + k * edf
                    }
                )

                p <- which.min(IC) + lag.restrict
            }
        }
    }

    # Prepare selected lag orders
    if (length(p) == 2) {
        p.free <- TRUE
    } else {
        p <- rep(p[1], 2)
    }

    maxp <- max(p)

    if (lag.restrict >= p[2]) {

        warning(
            paste0(
                "lag.restrict >= p or p[2]. ",
                "Using lag.restrict = 0 instead."
            )
        )

        lag.restrict <- 0
    }

    # Construct lagged variables
    if (lag.restrict > 0) {

        lagX <- embed(
            y[, cause],
            maxp + 1
        )[, -c(1:(lag.restrict + 1)), drop = FALSE]

    } else {

        lagX <- embed(
            y[, cause],
            maxp + 1
        )[, -1, drop = FALSE]
    }

    lagY <- embed(y[, dep], maxp + 1)

    # INTERMEDIATE OPTIMIZATION
    # Construct predictor matrices only once.

    X_restricted <- cbind(
        1,
        lagY[, 2:(p[1] + 1), drop = FALSE]
    )

    X_full <- cbind(
        X_restricted,
        lagX[, 1:(p[2] - lag.restrict), drop = FALSE]
    )

    # Observed forecasting
    FCST <- sapply(1:n_test - 1, function(i) {

        end <- n_train - maxp + i
        rows <- 1:end

        m_yx <- stats::lm.fit(
            x = X_full[rows, , drop = FALSE],
            y = lagY[rows, 1, drop = FALSE]
        )

        m_y <- stats::lm.fit(
            x = X_restricted[rows, , drop = FALSE],
            y = lagY[rows, 1, drop = FALSE]
        )

        c(
            m_yx$coefficients %*% X_full[end + 1, ],
            m_y$coefficients %*% X_restricted[end + 1, ]
        )
    })

    # Observed forecast errors
    efull <- y[(n_train + 1):n, dep] - FCST[1, ]
    eres <- y[(n_train + 1):n, dep] - FCST[2, ]

    OBS <- caustests(efull, eres)

    # Fit the restricted model
    m_y <- stats::lm.fit(
        x = X_restricted,
        y = lagY[, 1, drop = FALSE]
    )

    m_y_fit <- m_y$fitted.values
    m_y_res <- m_y$residuals

    # Shared bootstrap function
    bootstrap_once <- function(b) {

        dy_boot <- m_y_fit +
            sample(m_y_res, replace = TRUE)

        FCST <- sapply(1:n_test - 1, function(i) {

            end <- n_train - maxp + i
            rows <- 1:end

            m_yx <- stats::lm.fit(
                x = X_full[rows, , drop = FALSE],
                y = dy_boot[rows]
            )

            m_y <- stats::lm.fit(
                x = X_restricted[rows, , drop = FALSE],
                y = dy_boot[rows]
            )

            c(
                m_yx$coefficients %*% X_full[end + 1, ],
                m_y$coefficients %*% X_restricted[end + 1, ]
            )
        })

        efullb <- dy_boot[(n_train + 1):n - maxp] -
            FCST[1, ]

        eresb <- dy_boot[(n_train + 1):n - maxp] -
            FCST[2, ]

        caustests(efullb, eresb)
    }

    # Execute bootstrap simulations
    if (bootparallel) {

        parallel::clusterExport(
            cl,
            varlist = "caustests",
            envir = environment()
        )

        BOOT0 <- parallel::parSapply(
            cl,
            X = 1:B,
            FUN = bootstrap_once
        )

    } else {

        BOOT0 <- sapply(
            1:B,
            FUN = bootstrap_once
        )
    }

    # Return observed statistics and bootstrap p-values
    list(

        stat = data.frame(

            MSEt = c(
                OBS["MSEt"],
                (sum(BOOT0["MSEt", ] <= OBS["MSEt"]) + 1) /
                    (B + 1)
            ),

            MSEcor = c(
                OBS["MSEcor"],
                (sum(BOOT0["MSEcor", ] <= OBS["MSEcor"]) + 1) /
                    (B + 1)
            ),

            OOSF = c(
                OBS["OOSF"],
                (sum(BOOT0["OOSF", ] >= OBS["OOSF"]) + 1) /
                    (B + 1)
            ),

            EN = c(
                OBS["EN"],
                (sum(BOOT0["EN", ] >= OBS["EN"]) + 1) /
                    (B + 1)
            ),

            row.names = c("stat_obs", "p_boot")
        ),

        cause = cause,
        p = p
    )
}

