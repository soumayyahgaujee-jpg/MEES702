
# Final optimization of funtimes::causality_pred()
# Based on funtimes version 10.0.
#
# Optimizations:
# 1. Precompute predictor matrices.
# 2. Precompute QR decompositions for forecasting windows.
# 3. Reuse QR decompositions across bootstrap replicates.
# 4. Consolidate sequential and parallel bootstrap code.
# 5. Automatically clean up internally created clusters.


# Statistical helper retained from the original implementation.

caustests_fast <- function(efull, eres) {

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


causality_pred_fast <- function(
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

    # Identify variables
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

    # OPTIMIZATION 1:
    # Precompute predictor matrices.

    X_restricted <- cbind(
        1,
        lagY[, 2:(p[1] + 1), drop = FALSE]
    )

    X_full <- cbind(
        X_restricted,
        lagX[, 1:(p[2] - lag.restrict), drop = FALSE]
    )

    # Forecasting window endpoints
    train_ends <- n_train - maxp + (1:n_test - 1)

    # OPTIMIZATION 2:
    # Precompute QR decompositions.
    # The predictors are fixed across bootstrap replicates.

    qr_full <- lapply(train_ends, function(end) {

        qr(
            X_full[1:end, , drop = FALSE],
            tol = 1e-7,
            LAPACK = FALSE
        )
    })

    qr_restricted <- lapply(train_ends, function(end) {

        qr(
            X_restricted[1:end, , drop = FALSE],
            tol = 1e-7,
            LAPACK = FALSE
        )
    })

    # Precompute predictor rows for forecasting.
    prediction_full <- X_full[
        train_ends + 1,
        ,
        drop = FALSE
    ]

    prediction_restricted <- X_restricted[
        train_ends + 1,
        ,
        drop = FALSE
    ]

    # OPTIMIZATION 3:
    # Reuse the QR decompositions for different responses.

    forecast_response <- function(response) {

        vapply(
            seq_along(train_ends),
            function(j) {

                end <- train_ends[j]

                response_train <- response[1:end]

                coef_full <- qr.coef(
                    qr_full[[j]],
                    response_train
                )

                coef_restricted <- qr.coef(
                    qr_restricted[[j]],
                    response_train
                )

                c(
                    as.numeric(
                        coef_full %*% prediction_full[j, ]
                    ),

                    as.numeric(
                        coef_restricted %*%
                            prediction_restricted[j, ]
                    )
                )
            },
            FUN.VALUE = numeric(2)
        )
    }

    # Observed forecasts
    FCST <- forecast_response(lagY[, 1])

    efull <- y[(n_train + 1):n, dep] - FCST[1, ]
    eres <- y[(n_train + 1):n, dep] - FCST[2, ]

    OBS <- caustests_fast(efull, eres)

    # Fit the restricted model for bootstrap sampling.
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

        FCST <- forecast_response(dy_boot)

        efullb <- dy_boot[(n_train + 1):n - maxp] -
            FCST[1, ]

        eresb <- dy_boot[(n_train + 1):n - maxp] -
            FCST[2, ]

        caustests_fast(efullb, eresb)
    }

    # Execute bootstrap simulations
    if (bootparallel) {

        parallel::clusterExport(
            cl,
            varlist = "caustests_fast",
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

    # Return original output structure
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
