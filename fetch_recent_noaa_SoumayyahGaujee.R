install.packages(c("httr2", "readr", "dplyr", "ggplot2"))

# Soumayyah Gaujee
# MEES 702 Homework: NOAA API Data Retrieval and Visualization Function

fetch_recent_noaa <- function(
        station = "8577330",
        product = c("water_temperature", "air_temperature", "wind"),
        days_back = 30,
        start_date = NULL,
        end_date = NULL,
        plot = TRUE,
        ...
) {

    # 1. Check that required packages are installed

    packages <- c("httr2", "readr", "dplyr", "ggplot2")

    for (pkg in packages) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stop(
                paste("Please install the required package:", pkg),
                call. = FALSE
            )
        }
    }

    # 2. Validate input arguments

    product <- match.arg(product)

    if (!is.character(station) ||
        length(station) != 1 ||
        is.na(station) ||
        !nzchar(trimws(station))) {
        stop("station must be a single non-empty character string.",
             call. = FALSE)
    }

    if (!is.logical(plot) ||
        length(plot) != 1 ||
        is.na(plot)) {
        stop("plot must be TRUE or FALSE.", call. = FALSE)
    }

    if (!is.numeric(days_back) ||
        length(days_back) != 1 ||
        !is.finite(days_back) ||
        days_back < 0 ||
        days_back != floor(days_back)) {
        stop("days_back must be a non-negative whole number.",
             call. = FALSE)
    }

    # 3. Validate and convert dates

    validate_date <- function(x, argument) {

        if (length(x) != 1 ||
            !(is.character(x) || inherits(x, "Date")) ||
            is.na(x)) {
            stop(paste(argument, "must be a valid date."),
                 call. = FALSE)
        }

        date_text <- as.character(x)

        if (!grepl("^\\d{4}-\\d{2}-\\d{2}$", date_text)) {
            stop(paste(argument, "must use YYYY-MM-DD format."),
                 call. = FALSE)
        }

        result <- tryCatch(
            as.Date(date_text, format = "%Y-%m-%d"),
            error = function(e) as.Date(NA_character_)
        )

        if (is.na(result) ||
            format(result, "%Y-%m-%d") != date_text) {
            stop(paste(argument, "must be a valid date."),
                 call. = FALSE)
        }

        return(result)
    }

    if (is.null(end_date)) {
        end_d <- Sys.Date()
    } else {
        end_d <- validate_date(end_date, "end_date")
    }

    if (is.null(start_date)) {
        start_d <- end_d - days_back
    } else {
        start_d <- validate_date(start_date, "start_date")
    }

    if (start_d > end_d) {
        stop("start_date cannot be after end_date.",
             call. = FALSE)
    }

    if (as.numeric(end_d - start_d) > 31) {
        stop("The requested date range cannot exceed 31 days.",
             call. = FALSE)
    }

    # 4. Build the NOAA API request

    url <- "https://api.tidesandcurrents.noaa.gov/api/prod/datagetter"

    req <- httr2::request(url)

    req <- httr2::req_url_query(
        req,
        station = station,
        product = product,
        begin_date = format(start_d, "%Y%m%d"),
        end_date = format(end_d, "%Y%m%d"),
        units = "metric",
        time_zone = "gmt",
        format = "csv",
        application = "MEES702"
    )

    # 5. Execute the HTTP request

    response <- tryCatch(
        httr2::req_perform(req),
        error = function(e) {
            stop(
                paste("NOAA API request failed:", conditionMessage(e)),
                call. = FALSE
            )
        }
    )

    response_text <- httr2::resp_body_string(response)

    # 6. Check for empty data or API errors

    if (!nzchar(trimws(response_text))) {
        stop("The NOAA API returned an empty response.",
             call. = FALSE)
    }

    if (grepl("^\\s*(\\{|Error|<)", response_text,
              ignore.case = TRUE)) {
        stop(
            paste("NOAA API returned an error:", response_text),
            call. = FALSE
        )
    }

    # 7. Parse the CSV response

    raw_data <- tryCatch(
        readr::read_csv(
            I(response_text),
            show_col_types = FALSE,
            trim_ws = TRUE
        ),
        error = function(e) {
            stop("Unable to parse the NOAA API response.",
                 call. = FALSE)
        }
    )

    if (nrow(raw_data) == 0) {
        stop("No observations were returned by the NOAA API.",
             call. = FALSE)
    }

    # Standardize column names

    names(raw_data) <- tolower(trimws(names(raw_data)))

    value_col <- switch(
        product,
        water_temperature = "water temperature",
        air_temperature = "air temperature",
        wind = "speed"
    )

    if (!all(c("date time", value_col) %in% names(raw_data))) {
        stop("Expected data columns were not found in the NOAA response.",
             call. = FALSE)
    }

    # 8. Create a standardized data frame

    df <- dplyr::transmute(
        raw_data,
        datetime = as.POSIXct(
            as.character(.data[["date time"]]),
            tz = "GMT",
            format = "%Y-%m-%d %H:%M"
        ),
        value = suppressWarnings(
            as.numeric(.data[[value_col]])
        )
    )

    # Remove missing observations and sort by date

    df <- dplyr::filter(
        df,
        !is.na(datetime),
        !is.na(value)
    )

    df <- dplyr::arrange(df, datetime)

    if (nrow(df) == 0) {
        stop("No valid observations were found.",
             call. = FALSE)
    }

    # 9. Generate a time series plot if requested

    if (plot) {

        product_label <- switch(
            product,
            water_temperature = "Water Temperature",
            air_temperature = "Air Temperature",
            wind = "Wind Speed"
        )

        measurement_units <- switch(
            product,
            water_temperature = "°C",
            air_temperature = "°C",
            wind = "m/s"
        )

        p <- ggplot2::ggplot(
            df,
            ggplot2::aes(x = datetime, y = value)
        ) +
            ggplot2::geom_line(...) +
            ggplot2::labs(
                title = paste(product_label, "- NOAA Station", station),
                subtitle = paste(start_d, "to", end_d),
                x = "Date and Time (GMT)",
                y = paste0(product_label, " (", measurement_units, ")")
            ) +
            ggplot2::theme_minimal()

        print(p)
    }

    # 10. Return the cleaned data frame

    return(df)
}
