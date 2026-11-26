# CSE 5830: sparse Gamma DBN -- stage 01 (data preprocessing)
# Run from the project directory. Raw files are never modified.
# Calendar: NYSE official 2022-24 and 2024-26 holiday releases, plus Jan 9 2025 closure.
# Provider: https://hfdatalibrary.com/pages/docs and /pages/issues
# For the downloaded snapshot: 2022-03-07 to 2026-11-18.

library(arrow)
library(data.table)

assets <- c("AAPL", "AMZN", "GLD", "JPM", "MSFT", "NVDA", "SPY", "TLT", "WMT", "XOM")
start_date <- as.Date("2022-03-07")
end_date <- as.Date("2026-11-18")
thresholds <- c(5L, 10L, 15L) # maximum age in minutes since end of last observed bar
out <- "data/processed"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
files <- file.path("data/raw", paste0(assets, "_clean_1min.parquet"))
stopifnot(all(file.exists(files)))

# 1. Complete exchange-session index; do not derive lags from surviving RV rows.
closed <- as.Date(c(
  "2022-04-15", "2022-05-30", "2022-06-20", "2022-07-04", "2022-09-05", "2022-11-24", "2022-12-26",
  "2023-01-02", "2023-01-16", "2023-02-20", "2023-04-07", "2023-05-29", "2023-06-19", "2023-07-04", "2023-09-04", "2023-11-23", "2023-12-25",
  "2024-01-01", "2024-01-15", "2024-02-19", "2024-03-29", "2024-05-27", "2024-06-19", "2024-07-04", "2024-09-02", "2024-11-28", "2024-12-25",
  "2025-01-01", "2025-01-09", "2025-01-20", "2025-02-17", "2025-04-18", "2025-05-26", "2025-06-19", "2025-07-04", "2025-09-01", "2025-11-27", "2025-12-25",
  "2026-01-01", "2026-01-19", "2026-02-16", "2026-04-03", "2026-05-25", "2026-06-19", "2026-07-03", "2026-09-07"
))
early <- as.Date(c("2022-11-25", "2023-07-03", "2023-11-24", "2024-07-03", "2024-11-29", "2024-12-24", "2025-07-03", "2025-11-28", "2025-12-24"))
known_outage <- as.Date("2024-12-23")
dates <- seq(start_date, end_date, by = "day")
dates <- dates[as.POSIXlt(dates, tz = "UTC")$wday %in% 1:5 & !dates %in% closed]
calendar <- data.table(date = dates, session_minutes = ifelse(dates %in% early, 210L, 390L), known_outage = dates %in% known_outage)
stopifnot(nrow(calendar) == 1182L)

# 2. Previous-tick sampling at 09:35, 09:40, ..., actual session close.
# Close-only convention: first return is 09:35 -> 09:40 (77 returns on a full day).
# A bar labeled 09:34 becomes available at 09:35, not at 09:34.
# No interpolation, no future observations, no carrying prices across sessions.
sample_grid <- function(bar_end, close, session_minutes) {
  grid <- seq.int(5L, session_minutes, by = 5L)
  stopifnot(length(bar_end) == length(close), !is.unsorted(bar_end, strictly = TRUE))
  ix <- findInterval(grid, bar_end)
  price <- age <- rep(NA_real_, length(grid))
  has <- ix > 0L
  price[has] <- close[ix[has]]
  age[has] <- grid[has] - bar_end[ix[has]]
  stopifnot(all(age[has] >= 0))
  list(price = price, age = age, ix = ix)
}
# Small internal checks of sampling alignment and no look-ahead.
check <- sample_grid(c(1L, 5L, 11L), c(100, 101, 103), 15L)
stopifnot(identical(check$price, c(101, 101, 103)), identical(check$age, c(0, 5, 4)))
check2 <- sample_grid(c(6L, 10L), c(100, 102), 15L)
stopifnot(is.na(check2$price[1L]), check2$price[2L] == 102)

summarize_session <- function(bar_end, close, session_minutes, outage) {
  g <- sample_grid(bar_end, close, session_minutes)
  ans <- list(n_bars = length(close), expected_bars = session_minutes,
              expected_returns = length(g$price) - 1L,
              first_bar_offset = min(bar_end) - 1L,
              last_bar_offset = max(bar_end) - 1L,
              max_age = if (anyNA(g$age)) NA_real_ else max(g$age),
              n_exact_endpoints = sum(g$age == 0, na.rm = TRUE),
              repeated_endpoints = sum(diff(g$ix) == 0 & head(g$ix, -1) > 0L))
  for (s in thresholds) {
    valid <- is.finite(g$price) & g$price > 0 & !is.na(g$age) & g$age <= s
    pp <- g$price
    pp[!valid] <- NA_real_
    rr <- diff(log(pp))
    n_valid <- sum(is.finite(rr))
    candidate <- if (all(is.finite(rr))) 1e4 * sum(rr^2) else NA_real_
    ans[[paste0("valid_returns_", s)]] <- n_valid
    ans[[paste0("zero_rv_", s)]] <- !is.na(candidate) && candidate == 0
    # Strict baseline: all scheduled endpoints must pass, RV must be positive.
    # Known incomplete provider session is always unavailable, regardless of age cap.
    ans[[paste0("rv_", s)]] <- if (!outage && is.finite(candidate) && candidate > 0) candidate else NA_real_
  }
  ans
}

# 3. Read each Parquet file and compute each session independently.
# The timestamp[ns] field has no timezone. In this snapshot, formatting in UTC
# recovers the encoded Eastern wall-clock labels (verified against CSV preview).
# We use those clock labels directly rather than interpreting them as UTC instants.
read_asset <- function(f, ticker_name) {
  message("Processing ", ticker_name)
  dt <- as.data.table(read_parquet(f, col_select = c("datetime", "Close")))
  stopifnot(inherits(dt$datetime, "POSIXct"), !anyNA(dt$datetime),
            all(is.finite(dt$Close) & dt$Close > 0), !anyDuplicated(dt$datetime))
  dt[, date := as.Date(datetime, tz = "UTC")]
  clock <- as.POSIXlt(dt$datetime, tz = "UTC")
  stopifnot(all(clock$sec == 0))
  dt[, minute_offset := 60L * clock$hour + clock$min - 570L]
  dt <- dt[date >= start_date & date <= end_date]
  unexpected <- setdiff(dt$date, calendar$date)
  if (length(unexpected)) stop("Unexpected non-session date(s) for ", ticker_name, ": ", paste(as.Date(unexpected, origin = "1970-01-01"), collapse = ", "))
  missing_dates <- setdiff(calendar$date, dt$date)
  if (length(missing_dates)) message("Entire missing dates for ", ticker_name, ": ", length(missing_dates))
  if (any(dt$minute_offset < 0 | dt$minute_offset >= 390)) stop("Unexpected clock labels: verify timezone for ", ticker_name)
  dt <- merge(dt[, .(date, minute_offset, Close)], calendar, by = "date")
  removed <- dt[minute_offset >= session_minutes, .N]
  message("  post-close bars removed: ", removed)
  dt <- dt[minute_offset >= 0 & minute_offset < session_minutes]
  dt[, bar_end := minute_offset + 1L]
  setorder(dt, date, bar_end)
  daily <- dt[, summarize_session(bar_end, Close, session_minutes[1L], known_outage[1L]), by = date]
  daily <- merge(calendar, daily, by = "date", all.x = TRUE, sort = TRUE)
  daily[, ticker := ticker_name]
  daily[is.na(n_bars), n_bars := 0L]
  daily
}
long <- rbindlist(lapply(seq_along(files), function(i) read_asset(files[i], assets[i])))
setorder(long, date, ticker)
stopifnot(nrow(long) == length(assets) * nrow(calendar), !anyDuplicated(long[, .(date, ticker)]))
write_parquet(as.data.frame(long), file.path(out, "rv_diagnostics.parquet"))

# 4. Diagnostic summaries. No calendar rows are removed.
coverage <- long[, .(sessions = .N, median_bars = median(n_bars),
                     median_exact_endpoints = median(n_exact_endpoints, na.rm = TRUE),
                     median_max_age = median(max_age, na.rm = TRUE),
                     usable_5 = sum(is.finite(rv_5)), usable_10 = sum(is.finite(rv_10)),
                     usable_15 = sum(is.finite(rv_15)), zero_5 = sum(zero_rv_5, na.rm = TRUE)), by = ticker]
fwrite(coverage, file.path(out, "rv_coverage_summary.csv"))
print(coverage)

# Count contiguous blocks: L lag rows plus current target row, without closing gaps.
# For 5-step forecasting with a 22-day history, require 27 consecutive complete rows.
count_windows <- function(ok, size) {
  r <- rle(ok)
  sum(pmax(r$lengths[r$values] - size + 1L, 0L))
}
windows <- rbindlist(lapply(thresholds, function(s) {
  wide <- dcast(long, date ~ ticker, value.var = paste0("rv_", s))
  setcolorder(wide, c("date", assets))
  stopifnot(identical(wide$date, calendar$date))
  wide[, early_close := date %in% early]
  wide[, known_outage := date %in% known_outage]
  write_parquet(as.data.frame(wide), file.path(out, paste0("rv_wide_age", s, ".parquet")))
  rbindlist(lapply(list(assets, setdiff(assets, "GLD")), function(universe) {
    ok <- complete.cases(wide[, ..universe])
    data.table(max_age = s, universe = if (length(universe) == 10L) "all_10" else "without_GLD",
               sessions = length(ok), complete_days = sum(ok),
               AR1_rows = count_windows(ok, 2L), AR3_rows = count_windows(ok, 4L),
               AR5_rows = count_windows(ok, 6L), AR10_rows = count_windows(ok, 11L),
               HAR_rows = count_windows(ok, 23L), HAR_H5_windows = count_windows(ok, 27L))
  }))
}))
fwrite(windows, file.path(out, "rv_window_summary.csv"))
print(windows)
cat("\nKnown incomplete session:\n")
print(long[date == as.Date("2024-12-23"), .(date, ticker, n_bars, rv_5)])
cat("\nMost recent session:\n")
print(long[date == end_date, .(date, ticker, n_bars, max_age, rv_5, rv_10)])
cat("\nDone. Candidate RV panels saved; choose age limit only after coverage review.\n")
