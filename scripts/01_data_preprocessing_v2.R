# CSE 5830 -- Stage 01 revision: daily RV with session-level quality checks
# Run from the project root. Requires arrow and data.table.
# Does not overwrite stage-01 outputs or the raw data.
# Same fixed 5-minute closing-price grid and 1e4 scaling as stage 01.
# Candidate rules are provisional, not validated on the full raw dataset.
library(arrow)
library(data.table)

assets <- c("AAPL", "AMZN", "GLD", "JPM", "MSFT", "NVDA", "SPY", "TLT", "WMT", "XOM")
start_date <- as.Date("2022-03-07")
end_date <- as.Date("2026-11-18")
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

# 2. Candidate session-level quality rules.
# Fraction fresh is measured over ALL scheduled 5-minute endpoints, including
# endpoints before the first observed bar. No carry-forward across dates.
profiles <- data.table(
  profile = c("A_conservative", "B_balanced", "C_sensitivity"),
  fresh_age = c(5L, 10L, 10L),
  min_fresh = c(.95, .95, .90),
  max_age_allowed = c(15L, 30L, 30L),
  first_grid_allowed = c(10L, 10L, 15L),
  last_age_allowed = c(5L, 10L, 15L)
)

# Bar labels are start times; bar Close becomes available one minute later.
# At each grid endpoint use the last available close. When the first grid
# endpoint is unavailable, start at the first available endpoint (no backfill).
# All remaining returns are on the 5-minute grid, including zero returns from
# carried prices. A stale interval can move its price change into a later return.
sample_day <- function(bar_end, close, session_minutes) {
  stopifnot(length(bar_end) == length(close),
            !is.unsorted(bar_end, strictly = TRUE),
            all(is.finite(close) & close > 0))
  grid <- seq.int(5L, session_minutes, by = 5L)
  ix <- findInterval(grid, bar_end)
  has <- ix > 0L
  price <- age <- rep(NA_real_, length(grid))
  price[has] <- close[ix[has]]
  age[has] <- grid[has] - bar_end[ix[has]]
  stopifnot(all(age[has] >= 0))
  if (!any(has)) {
    return(list(n_bars = length(close), first_grid = NA_integer_,
                last_age = NA_real_, max_age = NA_real_, fresh5 = 0,
                fresh10 = 0, repeated = 0L, n_returns = 0L,
                expected_returns = length(grid)-1L, rv_candidate = NA_real_))
  }
  first <- which(has)[1L]
  rr <- diff(log(price[first:length(grid)]))
  rv <- if (length(rr) && all(is.finite(rr))) 1e4 * sum(rr^2) else NA_real_
  list(n_bars = length(close), first_grid = grid[first],
       last_age = tail(age, 1L), max_age = max(age[has]),
       fresh5 = sum(age <= 5L, na.rm = TRUE)/length(grid),
       fresh10 = sum(age <= 10L, na.rm = TRUE)/length(grid),
       repeated = sum(diff(ix) == 0L & head(ix,-1L) > 0L),
       n_returns = length(rr), expected_returns = length(grid)-1L,
       rv_candidate = rv)
}
# Synthetic alignment and missing-first-endpoint checks.
t1 <- sample_day(c(1L,5L,11L), c(100,101,103), 15L)
stopifnot(t1$first_grid == 5L, t1$last_age == 4L, t1$max_age == 5L,
          t1$repeated == 1L, t1$n_returns == 2L,
          isTRUE(all.equal(t1$rv_candidate, 1e4*log(103/101)^2)))
t2 <- sample_day(c(6L,10L,15L), c(100,102,104), 15L)
stopifnot(t2$first_grid == 10L, t2$n_returns == 1L,
          isTRUE(all.equal(t2$rv_candidate, 1e4*log(104/102)^2)))

read_asset <- function(f, ticker_name) {
  message("Processing ", ticker_name)
  dt <- as.data.table(read_parquet(f, col_select=c("datetime","Close")))
  stopifnot(inherits(dt$datetime,"POSIXct"), !anyNA(dt$datetime),
            all(is.finite(dt$Close) & dt$Close > 0), !anyDuplicated(dt$datetime))
  # The naive Parquet clock labels are Eastern wall time encoded as UTC.
  dt[, date := as.Date(datetime, tz="UTC")]
  clock <- as.POSIXlt(dt$datetime, tz="UTC")
  stopifnot(all(clock$sec == 0))
  dt[, minute_offset := 60L*clock$hour + clock$min - 570L]
  dt <- dt[date >= start_date & date <= end_date]
  if (any(!dt$date %in% calendar$date)) stop("Unexpected session for ", ticker_name)
  if (any(dt$minute_offset < 0 | dt$minute_offset >= 390)) stop("Unexpected clock for ",ticker_name)
  dt <- merge(dt[,.(date,minute_offset,Close)], calendar, by="date")
  dt <- dt[minute_offset < session_minutes]
  dt[, bar_end := minute_offset + 1L]
  setorder(dt,date,bar_end)
  daily <- dt[, sample_day(bar_end,Close,session_minutes[1L]), by=date]
  daily <- merge(calendar,daily,by="date",all.x=TRUE,sort=TRUE)
  daily[,ticker := ticker_name]
  daily[is.na(n_bars),n_bars := 0L]
  daily
}
quality <- rbindlist(lapply(seq_along(files),function(i) read_asset(files[i],assets[i])))
setorder(quality,date,ticker)
stopifnot(nrow(quality)==nrow(calendar)*length(assets), !anyDuplicated(quality[,.(date,ticker)]))

# 3. Keep actual RV for a session only if the quality rules pass.
# No scaling by the number of returns and no imputation of daily RV.
# Missing RV rows stay in the calendar, including the known provider outage.
candidates <- rbindlist(lapply(seq_len(nrow(profiles)), function(i) {
  rule <- profiles[i]
  q <- copy(quality)
  q[,profile := rule$profile]
  fresh <- if (rule$fresh_age == 5L) q$fresh5 else q$fresh10
  q[, `:=`(bad_fresh = is.na(fresh) | fresh < rule$min_fresh,
           bad_max_age = is.na(max_age) | max_age > rule$max_age_allowed,
           bad_start = is.na(first_grid) | first_grid > rule$first_grid_allowed,
           bad_end = is.na(last_age) | last_age > rule$last_age_allowed,
           bad_rv = !is.finite(rv_candidate) | rv_candidate <= 0)]
  q[,accepted := !(known_outage | bad_fresh | bad_max_age | bad_start | bad_end | bad_rv)]
  q[,rv := fifelse(accepted,rv_candidate,NA_real_)]
  q
}))
stopifnot(all(is.na(candidates[known_outage==TRUE,rv])))
write_parquet(as.data.frame(candidates),file.path(out,"rv_v2_diagnostics.parquet"))
fwrite(profiles,file.path(out,"rv_v2_profiles.csv"))

coverage_v2 <- candidates[,.(sessions=.N, usable=sum(accepted),
  missing=sum(!accepted), late_start=sum(accepted & first_grid>5L,na.rm=TRUE),
  median_fresh5=median(fresh5,na.rm=TRUE),median_fresh10=median(fresh10,na.rm=TRUE),
  bad_fresh=sum(bad_fresh),bad_max_age=sum(bad_max_age),
  bad_start=sum(bad_start),bad_end=sum(bad_end),bad_rv=sum(bad_rv)),by=.(profile,ticker)]
fwrite(coverage_v2,file.path(out,"rv_v2_coverage.csv"))

# 4. Build all candidate panels, preserving scheduled sessions.
# Count full consecutive windows with actual data only, before any imputation.
# Split by calendar date (not by complete cases). Windows may use earlier split
# history, but forecast targets must lie in the assigned split.
n <- nrow(calendar)
split <- rep("test",n)
split[seq_len(floor(.6*n))] <- "train"
split[seq.int(floor(.6*n)+1L,floor(.8*n))] <- "validation"
window_ends <- function(ok,size) {
  n <- length(ok)
  ans <- rep(FALSE,n)
  if (size > n) return(ans)
  cs <- c(0L,cumsum(!ok))
  idx <- seq.int(size,n)
  ans[idx] <- (cs[idx+1L]-cs[idx-size+1L]) == 0L
  ans
}
stopifnot(identical(window_ends(c(TRUE,TRUE,FALSE,TRUE,TRUE),2L),c(FALSE,TRUE,FALSE,FALSE,TRUE)))

panel_list <- lapply(profiles$profile,function(pr) {
  wide <- dcast(candidates[profile==pr],date~ticker,value.var="rv")
  setcolorder(wide,c("date",assets))
  stopifnot(identical(wide$date,calendar$date))
  wide[, `:=`(early_close=date %in% early, known_outage=date %in% known_outage)]
  write_parquet(as.data.frame(wide),file.path(out,paste0("rv_v2_",pr,".parquet")))
  wide
})
names(panel_list) <- profiles$profile
windows_v2 <- rbindlist(lapply(names(panel_list),function(pr) {
  wide <- panel_list[[pr]]
  rbindlist(lapply(list(assets,setdiff(assets,"GLD")),function(universe) {
    ok <- complete.cases(wide[,..universe])
    # H5 windows: 22-day history + 5 realized future targets. Count by last
    # target, and disallow future targets crossing a split boundary.
    h5 <- window_ends(ok,27L)
    same_split <- rep(FALSE,n)
    same_split[5:n] <- split[5:n] == split[1:(n-4L)]
    h5 <- h5 & same_split
    rbindlist(lapply(c("all","train","validation","test"),function(s) {
      mask <- if(s=="all") rep(TRUE,n) else split==s
      data.table(profile=pr,universe=if(length(universe)==10L) "all_10" else "without_GLD",
        split=s,sessions=sum(mask),complete_days=sum(ok & mask),
        AR1_rows=sum(window_ends(ok,2L)&mask),AR3_rows=sum(window_ends(ok,4L)&mask),
        AR5_rows=sum(window_ends(ok,6L)&mask),AR10_rows=sum(window_ends(ok,11L)&mask),
        HAR_rows=sum(window_ends(ok,23L)&mask),HAR_H5_windows=sum(h5&mask))
    }))
  }))
}))
fwrite(windows_v2,file.path(out,"rv_v2_windows.csv"))
# Individual HAR and independent AR rows, which need not have all assets observed.
individual_v2 <- rbindlist(lapply(names(panel_list),function(pr) {
  wide <- panel_list[[pr]]
  rbindlist(lapply(assets,function(a) {
    ok <- is.finite(wide[[a]])
    data.table(profile=pr,ticker=a,AR10_rows=sum(window_ends(ok,11L)),
               HAR_rows=sum(window_ends(ok,23L)))
  }))
}))
fwrite(individual_v2,file.path(out,"rv_v2_individual_windows.csv"))

# 5. Verify overlapping strict-stage RV values where available. With a full
# starting grid and the same sampled prices, both methods should agree.
old_file <- file.path(out,"rv_diagnostics.parquet")
if (file.exists(old_file)) {
  old <- as.data.table(read_parquet(old_file,col_select=c("date","ticker","rv_15")))
  overlap <- merge(quality[,.(date,ticker,rv_candidate,first_grid)],old,by=c("date","ticker"))
  overlap <- overlap[is.finite(rv_15)&is.finite(rv_candidate)&first_grid==5L]
  if(nrow(overlap)) {
    err <- max(abs(overlap$rv_candidate-overlap$rv_15))
    message("Max absolute RV difference on ",nrow(overlap)," overlapping rows: ",format(err))
    stopifnot(isTRUE(all.equal(overlap$rv_candidate,overlap$rv_15,tolerance=1e-10)))
  }
}
cat("\nCandidate quality rules:\n"); print(profiles)
cat("\nUsable days by asset:\n"); print(dcast(coverage_v2,ticker~profile,value.var="usable"))
cat("\nAll-sample joint windows:\n"); print(windows_v2[split=="all"])
cat("\nJoint windows by split (all 10):\n"); print(windows_v2[split!="all" & universe=="all_10"])
cat("\nIndividual model windows:\n"); print(individual_v2[profile=="B_balanced"])
cat("\nQuality check on Nov 18 2026:\n"); print(candidates[date==end_date & profile=="B_balanced",.(ticker,first_grid,last_age,max_age,fresh10,n_returns,rv)])
cat("\nDone. Do not select a final panel until coverage and quality diagnostics are reviewed.\n")
