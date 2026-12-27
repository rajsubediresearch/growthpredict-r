# One page per window: parameter histograms above the fit and forecast. Base graphics.
plot_window <- function(run, window = run$windows[[1]]$window) {
  w <- Filter(function(x) x$window == window, run$windows)[[1]]
  o <- run$options; f <- w$forecast; n <- o$windowsize1
  p <- w$params[w$params$estimated, ]; k <- nrow(p)
  old <- par(no.readonly = TRUE); on.exit(par(old))
  layout(rbind(seq_len(k), rep(k + 1, k)), heights = c(1, 1.7))
  par(mar = c(4, 4, 3, 1))
  for (j in seq_len(k)) {
    x <- w$Pboot[, p$parameter[j]]
    hist(x, main = sprintf("%s = %.3g (%.3g, %.3g)", p$parameter[j], p$estimate[j], p$lower[j], p$upper[j]),
         xlab = p$parameter[j], col = "grey85", border = "white", cex.main = 0.85)
    abline(v = c(p$lower[j], p$upper[j]), lty = 2, col = "#B2182B")
    abline(v = p$estimate[j], lwd = 2, col = "#B2182B")
  }
  lo <- f[["q0.025"]]; hi <- f[["q0.975"]]
  plot(f$time, f[["q0.5"]], type = "n", ylim = c(0, max(hi, f$observed, na.rm = TRUE) * 1.05),
       xlab = "Time", ylab = paste(o$caddisease, o$datatype),
       main = sprintf("%s fit, window starting at row %d", model_name(o$flag1), window))
  polygon(c(f$time, rev(f$time)), c(lo, rev(hi)), col = "#D1E5F0", border = NA)
  lines(f$time, f[["q0.5"]], lwd = 2, col = "#2166AC")
  if (o$forecastingperiod > 0) abline(v = f$time[n], lty = 2)
  cal <- f$period == "calibration"
  points(f$time[cal], f$observed[cal], pch = 19)
  points(f$time[!cal], f$observed[!cal], pch = 1)
  legend("topright", bty = "n", c("Data used to fit", if (o$forecastingperiod > 0) "Later data", "Median", "95% PI"),
         pch = c(19, if (o$forecastingperiod > 0) 1, NA, 15), lty = c(NA, if (o$forecastingperiod > 0) NA, 1, NA),
         col = c("black", if (o$forecastingperiod > 0) "black", "#2166AC", "#D1E5F0"), pt.cex = 1.2)
}
