## Plots of the GAMM effect curves (fig_T) and the shuffle-test t curves (fig_P).
.tw <- list(line = "#4a6fa5", shade = "#c3b6de", ref = "#8d889c", ink = "#1f1d2b")

shade <- function(w) {
  w <- w[!is.na(w$from) & w$p_uncorrected < 0.05, , drop = FALSE]
  if (!nrow(w)) return(list())
  w <- w[order(w$from), , drop = FALSE]
  lab <- ifelse(w$p_uncorrected < 0.001, "p < .001", sprintf("p = %.3f", w$p_uncorrected))
  list(ggplot2::annotate("rect", xmin = w$from, xmax = w$to, ymin = -Inf, ymax = Inf,
                         fill = .tw$shade, alpha = 0.35),
       ggplot2::annotate("text", x = (w$from + w$to) / 2, y = Inf, label = lab,
                         vjust = ifelse(seq_len(nrow(w)) %% 2 == 1, 1.3, 2.9), size = 3, colour = .tw$ink))
}

fig_T <- function(b, w, title, ylab = "Effect per +1 SD (a.u.)") {
  ggplot2::ggplot(b, ggplot2::aes(Time, beta)) +
    shade(w) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = .tw$ref) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = beta - 1.96 * se, ymax = beta + 1.96 * se),
                         alpha = 0.25, fill = .tw$line) +
    ggplot2::geom_line(linewidth = 0.9, colour = .tw$line) +
    ggplot2::labs(title = title, x = "Time (s)", y = ylab,
                  subtitle = "GAMM (model T) curve, pointwise SE ribbon; shaded = shuffle-test windows p < .05") +
    ggplot2::theme_minimal(base_size = 11)
}

fig_P <- function(cv, w, title) {
  tc <- cv$t_crit[1]
  hasB <- all(c("beta", "se") %in% names(cv))
  pT <- "t (item level)"; pB <- "effect per +1 SD (± 1.96 SE)"; lv <- if (hasB) c(pB, pT) else pT
  dt <- data.frame(Time = cv$Time, y = cv$t, lo = NA_real_, hi = NA_real_, panel = factor(pT, lv))
  if (hasB) dt <- rbind(data.frame(Time = cv$Time, y = cv$beta, lo = cv$beta - 1.96 * cv$se, hi = cv$beta + 1.96 * cv$se, panel = factor(pB, lv)), dt)
  ref <- data.frame(y = c(-tc, tc), panel = factor(pT, lv))
  ww <- w[!is.na(w$from) & w$p_uncorrected < 0.05, , drop = FALSE]; ww <- ww[order(ww$from), , drop = FALSE]
  p <- ggplot2::ggplot(dt, ggplot2::aes(Time, y))
  if (nrow(ww)) p <- p +
    ggplot2::annotate("rect", xmin = ww$from, xmax = ww$to, ymin = -Inf, ymax = Inf, fill = .tw$shade, alpha = 0.35) +
    ggplot2::geom_text(data = data.frame(Time = (ww$from + ww$to) / 2, y = Inf, panel = factor(lv[1], lv),
                                         lab = ifelse(ww$p_uncorrected < 0.001, "p < .001", sprintf("p = %.3f", ww$p_uncorrected)),
                                         vj = ifelse(seq_len(nrow(ww)) %% 2 == 1, 1.3, 2.9)),
                       ggplot2::aes(label = lab, vjust = vj), size = 3, colour = .tw$ink)
  if (hasB) p <- p + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), data = dt[dt$panel == pB, ], fill = .tw$line, alpha = 0.22)
  p + ggplot2::geom_hline(yintercept = 0, colour = .tw$ink) +
    ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = y), linetype = "dashed", colour = .tw$ref) +
    ggplot2::geom_line(linewidth = 0.9, colour = .tw$line) +
    ggplot2::facet_grid(panel ~ ., scales = "free_y", switch = "y") +
    ggplot2::labs(title = title, x = "Time (s)", y = NULL,
                  subtitle = sprintf("Shuffle test: dashed = t of +/-%.2f; shaded = windows p < .05 (edges descriptive)", tc)) +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(strip.placement = "outside")
}
