## Item-level shuffle test for time-resolved effects: response averaged over subjects per
## item and time, item mean ~ Digit + predictor(s), clusters of |t| compared with shuffles
## of whole sounds (Freedman-Lane with nuisance predictors). Also the tested window
## (testwin) and the time grid for the simultaneous bands (bandgrid).
## Also, from the same shuffles:

tfce <- function(t, E = 0.5, H = 2, dh = 0.1) {
  out <- numeric(length(t))
  for (sg in c(1, -1)) {
    x <- pmax(sg * t, 0); if (max(x) < dh) next
    for (h in seq(dh, max(x), by = dh)) {
      r <- rle(x >= h); e <- cumsum(r$lengths); s <- e - r$lengths + 1
      for (j in which(r$values)) out[s[j]:e[j]] <- out[s[j]:e[j]] + sg * (e[j] - s[j] + 1)^E * h^H * dh
    }
  }
  out
}

testwin <- function(f = "./preprocessed2/DigitTiming.csv") {
  g <- read.csv(f)$GapNext
  c(0, unname(quantile(g[is.finite(g)], 0.05)))
}

bandgrid <- function(full = TRUE) {
  tw <- testwin(); g <- seq(tw[1], tw[2], length.out = 101)
  if (full) g <- sort(unique(c(seq(-0.25, 0.7, by = 0.005), g)))
  g
}

itemperm <- function(d, yvar, test, nuis = character(0), nperm = 1000, seed = 20261026,
                        twin = NULL, baseline = NULL, allow_na = FALSE, block = NULL) {
  items <- d %>% dplyr::group_by(Trial, Time) %>%
    dplyr::summarise(y = mean(.data[[yvar]], na.rm = TRUE), .groups = "drop")
  Y <- with(items, tapply(y, list(Trial, Time), mean))
  trl  <- as.integer(rownames(Y)); tt <- as.numeric(colnames(Y))
  if (!is.null(baseline)) {
    bl <- tt >= baseline[1] & tt <= baseline[2]
    Y <- Y - rowMeans(Y[, bl, drop = FALSE])
  }
  if (!is.null(twin)) {
    keep <- tt >= twin[1] & tt <= twin[2]
    Y <- Y[, keep, drop = FALSE]; tt <- tt[keep]
  }
  pred <- d %>% dplyr::distinct(Trial, .keep_all = TRUE) %>%
    dplyr::select(dplyr::all_of(c("Trial", test, nuis, block)))
  pred <- pred[match(trl, pred$Trial), , drop = FALSE]
  ok <- (if (allow_na) rowSums(!is.na(Y)) > 0 else stats::complete.cases(Y)) & stats::complete.cases(pred)
  snd <- ceiling(trl / 3); dig <- ((trl - 1) %% 3) + 1
  digs <- sort(unique(dig[ok])); nd <- length(digs)
  full <- names(which(table(snd[ok]) == nd))
  ok <- ok & as.character(snd) %in% full
  Y <- Y[ok, , drop = FALSE]; pred <- pred[ok, , drop = FALSE]; snd <- snd[ok]; dig <- dig[ok]
  ord <- order(snd, dig); Y <- Y[ord, , drop = FALSE]; pred <- pred[ord, , drop = FALSE]
  snd <- snd[ord]; dig <- dig[ord]; nS <- length(unique(snd))
  if (!is.null(block)) {
    if (any(tapply(pred[[block]], snd, function(x) length(unique(x))) != 1)) stop("itemperm: block must have one value per sound")
    blkS <- as.vector(tapply(as.character(pred[[block]]), snd, function(x) x[1]))
    blkI <- split(seq_len(nS), blkS)
  }

  Dd <- if (nd > 1) sapply(digs[-1], function(g) as.numeric(dig == g)) else NULL
  Xn <- cbind(1, Dd, as.matrix(pred[, nuis, drop = FALSE]))
  Xf <- cbind(Xn, pred[[test]]); k <- ncol(Xf)
  XtXi <- solve(crossprod(Xf)); df <- nrow(Xf) - k
  if (allow_na) df <- min(colSums(!is.na(Y))) - k
  tcrit <- stats::qt(0.975, df)
  tstat <- function(Ym) {
    if (!anyNA(Ym)) {
      B <- XtXi %*% crossprod(Xf, Ym); R <- Ym - Xf %*% B
      s2 <- colSums(R^2) / (nrow(Xf) - k)
      return(list(t = B[k, ] / sqrt(s2 * XtXi[k, k]), beta = B[k, ], se = sqrt(s2 * XtXi[k, k])))
    }
    out <- vapply(seq_len(ncol(Ym)), function(j) {
      r <- !is.na(Ym[, j]); Xr <- Xf[r, , drop = FALSE]; Xi <- solve(crossprod(Xr))
      b <- Xi %*% crossprod(Xr, Ym[r, j]); s2 <- sum((Ym[r, j] - Xr %*% b)^2) / (sum(r) - k)
      c(b[k], sqrt(s2 * Xi[k, k]))
    }, numeric(2))
    list(t = out[1, ] / out[2, ], beta = out[1, ], se = out[2, ])
  }
  hfit <- function(Ym) {
    if (!anyNA(Ym)) return(Xn %*% solve(crossprod(Xn), crossprod(Xn, Ym)))
    Fm <- Ym
    for (j in seq_len(ncol(Ym))) { r <- !is.na(Ym[, j]); Xr <- Xn[r, , drop = FALSE]
      Fm[r, j] <- Xr %*% solve(crossprod(Xr), crossprod(Xr, Ym[r, j])) }
    Fm
  }
  clusters <- function(t) {
    r <- rle(sign(t) * (abs(t) > tcrit)); e <- cumsum(r$lengths); s <- e - r$lengths + 1
    w <- which(r$values != 0)
    data.frame(start = s[w], end = e[w], sign = r$values[w],
               mass = vapply(w, function(j) sum(abs(t[s[j]:e[j]])), numeric(1)))
  }
  obs <- tstat(Y); cl <- clusters(obs$t)
  Ya  <- matrix(rowMeans(Y, na.rm = allow_na), ncol = 1); obsA <- tstat(Ya)
  obsTF <- tfce(obs$t)
  Fit <- hfit(Y); Res <- Y - Fit
  FitA <- hfit(Ya); ResA <- Ya - FitA
  set.seed(seed)
  nulls <- replicate(nperm, {
    p <- if (is.null(block)) sample(nS) else {
      q <- seq_len(nS); for (i in blkI) q[i] <- i[sample.int(length(i))]; q }
    idx <- as.vector(matrix(seq_len(nd * nS), nrow = nd)[, p])
    tt0 <- tstat(Fit + Res[idx, , drop = FALSE])$t
    cs <- clusters(tt0)
    c(mass = if (nrow(cs)) max(cs$mass) else 0,
      tfce = max(abs(tfce(tt0))),
      tavg = unname(abs(tstat(FitA + ResA[idx, , drop = FALSE])$t)))
  })
  nullmax <- nulls["mass", ]
  win <- if (nrow(cl)) data.frame(Var = test, from = tt[cl$start], to = tt[cl$end],
                                  sign = ifelse(cl$sign > 0, "positive", "negative"), mass = cl$mass,
                                  p_uncorrected = (vapply(cl$mass, function(m) sum(nullmax >= m), numeric(1)) + 1) / (nperm + 1))
         else data.frame(Var = test, from = NA, to = NA, sign = NA, mass = NA, p_uncorrected = NA)
  pTF <- (vapply(abs(obsTF), function(v) sum(nulls["tfce", ] >= v), numeric(1)) + 1) / (nperm + 1)
  curve <- data.frame(Var = test, Time = tt, beta = obs$beta, se = obs$se, t = obs$t, t_crit = tcrit,
                      tfce = obsTF, p_tfce = pTF)
  r <- rle(pTF < 0.05); e <- cumsum(r$lengths); s <- e - r$lengths + 1; w <- which(r$values)
  winTF <- if (length(w)) data.frame(Var = test, from = tt[s[w]], to = tt[e[w]],
                                     sign = ifelse(obsTF[s[w]] > 0, "positive", "negative"),
                                     p_min = vapply(w, function(j) min(pTF[s[j]:e[j]]), numeric(1)))
           else data.frame(Var = test, from = NA, to = NA, sign = NA, p_min = NA)
  global <- data.frame(Var = test, beta = obsA$beta, t = obsA$t,
                       p_uncorrected = (sum(nulls["tavg", ] >= abs(obsA$t)) + 1) / (nperm + 1),
                       window_from = min(tt), window_to = max(tt))
  out <- list(windows = cbind(win, n_items = nrow(Y), n_sounds = nS, nperm = nperm,
                       nuisance = paste(c(if (nd > 1) "Digit", nuis), collapse = " + "),
                       tested = sprintf("%g to %g", min(tt), max(tt)),
                       baseline = if (is.null(baseline)) "none" else sprintf("%g to %g", baseline[1], baseline[2])),
       curve = curve, nullmax = nullmax, windows_tfce = winTF, global = global)
  if (!is.null(block)) out$windows$shuffled <- paste("within", block)
  out
}
