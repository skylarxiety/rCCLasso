#' Plot rCCLasso networks
#'
#' @param x A fitted [rCCLasso()] object.
#' @param type `"both"`, `"corr"`, or `"significant"`.
#' @param alpha Significance level used to identify statistically significant
#'   associations. Default is `0.05`.
#' @param eps Show only edges with absolute correlation greater than `eps`.
#' @param node_names Optional node names in matrix order.
#' @param group Optional groups in matrix order or named by node.
#' @param group_colors Optional colors in group order or named by group.
#' @param layout Node arrangement: `"circle"`, `"spring"`, or `"grid"`.
#' @param main One title, two panel titles, or `""` for no title.
#' @param labels Show node names (default for up to 30 nodes).
#' @param label_cex Relative size of node labels.
#' @param legend Show the legend. Set to `FALSE` to hide all keys.
#' @param numeric_legend Also show the line width (absolute correlation)
#'   and node size (weighted degree) scales together. Default is `FALSE`.
#' @param legend_cex Relative size of legend text, sign and group symbols, and
#'   spacing. Numeric keys retain the network's line widths and node sizes.
#'   Default is `1`.
#' @param main_cex Relative title size. Long titles shrink to fit. Default is `1`.
#' @param colors Two edge colors, positive first and negative second.
#'   Defaults to `c("steelblue", "tomato3")`. Names `Positive` and `Negative`
#'   can be used to specify the colors in either order.
#' @param ... Reserved for S3 compatibility.
#'
#' @details
#' By default, blue and red edges indicate positive and negative correlations,
#' respectively. Edge width indicates the absolute correlation, and node
#' size represents the weighted degree, defined as the sum of absolute
#' correlations between a node and its neighbors.
#'
#' Both networks share the same node positions and visual scales.
#' The significant network retains only edges with p-values less than
#' or equal to `alpha`, using the p-values returned by `rCCLasso()`.
#'
#' @return The function displays the network plot and invisibly returns
#' a list containing the following elements:
#' \describe{
#'   \item{layout}{The coordinates of each node.}
#'   \item{corr}{The edge list and weighted degrees of the correlation network.}
#'   \item{significant}{The edge list and weighted degrees of the significant network.}
#' }
#' @examples
#' # Generate logistic-normal compositional data with a block correlation structure
#' set.seed(123)
#' n <- 100
#' p <- 10
#' sigma0 <- diag(p)
#' sigma0[1:4, 1:4] <- 0.5
#' sigma0[5:8, 5:8] <- 0.6
#' sigma0[9, 10] <- sigma0[10, 9] <- -0.5
#' diag(sigma0) <- 1
#'
#' x <- MASS::mvrnorm(n, runif(p, -1, 1), sigma0)
#' x.frac <- exp(x) / rowSums(exp(x))
#'
#' # Fit rCCLasso
#' fit <- rCCLasso(data = x.frac, n_runs = 20, input_type = "composition")
#'
#' # Display both networks
#' plot(fit)
#'
#' # Display the significant network using a spring layout
#' plot(fit, type = "significant", layout = "spring")
#'
#' # Customize edge colors, titles, and legends
#' plot(fit, colors = c("darkgreen", "purple"),
#'      main = c("Correlation Network", "Significant Network"),
#'      numeric_legend = TRUE, legend_cex = 2, main_cex = 2, label_cex = 2)
#' @importFrom graphics plot
#' @export
plot.rCCLasso <- function(x, type = c("both", "corr", "significant"),
                          alpha = 0.05, eps = 1e-12, node_names = NULL,
                          group = NULL, group_colors = NULL,
                          layout = c("circle", "spring", "grid"), main = NULL,
                          labels = NULL, label_cex = 1, legend = TRUE,
                          numeric_legend = FALSE, legend_cex = 1, main_cex = 1,
                          colors = c("steelblue", "tomato3"), ...) {
  type <- match.arg(type)
  layout <- match.arg(layout)
  if (length(list(...))) stop("Unsupported plot argument. See ?plot.rCCLasso.")
  r <- x$corr
  p <- x$p_vals
  if (!is.matrix(r) || !is.numeric(r) || !nrow(r) || nrow(r) != ncol(r) ||
      !is.matrix(p) || !is.numeric(p) || !identical(dim(p), dim(r)))
    stop("corr and p_vals must be numeric square matrices of the same size.")
  n <- nrow(r)
  scalar <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z)
  flag <- function(z) is.logical(z) && length(z) == 1L && !is.na(z)
  if (!scalar(alpha) || alpha < 0 || alpha > 1) stop("alpha must be in [0, 1].")
  if (!scalar(eps) || eps < 0) stop("eps must be finite and nonnegative.")
  if (!scalar(label_cex) || label_cex <= 0) stop("label_cex must be positive.")
  if (!scalar(legend_cex) || legend_cex <= 0) stop("legend_cex must be positive.")
  if (!scalar(main_cex) || main_cex <= 0) stop("main_cex must be positive.")
  if (!is.character(colors) || length(colors) != 2L || anyNA(colors) || any(!nzchar(colors)))
    stop("Supply two colors, one for positive and one for negative correlations.")
  if (!is.null(names(colors))) {
    idx <- match(c("positive", "negative"), tolower(names(colors)))
    if (anyNA(idx)) stop("Use Positive and Negative as color names.")
    colors <- colors[idx]
  }
  grDevices::col2rgb(colors)
  if (is.null(labels)) labels <- n <= 30
  if (!flag(numeric_legend)) stop("numeric_legend must be TRUE or FALSE.")
  if (!flag(labels) || !flag(legend)) stop("labels and legend must be TRUE or FALSE.")

  panels <- if (type == "both") c("corr", "significant") else type
  if (is.null(main)) main <- c(corr = "Correlation network",
                               significant = "Significant network")[panels]
  if (!is.character(main) || anyNA(main) || !length(main) || length(main) > length(panels))
    stop("Supply a single title or one title per panel.")
  if (is.null(node_names)) node_names <- colnames(r)
  if (is.null(node_names)) node_names <- rownames(r)
  if (is.null(node_names)) node_names <- paste0("V", seq_len(n))
  nm <- as.character(node_names)
  if (length(nm) != n || anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm))
    stop("Provide one unique, nonempty node name per taxon.")

  # Use each pair once. Retain isolated nodes in both networks.
  keep <- upper.tri(r) & is.finite(r) & abs(r) > eps
  w <- matrix(0, n, n)
  w[keep] <- abs(r[keep])
  network <- function(mask) {
    ij <- which(mask, arr.ind = TRUE)
    weights <- w * mask
    strength <- rowSums(weights) + colSums(weights)
    names(strength) <- nm
    edges <- data.frame(from = nm[ij[, 1]], to = nm[ij[, 2]],
                        corr = r[ij], p_val = p[ij], row.names = NULL)
    list(edges = edges, strength = strength)
  }
  xy <- .rcc_layout(w + t(w), layout)
  out <- list(layout = data.frame(name = nm, x = xy[, 1], y = xy[, 2]),
              corr = network(keep),
              significant = network(keep & is.finite(p) & p <= alpha))

  align <- function(v, keys) {
    if (!is.null(names(v))) {
      if (anyDuplicated(names(v))) stop("Duplicated group or color names.")
      v <- v[keys]
    }
    if (length(v) != length(keys) || anyNA(v)) stop("Incomplete group or color vector.")
    as.character(v)
  }
  key <- NULL
  fill <- rep("#008580", n)
  if (!is.null(group)) {
    g <- align(group, nm)
    lev <- unique(g)
    if (is.null(group_colors)) group_colors <- grDevices::hcl.colors(length(lev), "Dark 3")
    key <- align(group_colors, lev)
    names(key) <- lev
    fill <- key[g]
  } else if (!is.null(group_colors)) stop("Supply group with group_colors.")

  # One canvas keeps node positions and visual scales identical across panels.
  old <- graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  k <- length(panels)
  size <- graphics::par("pin")
  s <- min(size / c(5 * k, 5.8))
  width <- size[1] / s
  height <- size[2] / s
  pw <- width / k
  graphics::plot.window(c(0, width), c(0, height))
  ink <- "#1E3446"
  signs <- c(Positive = colors[[1]], Negative = colors[[2]])
  # Use the same scale functions for the networks and their shared legend.
  peak <- max(w)
  max_strength <- max(out$corr$strength)
  edge_width <- function(v) s * (.4 + 5 * abs(v) / max(peak, 1e-15))
  node_radius <- function(v) .05 + .1 * sqrt(v / max(max_strength, 1e-15))

  bottom <- .08
  if (legend) {
    # Compact shared key, wrapping extra groups as needed.
    legend_colors <- c(signs, key)
    unit <- legend_cex
    key_cex <- .8 * s * unit
    widths <- graphics::strwidth(names(legend_colors), cex = key_cex) + .48 * unit
    if (max(widths) > width - .1)
      stop("Legend labels are too wide. Reduce legend_cex or widen the plot.")
    last <- length(legend_colors)
    while (last > 0) {
      count <- max(1, sum(cumsum(rev(widths[seq_len(last)])) < width - .1))
      if (count > 1L && last - count == 1L) count <- count - 1L  # Keep signs together
      idx <- seq.int(last - count + 1, last)
      xx <- (width - sum(widths[idx])) / 2 + cumsum(widths[idx]) - widths[idx] + .14 * unit
      yy <- bottom + .14 * unit
      line <- idx <= 2
      if (any(line)) graphics::segments(xx[line] - .1 * unit, yy, xx[line] + .1 * unit, yy,
                                        col = legend_colors[idx[line]], lwd = 3 * s * unit)
      if (any(!line)) graphics::points(xx[!line], rep(yy, sum(!line)), pch = 16,
                                       col = legend_colors[idx[!line]], cex = 1.1 * s * unit)
      graphics::text(xx + .16 * unit, yy, names(legend_colors)[idx], adj = c(0, .5),
                     col = ink, cex = key_cex)
      bottom <- bottom + .28 * unit
      last <- last - count
    }

    if (numeric_legend) {
      # Stack numeric keys on narrow devices. Keep their data scales unchanged.
      gap <- max(.9, unit)
      stacked <- width < 4.8 * gap
      if (stacked) gap <- min(gap, width / 2.4)
      row_height <- .30 + .42 * unit
      mid <- if (stacked) rep(width / 2, 2) else width / 2 + c(-1.2, 1.2) * gap
      yy <- bottom + .15 + .10 * unit + c(as.numeric(stacked), 0) * row_height
      graphics::text(mid, yy + .15 + .14 * unit, c("|corr|", "Centrality"),
                     col = ink, cex = .79 * s * unit, font = 2)
      for (i in 1:2) {
        y <- yy[i]
        limit <- c(peak, max_strength)[i]
        if (limit == 0 && i == 1) {
          graphics::text(mid[i], y, "No edges", col = ink, cex = .72 * s * unit)
          next
        }
        v <- if (i == 1) limit * c(1/3, 2/3, 1) else unique(limit * c(0, .5, 1))
        xx <- mid[i] + if (length(v) == 1) 0 else c(-.76, 0, .76) * gap
        if (i == 1) {
          graphics::segments(xx - .31 * gap, y, xx - .07 * gap, y,
                             col = ink, lwd = edge_width(v))
        } else {
          graphics::symbols(xx - .18 * gap, rep(y, length(v)), circles = node_radius(v),
                            inches = FALSE, add = TRUE, bg = ink, fg = "white", lwd = s)
        }
        values <- formatC(v, format = "g", digits = 2, width = 1)
        cex <- .72 * s * unit
        cex <- cex * min(1, .36 * gap / max(graphics::strwidth(values, cex = cex)))
        graphics::text(xx + .025 * gap, y, values, adj = c(0, .5), col = ink, cex = cex)
      }
      bottom <- bottom + row_height * (1 + stacked)
    }
  }
  centers <- (seq_len(k) - .5) * pw
  top <- height - .08
  if (any(nzchar(main))) {
    title_x <- if (length(main) == 1) width / 2 else centers
    title_size <- 1.1 * s * main_cex
    title_w <- max(graphics::strwidth(main, font = 2, cex = title_size), .01)
    fit <- min(1, (width / length(main) - .2) / title_w)
    title_scale <- main_cex * fit
    top <- height - .54 * title_scale
    graphics::text(title_x, height - .3 * title_scale, main, font = 2, col = ink,
                   cex = title_size * fit)
  }
  if (top - bottom < 1) stop("Enlarge the plot or reduce legend_cex or main_cex.")
  font <- .8 * s * label_cex
  pad <- if (labels) max(graphics::strwidth(nm, cex = font)) / 2 else 0
  span <- min(max(.25, pw/2 - pad - .22), (top - bottom)/2 - if (labels) .42 else .2)
  for (i in seq_along(panels)) {
    obj <- out[[panels[i]]]
    xx <- centers[i] + span * xy[, 1]
    yy <- (top + bottom)/2 + span * xy[, 2]
    e <- obj$edges
    if (nrow(e)) {
      e <- e[order(abs(e$corr)), , drop = FALSE]
      a <- match(e$from, nm)
      b <- match(e$to, nm)
      col <- signs[ifelse(e$corr > 0, 1, 2)]
      graphics::segments(xx[a], yy[a], xx[b], yy[b], lend = "round",
                         lwd = edge_width(e$corr),
                         col = grDevices::adjustcolor(col, alpha.f = .76))
    }
    rad <- node_radius(obj$strength)
    graphics::symbols(xx, yy, circles = rad, inches = FALSE, add = TRUE,
                      fg = "white", bg = fill, lwd = s)
    if (labels) {
      tx <- xx + .14 * xy[, 1]
      ty <- yy + ifelse(xy[, 2] < 0, -.25, .25)
      hw <- graphics::strwidth(nm, cex = font) / 2 + .02
      hh <- graphics::strheight("Mg", cex = font) * .7
      # Stagger overlapping labels, keeping both panels aligned.
      for (j in seq_along(nm)) {
        prev <- seq_len(j - 1)
        near <- prev[abs(tx[prev] - tx[j]) < hw[prev] + hw[j]]
        if (!length(near)) next
        candidates <- ty[j] + c(0, 2.2 * hh, -2.2 * hh, yy[j] - ty[j] + c(-.25, .25))
        candidates <- candidates[candidates > bottom + hh & candidates < top - hh]
        score <- vapply(candidates, function(y) {
          sum(abs(ty[near] - y) < 2 * hh) +
            sum(abs(xx - tx[j]) < hw[j] + .15 & abs(yy - y) < hh + .15)
        }, numeric(1))
        if (length(score)) ty[j] <- candidates[which.min(score)]
      }
      graphics::rect(tx - hw, ty - hh, tx + hw, ty + hh, col = "#FFFFFFE6", border = NA)
      graphics::text(tx, ty, nm, cex = font, col = ink)
    }
  }
  invisible(out)
}

# Deterministic layouts do not change the user's random seed.
.rcc_layout <- function(w, layout) {
  n <- nrow(w)
  j <- seq_len(n) - 1
  angle <- 2 * pi * j / n
  xy <- cbind(sin(angle), cos(angle))
  if (layout == "grid") {
    cols <- ceiling(sqrt(n))
    xy <- cbind(j %% cols, -(j %/% cols))
  } else if (layout == "spring" && n > 2 && max(w) > 0) {
    # Repel all pairs and attract connected nodes by absolute correlation.
    w <- w / max(w)
    for (step in seq_len(80)) {
      dx <- outer(xy[, 1], xy[, 1], "-")
      dy <- outer(xy[, 2], xy[, 2], "-")
      d2 <- dx^2 + dy^2 + 1e-8
      f <- 1 / (n * d2) - w * sqrt(d2)
      move <- cbind(rowSums(f * dx), rowSums(f * dy))
      xy <- xy + move / pmax(1, sqrt(rowSums(move^2)) / (.12 * (81 - step) / 80))
    }
  }
  xy <- apply(xy, 2, function(v) v - mean(range(v)))
  matrix(xy / max(abs(xy), 1e-10), ncol = 2)
}
