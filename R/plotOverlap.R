#' Plot a network with overlapping communities
#'
#' @description
#' Plots a partial correlation network with the nodes coloured by their
#' community assignment, in which overlapping nodes are divided into equal
#' slices, one for each of their communities.
#'
#' @details
#' Non-overlapping nodes are coloured by their community and nodes in no
#' community are white. Edge width increases with the absolute partial
#' correlation; positive edges are blue and negative edges are red by default.
#'
#' By default (\code{layout = "clustered"}), the nodes are placed with the
#' force model for clustered graphs of Eades and Huang (2000), using the spring
#' layout (Fruchterman & Reingold, 1991) of the function \code{qgraph()} from
#' the qgraph package. The model has three types of spring: internal springs
#' (edges within a community), which are stronger than external springs (edges
#' between communities), and virtual springs, which join each node to a virtual
#' node of its community and hold the nodes of the community together. All
#' nodes repel each other. Here, the internal springs are \code{internal} times
#' the absolute partial correlations, and the virtual springs are
#' \code{virtual} times the strongest absolute partial correlation; overlapping
#' nodes have a virtual spring to each of their communities. The springs are
#' only used to place the nodes; the plotted edges are the partial
#' correlations in \code{W}. With \code{layout = "spring"}, the nodes are
#' placed with the spring layout of \code{W}. Nodes that are too close are then
#' pushed apart.
#'
#' With \code{reference}, each community is coloured as the community of the
#' reference community assignment with which it shares most nodes (Jaccard
#' index), so that the same communities have the same colours in plots of
#' different community assignments (for example, Walktrap and WOS).
#'
#' The plot is a
#' \pkg{ggplot2} object, which can be modified with \pkg{ggplot2} functions
#' (for example, \code{+ ggplot2::theme(legend.position = "right")} adds a
#' legend).
#'
#' @param W Matrix. Partial correlation network, with the item names as row
#'   and column names
#' @param communities List. Community assignment, with one character vector of
#'   item names per community (for example, \code{communities} returned by
#'   \code{\link{WOS}} or \code{\link{WalkOv}})
#' @param layout Character (length = 1) or matrix. \code{"clustered"} for the
#'   force model for clustered graphs (Eades & Huang, 2000), \code{"spring"}
#'   for the spring layout (Fruchterman & Reingold, 1991), or a matrix of node
#'   coordinates, with two columns and one row per node in the order of
#'   \code{rownames(W)}. Defaults to \code{"clustered"}
#' @param internal Numeric (length = 1). Strength of the internal springs
#'   (edges within communities) relative to the external springs (edges
#'   between communities), at least 1. Used with \code{layout = "clustered"}.
#'   Defaults to \code{2}
#' @param virtual Numeric (length = 1). Strength of the virtual springs
#'   (between each node and the virtual node of its community) as a proportion
#'   of the strongest absolute partial correlation. Used with
#'   \code{layout = "clustered"}. Defaults to \code{0.5}
#' @param labels Character. Node labels. Defaults to \code{rownames(W)}
#' @param colors Character. One colour per community (or, with
#'   \code{reference}, per community of \code{reference}). Defaults to the
#'   colour-blind safe Okabe-Ito palette for up to seven
#'   communities, and the \code{"Set 2"} palette of
#'   \code{grDevices::hcl.colors()} otherwise
#' @param reference List. Community assignment to which the colours are
#'   matched, with one character vector of item names per community (for
#'   example, \code{walktrap} returned by \code{\link{WOS}}). Defaults to
#'   \code{NULL} (no matching)
#' @param node.size Numeric (length = 1). Node radius as a proportion of the
#'   plot width. Defaults to a size based on the number of nodes
#' @param label.cex Numeric (length = 1). Size of the node labels, before any
#'   reduction to fit inside the nodes. Defaults to \code{1}
#' @param label.length Numeric (length = 1). Number of letters of the
#'   shortened node labels; labels with up to \code{label.length} characters
#'   are not changed. Set to \code{NULL} to show the full labels.
#'   Defaults to \code{5}
#' @param label.equal Boolean (length = 1). Whether all node labels are drawn
#'   at the same size, the largest at which the widest label fits inside its
#'   node. If \code{FALSE}, each label is drawn at \code{label.cex} and reduced
#'   only if it does not fit inside its node. Defaults to \code{TRUE}
#' @param edge.width Numeric (length = 1). Width of the strongest edge.
#'   Defaults to \code{5}
#' @param positive,negative Character (length = 1). Colours of the positive and
#'   negative edges. Default to \code{"#2E6FAD"} (blue) and \code{"#C0392B"}
#'   (red)
#' @param fade Boolean (length = 1). Whether weaker edges are more transparent.
#'   Defaults to \code{TRUE}
#' @param edge.labels Boolean (length = 1). Whether to show the edge weights
#'   (partial correlations) on the edges. Defaults to \code{FALSE}
#' @param edge.label.cex Numeric (length = 1). Size of the edge labels.
#'   Defaults to \code{0.7}
#' @param separator Boolean (length = 1). Whether to draw dark lines
#'   separating the slices of overlapping nodes, with node borders of the same
#'   width. Defaults to \code{FALSE}
#' @param main Character (length = 1). Plot title. Defaults to \code{NULL}
#'   (no title)
#'
#' @return Returns a \pkg{ggplot2} object. Its \code{data}
#'   contains the node coordinates (\code{x}, \code{y}), which can be passed to
#'   \code{layout} to plot another community assignment of the same network
#'
#' @author Pedro Henrique Ribeiro Santiago <pedro.ribeirosantiago at adelaide.edu.au>,
#'   Adrian Quintero <adrianquintero987 at hotmail.com>
#'
#' @references
#' \emph{Force model for clustered graphs} \cr
#' Eades, P., & Huang, M. L. (2000). Navigating clustered graphs using
#' force-directed methods. \emph{Journal of Graph Algorithms and Applications},
#' \emph{4}(3), 157--181.
#'
#' \emph{Fruchterman-Reingold algorithm} \cr
#' Fruchterman, T. M. J., & Reingold, E. M. (1991). Graph drawing by
#' force-directed placement. \emph{Software: Practice and Experience},
#' \emph{21}(11), 1129--1164. \doi{10.1002/spe.4380211102}
#'
#' @examples
#' # Simulate data from a two-factor model (V4 overlapping)
#' Lambda <- cbind(F1 = c(.6, .6, .6, .6, 0, 0, 0, 0),
#'                 F2 = c(0, 0, 0, .5, .6, .6, .6, .6))
#' R <- Lambda %*% t(Lambda); diag(R) <- 1
#' set.seed(1)
#' X <- matrix(rnorm(500 * 8), 500) %*% chol(R)
#' colnames(X) <- paste0("V", 1:8)
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot with edge weights
#' plotOverlap(fit$network, fit$communities, edge.labels = TRUE)
#'
#' # Plot the Walktrap and WOS community assignments with matching colours
#' plotOverlap(fit$network, fit$walktrap)
#' plotOverlap(fit$network, fit$communities, reference = fit$walktrap)
#'
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' # Load data
#' X <- lavaan::HolzingerSwineford1939[, paste0("x", 1:9)]
#'
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot the WOS community assignment
#' plotOverlap(fit$network, fit$communities)
#'
#' @examplesIf requireNamespace("psychTools", quietly = TRUE)
#' # Load data (mood adjectives)
#' items <- c("active", "alert", "aroused", "energetic", "wakeful", "vigorous",
#'            "sleepy", "tired", "drowsy", "idle", "anxious", "jittery",
#'            "nervous", "tense", "fearful", "calm", "relaxed", "at.ease",
#'            "quiet", "still", "happy", "content", "sad", "blue")
#' X <- psychTools::msq[, items]
#'
#' \donttest{
#' # Estimate WOS
#' fit <- WOS(X, plot = FALSE)
#'
#' # Plot the WOS community assignment
#' plotOverlap(fit$network, fit$communities)
#' }
#' @export
plotOverlap <- function(W, communities, layout = "clustered", internal = 2, virtual = 0.5,
                        labels = rownames(W), colors = NULL, reference = NULL,
                        node.size = NULL, label.cex = 1, label.length = 5,
                        label.equal = TRUE, edge.width = 5,
                        positive = "#2E6FAD", negative = "#C0392B", fade = TRUE,
                        edge.labels = FALSE, edge.label.cex = 0.7, separator = FALSE,
                        main = NULL) {
  for (arg in c("fade", "edge.labels", "separator", "label.equal")) {
    value <- get(arg)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(arg, " must be TRUE or FALSE.")
    }
  }
  W <- as.matrix(W)
  if (!is.numeric(W) || nrow(W) != ncol(W) || is.null(rownames(W))) {
    stop("W must be a square, named numeric matrix.")
  }
  nodes <- rownames(W)
  p <- length(nodes)
  diag(W) <- 0
  labels <- as.character(labels)
  if (length(labels) != p) stop("Supply one label per node.")
  if (!is.null(label.length)) {
    if (!is.numeric(label.length) || length(label.length) != 1L || is.na(label.length) ||
        label.length < 1) {
      stop("label.length must be a number of at least 1, or NULL for the full labels.")
    }
    labels <- shorten_labels(labels, as.integer(label.length))
  }
  if (!is.list(communities) || !all(unlist(communities) %in% nodes)) {
    stop("communities must be a list of node names from rownames(W).")
  }
  if (!is.numeric(internal) || length(internal) != 1L || !is.finite(internal) || internal < 1) {
    stop("internal must be a number of at least 1.")
  }
  if (!is.numeric(virtual) || length(virtual) != 1L || !is.finite(virtual) || virtual < 0) {
    stop("virtual must be a nonnegative number.")
  }
  if (is.character(layout) && !(length(layout) == 1L && layout %in% c("clustered", "spring"))) {
    stop("layout must be \"clustered\", \"spring\" or a matrix of node coordinates.")
  }
  K <- length(communities)
  community_names <- if (is.null(names(communities))) as.character(seq_len(K)) else names(communities)
  membership <- vapply(communities, function(g) nodes %in% g, logical(p))
  if (!is.matrix(membership)) membership <- matrix(membership, nrow = p)
  if (!is.null(reference)) {
    if (!is.list(reference) || !all(unlist(reference) %in% nodes)) {
      stop("reference must be a list of node names from rownames(W).")
    }
    colors <- match_colors(communities, reference, colors)
  }
  if (is.null(colors)) colors <- community_colors(K)
  if (length(colors) < K) stop("Supply at least one colour per community.")
  colors <- stats::setNames(colors[seq_len(K)], community_names)
  if (identical(layout, "clustered")) {
    layout <- clustered_layout(W, membership, internal, virtual)
  } else if (identical(layout, "spring")) {
    layout <- qgraph::qgraph(W, layout = "spring", DoNotPlot = TRUE)$layout
  }
  layout <- as.matrix(layout)
  if (nrow(layout) != p || ncol(layout) != 2L) stop("layout must have one row per node and two columns.")
  if (is.null(node.size)) node.size <- min(.075, .32 / sqrt(p))
  radius <- node.size

  # Scale the layout to the unit square.
  span <- apply(layout, 2, function(x) diff(range(x)))
  span[span == 0] <- 1
  xy <- sweep(sweep(layout, 2, apply(layout, 2, min)), 2, span, "/")
  spaced <- separate_nodes(xy, radius)
  xy <- spaced$xy
  radius <- spaced$radius
  rownames(xy) <- nodes
  node_data <- data.frame(node = nodes, x = xy[, 1], y = xy[, 2], label = labels)

  # Edges: weakest first so that strong edges are drawn on top.
  pairs <- which(upper.tri(W) & W != 0, arr.ind = TRUE)
  edge_data <- NULL
  if (nrow(pairs)) {
    weight <- W[pairs]
    strength <- abs(weight) / max(abs(weight))
    o <- order(strength)
    pairs <- pairs[o, , drop = FALSE]
    weight <- weight[o]
    strength <- strength[o]
    alpha <- if (fade) pmax(.15, strength) else rep(1, length(strength))
    colour <- grDevices::adjustcolor(ifelse(weight > 0, positive, negative))
    colour <- vapply(seq_along(colour), function(e) grDevices::adjustcolor(colour[e], alpha.f = alpha[e]), "")
    edge_data <- data.frame(
      x = xy[pairs[, 1], 1], y = xy[pairs[, 1], 2],
      xend = xy[pairs[, 2], 1], yend = xy[pairs[, 2], 2],
      weight = weight, colour = colour,
      linewidth = pmax(.7, edge.width * strength) / 1.9,
      label = sub("^(-?)0[.]", "\\1.", formatC(weight, format = "f", digits = 2))
    )
  }

  # Nodes: circles for one community, equal slices for several (starting at
  # the top and going clockwise, so two communities give left and right halves).
  theta <- seq(0, 2 * pi, length.out = 121)
  slices <- list()
  lines <- list()
  empty <- list()
  for (i in seq_len(p)) {
    groups <- which(membership[i, ])
    x <- unname(xy[i, 1])
    y <- unname(xy[i, 2])
    if (!length(groups)) {
      empty[[i]] <- data.frame(id = i, x = x + radius * cos(theta), y = y + radius * sin(theta))
    } else if (length(groups) == 1L) {
      slices[[length(slices) + 1L]] <- data.frame(
        id = paste(i, 1), community = community_names[groups],
        x = x + radius * cos(theta), y = y + radius * sin(theta))
    } else {
      cuts <- pi / 2 - 2 * pi * (0:length(groups)) / length(groups)
      for (s in seq_along(groups)) {
        a <- seq(cuts[s], cuts[s + 1], length.out = 61)
        slices[[length(slices) + 1L]] <- data.frame(
          id = paste(i, s), community = community_names[groups[s]],
          x = c(x, x + radius * cos(a)), y = c(y, y + radius * sin(a)))
      }
      lines[[i]] <- data.frame(x = x, y = y, xend = x + radius * cos(cuts[-1L]),
                               yend = y + radius * sin(cuts[-1L]))
    }
  }
  slice_data <- do.call(rbind, slices)
  if (!is.null(slice_data)) slice_data$community <- factor(slice_data$community, community_names)
  outline <- do.call(rbind, lapply(seq_len(p), function(i) {
    data.frame(id = i, x = xy[i, 1] + radius * cos(theta), y = xy[i, 2] + radius * sin(theta))
  }))

  # Labels are sized when the plot is drawn: at label.cex, reduced so that the
  # labels fit inside the nodes (85% of the diameter), either all to the same
  # size (label.equal) or each label separately.
  span <- 1 + 2 * radius
  label_grob <- grid::gTree(
    labels = labels, x = (xy[, 1] + radius) / span,
    y = (xy[, 2] + radius) / span, diameter = 2 * radius / span,
    fontsize = 11 * label.cex, equal = label.equal, cl = "overlap_labels")

  plot <- ggplot2::ggplot(node_data, ggplot2::aes(x = .data$x, y = .data$y))
  if (!is.null(edge_data)) {
    plot <- plot + ggplot2::geom_segment(
      data = edge_data,
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend,
                   colour = .data$colour, linewidth = .data$linewidth),
      lineend = "butt") +
      ggplot2::scale_colour_identity() +
      ggplot2::scale_linewidth_identity()
    if (edge.labels) {
      plot <- plot + ggplot2::geom_label(
        data = edge_data,
        ggplot2::aes(x = (.data$x + .data$xend) / 2, y = (.data$y + .data$yend) / 2,
                     label = .data$label),
        size = 3.88 * edge.label.cex, fill = "white", linewidth = 0,
        label.padding = ggplot2::unit(.1, "lines"))
    }
  }
  if (length(empty)) {
    plot <- plot + ggplot2::geom_polygon(data = do.call(rbind, empty),
                                         ggplot2::aes(group = .data$id), fill = "white")
  }
  if (!is.null(slice_data)) {
    plot <- plot +
      ggplot2::geom_polygon(data = slice_data,
                            ggplot2::aes(group = .data$id, fill = .data$community)) +
      ggplot2::scale_fill_manual(values = colors, name = "Community", drop = FALSE)
  }
  if (separator && length(lines)) {
    plot <- plot + ggplot2::geom_segment(
      data = do.call(rbind, lines),
      ggplot2::aes(x = .data$x, y = .data$y, xend = .data$xend, yend = .data$yend),
      colour = "black", linewidth = .5)
  }
  plot +
    ggplot2::geom_path(data = outline, ggplot2::aes(group = .data$id), colour = "black",
                       linewidth = if (separator) .5 else .3) +
    ggplot2::annotation_custom(label_grob, xmin = -radius, xmax = 1 + radius,
                               ymin = -radius, ymax = 1 + radius) +
    ggplot2::coord_equal(xlim = c(-radius, 1 + radius), ylim = c(-radius, 1 + radius),
                         expand = FALSE) +
    ggplot2::labs(title = main) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = .5, margin = ggplot2::margin(b = 12)),
                   legend.position = "none",
                   plot.margin = ggplot2::margin(5, 5, 5, 5))
}

# Pushes apart nodes closer than 2.2 radii (a small gap between nodes), keeping
# them inside the unit square; nodes that are not too close do not move. The
# layout is not rescaled, so crowded areas can expand into empty space. If the
# nodes cannot be separated, the radius is reduced instead.
separate_nodes <- function(xy, radius, gap = 2.2, iterations = 2000L) {
  p <- nrow(xy)
  if (p < 2L) return(list(xy = xy, radius = radius))
  target <- gap * radius
  for (iteration in seq_len(iterations)) {
    dx <- outer(xy[, 1], xy[, 1], "-")
    dy <- outer(xy[, 2], xy[, 2], "-")
    d <- sqrt(dx^2 + dy^2)
    diag(d) <- Inf
    if (min(d) >= target * .999) break
    # Coincident nodes are separated along a fixed direction.
    same <- d < 1e-9
    dx[same] <- outer(seq_len(p), seq_len(p), "-")[same]
    dy[same] <- 0
    d[same] <- abs(dx[same])
    push <- (target - d) / 2
    push[push < 0] <- 0
    xy[, 1] <- pmin(1, pmax(0, xy[, 1] + rowSums(push * dx / d)))
    xy[, 2] <- pmin(1, pmax(0, xy[, 2] + rowSums(push * dy / d)))
  }
  d <- as.matrix(stats::dist(xy))
  diag(d) <- Inf
  list(xy = xy, radius = min(radius, min(d) / gap))
}

# Draws the node labels, reducing labels wider than 85% of the node diameter
# (measured on the device when the plot is drawn): all labels to the size of
# the widest one (equal = TRUE) or each label separately.
#' @exportS3Method grid::makeContent
makeContent.overlap_labels <- function(x) {
  diameter <- grid::convertWidth(grid::unit(x$diameter, "npc"), "mm", valueOnly = TRUE)
  width <- vapply(x$labels, function(label) {
    grid::convertWidth(grid::stringWidth(label), "mm", valueOnly = TRUE)
  }, numeric(1), USE.NAMES = FALSE)
  width <- width * x$fontsize / grid::get.gpar("fontsize")$fontsize
  fit <- pmin(1, .85 * diameter / pmax(width, 1e-8))
  if (isTRUE(x$equal)) fit <- rep(min(fit), length(fit))
  size <- x$fontsize * fit
  grid::setChildren(x, grid::gList(grid::textGrob(
    x$labels, x = grid::unit(x$x, "npc"), y = grid::unit(x$y, "npc"),
    gp = grid::gpar(fontsize = size))))
}

# Shortens node labels longer than n characters to n letters. Words are runs
# of letters (digits, dots and other symbols are removed); function words are
# dropped when other words remain. One word keeps its first n letters; several
# words share the n letters in order, each word after the first starting with
# a capital letter. Labels that would become identical keep more letters, or
# their full text if letters cannot tell them apart.
shorten_labels <- function(labels, n) {
  long <- nchar(labels) > n
  size <- rep(n, length(labels))
  full <- nchar(gsub("[^[:alpha:]]", "", labels))
  short <- labels
  short[long] <- vapply(which(long), function(i) shorten_label(labels[i], n), "")
  repeat {
    grow <- long & short %in% short[duplicated(short)] & size < full
    if (!any(grow)) break
    size[grow] <- size[grow] + 1L
    short[grow] <- vapply(which(grow), function(i) shorten_label(labels[i], size[i]), "")
  }
  same <- long & short %in% short[duplicated(short)]
  short[same] <- labels[same]
  short
}

label_function_words <- c("a", "an", "and", "as", "at", "by", "for", "from", "in", "into",
                          "of", "on", "or", "the", "to", "with", "without")

shorten_label <- function(label, n) {
  words <- regmatches(label, gregexpr("[[:alpha:]]+", label))[[1]]
  if (!length(words)) return(label)
  content <- words[!tolower(words) %in% label_function_words]
  if (length(content)) words <- content
  if (length(words) == 1L) return(substr(words, 1L, n))
  if (length(words) >= n) {
    words <- words[seq_len(n)]
    return(paste0(substr(words[1L], 1L, 1L), paste(toupper(substr(words[-1L], 1L, 1L)), collapse = "")))
  }
  # Share the characters across the words, passing on those a short word
  # cannot use.
  share <- rep(n %/% length(words), length(words))
  extra <- n - sum(share)
  if (extra) share[seq_len(extra)] <- share[seq_len(extra)] + 1L
  parts <- substr(words, 1L, share)
  left <- sum(share - nchar(parts))
  for (k in seq_along(words)) {
    if (left <= 0) break
    add <- min(left, nchar(words[k]) - nchar(parts[k]))
    parts[k] <- substr(words[k], 1L, nchar(parts[k]) + add)
    left <- left - add
  }
  parts[-1L] <- paste0(toupper(substr(parts[-1L], 1L, 1L)), substring(parts[-1L], 2L))
  paste(parts, collapse = "")
}

# Colour-blind safe Okabe-Ito colours for up to seven communities; the "Set 2"
# palette of grDevices::hcl.colors() for more.
community_colors <- function(K) {
  if (K < 1L) return(character())
  okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#CC79A7", "#D55E00", "#0072B2")
  if (K <= length(okabe_ito)) return(okabe_ito[seq_len(K)])
  grDevices::hcl.colors(K, "Set 2")
}

# Colours of a community assignment matched to a reference community
# assignment: each community takes the colour of the reference community with
# which it shares most nodes (Jaccard index, matched in decreasing order);
# communities without a match take colours not used by the reference.
match_colors <- function(communities, reference, colors = NULL) {
  K <- length(communities)
  R <- length(reference)
  if (is.null(colors)) colors <- community_colors(R)
  if (length(colors) < R) stop("Supply at least one colour per community of reference.")
  colors <- colors[seq_len(R)]
  jaccard <- matrix(0, K, R)
  for (i in seq_len(K)) for (j in seq_len(R)) {
    jaccard[i, j] <- length(intersect(communities[[i]], reference[[j]])) /
      max(1, length(union(communities[[i]], reference[[j]])))
  }
  matched <- rep(NA_character_, K)
  while (any(jaccard > 0)) {
    best <- which(jaccard == max(jaccard), arr.ind = TRUE)[1L, ]
    matched[best[1L]] <- colors[best[2L]]
    jaccard[best[1L], ] <- 0
    jaccard[, best[2L]] <- 0
  }
  spare <- setdiff(c(community_colors(7L), grDevices::hcl.colors(K + R, "Set 2")), colors)
  matched[is.na(matched)] <- spare[seq_len(sum(is.na(matched)))]
  matched
}

# Force model for clustered graphs (Eades & Huang, 2000), run with the spring
# layout of qgraph: internal springs (edges within a community) are `internal`
# times stronger than external springs (edges between communities), and each
# node has a virtual spring (`virtual` times the strongest edge) to a virtual
# node of each of its communities. The virtual nodes are removed from the
# returned layout.
clustered_layout <- function(W, membership, internal = 2, virtual = 0.5) {
  p <- nrow(W)
  K <- ncol(membership)
  A <- abs(W)
  same <- (membership %*% t(membership)) > 0
  A[same] <- A[same] * internal
  diag(A) <- 0
  V <- membership * virtual * max(abs(W))
  A <- rbind(cbind(A, V), cbind(t(V), matrix(0, K, K)))
  layout <- qgraph::qgraph(A, layout = "spring", DoNotPlot = TRUE)$layout
  layout[seq_len(p), , drop = FALSE]
}
