#' Plot a Triangular Mesh
#'
#' Draws the mesh using base R graphics: edges as line segments,
#' vertices as points. Optionally colors triangles by a quality metric.
#'
#' @param x A `tulpa_mesh` object.
#' @param color Optional per-triangle numeric vector to color triangles
#'   (e.g., output of `mesh_quality()$min_angle`). If `"quality"`, uses
#'   minimum angle. If `NULL`, draws edges only.
#' @param border Edge color. Default `"grey50"`.
#' @param vertex_col Vertex point color. Default `NULL` (no vertices drawn).
#' @param vertex_cex Vertex point size. Default 0.5.
#' @param palette Color palette function for triangle fill. Default
#'   `grDevices::hcl.colors`.
#' @param n_colors Number of colors in palette. Default 100.
#' @param main Plot title.
#' @param ... Additional arguments passed to [plot.default()].
#'
#' @return The `tulpa_mesh` object `x`, returned invisibly. Called for
#'   the side effect of producing a plot.
#'
#' @export
plot.tulpa_mesh <- function(x, color = NULL, border = "grey50",
                            vertex_col = NULL, vertex_cex = 0.5,
                            palette = grDevices::hcl.colors,
                            n_colors = 100L, main = "tulpa_mesh", ...) {
  v <- x$vertices
  tri <- x$triangles

  # Set up plot area
  plot(v, type = "n", asp = 1, xlab = "x", ylab = "y", main = main, ...)

  # Resolve color
  if (identical(color, "quality")) {
    color <- mesh_quality(x)$min_angle
  }

  if (!is.null(color)) {
    pal <- palette(n_colors)
    rng <- range(color, finite = TRUE)
    if (rng[1] == rng[2]) {
      col_idx <- rep(1L, length(color))
    } else {
      col_idx <- as.integer((color - rng[1]) / (rng[2] - rng[1]) * (n_colors - 1)) + 1L
    }

    for (t in seq_len(nrow(tri))) {
      idx <- tri[t, ]
      graphics::polygon(v[idx, 1], v[idx, 2],
                         col = pal[col_idx[t]], border = border)
    }
  } else {
    # Draw edges only
    for (t in seq_len(nrow(tri))) {
      idx <- c(tri[t, ], tri[t, 1])
      graphics::lines(v[idx, 1], v[idx, 2], col = border)
    }
  }

  # Draw vertices
  if (!is.null(vertex_col)) {
    graphics::points(v[, 1], v[, 2], pch = 16, col = vertex_col, cex = vertex_cex)
  }

  invisible(x)
}
