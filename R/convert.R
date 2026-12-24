#' Convert to a tulpa_mesh Object
#'
#' Generic function to convert mesh objects from other packages into
#' `tulpa_mesh` objects. Currently supports `fm_mesh_2d` objects from
#' the fmesher package, planar or on a surface. A spherical mesh (manifold
#' `"S2"`) keeps its 3D vertices and gains the `lonlat` and `sphere`
#' components of [tulpa_mesh_sphere()], with `subdivisions` set to `NA`; any
#' other surface mesh (`"M2"`) keeps its 3D vertices.
#'
#' @param x Object to convert.
#' @param ... Additional arguments (currently unused).
#'
#' @return A `tulpa_mesh` object.
#'
#' @export
as_tulpa_mesh <- function(x, ...) {
  UseMethod("as_tulpa_mesh")
}

#' @rdname as_tulpa_mesh
#' @export
as_tulpa_mesh.fm_mesh_2d <- function(x, ...) {
  # fmesher stores every location with three coordinates. A planar mesh
  # ("R2") lies in z = 0; spherical ("S2") and general surface ("M2") meshes
  # need all three.
  loc <- x$loc
  dimnames(loc) <- NULL
  manifold <- x$manifold
  if (is.null(manifold)) {
    manifold <- if (ncol(loc) == 2 || all(loc[, 3] == 0)) "R2" else "M2"
  }
  verts <- if (manifold == "R2") loc[, 1:2, drop = FALSE] else loc
  tris <- x$graph$tv
  edges <- triangle_edges(tris)

  result <- structure(
    list(
      vertices = verts,
      triangles = tris,
      edges = edges,
      n_vertices = nrow(verts),
      n_triangles = nrow(tris),
      n_edges = nrow(edges),
      n_input_points = nrow(verts)
    ),
    class = "tulpa_mesh"
  )
  if (manifold == "S2") {
    radius <- mean(sqrt(rowSums(verts^2)))
    result$lonlat <- xyz_to_lonlat(verts, radius)
    result$sphere <- list(radius = radius, subdivisions = NA_integer_)
  }

  # Propagate CRS from fmesher mesh
  if (!is.null(x$crs) && requireNamespace("sf", quietly = TRUE)) {
    result$crs <- sf::st_crs(x$crs)
  }

  result
}

#' @rdname as_tulpa_mesh
#' @export
as_tulpa_mesh.inla.mesh <- as_tulpa_mesh.fm_mesh_2d
