#' Create a Triangular Mesh on the Sphere
#'
#' Generates a geodesic mesh on the unit sphere by recursive subdivision
#' of an icosahedron. Data locations can be added as mesh vertices; the
#' mesh is then the spherical Delaunay triangulation of the icosahedral
#' vertices and the data locations.
#'
#' @param subdivisions Number of recursive icosahedral subdivisions.
#'   Each level quadruples the triangle count: 0 = 20 triangles,
#'   1 = 80, 2 = 320, 3 = 1280, 4 = 5120, 5 = 20480. Default 3.
#' @param coords Optional matrix of lon/lat coordinates (degrees) to
#'   insert into the mesh. Each point becomes a vertex: the triangle (or
#'   edge) it falls on is split and the surrounding edges are flipped until
#'   the triangulation is Delaunay again. A point that coincides with an
#'   existing vertex (an icosahedral vertex or an earlier row of `coords`)
#'   shares that vertex.
#' @param radius Sphere radius. Default 1 (unit sphere). For Earth,
#'   use 6371 (km).
#'
#' @return A `tulpa_mesh` object with components:
#'   \itemize{
#'     \item `vertices`: N x 3 matrix of (x, y, z) Cartesian coordinates
#'       on the sphere surface
#'     \item `triangles`: M x 3 integer matrix of vertex indices (1-based)
#'     \item `edges`: K x 2 integer matrix of edge vertex indices (1-based)
#'     \item `lonlat`: N x 2 matrix of (longitude, latitude) in degrees
#'     \item `n_vertices`, `n_triangles`, `n_edges`: counts
#'     \item `n_input_points`: number of original input points
#'     \item `sphere`: list with `radius` and `subdivisions`
#'     \item `coords_idx`: (only if `coords` is supplied) for each row of
#'       `coords`, the index of its mesh vertex
#'   }
#'   The icosahedral vertices come first, followed by the vertices added
#'   for `coords` in row order.
#'
#' @export
#'
#' @examples
#' globe <- tulpa_mesh_sphere(subdivisions = 2)
#' globe
#'
#' # Add observation sites as mesh vertices
#' sites <- cbind(lon = c(16.4, -74.0, 151.2), lat = c(48.2, 40.7, -33.9))
#' globe_sites <- tulpa_mesh_sphere(subdivisions = 2, coords = sites)
#' globe_sites$lonlat[globe_sites$coords_idx, ]
tulpa_mesh_sphere <- function(subdivisions = 3L, coords = NULL,
                              radius = 1.0) {
  subdivisions <- as.integer(subdivisions)
  if (subdivisions < 0 || subdivisions > 8) {
    stop("subdivisions must be between 0 and 8")
  }

  # Build icosahedron
  ico <- icosahedron()
  verts <- ico$vertices
  tris <- ico$triangles

  # Subdivide
  for (s in seq_len(subdivisions)) {
    sub <- subdivide_sphere(verts, tris)
    verts <- sub$vertices
    tris <- sub$triangles
  }

  storage.mode(tris) <- "integer"

  # Insert data points on the unit sphere
  n_input <- nrow(verts)
  coords_idx <- NULL
  if (!is.null(coords)) {
    coords <- as.matrix(coords)
    if (ncol(coords) != 2) {
      stop("coords must have 2 columns (longitude, latitude in degrees)")
    }
    if (!is.numeric(coords) || !all(is.finite(coords))) {
      stop("coords must be finite numbers (longitude, latitude in degrees)")
    }
    inserted <- cpp_sphere_insert(
      vertices = verts,
      triangles = tris,
      points = lonlat_to_xyz(coords),
      merge_tol = sphere_merge_tol
    )
    verts <- inserted$vertices
    tris <- inserted$triangles
    coords_idx <- inserted$index
    n_input <- nrow(coords)
  }

  # Scale to radius
  verts <- verts * radius
  edges <- triangle_edges(tris)

  out <- structure(
    list(
      vertices = verts,
      triangles = tris,
      edges = edges,
      lonlat = xyz_to_lonlat(verts, radius),
      n_vertices = nrow(verts),
      n_triangles = nrow(tris),
      n_edges = nrow(edges),
      n_input_points = n_input,
      sphere = list(radius = radius, subdivisions = subdivisions)
    ),
    class = "tulpa_mesh"
  )
  if (!is.null(coords_idx)) out$coords_idx <- coords_idx
  out
}

# Chord distance on the unit sphere below which an inserted point shares an
# existing vertex (about 0.6 mm on Earth).
sphere_merge_tol <- 1e-10

#' @rdname tulpa_mesh
#' @param x A `tulpa_mesh` object.
#' @param ... Additional arguments (ignored).
#' @return The `tulpa_mesh` object `x`, returned invisibly.
#' @export
print.tulpa_mesh <- function(x, ...) {
  if (!is.null(x$sphere)) {
    cat("tulpa_mesh (sphere, radius =", x$sphere$radius, "):\n")
  } else {
    cat("tulpa_mesh:\n")
  }
  cat("  Vertices:  ", x$n_vertices, "\n")
  cat("  Triangles: ", x$n_triangles, "\n")
  cat("  Edges:     ", x$n_edges, "\n")
  if (x$n_input_points < x$n_vertices) {
    cat("  (", x$n_input_points, " input +",
        x$n_vertices - x$n_input_points, " generated)\n")
  }
  invisible(x)
}

# ---------------------------------------------------------------------------
# Icosahedron construction
# ---------------------------------------------------------------------------
icosahedron <- function() {
  phi <- (1 + sqrt(5)) / 2  # golden ratio

  # 12 vertices of a regular icosahedron (normalized to unit sphere)
  v <- rbind(
    c(-1,  phi, 0),
    c( 1,  phi, 0),
    c(-1, -phi, 0),
    c( 1, -phi, 0),
    c(0, -1,  phi),
    c(0,  1,  phi),
    c(0, -1, -phi),
    c(0,  1, -phi),
    c( phi, 0, -1),
    c( phi, 0,  1),
    c(-phi, 0, -1),
    c(-phi, 0,  1)
  )

  # Normalize to unit sphere
  norms <- sqrt(rowSums(v^2))
  v <- v / norms

  # 20 triangular faces (1-based indices)
  tris <- rbind(
    c(1, 12, 6),  c(1, 6, 2),   c(1, 2, 8),   c(1, 8, 11),  c(1, 11, 12),
    c(2, 6, 10),  c(6, 12, 5),  c(12, 11, 3),  c(11, 8, 7),  c(8, 2, 9),
    c(4, 10, 5),  c(4, 5, 3),   c(4, 3, 7),    c(4, 7, 9),   c(4, 9, 10),
    c(5, 10, 6),  c(3, 5, 12),  c(7, 3, 11),   c(9, 7, 8),   c(10, 9, 2)
  )

  list(vertices = v, triangles = tris)
}

# ---------------------------------------------------------------------------
# Subdivide each triangle into 4 sub-triangles, project to unit sphere
# ---------------------------------------------------------------------------
subdivide_sphere <- function(verts, tris) {
  n_tri <- nrow(tris)

  # Use a list to accumulate new vertices (matrices can't grow by assignment)
  vert_list <- vector("list", nrow(verts))
  for (i in seq_len(nrow(verts))) vert_list[[i]] <- verts[i, ]
  next_idx <- nrow(verts) + 1L

  mid_cache <- new.env(hash = TRUE, parent = emptyenv())

  get_midpoint <- function(i, j) {
    key <- paste(min(i, j), max(i, j))
    if (exists(key, envir = mid_cache)) {
      return(get(key, envir = mid_cache))
    }
    mid <- (vert_list[[i]] + vert_list[[j]]) / 2
    mid <- mid / sqrt(sum(mid^2))
    idx <- next_idx
    vert_list[[idx]] <<- mid
    next_idx <<- next_idx + 1L
    assign(key, idx, envir = mid_cache)
    idx
  }

  new_tris <- matrix(0L, nrow = n_tri * 4, ncol = 3)

  for (t in seq_len(n_tri)) {
    a <- tris[t, 1]
    b <- tris[t, 2]
    cc <- tris[t, 3]

    ab <- get_midpoint(a, b)
    bc <- get_midpoint(b, cc)
    ca <- get_midpoint(cc, a)

    row_base <- (t - 1) * 4
    new_tris[row_base + 1, ] <- c(a, ab, ca)
    new_tris[row_base + 2, ] <- c(b, bc, ab)
    new_tris[row_base + 3, ] <- c(cc, ca, bc)
    new_tris[row_base + 4, ] <- c(ab, bc, ca)
  }

  new_verts <- do.call(rbind, vert_list)
  list(vertices = new_verts, triangles = new_tris)
}

# ---------------------------------------------------------------------------
# Conversion between lon/lat (degrees) and Cartesian coordinates
# ---------------------------------------------------------------------------
lonlat_to_xyz <- function(lonlat, radius = 1) {
  lon_rad <- lonlat[, 1] * pi / 180
  lat_rad <- lonlat[, 2] * pi / 180
  cbind(
    radius * cos(lat_rad) * cos(lon_rad),
    radius * cos(lat_rad) * sin(lon_rad),
    radius * sin(lat_rad)
  )
}

xyz_to_lonlat <- function(xyz, radius = 1) {
  x <- xyz[, 1] / radius
  y <- xyz[, 2] / radius
  z <- xyz[, 3] / radius
  lat <- asin(pmin(1, pmax(-1, z))) * 180 / pi

  lon <- atan2(y, x) * 180 / pi
  cbind(lon = lon, lat = lat)
}
