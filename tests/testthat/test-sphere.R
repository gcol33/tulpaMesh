test_that("icosahedral mesh has correct vertex/triangle counts", {
  # Level 0: 12 vertices, 20 triangles
  mesh0 <- tulpa_mesh_sphere(subdivisions = 0)
  expect_equal(mesh0$n_vertices, 12)
  expect_equal(mesh0$n_triangles, 20)

  # Level 1: 42 vertices, 80 triangles
  mesh1 <- tulpa_mesh_sphere(subdivisions = 1)
  expect_equal(mesh1$n_vertices, 42)
  expect_equal(mesh1$n_triangles, 80)

  # Level 2: 162 vertices, 320 triangles
  mesh2 <- tulpa_mesh_sphere(subdivisions = 2)
  expect_equal(mesh2$n_vertices, 162)
  expect_equal(mesh2$n_triangles, 320)
})

test_that("all vertices lie on the unit sphere", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  radii <- sqrt(rowSums(mesh$vertices^2))
  expect_equal(radii, rep(1, mesh$n_vertices), tolerance = 1e-12)
})

test_that("custom radius works", {
  mesh <- tulpa_mesh_sphere(subdivisions = 1, radius = 6371)
  radii <- sqrt(rowSums(mesh$vertices^2))
  expect_equal(radii, rep(6371, mesh$n_vertices), tolerance = 1e-8)
})

test_that("lonlat coordinates are valid", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  expect_equal(ncol(mesh$lonlat), 2)
  expect_equal(nrow(mesh$lonlat), mesh$n_vertices)
  # Latitude in [-90, 90]
  expect_true(all(mesh$lonlat[, 2] >= -90 - 1e-10))
  expect_true(all(mesh$lonlat[, 2] <= 90 + 1e-10))
  # Longitude in [-180, 180]
  expect_true(all(mesh$lonlat[, 1] >= -180 - 1e-10))
  expect_true(all(mesh$lonlat[, 1] <= 180 + 1e-10))
})

# Largest height of any vertex above the plane of any triangle, on the unit
# sphere. A spherical Delaunay triangulation has no vertex above a triangle
# plane (the triangulation is the convex hull of its vertices).
sphere_delaunay_violation <- function(mesh) {
  v <- mesh$vertices / mesh$sphere$radius
  tri <- mesh$triangles
  a <- v[tri[, 1], , drop = FALSE]
  e1 <- v[tri[, 2], , drop = FALSE] - a
  e2 <- v[tri[, 3], , drop = FALSE] - a
  n <- cbind(e1[, 2] * e2[, 3] - e1[, 3] * e2[, 2],
             e1[, 3] * e2[, 1] - e1[, 1] * e2[, 3],
             e1[, 1] * e2[, 2] - e1[, 2] * e2[, 1])
  n <- n / sqrt(rowSums(n^2))
  max(v %*% t(n) - matrix(rowSums(n * a), nrow(v), nrow(n), byrow = TRUE))
}

expect_closed_sphere_mesh <- function(mesh) {
  # every vertex belongs to a triangle
  expect_setequal(unique(as.integer(mesh$triangles)),
                  seq_len(mesh$n_vertices))
  # closed surface of genus 0
  expect_equal(mesh$n_vertices - mesh$n_edges + mesh$n_triangles, 2)
  expect_equal(mesh$n_triangles, 2 * mesh$n_vertices - 4)
  # triangles are counter-clockwise seen from outside
  v <- mesh$vertices
  tri <- mesh$triangles
  vol <- vapply(seq_len(nrow(tri)), function(i) det(v[tri[i, ], ]), numeric(1))
  expect_true(all(vol > 0))
}

test_that("data points become vertices of the triangulation", {
  obs <- cbind(lon = c(10, 45, -90, 170), lat = c(5, 45, -30, 60))
  mesh <- tulpa_mesh_sphere(subdivisions = 2, coords = obs)

  expect_equal(mesh$n_vertices, 162 + 4)
  expect_equal(mesh$n_input_points, 4)
  expect_equal(mesh$coords_idx, 163:166)
  expect_equal(unname(mesh$lonlat[mesh$coords_idx, ]), unname(obs),
               tolerance = 1e-10)
  expect_closed_sphere_mesh(mesh)

  # every vertex carries mass, so the lumped mass matrix is invertible
  fem <- fem_matrices(mesh, lumped = TRUE)
  expect_true(all(fem$va > 0))
  expect_equal(as.numeric(Matrix::rowSums(fem$G)), rep(0, mesh$n_vertices),
               tolerance = 1e-10)

  # an observation at an inserted point projects onto its own vertex
  A <- fem_matrices(mesh, obs_coords = obs)$A
  expect_equal(as.matrix(A[, mesh$coords_idx]), diag(4), tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("mesh with inserted points is the spherical Delaunay triangulation", {
  set.seed(11)
  n <- 400
  obs <- cbind(runif(n, -180, 180), asin(runif(n, -1, 1)) * 180 / pi)
  for (subdivisions in c(0, 2)) {
    mesh <- tulpa_mesh_sphere(subdivisions, coords = obs, radius = 6371)
    expect_closed_sphere_mesh(mesh)
    expect_lt(sphere_delaunay_violation(mesh), 1e-12)
    expect_equal(unname(mesh$lonlat[mesh$coords_idx, ]), obs,
                 tolerance = 1e-10)
    radii <- sqrt(rowSums(mesh$vertices^2))
    expect_equal(radii, rep(6371, mesh$n_vertices), tolerance = 1e-12)
  }

  # the base mesh is unchanged when no points are inserted
  expect_lt(sphere_delaunay_violation(tulpa_mesh_sphere(2)), 1e-12)
})

test_that("inserted points at existing vertices and on edges are handled", {
  base <- tulpa_mesh_sphere(subdivisions = 1)
  mid <- (base$vertices[base$edges[1:6, 1], ] +
            base$vertices[base$edges[1:6, 2], ]) / 2
  mid <- tulpaMesh:::xyz_to_lonlat(mid / sqrt(rowSums(mid^2)))
  obs <- rbind(
    base$lonlat[c(3, 7), ],  # existing vertices
    mid,                     # points on edges
    c(0, 90), c(77, 90),     # the pole, written with two longitudes
    c(12, 34), c(12, 34)     # a repeated point
  )
  mesh <- tulpa_mesh_sphere(subdivisions = 1, coords = obs)

  expect_equal(mesh$coords_idx[1:2], c(3L, 7L))
  expect_equal(mesh$coords_idx[3:8], 43:48)
  expect_equal(mesh$coords_idx[9], mesh$coords_idx[10])
  expect_equal(mesh$coords_idx[11], mesh$coords_idx[12])
  expect_equal(mesh$n_vertices, max(mesh$coords_idx))
  expect_closed_sphere_mesh(mesh)
  expect_lt(sphere_delaunay_violation(mesh), 1e-12)
  expect_true(all(fem_matrices(mesh, lumped = TRUE)$va > 0))
})

test_that("tightly clustered points are inserted", {
  set.seed(5)
  obs <- cbind(20 + rnorm(300) * 1e-3, 5 + rnorm(300) * 1e-3)
  mesh <- tulpa_mesh_sphere(subdivisions = 1, coords = obs)
  expect_equal(mesh$n_vertices, 42 + 300)
  expect_closed_sphere_mesh(mesh)
  expect_true(all(fem_matrices(mesh, lumped = TRUE)$va > 0))
})

test_that("coords of a sphere mesh are validated", {
  expect_error(tulpa_mesh_sphere(1, coords = cbind(1:3, 1:3, 1:3)),
               "2 columns")
  expect_error(tulpa_mesh_sphere(1, coords = cbind(c(10, NA), c(30, 40))),
               "finite")
  expect_null(tulpa_mesh_sphere(1)$coords_idx)
})

test_that("FEM matrices work on spherical mesh", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  fem <- fem_matrices(mesh)

  expect_equal(nrow(fem$C), mesh$n_vertices)
  expect_equal(ncol(fem$C), mesh$n_vertices)
  expect_true(Matrix::isSymmetric(fem$C, tol = 1e-10))
  expect_true(Matrix::isSymmetric(fem$G, tol = 1e-10))
  expect_true(all(Matrix::diag(fem$C) > 0))

  # Stiffness row sums should be ~0
  g_rowsums <- as.numeric(Matrix::rowSums(fem$G))
  expect_equal(g_rowsums, rep(0, length(g_rowsums)), tolerance = 1e-10)
})

test_that("total surface area of unit sphere mesh approximates 4*pi", {
  mesh <- tulpa_mesh_sphere(subdivisions = 3)
  fem <- fem_matrices(mesh, lumped = TRUE)

  total_area <- sum(fem$va)
  expect_equal(total_area, 4 * pi, tolerance = 0.01)  # ~0.3% error at level 3
})

test_that("sphere projection matrix has row sums = 1", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  obs <- cbind(lon = runif(10, -180, 180), lat = runif(10, -60, 60))
  fem <- fem_matrices(mesh, obs_coords = obs)

  row_sums <- as.numeric(Matrix::rowSums(fem$A))
  expect_equal(row_sums, rep(1, 10), tolerance = 1e-6)
})

test_that("print method shows sphere info", {
  mesh <- tulpa_mesh_sphere(subdivisions = 1)
  expect_output(print(mesh), "sphere")
})

test_that("Euler characteristic is 2 for sphere", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  # V - E + T = 2 for a closed sphere
  euler <- mesh$n_vertices - mesh$n_edges + mesh$n_triangles
  expect_equal(euler, 2)
})

test_that("triangle areas on a sphere are surface areas", {
  mesh <- tulpa_mesh_sphere(subdivisions = 2)
  fem <- fem_matrices(mesh, lumped = TRUE)

  expect_equal(sum(fem$ta), sum(fem$C))
  expect_equal(sum(mesh_quality(mesh)$area), sum(fem$C))
  # Icosahedral faces of one subdivision level differ little in area
  expect_gt(min(fem$ta) / max(fem$ta), 0.5)
})

test_that("subset_mesh keeps the sphere metadata", {
  mesh <- tulpa_mesh_sphere(subdivisions = 1, radius = 10)
  sub <- subset_mesh(mesh, 1:10)

  expect_equal(sub$sphere, mesh$sphere)
  expect_equal(nrow(sub$lonlat), sub$n_vertices)
  expect_equal(unname(sub$lonlat),
               unname(tulpaMesh:::xyz_to_lonlat(sub$vertices, 10)))
})

test_that("missing sphere observation coordinates give an empty row of A", {
  mesh <- tulpa_mesh_sphere(subdivisions = 1)
  obs <- cbind(lon = c(10, NA, 120), lat = c(20, -45, 70))
  expect_warning(A <- fem_matrices(mesh, obs_coords = obs)$A,
                 "1 of 3 rows")
  expect_equal(as.numeric(Matrix::rowSums(A)), c(1, 0, 1), tolerance = 1e-8)
})

test_that("sphere FEM matrices do not depend on the length unit", {
  unit <- tulpa_mesh_sphere(subdivisions = 1)
  obs <- cbind(lon = c(10, -60, 120), lat = c(20, -45, 70))
  fem_unit <- fem_matrices(unit, obs_coords = obs)

  for (radius in c(1e-9, 1e9)) {
    mesh <- tulpa_mesh_sphere(subdivisions = 1, radius = radius)
    fem <- fem_matrices(mesh, obs_coords = obs)
    expect_equal(fem$C / radius^2, fem_unit$C, tolerance = 1e-10)
    expect_equal(fem$G, fem_unit$G, tolerance = 1e-10)
    expect_equal(fem$A, fem_unit$A, tolerance = 1e-8)
  }
})
