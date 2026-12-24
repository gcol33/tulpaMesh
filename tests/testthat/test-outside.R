test_that("locations outside a planar mesh follow the outside argument", {
  square <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  set.seed(1)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)), boundary = square)
  obs <- rbind(c(0.5, 0.5), c(1.2, 1.1), c(NA, 0.5), c(0.2, 0.7), c(-1, 0.1))
  corner <- function(x, y) {
    which(mesh$vertices[, 1] == x & mesh$vertices[, 2] == y)
  }

  A <- suppressWarnings(fem_matrices(mesh, obs_coords = obs)$A)
  expect_equal(as.numeric(Matrix::rowSums(A)), c(1, 1, 0, 1, 1),
               tolerance = 1e-12)
  expect_equal(A[2, corner(1, 1)], 1)
  expect_equal(A[5, corner(0, 0)], 1)

  located <- obs[-3, ]
  expect_warning(fem_matrices(mesh, obs_coords = located),
                 "2 of 4 rows of obs_coords lie outside the mesh")
  # an explicit choice is not warned about
  expect_no_warning(
    near <- fem_matrices(mesh, obs_coords = located, outside = "nearest")$A
  )
  expect_equal(near, A[-3, ])
  expect_no_warning(
    zero <- fem_matrices(mesh, obs_coords = located, outside = "zero")$A
  )
  expect_equal(dim(zero), dim(near))
  expect_equal(zero[c(1, 3), ], near[c(1, 3), ])
  expect_equal(sum(abs(zero[c(2, 4), ])), 0)

  expect_error(fem_matrices(mesh, obs_coords = located, outside = "drop"),
               "should be one of")
})

test_that("locations on the boundary are inside, locations in a hole are not", {
  set.seed(1)
  mesh <- tulpa_mesh(cbind(runif(60), runif(60)), max_edge = 0.1)
  centre <- (mesh$vertices[mesh$triangles[, 1], ] +
               mesh$vertices[mesh$triangles[, 2], ] +
               mesh$vertices[mesh$triangles[, 3], ]) / 3
  holed <- subset_mesh(mesh, rowSums((centre - 0.5)^2) > 0.2^2)

  bnd <- mesh_boundary_edges(holed$triangles)
  from <- holed$vertices[bnd[, 1], ]
  to <- holed$vertices[bnd[, 2], ]
  on_edge <- from + runif(nrow(bnd)) * (to - from)
  expect_no_warning(A <- fem_matrices(holed, obs_coords = on_edge)$A)
  expect_equal(as.matrix(A %*% holed$vertices), on_edge, ignore_attr = TRUE,
               tolerance = 1e-7)

  zero <- fem_matrices(holed, obs_coords = cbind(0.5, 0.5), outside = "zero")$A
  expect_equal(sum(abs(zero)), 0)
})

test_that("outside = \"zero\" agrees with fmesher", {
  skip_if_not_installed("fmesher")
  set.seed(4)
  fm <- fmesher::fm_mesh_2d(loc = cbind(runif(40), runif(40)),
                            max.edge = c(0.3, 0.6))
  span <- apply(fm$loc[, 1:2], 2, range)
  obs <- cbind(runif(300, span[1, 1] - 0.2, span[2, 1] + 0.2),
               runif(300, span[1, 2] - 0.2, span[2, 2] + 0.2))
  A <- fem_matrices(as_tulpa_mesh(fm), obs_coords = obs, outside = "zero")$A
  expect_true(any(Matrix::rowSums(A) == 0))
  expect_lt(max(abs(A - fmesher::fm_basis(fm, loc = obs))), 1e-10)
})

test_that("every direction is located on a closed spherical mesh", {
  set.seed(3)
  n <- 2000
  obs <- cbind(runif(n, -180, 180), asin(runif(n, -1, 1)) * 180 / pi)
  for (subdivisions in 0:2) {
    mesh <- tulpa_mesh_sphere(subdivisions, radius = 10)
    expect_no_warning(A <- fem_matrices(mesh, obs_coords = obs)$A)
    # the interpolated position lies on the ray of the observation
    placed <- as.matrix(A %*% mesh$vertices)
    expect_equal(placed / sqrt(rowSums(placed^2)), lonlat_to_xyz(obs),
                 ignore_attr = TRUE, tolerance = 1e-10)
  }

  # a point of an edge is shared by the two vertices of the edge
  mid <- colMeans(mesh$vertices[mesh$edges[1, ], ])
  A <- fem_matrices(mesh, obs_coords = rbind(mid))$A
  expect_equal(A[1, mesh$edges[1, ]], c(0.5, 0.5), tolerance = 1e-10)
})

test_that("locations beyond a spherical cap are outside", {
  globe <- tulpa_mesh_sphere(2)
  z <- rowMeans(matrix(globe$vertices[globe$triangles, 3], ncol = 3))
  cap <- subset_mesh(globe, z > 0.5)
  obs <- cbind(c(30, 30, -120), c(85, -85, -20))
  expect_warning(A <- fem_matrices(cap, obs_coords = obs)$A, "2 of 3 rows")
  expect_equal(as.numeric(Matrix::rowSums(A)), c(1, 1, 1), tolerance = 1e-12)
  zero <- fem_matrices(cap, obs_coords = obs, outside = "zero")$A
  expect_equal(as.numeric(Matrix::rowSums(zero)), c(1, 0, 0),
               tolerance = 1e-12)
})

test_that("locations near a surface mesh move to its closest point", {
  # A roof: two rectangles that meet at the ridge x = 0, z = 1
  vertices <- rbind(c(-1, 0, 0), c(-1, 2, 0), c(0, 0, 1), c(0, 2, 1),
                    c(1, 0, 0), c(1, 2, 0))
  triangles <- rbind(c(1L, 3L, 4L), c(1L, 4L, 2L),
                     c(3L, 5L, 6L), c(3L, 6L, 4L))
  roof <- structure(
    list(vertices = vertices, triangles = triangles,
         edges = triangle_edges(triangles), n_vertices = 6L, n_triangles = 4L),
    class = "tulpa_mesh"
  )

  obs <- rbind(c(0, 0.5, 1.3),      # above the ridge
               c(-0.5, 1, 0.5),     # on a face
               c(0.4, 1, 0.8),      # above a face
               c(1.5, 1, -0.5),     # beyond the eave, in the plane of a face
               c(0, 3, 1.1))        # beyond the end of the ridge
  expect_warning(A <- fem_matrices(roof, obs_coords = obs)$A, "2 of 5 rows")
  expect_equal(as.matrix(A[1:3, ] %*% vertices),
               rbind(c(0, 0.5, 1), c(-0.5, 1, 0.5), c(0.3, 1, 0.7)),
               ignore_attr = TRUE, tolerance = 1e-12)
  expect_equal(A[5, 4], 1)
  zero <- fem_matrices(roof, obs_coords = obs, outside = "zero")$A
  expect_equal(as.numeric(Matrix::rowSums(zero)), c(1, 1, 1, 0, 0),
               tolerance = 1e-12)
})
