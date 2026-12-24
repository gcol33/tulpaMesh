test_that("tulpa_mesh creates valid triangulation from random points", {
  set.seed(42)
  coords <- cbind(runif(50), runif(50))
  mesh <- tulpa_mesh(coords)

  expect_s3_class(mesh, "tulpa_mesh")
  expect_true(mesh$n_vertices >= 50)
  expect_true(mesh$n_triangles > 0)
  expect_true(mesh$n_edges > 0)
  expect_equal(ncol(mesh$vertices), 2)
  expect_equal(ncol(mesh$triangles), 3)
  expect_equal(ncol(mesh$edges), 2)

  # All triangle indices should be valid
  expect_true(all(mesh$triangles >= 1))
  expect_true(all(mesh$triangles <= mesh$n_vertices))
})

test_that("tulpa_mesh works with formula interface", {
  set.seed(42)
  df <- data.frame(x = runif(30), y = runif(30), z = rnorm(30))
  mesh <- tulpa_mesh(~ x + y, data = df)

  expect_s3_class(mesh, "tulpa_mesh")
  expect_true(mesh$n_vertices >= 30)
})

test_that("fem_matrices returns valid sparse matrices", {
  set.seed(42)
  coords <- cbind(runif(30), runif(30))
  mesh <- tulpa_mesh(coords)

  fem <- fem_matrices(mesh)

  expect_true(inherits(fem$C, "Matrix"))
  expect_true(inherits(fem$G, "Matrix"))
  expect_equal(nrow(fem$C), mesh$n_vertices)
  expect_equal(ncol(fem$C), mesh$n_vertices)
  expect_equal(nrow(fem$G), mesh$n_vertices)

  # Mass matrix should be positive (all diagonal entries > 0)
  expect_true(all(Matrix::diag(fem$C) > 0))

  # Stiffness matrix should be symmetric
  expect_true(Matrix::isSymmetric(fem$G, tol = 1e-10))
})

test_that("fem_matrices computes projection matrix", {
  set.seed(42)
  coords <- cbind(runif(30), runif(30))
  mesh <- tulpa_mesh(coords)

  # Observation points (some inside mesh)
  obs <- cbind(runif(10, 0.1, 0.9), runif(10, 0.1, 0.9))
  fem <- fem_matrices(mesh, obs_coords = obs)

  expect_equal(nrow(fem$A), 10)
  expect_equal(ncol(fem$A), mesh$n_vertices)

  # Each row of A should sum to ~1 (barycentric weights)
  row_sums <- Matrix::rowSums(fem$A)
  expect_equal(row_sums, rep(1, 10), tolerance = 1e-6)
})

test_that("print method works", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)))
  expect_output(print(mesh), "tulpa_mesh")
})

# Regression test for gcol33/tulpaMesh#2 — cutoff > 0 collapsed the
# constraint loop and produced 0 triangles.
test_that("cutoff > 0 still produces a valid triangulation", {
  set.seed(11)
  coords <- cbind(runif(200), runif(200))

  cases <- list(
    list(cutoff = 0.05),
    list(cutoff = 0.05, max_edge = c(0.15, 0.4)),
    list(cutoff = 0.1,  max_edge = c(0.15, 0.4)),
    list(cutoff = 0.05, max_edge = 0.4)
  )

  for (args in cases) {
    mesh <- do.call(tulpa_mesh, c(list(coords = coords), args))
    label <- paste(names(args), unlist(args), sep = "=", collapse = ", ")
    expect_gt(mesh$n_triangles, 0L, label = label)
    expect_true(all(mesh$triangles >= 1), label = label)
    expect_true(all(mesh$triangles <= mesh$n_vertices), label = label)
  }
})

test_that("fem_matrices errors on a mesh with 0 triangles", {
  mesh <- structure(
    list(vertices = cbind(c(0, 1, 0), c(0, 0, 1)),
         triangles = matrix(integer(0), ncol = 3),
         n_vertices = 3L, n_triangles = 0L),
    class = "tulpa_mesh"
  )
  expect_error(fem_matrices(mesh), "0 triangles")
})

test_that("projection finds points behind a hole in the mesh", {
  skip_if_not_installed("sf")
  set.seed(2)
  closed <- function(m) rbind(m, m[1, ])
  slit <- rbind(c(4.99, 9), c(5.01, 9), c(5.01, 1), c(4.99, 1))
  domain <- sf::st_sfc(sf::st_polygon(list(
    closed(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10))), closed(slit)
  )))
  mesh <- tulpa_mesh(cbind(runif(30, 0, 10), runif(30, 0, 10)),
                     boundary = domain, max_edge = 1)

  # Observations alternate between the two sides of the slit
  obs <- cbind(c(runif(500, 4.5, 4.98), runif(500, 5.02, 5.5)),
               runif(1000, 1, 9))
  obs <- obs[sample(nrow(obs)), ]
  A <- fem_matrices(mesh, obs_coords = obs)$A

  # Barycentric weights reproduce the coordinates of every interior point
  expect_equal(as.matrix(A %*% mesh$vertices), obs, ignore_attr = TRUE,
               tolerance = 1e-10)
})

test_that("obs_coords with too few columns is rejected", {
  set.seed(1)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)))
  expect_error(fem_matrices(mesh, obs_coords = c(0.5, 0.5)), "2 \\(x, y\\)")
  # Columns after the coordinates are ignored
  obs <- cbind(c(0.4, 0.5), c(0.5, 0.6), 9)
  expect_equal(fem_matrices(mesh, obs_coords = obs)$A,
               fem_matrices(mesh, obs_coords = obs[, 1:2])$A)
  expect_error(fem_matrices(tulpa_mesh_sphere(0), obs_coords = c(0, 0)),
               "3 \\(x, y, z\\)")
})

test_that("a closed boundary ring is accepted as a matrix", {
  set.seed(1)
  coords <- cbind(runif(20), runif(20))
  square <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))

  open <- tulpa_mesh(coords, boundary = square)
  closed <- tulpa_mesh(coords, boundary = rbind(square, square[1, ]))
  expect_equal(closed$vertices, open$vertices)
  expect_equal(closed$triangles, open$triangles)
})

test_that("repeated coordinates give one mesh vertex each", {
  set.seed(1)
  coords <- cbind(runif(20), runif(20))
  repeated <- rbind(coords, coords[1:3, ])

  for (extend in c(0, 0.1)) {
    once <- tulpa_mesh(coords, extend = extend)
    twice <- tulpa_mesh(repeated, extend = extend)
    expect_equal(twice$vertices, once$vertices)
    expect_equal(twice$triangles, once$triangles)
  }

  # A coordinate on a boundary vertex merges into that vertex
  square <- rbind(c(0, 0), c(1, 0), c(1, 1), c(0, 1))
  on_corner <- tulpa_mesh(rbind(coords, c(1, 1)), boundary = square)
  expect_equal(on_corner$n_vertices, 24L)
  expect_false(anyDuplicated(on_corner$vertices) > 0)
})

test_that("obs_coords rows with missing coordinates get an empty row of A", {
  set.seed(1)
  mesh <- tulpa_mesh(cbind(runif(30), runif(30)))
  obs <- rbind(c(0.5, 0.5), c(NA, 0.5), c(0.2, 0.7), c(0.3, Inf), c(NaN, NaN))

  expect_warning(A <- fem_matrices(mesh, obs_coords = obs)$A,
                 "3 of 5 rows of obs_coords")
  expect_equal(dim(A), c(5L, mesh$n_vertices))
  expect_equal(as.numeric(Matrix::rowSums(A)), c(1, 0, 1, 0, 0),
               tolerance = 1e-12)

  # located rows are the rows obtained without the missing locations
  A_ok <- fem_matrices(mesh, obs_coords = obs[c(1, 3), ])$A
  expect_equal(A[c(1, 3), ], A_ok)

  expect_warning(A0 <- fem_matrices(mesh, obs_coords = cbind(NA_real_, 1))$A,
                 "1 of 1 rows")
  expect_equal(sum(abs(A0)), 0)
  expect_no_warning(fem_matrices(mesh, obs_coords = obs[c(1, 3), ]))
})
