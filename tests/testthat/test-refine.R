test_that("refine_mesh adds vertices for high-error triangles", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(30), runif(30)))

  # Simulate error: large for first half of triangles
  indicators <- rep(0.1, mesh$n_triangles)
  indicators[1:floor(mesh$n_triangles / 2)] <- 1.0

  refined <- refine_mesh(mesh, indicators, threshold = 0.5)

  expect_s3_class(refined, "tulpa_mesh")
  expect_gt(refined$n_vertices, mesh$n_vertices)
  expect_gt(refined$n_triangles, mesh$n_triangles)
})

test_that("refine_mesh with fraction refines specified proportion", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(30), runif(30)))
  indicators <- runif(mesh$n_triangles)

  refined <- refine_mesh(mesh, indicators, fraction = 0.3)

  expect_gt(refined$n_vertices, mesh$n_vertices)
})

test_that("refine_mesh with no high-error triangles returns same size", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)))
  indicators <- rep(0.1, mesh$n_triangles)

  refined <- refine_mesh(mesh, indicators, threshold = 1.0)

  # No refinement — same number of input points
  expect_equal(refined$n_vertices, mesh$n_vertices)
})

test_that("refine_mesh respects min_area", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)))
  indicators <- rep(1.0, mesh$n_triangles)

  # Set min_area very large — no triangle should be refined
  refined <- refine_mesh(mesh, indicators, threshold = 0.5, min_area = 100)

  expect_equal(refined$n_vertices, mesh$n_vertices)
})

test_that("FEM matrices work on refined mesh", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(30), runif(30)))
  indicators <- runif(mesh$n_triangles)

  refined <- refine_mesh(mesh, indicators, fraction = 0.5)
  fem <- fem_matrices(refined)

  expect_equal(nrow(fem$C), refined$n_vertices)
  expect_true(Matrix::isSymmetric(fem$G, tol = 1e-10))
})

test_that("refine_mesh validates inputs", {
  set.seed(42)
  mesh <- tulpa_mesh(cbind(runif(20), runif(20)))

  expect_error(refine_mesh(mesh, c(1, 2, 3)), "n_triangles")
  expect_error(refine_mesh("not a mesh", rep(1, 10)), "tulpa_mesh")
})

test_that("refine_mesh preserves holes and concave boundaries", {
  skip_if_not_installed("sf")
  set.seed(3)
  closed <- function(m) rbind(m, m[1, ])
  th <- seq(0, 2 * pi, length.out = 21)[-21]
  hole <- cbind(5 + 2 * cos(th), 5 + 2 * sin(th))
  domain <- sf::st_sfc(sf::st_polygon(list(
    closed(rbind(c(0, 0), c(10, 0), c(10, 10), c(0, 10))),
    closed(hole[nrow(hole):1, ])
  )))
  holed <- tulpa_mesh(cbind(runif(30, 0, 10), runif(30, 0, 10)),
                      boundary = domain, max_edge = 1)
  refined <- refine_mesh(holed, mesh_quality(holed)$area)
  expect_gt(refined$n_triangles, holed$n_triangles)
  expect_equal(sum(mesh_quality(refined)$area), sum(mesh_quality(holed)$area))

  c_shape <- rbind(c(0, 0), c(10, 0), c(10, 2), c(2, 2), c(2, 8), c(10, 8),
                   c(10, 10), c(0, 10))
  concave <- tulpa_mesh(cbind(runif(20, 0, 2), runif(20, 0, 10)),
                        boundary = c_shape, max_edge = 1)
  refined <- refine_mesh(concave, mesh_quality(concave)$area)
  expect_gt(refined$n_triangles, concave$n_triangles)
  expect_equal(sum(mesh_quality(refined)$area), 52)
})
