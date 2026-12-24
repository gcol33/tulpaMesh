skip_if_not_installed("fmesher")

test_that("as_tulpa_mesh converts fm_mesh_2d correctly", {
  set.seed(42)
  pts <- cbind(runif(50), runif(50))
  fm <- fmesher::fm_mesh_2d(loc = pts, max.edge = c(0.3, 0.6))

  tm <- as_tulpa_mesh(fm)

  expect_s3_class(tm, "tulpa_mesh")
  expect_equal(tm$n_vertices, fm$n)
  expect_equal(tm$n_triangles, nrow(fm$graph$tv))
  expect_equal(ncol(tm$vertices), 2)
  expect_equal(ncol(tm$triangles), 3)
  expect_equal(ncol(tm$edges), 2)
})

test_that("FEM matrices from converted mesh match fmesher", {
  set.seed(42)
  pts <- cbind(runif(50), runif(50))
  fm <- fmesher::fm_mesh_2d(loc = pts, max.edge = c(0.3, 0.6))
  tm <- as_tulpa_mesh(fm)

  tp_fem <- fem_matrices(tm)
  fm_fem <- fmesher::fm_fem(fm, order = 2)

  expect_lt(max(abs(tp_fem$C - fm_fem$c1)), 1e-12)
  expect_lt(max(abs(tp_fem$G - fm_fem$g1)), 1e-12)
})

test_that("projection matrix from converted mesh matches fmesher", {
  set.seed(42)
  pts <- cbind(runif(50), runif(50))
  fm <- fmesher::fm_mesh_2d(loc = pts, max.edge = c(0.3, 0.6))
  tm <- as_tulpa_mesh(fm)

  obs <- cbind(runif(15, 0.1, 0.9), runif(15, 0.1, 0.9))
  tp_A <- fem_matrices(tm, obs_coords = obs)$A
  fm_A <- fmesher::fm_basis(fm, loc = obs)

  expect_lt(max(abs(tp_A - fm_A)), 1e-12)
})

test_that("a spherical fmesher mesh keeps its three coordinates", {
  fm <- fmesher::fm_rcdt_2d(globe = 3)
  tm <- as_tulpa_mesh(fm)

  expect_equal(tm$vertices, fm$loc, ignore_attr = TRUE)
  expect_equal(tm$sphere$radius, 1)
  expect_equal(dim(tm$lonlat), c(tm$n_vertices, 2L))
  expect_equal(lonlat_to_xyz(tm$lonlat), tm$vertices, ignore_attr = TRUE)
  expect_output(print(tm), "sphere")

  tp_fem <- fem_matrices(tm)
  fm_fem <- fmesher::fm_fem(fm, order = 2)
  expect_lt(max(abs(tp_fem$G - fm_fem$g1)), 1e-12)
  # fmesher weights the mass matrix by the area of the spherical triangle,
  # fem_matrices() by the area of the flat one: 3 to 4% apart on this mesh
  expect_equal(as.matrix(tp_fem$C), as.matrix(fm_fem$c1),
               ignore_attr = TRUE, tolerance = 0.05)

  # lon/lat and xyz observations are the same locations
  sites <- cbind(lon = c(16.4, -74, 151.2), lat = c(48.2, 40.7, -33.9))
  A <- fem_matrices(tm, obs_coords = sites)$A
  expect_equal(fem_matrices(tm, obs_coords = lonlat_to_xyz(sites))$A, A)
  placed <- as.matrix(A %*% tm$vertices)
  expect_equal(placed / sqrt(rowSums(placed^2)), lonlat_to_xyz(sites),
               ignore_attr = TRUE, tolerance = 0.01)
})

test_that("the radius of a spherical fmesher mesh is kept", {
  fm <- fmesher::fm_rcdt_2d(globe = 2)
  fm$loc <- fm$loc * 6371
  tm <- as_tulpa_mesh(fm)
  expect_equal(tm$sphere$radius, 6371)
  expect_equal(sum(fem_matrices(tm, lumped = TRUE)$va), 4 * pi * 6371^2,
               tolerance = 0.1)
})

test_that("a surface mesh in 3D keeps its three coordinates", {
  set.seed(1)
  fm <- fmesher::fm_rcdt_2d(loc = cbind(runif(20), runif(20)))
  flat <- as_tulpa_mesh(fm)
  fm$loc[, 3] <- 2 * fm$loc[, 1]  # plane with slope 2: areas grow by sqrt(5)
  fm$manifold <- "M2"
  tm <- as_tulpa_mesh(fm)

  expect_equal(ncol(tm$vertices), 3)
  expect_null(tm$sphere)
  expect_equal(sum(fem_matrices(tm, lumped = TRUE)$ta),
               sqrt(5) * sum(mesh_quality(flat)$area))
  expect_error(fem_matrices(tm, obs_coords = cbind(0.5, 0.5)), "not a sphere")
})
