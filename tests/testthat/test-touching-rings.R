square <- rbind(c(0, 0), c(4, 0), c(4, 4), c(0, 4))
set.seed(1)
pts <- cbind(runif(30, 0, 4), runif(30, 0, 4))

polygon_of <- function(...) {
  sf::st_sfc(sf::st_polygon(lapply(list(...), function(r) rbind(r, r[1, ]))))
}

expect_domain <- function(mesh, area) {
  expect_equal(sum(mesh_quality(mesh)$area), area, tolerance = 1e-8)
  expect_false(anyDuplicated(mesh$vertices) > 0)
  expect_true(all(fem_matrices(mesh, lumped = TRUE)$va > 0))
}

test_that("a ring with a repeated vertex gives the mesh of the clean ring", {
  clean <- tulpa_mesh(pts, boundary = square)
  repeated <- tulpa_mesh(pts, boundary = square[c(1, 2, 2, 3, 4, 4, 1), ])
  expect_equal(repeated$vertices, clean$vertices)
  expect_equal(repeated$triangles, clean$triangles)
  expect_domain(repeated, 16)
})

test_that("a hole may touch the outer ring at a vertex", {
  skip_if_not_installed("sf")
  hole <- rbind(c(0, 0), c(1, 2), c(2, 1))
  domain <- polygon_of(square, hole)
  expect_domain(tulpa_mesh(pts, boundary = domain), 16 - 1.5)
  expect_domain(tulpa_mesh(pts, boundary = domain, max_edge = 0.5), 16 - 1.5)
  expect_domain(tulpa_mesh(pts, boundary = domain, min_angle = 15), 16 - 1.5)
})

test_that("two holes may touch at a vertex", {
  skip_if_not_installed("sf")
  domain <- polygon_of(square, rbind(c(1, 1), c(2, 2), c(1, 2)),
                       rbind(c(2, 2), c(3, 3), c(3, 2)))
  expect_domain(tulpa_mesh(pts, boundary = domain), 15)
})

test_that("a hole along an outer edge cuts a notch", {
  skip_if_not_installed("sf")
  notch <- rbind(c(0, 0), c(4, 0), c(2, 1))
  expect_domain(tulpa_mesh(pts, boundary = polygon_of(square, notch)), 14)
})

test_that("a hole may run along part of an outer edge", {
  skip_if_not_installed("sf")
  for (from in c(0, 1)) {
    hole <- rbind(c(from, 0), c(3, 0), c(2, 1))
    domain <- polygon_of(square, hole)
    area <- 16 - (3 - from) / 2
    expect_domain(tulpa_mesh(pts, boundary = domain), area)
    expect_domain(tulpa_mesh(pts, boundary = domain, min_angle = 15,
                             max_steiner = 500), area)
  }
})

test_that("edges are split at the vertices that lie on them", {
  p <- rbind(c(0, 0), c(4, 0), c(3, 0), c(1, 0), c(2, 1), c(2, 0.5))
  e <- rbind(c(2L, 1L), c(4L, 5L), c(5L, 3L), c(6L, 6L))
  expect_equal(split_edges_at_vertices(e, p, tol = 1e-9),
               rbind(c(2, 3), c(3, 4), c(4, 1), c(4, 5), c(5, 3), c(6, 6)))
})

test_that("an outer ring may pass through one vertex twice", {
  bow <- rbind(c(0, 0), c(2, 2), c(4, 0), c(4, 4), c(2, 2), c(0, 4))
  expect_domain(tulpa_mesh(pts, boundary = bow), 8)
})

test_that("a spike traced out and back adds no area", {
  spike <- rbind(square[1:2, ], c(6, 0), square[2:4, ])
  expect_domain(tulpa_mesh(pts, boundary = spike), 16)
})

test_that("a boundary without area is rejected", {
  expect_error(tulpa_mesh(pts, boundary = square[c(1, 3), ]),
               "encloses no area")
})
