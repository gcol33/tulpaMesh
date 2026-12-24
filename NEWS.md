# tulpaMesh (development version)

## New features

* `tulpa_mesh()` and `tulpa_mesh_sphere()` return `coords_idx`: for each row
  of `coords`, the index of its mesh vertex (`NA` for a row dropped because it
  lies outside `boundary`). `subdivide_mesh()`, `refine_mesh()` and
  `subset_mesh()` carry it along.
* `as_tulpa_mesh()` keeps the third coordinate of spherical and other surface
  meshes from fmesher, and gives spherical ones the `lonlat` and `sphere`
  components. They were flattened onto the xy plane before.
* The boundary and hole rings of `tulpa_mesh()` may touch at a vertex, repeat
  a vertex (a closed ring given as a matrix included) or run along each
  other. These inputs stopped with "Duplicate
  vertex detected" before.

## Changed behaviour

* `fem_matrices()` warns when rows of `obs_coords` lie outside the mesh. They
  still take the value of the nearest vertex; the new argument `outside`
  accepts this (`"nearest"`) or gives them all-zero rows of `A` (`"zero"`, as
  fmesher does), both without a warning.
* `tulpa_mesh()` merges rows of `coords` at exactly the same location also
  with `cutoff = 0`, where it stopped with an error before.
* `tulpa_mesh_1d(boundary = )` sets the mesh domain: the mesh has a knot at
  each end of `boundary`, knots outside are dropped, and the extension starts
  from the boundary. It was ignored with `n_extend = 0`.
* `fem_matrices()` gives a row of `obs_coords` with a missing or infinite
  coordinate an all-zero row of `A`, with a warning, instead of weight 1 on
  the first vertex.
* `fem_matrices()` rejects `obs_coords` with too few columns, and two-column
  `obs_coords` for a surface mesh that is not a sphere.
* `subset_mesh()` with an empty selection returns a consistent empty mesh.

## Bug fixes

* `fem_matrices(obs_coords = )` on a spherical mesh places each location along
  its ray from the centre, and on other surface meshes at the closest point.
  Locations above an edge of the mesh were assigned to the nearest vertex
  before: 12% of 4000 random directions with `subdivisions = 0`, 0.7% with
  `subdivisions = 2`.
* `tulpa_mesh_sphere(coords = )` triangulates the inserted points. They were
  added as vertices without a triangle, which made the lumped mass matrix
  singular.
* `fem_matrices()` finds observations in every part of a mesh with holes or a
  concave boundary. Some interior points were assigned to the nearest vertex
  before.
* `fem_matrices(barrier = )` works on spherical meshes, and
  `fem_matrices(lumped = TRUE)$ta` and `mesh_quality()$area` give the surface
  area of 3D triangles.
* `refine_mesh()` keeps the holes and concave boundary of the mesh. Mesh
  operations keep the CRS.
* FEM matrices and triangulation no longer depend on the units of the
  coordinates: the degenerate-triangle and distance tolerances are relative to
  the size of the triangle and of the domain.
* `tulpa_mesh_graph()` keeps the parts of an sf `MULTILINESTRING` separate
  instead of joining them end to start.

## Performance

* `fem_matrices(obs_coords = )` locates observations in a bounding-box tree.
  A prediction grid over the bounding box of a non-convex domain no longer
  searches every triangle for each point outside the mesh.

# tulpaMesh 0.1.4

* `tulpa_mesh()` no longer returns vertices that belong to no triangle
  (#4). Lattice points from `max_edge` were laid over the bounding box of
  the domain, so points in its corners fell outside the constraint loop and
  received zero mass in `fem_matrices()`. The lattice is now generated only
  inside the domain, and the triangulation drops any vertex that no triangle
  references (for example input points outside a user `boundary`).
* `extend` now reaches the documented distance: the extended boundary is the
  outward buffer of the convex hull of `coords` by `extend` times the domain
  diameter, with rounded corners. Previously the hull was scaled about its
  centroid, which reached roughly half that distance.
* The outer value of `max_edge = c(inner, outer)` now sets the lattice
  spacing and boundary segment length in the extension region, as
  documented; it was previously ignored.
* `tulpa_mesh(extend = 0)` without a `boundary` now triangulates the convex
  hull of the points instead of failing with zero triangles.
* `n_input_points` now counts the supplied coordinates.

# tulpaMesh 0.1.3

* Parallel FEM assembly (`fem_matrices(parallel = TRUE)`) no longer references
  Intel TBB symbols directly. Each worker now accumulates triplets into a
  chunk-local buffer that is merged under a mutex, so the package builds on
  platforms where `RcppParallel` falls back to its TinyThread backend (for
  example Alpine Linux with musl).
* Fixed `tulpa_mesh(max_edge = ...)` collapsing to zero triangles for some
  `(max_edge, cutoff)` settings and point counts. Vertex deduplication could
  merge extended-hull boundary vertices that fell within `max_edge * 0.3` of
  each other, deleting a constraint edge and leaving the boundary loop open;
  the constrained triangulation then erased every triangle. Boundary and hole
  vertices are now protected from deduplication so the constraint loop stays
  closed.
* `tulpa_mesh()` now errors loudly when the triangulation yields zero
  triangles (for example a collinear point set) instead of returning an empty
  mesh that silently produces all-zero FEM matrices.

# tulpaMesh 0.1.1

* Removed single quotes from person names and algorithm names in DESCRIPTION
  Title and Description fields per CRAN policy.
* Added Artem Amirkhanov (CDT library) and William C. Lenthe (predicates.h)
  to Authors@R with ctb and cph roles.
* Updated inst/COPYRIGHTS to separately document predicates.h (BSD-3-Clause).

# tulpaMesh 0.1.0

Initial CRAN release.

## Mesh Generation

* `tulpa_mesh()`: constrained Delaunay triangulation with formula interface,
  sf boundary support (POLYGON, MULTIPOLYGON, holes), hexagonal lattice
  refinement, Ruppert refinement (`min_angle`, `max_area`), and vertex
  deduplication.
* `tulpa_mesh_sphere()`: icosahedral geodesic meshes with 3D surface FEM.
* `tulpa_mesh_1d()`: temporal meshes with tridiagonal FEM matrices.
* `tulpa_mesh_graph()`: metric graph meshes for network SPDE models.

## FEM Assembly

* `fem_matrices()`: P1 linear FEM producing mass (C), stiffness (G), and
  projection (A) sparse matrices. Supports lumped mass, barrier models,
  and parallel assembly via RcppParallel.
* `fem_matrices_p2()`: P2 quadratic FEM with 6-node triangular elements.
* `fem_matrices_nonstationary()`: spatially varying kappa/tau weighting.

## Mesh Operations

* `mesh_quality()`, `mesh_summary()`, `plot.tulpa_mesh()`: diagnostics.
* `subdivide_mesh()`, `subset_mesh()`, `mesh_components()`: mesh manipulation.
* `refine_mesh()`: adaptive refinement from error indicators.
* `as_tulpa_mesh()`: convert fmesher/INLA meshes.
* `barrier_triangles()`: identify barrier regions from polygons.
* `mesh_crs()`, `set_crs()`: CRS support.
