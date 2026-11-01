# tulpaMesh

*a mesh from scattered points*

tulpaMesh builds triangular meshes from point coordinates, such as
survey sites or sampling stations, and assembles the finite-element
matrices that spatial models based on stochastic partial differential
equations (SPDE) need.

The package is the mesh backend for the
[tulpa](https://gillescolling.com/tulpa/) Bayesian modelling engine and
runs standalone for any spatial triangulation task. It triangulates the
points with the constrained Delaunay triangulation of the
[CDT](https://github.com/artem-ogre/CDT) C++ library (Amirkhanov 2024),
which uses exact geometric predicates, and can refine the triangles
until every angle exceeds a minimum. From the mesh it assembles the
mass, stiffness and projection matrices of the SPDE approach (Lindgren,
Rue and Lindström 2011) as sparse matrices. You set the mesh resolution,
check the triangle quality and pass the matrices to the spatial model.

tulpaMesh supports:

- **Meshes from points or boundaries.**
  [`tulpa_mesh()`](https://gillescolling.com/tulpaMesh/reference/tulpa_mesh.md)
  takes a coordinate matrix, a formula with a data frame, or a boundary
  polygon from [sf](https://r-spatial.github.io/sf/), with holes. A
  maximum edge length sets the density, and Ruppert refinement enforces
  a minimum angle or a maximum triangle area.
- **Finite-element matrices.**
  [`fem_matrices()`](https://gillescolling.com/tulpaMesh/reference/fem_matrices.md)
  returns the mass, stiffness and projection matrices, with a lumped
  mass option and parallel assembly. Quadratic elements and spatially
  varying range and variance have their own assembly functions.
- **Barrier models.** A field that must not cross a coastline or another
  region (Bakka et al. 2019) gets zero stiffness across the barrier
  triangles.
- **Spheres, time and networks.** Icosahedral meshes for global models,
  one-dimensional meshes for time, and metric-graph meshes for rivers
  and roads use the same matrix assembly.
- **Conversion from fmesher.** An existing mesh from
  [fmesher](https://cran.r-project.org/package=fmesher) converts with
  [`as_tulpa_mesh()`](https://gillescolling.com/tulpaMesh/reference/as_tulpa_mesh.md)
  and gives the same matrices.

The automated tests compare the mass and stiffness matrices with those
fmesher assembles on the same mesh and require them to match.

## Installation

Install the released version from CRAN:

``` r

install.packages("tulpaMesh")
```

CRAN provides binaries for Windows and macOS, which need no build tools.

The development version compiles C++17 code. Install the build tools for
your operating system first:

| Operating system | Build tools |
|----|----|
| Windows | [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version |
| macOS | Run `xcode-select --install` in Terminal |
| Debian / Ubuntu | Install `r-base-dev` |

Check that R can find the compiler:

``` r

pkgbuild::has_build_tools(debug = TRUE)
```

Then install tulpaMesh from GitHub:

``` r

# install.packages("pak")
pak::pak("gcol33/tulpaMesh")
```

The build needs GNU make. The triangulation library is bundled in the
package sources and the threading library comes with
[RcppParallel](https://rcppcore.github.io/RcppParallel/), so no other
system library is needed.

### Optional: parallel assembly

`parallel = TRUE` in
[`fem_matrices()`](https://gillescolling.com/tulpaMesh/reference/fem_matrices.md)
assembles the matrices on several CPU threads through RcppParallel’s
thread pool. No compiler setup is needed: RcppParallel ships its
threading library, and on platforms where that library is unavailable it
falls back to its own portable backend. The result is the same at any
thread count.

## Usage

1.  Build a mesh from the coordinates with
    [`tulpa_mesh()`](https://gillescolling.com/tulpaMesh/reference/tulpa_mesh.md).
2.  Check the triangles with
    [`mesh_summary()`](https://gillescolling.com/tulpaMesh/reference/mesh_summary.md)
    or [`plot()`](https://rdrr.io/r/graphics/plot.default.html).
3.  Assemble the matrices with
    [`fem_matrices()`](https://gillescolling.com/tulpaMesh/reference/fem_matrices.md).

The input is a two-column matrix of coordinates in a planar projection,
or a formula naming two columns of a data frame. Coordinates in
longitude and latitude belong on a spherical mesh ([Spherical and
Temporal
Meshes](https://gillescolling.com/tulpaMesh/articles/advanced.html)).

``` r

library(tulpaMesh)

coords <- cbind(runif(200), runif(200))
mesh <- tulpa_mesh(coords)
mesh
#> tulpa_mesh:
#>   Vertices:   212 
#>   Triangles:  410 
#>   Edges:      621
```

Without further arguments the mesh is the Delaunay triangulation of the
points, extended by a margin around their hull. `max_edge` adds vertices
on a hexagonal lattice so that no edge exceeds the given length, and
`min_angle` or `max_area` run Ruppert refinement to the stated quality.

``` r

mesh <- tulpa_mesh(coords, max_edge = 0.1)
fem <- fem_matrices(mesh, obs_coords = coords)
dim(fem$A)
#> [1] 200 305
```

The result contains the mass matrix `C`, the stiffness matrix `G` and,
when observation coordinates are given, the projection matrix `A` with
one row per observation and one column per mesh vertex. [Quick
Start](https://gillescolling.com/tulpaMesh/articles/quickstart.html)
continues with mesh density, the formula interface and quality
diagnostics.

## Boundaries and barriers

A boundary polygon from sf restricts the mesh to a study area, with
holes left untriangulated. A barrier model keeps a spatial field from
crossing a region such as a coastline:
[`barrier_triangles()`](https://gillescolling.com/tulpaMesh/reference/barrier_triangles.md)
identifies the triangles inside the barrier polygons, and the stiffness
matrix then carries zero stiffness across them.

``` r

library(sf)

barrier <- st_polygon(list(rbind(c(3, 3), c(7, 3), c(7, 7), c(3, 7), c(3, 3))))
bt <- barrier_triangles(mesh, st_sfc(barrier))
fem <- fem_matrices(mesh, barrier = bt)
```

[Spatial
Workflows](https://gillescolling.com/tulpaMesh/articles/workflows.html)
covers custom boundaries, polygons with holes, barrier models,
subdivision and adaptive refinement.

## Spheres, time and networks

[`tulpa_mesh_sphere()`](https://gillescolling.com/tulpaMesh/reference/tulpa_mesh_sphere.md)
subdivides an icosahedron into a geodesic mesh for global models, with
the matrices assembled on the surface.
[`tulpa_mesh_1d()`](https://gillescolling.com/tulpaMesh/reference/tulpa_mesh_1d.md)
builds a mesh over time knots for space-time models.
[`tulpa_mesh_graph()`](https://gillescolling.com/tulpaMesh/reference/tulpa_mesh_graph.md)
builds a mesh over the edges of a river or road network. [Spherical and
Temporal
Meshes](https://gillescolling.com/tulpaMesh/articles/advanced.html)
works through each, together with non-stationary and quadratic-element
assembly.

## Mesh quality and operations

[`mesh_quality()`](https://gillescolling.com/tulpaMesh/reference/mesh_quality.md)
returns the angles, aspect ratio and area of every triangle, and
[`mesh_summary()`](https://gillescolling.com/tulpaMesh/reference/mesh_summary.md)
their minimum, median and maximum. The plot method shades the triangles
by their minimum angle with `color = "quality"`.
[`subdivide_mesh()`](https://gillescolling.com/tulpaMesh/reference/subdivide_mesh.md)
splits every triangle into four,
[`subset_mesh()`](https://gillescolling.com/tulpaMesh/reference/subset_mesh.md)
extracts a submesh,
[`mesh_components()`](https://gillescolling.com/tulpaMesh/reference/mesh_components.md)
finds disconnected parts, and
[`refine_mesh()`](https://gillescolling.com/tulpaMesh/reference/refine_mesh.md)
refines the triangles with the largest error indicators.

## Documentation

Start with [Quick
Start](https://gillescolling.com/tulpaMesh/articles/quickstart.html):
one path from a coordinate matrix to the finite-element matrices, with
mesh density, the formula interface and quality checks.

- [Spatial
  Workflows](https://gillescolling.com/tulpaMesh/articles/workflows.html):
  boundaries, polygons with holes, barrier models, subdivision, adaptive
  refinement and conversion from fmesher.
- [Spherical and Temporal
  Meshes](https://gillescolling.com/tulpaMesh/articles/advanced.html):
  spheres, time, metric graphs, non-stationary and quadratic elements,
  parallel assembly.
- [Full reference](https://gillescolling.com/tulpaMesh/reference/):
  every function, grouped by job.

## Getting help

Questions and bug reports go to the [GitHub
issues](https://github.com/gcol33/tulpaMesh/issues). A bug report is
easiest to act on with a small reproducible example, for instance made
with [reprex](https://reprex.tidyverse.org/).

## Support

> “Software is like sex: it’s better when it’s free.” — Linus Torvalds

I’m a PhD student who builds R packages in my free time because I
believe good tools should be free and open. I started these projects for
my own work and figured others might find them useful too.

If this package saved you some time, buying me a coffee is a nice way to
say thanks. It helps with my coffee addiction.

[![Buy Me A
Coffee](https://img.shields.io/badge/-Buy%20me%20a%20coffee-FFDD00?logo=buymeacoffee&logoColor=black)](https://buymeacoffee.com/gcol33)

## Acknowledgements

The constrained Delaunay triangulation comes from the
[CDT](https://github.com/artem-ogre/CDT) header-only library by Artem
Amirkhanov, with the exact geometric predicates by William C. Lenthe.

## License

tulpaMesh is licensed under MIT. Two bundled components carry their own
licences:

- The CDT library (`src/cdt/`) by Artem Amirkhanov, under MPL-2.0.
- The geometric predicates (`src/cdt/predicates.h`) by William C.
  Lenthe, under the 3-clause BSD licence.

## Citation

``` text
Colling G (2026). _tulpaMesh: Constrained Delaunay Triangulation Meshes
for Spatial SPDE Models_. doi:10.32614/CRAN.package.tulpaMesh
<https://doi.org/10.32614/CRAN.package.tulpaMesh>.
<https://CRAN.R-project.org/package=tulpaMesh>.
```

BibTeX:

``` bibtex
@Manual{,
  title = {tulpaMesh: Constrained Delaunay Triangulation Meshes for Spatial SPDE Models},
  author = {Gilles Colling},
  year = {2026},
  url = {https://CRAN.R-project.org/package=tulpaMesh},
  doi = {10.32614/CRAN.package.tulpaMesh},
}
```

Download the citation as
[BibTeX](https://gillescolling.com/tulpaMesh/tulpaMesh.bib) or
[RIS](https://gillescolling.com/tulpaMesh/tulpaMesh.ris).
