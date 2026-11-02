## R CMD check results

0 errors | 0 warnings | 0 notes

## Changes since last CRAN release (0.1.3 -> 0.1.4)

Bug fixes in `tulpa_mesh()`:

* Meshes no longer contain vertices outside every triangle, which carried
  zero mass in the finite element matrices and made SPDE precision matrices
  singular on those nodes.
* The `extend` argument now reaches the documented fraction of the domain
  diameter, and the outer `max_edge` value is applied to the extension region.
* `extend = 0` without a boundary no longer fails with zero triangles.

## Test environments

* local: Windows 11 Pro, R 4.6.1
* win-builder: R-devel

## Downstream dependencies

No reverse dependencies.

## Notes

* The package vendors the CDT (Constrained Delaunay Triangulation) C++
  header-only library by Artem Amirkhanov under MPL-2.0 license, documented
  in inst/COPYRIGHTS. The CDT library includes predicates.h by William C.
  Lenthe under BSD-3-Clause. Both authors are listed in Authors@R with
  ctb + cph roles.
* Uses RcppParallel for optional parallel FEM assembly; configure/configure.win
  scripts handle TBB linking portably via RcppParallel::CxxFlags()/LdFlags().
