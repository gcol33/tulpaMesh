// mesh.cpp
// Rcpp wrapper around CDT constrained Delaunay triangulation

// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
// Suppress -Wunused-parameter in vendored CDT headers (callback interface)
#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC diagnostic push
#  pragma GCC diagnostic ignored "-Wunused-parameter"
#endif
#include "cdt/CDT.h"
#if defined(__GNUC__) || defined(__clang__)
#  pragma GCC diagnostic pop
#endif
#include <vector>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <algorithm>
#include <set>
#include <unordered_map>
#include <utility>
#include <mutex>

using namespace Rcpp;

// Remove the triangles outside the meshed domain. With constraint edges the
// domain is the region enclosed by them (outer triangles and holes are
// erased). Without constraint edges the domain is the convex hull of the
// points: the depth-based classification would mark every triangle as outer,
// so only the super-triangle is removed.
static void erase_outside_domain(CDT::Triangulation<double>& cdt,
                                 bool has_constraints) {
    if (has_constraints) {
        cdt.eraseOuterTrianglesAndHoles();
    } else {
        cdt.eraseSuperTriangle();
    }
}

// Convert a finished CDT triangulation into the R mesh list. Vertices that no
// triangle references (points left outside the constraint loop, whose
// triangles eraseOuterTrianglesAndHoles removed) are dropped and the
// remaining vertices renumbered in their original order, so every returned
// vertex carries mass in the FEM matrices. `input_index` gives, for each of
// the first `n_input` triangulated points, its 1-based vertex index in the
// mesh, or NA when it was dropped.
static List cdt_to_mesh_list(const CDT::Triangulation<double>& cdt,
                             int n_input) {
    const auto& tri_verts = cdt.vertices;
    const auto& triangles = cdt.triangles;
    const int n_all = static_cast<int>(tri_verts.size());
    const int n_tri = static_cast<int>(triangles.size());

    std::vector<int> new_index(n_all, -1);
    for (int i = 0; i < n_tri; i++) {
        for (int j = 0; j < 3; j++) {
            new_index[triangles[i].vertices[j]] = 0;
        }
    }
    int n_verts = 0;
    for (int i = 0; i < n_all; i++) {
        if (new_index[i] == 0) new_index[i] = n_verts++;
    }

    IntegerVector input_index(n_input);
    for (int i = 0; i < n_input; i++) {
        input_index[i] = new_index[i] < 0 ? NA_INTEGER : new_index[i] + 1;
    }

    NumericMatrix out_vertices(n_verts, 2);
    for (int i = 0; i < n_all; i++) {
        if (new_index[i] < 0) continue;
        out_vertices(new_index[i], 0) = tri_verts[i].x;
        out_vertices(new_index[i], 1) = tri_verts[i].y;
    }

    // Triangles (1-based indices for R)
    IntegerMatrix out_triangles(n_tri, 3);
    for (int i = 0; i < n_tri; i++) {
        for (int j = 0; j < 3; j++) {
            out_triangles(i, j) = new_index[triangles[i].vertices[j]] + 1;
        }
    }

    // Edge list (unique edges from triangles, 1-based)
    std::set<std::pair<int,int>> edge_set;
    for (int i = 0; i < n_tri; i++) {
        for (int j = 0; j < 3; j++) {
            int v1 = out_triangles(i, j);
            int v2 = out_triangles(i, (j + 1) % 3);
            if (v1 > v2) std::swap(v1, v2);
            edge_set.insert({v1, v2});
        }
    }
    IntegerMatrix out_edges(edge_set.size(), 2);
    int idx = 0;
    for (const auto& e : edge_set) {
        out_edges(idx, 0) = e.first;
        out_edges(idx, 1) = e.second;
        idx++;
    }

    return List::create(
        Named("vertices") = out_vertices,
        Named("triangles") = out_triangles,
        Named("edges") = out_edges,
        Named("n_vertices") = n_verts,
        Named("n_triangles") = n_tri,
        Named("n_edges") = static_cast<int>(edge_set.size()),
        Named("input_index") = input_index
    );
}

// [[Rcpp::export]]
List cpp_triangulate(
    NumericMatrix points,
    Nullable<IntegerMatrix> edges_nullable = R_NilValue,
    double min_dist_tolerance = 0.0
) {
    int n_pts = points.nrow();
    if (n_pts < 3) stop("Need at least 3 points for triangulation");
    if (points.ncol() != 2) stop("points must be an N x 2 matrix");

    // Build CDT vertex list
    std::vector<CDT::V2d<double>> vertices(n_pts);
    for (int i = 0; i < n_pts; i++) {
        vertices[i] = CDT::V2d<double>(points(i, 0), points(i, 1));
    }

    // Build edge constraint list (if provided)
    std::vector<CDT::Edge> constraint_edges;
    if (edges_nullable.isNotNull()) {
        IntegerMatrix edges = as<IntegerMatrix>(edges_nullable);
        int n_edges = edges.nrow();
        for (int i = 0; i < n_edges; i++) {
            // R is 1-based, CDT is 0-based
            CDT::VertInd v1 = static_cast<CDT::VertInd>(edges(i, 0) - 1);
            CDT::VertInd v2 = static_cast<CDT::VertInd>(edges(i, 1) - 1);
            constraint_edges.push_back(CDT::Edge(v1, v2));
        }
    }

    // Create triangulation
    CDT::Triangulation<double> cdt(
        CDT::VertexInsertionOrder::Auto,
        CDT::IntersectingConstraintEdges::TryResolve,
        min_dist_tolerance
    );

    cdt.insertVertices(vertices);
    if (!constraint_edges.empty()) {
        cdt.insertEdges(constraint_edges);
    }
    erase_outside_domain(cdt, !constraint_edges.empty());

    List out = cdt_to_mesh_list(cdt, n_pts);
    out["n_input_points"] = n_pts;
    return out;
}

// ---------------------------------------------------------------------------
// Ruppert refinement: iteratively insert circumcenters of bad triangles
// until all triangles have min angle >= threshold.
// ---------------------------------------------------------------------------

// Circumcenter of triangle (px0,py0), (px1,py1), (px2,py2)
static inline void circumcenter(
    double x0, double y0, double x1, double y1, double x2, double y2,
    double& cx, double& cy
) {
    double ax = x0, ay = y0;
    double bx = x1, by = y1;
    double ccx = x2, ccy = y2;
    double D = 2.0 * (ax * (by - ccy) + bx * (ccy - ay) + ccx * (ay - by));
    if (std::abs(D) < 1e-30) {
        // Degenerate: use centroid
        cx = (x0 + x1 + x2) / 3.0;
        cy = (y0 + y1 + y2) / 3.0;
        return;
    }
    double ax2ay2 = ax * ax + ay * ay;
    double bx2by2 = bx * bx + by * by;
    double cx2cy2 = ccx * ccx + ccy * ccy;
    cx = (ax2ay2 * (by - ccy) + bx2by2 * (ccy - ay) + cx2cy2 * (ay - by)) / D;
    cy = (ax2ay2 * (ccx - bx) + bx2by2 * (ax - ccx) + cx2cy2 * (bx - ax)) / D;
}

// Minimum angle (radians) of a triangle given its three edge lengths
static inline double min_angle_from_lengths(double l0, double l1, double l2) {
    // Law of cosines: cos(A) = (b² + c² - a²) / (2bc)
    // Angle opposite l0
    double c0 = (l1 * l1 + l2 * l2 - l0 * l0) / (2.0 * l1 * l2);
    double c1 = (l0 * l0 + l2 * l2 - l1 * l1) / (2.0 * l0 * l2);
    double c2 = (l0 * l0 + l1 * l1 - l2 * l2) / (2.0 * l0 * l1);
    c0 = std::max(-1.0, std::min(1.0, c0));
    c1 = std::max(-1.0, std::min(1.0, c1));
    c2 = std::max(-1.0, std::min(1.0, c2));
    return std::min({std::acos(c0), std::acos(c1), std::acos(c2)});
}

// Off-center point for Delaunay refinement (Üngör 2009).
// Given a bad triangle, computes the off-center: a point on the perpendicular
// bisector of the shortest edge at distance beta*l from each endpoint.
// Returns the closer of {off-center, circumcenter} to the shortest edge.
// This guarantees the new triangle on the shortest edge has min angle >= theta_min.
static inline void offcenter(
    double x0, double y0, double x1, double y1, double x2, double y2,
    double theta_min_rad,
    double& ox, double& oy
) {
    // Edge vectors from v0
    double xdo = x1 - x0, ydo = y1 - y0;
    double xao = x2 - x0, yao = y2 - y0;

    // Squared edge lengths
    double dodist = xdo * xdo + ydo * ydo;  // |v0-v1|²
    double aodist = xao * xao + yao * yao;  // |v0-v2|²
    double dadist = (x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2);  // |v1-v2|²

    // Circumcenter relative to v0
    double denom = 2.0 * (xdo * yao - xao * ydo);
    double dx, dy;
    if (std::abs(denom) < 1e-30) {
        // Degenerate: use centroid
        ox = (x0 + x1 + x2) / 3.0;
        oy = (y0 + y1 + y2) / 3.0;
        return;
    }
    dx = (yao * dodist - ydo * aodist) / denom;
    dy = (xdo * aodist - xao * dodist) / denom;

    // Off-center constant: 0.475 / tan(theta_min / 2)
    double goodangle = std::cos(theta_min_rad);
    double offconst = (goodangle >= 1.0) ? 0.0
        : 0.475 * std::sqrt((1.0 + goodangle) / (1.0 - goodangle));

    // Find shortest edge and compute off-center on its perpendicular bisector
    if (dodist <= aodist && dodist <= dadist) {
        // Shortest: v0-v1
        double dxoff = 0.5 * xdo - offconst * ydo;
        double dyoff = 0.5 * ydo + offconst * xdo;
        // Use off-center if closer to v0 than circumcenter
        if (dxoff * dxoff + dyoff * dyoff < dx * dx + dy * dy) {
            dx = dxoff; dy = dyoff;
        }
    } else if (aodist <= dadist) {
        // Shortest: v0-v2
        double dxoff = 0.5 * xao + offconst * yao;
        double dyoff = 0.5 * yao - offconst * xao;
        if (dxoff * dxoff + dyoff * dyoff < dx * dx + dy * dy) {
            dx = dxoff; dy = dyoff;
        }
    } else {
        // Shortest: v1-v2
        double xda = x2 - x1, yda = y2 - y1;
        double dxoff = 0.5 * xda - offconst * yda;
        double dyoff = 0.5 * yda + offconst * xda;
        // Off-center relative to v1
        double cc_from_v1_x = dx - xdo, cc_from_v1_y = dy - ydo;
        if (dxoff * dxoff + dyoff * dyoff <
            cc_from_v1_x * cc_from_v1_x + cc_from_v1_y * cc_from_v1_y) {
            dx = xdo + dxoff; dy = ydo + dyoff;
        }
    }

    ox = x0 + dx;
    oy = y0 + dy;
}

// Check if point (px, py) is inside a polygon defined by edges
// Uses ray casting
static inline bool point_in_polygon(
    double px, double py,
    const std::vector<CDT::V2d<double>>& poly_verts,
    const std::vector<CDT::Edge>& poly_edges
) {
    int crossings = 0;
    for (const auto& e : poly_edges) {
        double x0 = poly_verts[e.v1()].x, y0 = poly_verts[e.v1()].y;
        double x1 = poly_verts[e.v2()].x, y1 = poly_verts[e.v2()].y;
        if ((y0 <= py && y1 > py) || (y1 <= py && y0 > py)) {
            double t = (py - y0) / (y1 - y0);
            if (px < x0 + t * (x1 - x0)) {
                crossings++;
            }
        }
    }
    return (crossings % 2) == 1;
}

// Encroachment test: point (px,py) encroaches segment (ax,ay)-(bx,by)
// iff it lies strictly inside the diametral circle of the segment,
// i.e. the angle ∠apb > 90° ⟺ dot product (a-p)·(b-p) < 0.
static inline bool point_encroaches_segment(
    double px, double py,
    double ax, double ay, double bx, double by
) {
    return (ax - px) * (bx - px) + (ay - py) * (by - py) < 0.0;
}

// [[Rcpp::export]]
List cpp_ruppert_refine(
    NumericMatrix points,
    Nullable<IntegerMatrix> edges_nullable,
    double min_angle_deg,
    double max_area,
    int max_steiner,
    double min_dist_tolerance
) {
    int n_pts = points.nrow();
    if (n_pts < 3) stop("Need at least 3 points for triangulation");

    double min_angle_rad = min_angle_deg * M_PI / 180.0;

    // Build mutable vertex and edge lists
    std::vector<CDT::V2d<double>> vertices(n_pts);
    for (int i = 0; i < n_pts; i++) {
        vertices[i] = CDT::V2d<double>(points(i, 0), points(i, 1));
    }

    std::vector<CDT::Edge> constraint_edges;
    if (edges_nullable.isNotNull()) {
        IntegerMatrix edges = as<IntegerMatrix>(edges_nullable);
        for (int i = 0; i < edges.nrow(); i++) {
            constraint_edges.push_back(CDT::Edge(
                static_cast<CDT::VertInd>(edges(i, 0) - 1),
                static_cast<CDT::VertInd>(edges(i, 1) - 1)
            ));
        }
    }

    // Store original constraint edges for encroachment checks
    std::vector<CDT::Edge> original_constraints = constraint_edges;

    // Shewchuk (1997) Ruppert refinement with off-centers (Üngör 2009):
    // Phase 1: split ALL encroached segments before touching bad triangles.
    //          A segment is encroached if any non-endpoint vertex lies inside
    //          its diametral circle (angle ∠apb > 90°).
    // Phase 2: find worst bad triangle, compute off-center.
    //          If it encroaches any segment → split those segments instead.
    //          Otherwise insert the off-center.

    int steiner_count = 0;
    int consecutive_skips = 0;
    double tol2 = min_dist_tolerance * min_dist_tolerance;
    bool has_boundary = !constraint_edges.empty();

    for (int iter = 0; iter < max_steiner * 3; iter++) {
        if (consecutive_skips > 200 || steiner_count >= max_steiner) break;

        // Build CDT with current vertices and constraint edges
        CDT::Triangulation<double> cdt(
            CDT::VertexInsertionOrder::Auto,
            CDT::IntersectingConstraintEdges::TryResolve,
            min_dist_tolerance
        );
        cdt.insertVertices(vertices);
        if (has_boundary) {
            cdt.insertEdges(constraint_edges);
        }
        erase_outside_domain(cdt, has_boundary);

        const auto& tv = cdt.vertices;
        const auto& tris = cdt.triangles;
        if (tris.empty()) break;

        // Sync: adopt any vertices CDT added during constraint resolution
        for (size_t vi = vertices.size(); vi < tv.size(); vi++) {
            vertices.push_back(tv[vi]);
        }

        // ---- Phase 1: Split encroached segments (priority) ----
        // All segment encroachments must be resolved before processing
        // bad triangles. This is the key insight from Shewchuk (1997) that
        // makes Ruppert refinement work on constrained domains.
        if (has_boundary) {
            bool found_encroached = false;
            for (size_t si = 0; si < constraint_edges.size(); si++) {
                CDT::VertInd sv1 = constraint_edges[si].v1();
                CDT::VertInd sv2 = constraint_edges[si].v2();
                double ax = vertices[sv1].x, ay = vertices[sv1].y;
                double bx = vertices[sv2].x, by = vertices[sv2].y;

                for (size_t vi = 0; vi < tv.size(); vi++) {
                    if (vi == sv1 || vi == sv2) continue;
                    if (!point_encroaches_segment(tv[vi].x, tv[vi].y,
                                                  ax, ay, bx, by)) continue;

                    // Encroached — split segment at midpoint
                    double mx = (ax + bx) / 2.0;
                    double my = (ay + by) / 2.0;

                    // Check proximity to existing vertices
                    bool too_close = false;
                    CDT::VertInd close_v = 0;
                    for (size_t vj = 0; vj < vertices.size(); vj++) {
                        double ddx = mx - vertices[vj].x;
                        double ddy = my - vertices[vj].y;
                        if (ddx * ddx + ddy * ddy < tol2) {
                            too_close = true;
                            close_v = static_cast<CDT::VertInd>(vj);
                            break;
                        }
                    }

                    if (too_close && close_v != sv1 && close_v != sv2) {
                        // Route through existing nearby vertex (no new Steiner)
                        constraint_edges[si] = CDT::Edge(sv1, close_v);
                        constraint_edges.push_back(CDT::Edge(close_v, sv2));
                    } else if (!too_close) {
                        CDT::VertInd mid = static_cast<CDT::VertInd>(vertices.size());
                        vertices.push_back(CDT::V2d<double>(mx, my));
                        constraint_edges[si] = CDT::Edge(sv1, mid);
                        constraint_edges.push_back(CDT::Edge(mid, sv2));
                        steiner_count++;
                    } else {
                        continue;  // too close to endpoint — try next vertex
                    }
                    found_encroached = true;
                    consecutive_skips = 0;
                    break;
                }
                if (found_encroached) break;
            }
            if (found_encroached) continue;  // rebuild CDT, re-check
        }

        // ---- Phase 2: Refine worst bad triangle ----
        int worst = -1;
        double worst_ma = M_PI;
        for (int t = 0; t < (int)tris.size(); t++) {
            auto q0 = tv[tris[t].vertices[0]];
            auto q1 = tv[tris[t].vertices[1]];
            auto q2 = tv[tris[t].vertices[2]];

            double l0 = std::sqrt((q1.x-q0.x)*(q1.x-q0.x) + (q1.y-q0.y)*(q1.y-q0.y));
            double l1 = std::sqrt((q2.x-q1.x)*(q2.x-q1.x) + (q2.y-q1.y)*(q2.y-q1.y));
            double l2 = std::sqrt((q0.x-q2.x)*(q0.x-q2.x) + (q0.y-q2.y)*(q0.y-q2.y));
            if (l0 < 1e-15 || l1 < 1e-15 || l2 < 1e-15) continue;

            double ma = min_angle_from_lengths(l0, l1, l2);
            double area = 0.5 * std::abs(
                (q1.x-q0.x)*(q2.y-q0.y) - (q2.x-q0.x)*(q1.y-q0.y));

            bool bad = (min_angle_deg > 0 && ma < min_angle_rad) ||
                       (max_area > 0 && area > max_area);
            if (bad && ma < worst_ma) { worst_ma = ma; worst = t; }
        }
        if (worst < 0) break;  // All triangles satisfy constraints

        auto p0 = tv[tris[worst].vertices[0]];
        auto p1 = tv[tris[worst].vertices[1]];
        auto p2 = tv[tris[worst].vertices[2]];

        // Compute off-center (Üngör 2009: closer to shortest edge)
        double ox, oy;
        offcenter(p0.x, p0.y, p1.x, p1.y, p2.x, p2.y, min_angle_rad, ox, oy);

        // Check if off-center encroaches any constraint edge
        if (has_boundary) {
            std::vector<size_t> encroached_segs;
            for (size_t e = 0; e < constraint_edges.size(); e++) {
                double eax = vertices[constraint_edges[e].v1()].x;
                double eay = vertices[constraint_edges[e].v1()].y;
                double ebx = vertices[constraint_edges[e].v2()].x;
                double eby = vertices[constraint_edges[e].v2()].y;
                if (point_encroaches_segment(ox, oy, eax, eay, ebx, eby)) {
                    encroached_segs.push_back(e);
                }
            }

            if (!encroached_segs.empty()) {
                // Split ALL encroached segments instead of inserting off-center.
                // Process in reverse index order to preserve earlier indices
                // when modifying constraint_edges in-place.
                std::sort(encroached_segs.rbegin(), encroached_segs.rend());
                bool any_split = false;
                for (size_t eidx : encroached_segs) {
                    if (steiner_count >= max_steiner) break;
                    CDT::VertInd ev1 = constraint_edges[eidx].v1();
                    CDT::VertInd ev2 = constraint_edges[eidx].v2();
                    double mx = (vertices[ev1].x + vertices[ev2].x) / 2.0;
                    double my = (vertices[ev1].y + vertices[ev2].y) / 2.0;

                    bool too_close = false;
                    CDT::VertInd close_v = 0;
                    for (size_t vj = 0; vj < vertices.size(); vj++) {
                        double ddx = mx - vertices[vj].x;
                        double ddy = my - vertices[vj].y;
                        if (ddx * ddx + ddy * ddy < tol2) {
                            too_close = true;
                            close_v = static_cast<CDT::VertInd>(vj);
                            break;
                        }
                    }

                    if (too_close && close_v != ev1 && close_v != ev2) {
                        constraint_edges[eidx] = CDT::Edge(ev1, close_v);
                        constraint_edges.push_back(CDT::Edge(close_v, ev2));
                        any_split = true;
                    } else if (!too_close) {
                        CDT::VertInd mid = static_cast<CDT::VertInd>(vertices.size());
                        vertices.push_back(CDT::V2d<double>(mx, my));
                        constraint_edges[eidx] = CDT::Edge(ev1, mid);
                        constraint_edges.push_back(CDT::Edge(mid, ev2));
                        steiner_count++;
                        any_split = true;
                    }
                }
                if (any_split) { consecutive_skips = 0; continue; }
                consecutive_skips++;
                continue;
            }

            // Off-center doesn't encroach any segment; check domain containment.
            if (!point_in_polygon(ox, oy, vertices, original_constraints)) {
                double gx = (p0.x + p1.x + p2.x) / 3.0;
                double gy = (p0.y + p1.y + p2.y) / 3.0;
                double lo = 0.0, hi = 1.0;
                for (int bs = 0; bs < 20; bs++) {
                    double mid_t = (lo + hi) / 2.0;
                    double tx = gx + mid_t * (ox - gx);
                    double ty = gy + mid_t * (oy - gy);
                    if (point_in_polygon(tx, ty, vertices, original_constraints))
                        lo = mid_t;
                    else
                        hi = mid_t;
                }
                if (lo > 0.01) {
                    ox = gx + lo * (ox - gx);
                    oy = gy + lo * (oy - gy);
                } else {
                    consecutive_skips++;
                    continue;
                }
            }
        }

        // Check proximity to existing vertices
        bool close = false;
        for (size_t vi = 0; vi < vertices.size(); vi++) {
            double ddx = ox - vertices[vi].x, ddy = oy - vertices[vi].y;
            if (ddx * ddx + ddy * ddy < tol2) { close = true; break; }
        }
        if (close) { consecutive_skips++; continue; }

        // Insert off-center
        vertices.push_back(CDT::V2d<double>(ox, oy));
        steiner_count++;
        consecutive_skips = 0;
    }

    // Final triangulation
    CDT::Triangulation<double> cdt_final(
        CDT::VertexInsertionOrder::Auto,
        CDT::IntersectingConstraintEdges::TryResolve,
        min_dist_tolerance
    );
    cdt_final.insertVertices(vertices);
    if (!constraint_edges.empty()) {
        cdt_final.insertEdges(constraint_edges);
    }
    erase_outside_domain(cdt_final, !constraint_edges.empty());

    List out = cdt_to_mesh_list(cdt_final, n_pts);
    out["n_input_points"] = n_pts;
    out["n_steiner"] = steiner_count;
    return out;
}

// ---------------------------------------------------------------------------
// Degenerate triangles.
//
// A triangle whose area is within rounding error of zero for its edge
// lengths carries no usable gradient: the stiffness entries divide edge
// products by the area. The test compares the area with the sum of the
// squared edge lengths, so it is a property of the triangle's shape and does
// not depend on the units of the coordinates.
// ---------------------------------------------------------------------------
constexpr double kDegenerateAreaRatio = 1e-15;

static inline bool degenerate_triangle(double area, double edge_sq_sum) {
    return !(area > kDegenerateAreaRatio * edge_sq_sum);
}

// Area of a planar triangle. Returns false when the triangle is degenerate.
static inline bool triangle_area_2d(
    double x0, double y0, double x1, double y1, double x2, double y2,
    double& area
) {
    double ax = x1 - x0, ay = y1 - y0;
    double bx = x2 - x0, by = y2 - y0;
    double cx = x2 - x1, cy = y2 - y1;
    area = 0.5 * std::abs(ax * by - bx * ay);
    return !degenerate_triangle(
        area, ax * ax + ay * ay + bx * bx + by * by + cx * cx + cy * cy);
}

// Area and metric tensor (g11 = e1.e1, g12 = e1.e2, g22 = e2.e2) of a surface
// triangle spanned by the edge vectors e1 and e2 in 3D. Returns false when
// the triangle is degenerate.
static inline bool triangle_metric_3d(
    const double e1[3], const double e2[3],
    double& area, double& g11, double& g12, double& g22
) {
    double nx = e1[1] * e2[2] - e1[2] * e2[1];
    double ny = e1[2] * e2[0] - e1[0] * e2[2];
    double nz = e1[0] * e2[1] - e1[1] * e2[0];
    area = 0.5 * std::sqrt(nx * nx + ny * ny + nz * nz);
    g11 = e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2];
    g12 = e1[0] * e2[0] + e1[1] * e2[1] + e1[2] * e2[2];
    g22 = e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2];
    // |e2 - e1|^2 = g11 + g22 - 2 g12
    return !degenerate_triangle(area, 2.0 * (g11 + g22 - g12));
}

// Compute FEM matrices (mass C and stiffness G) from a triangulation.
// Uses linear (P1) basis functions on triangles.
// Returns sparse matrices in triplet format (i, j, x) for conversion to dgCMatrix.

// [[Rcpp::export]]
List cpp_fem_matrices(NumericMatrix vertices, IntegerMatrix triangles) {
    int n_verts = vertices.nrow();
    int n_tri = triangles.nrow();

    // Triplet accumulators for C (mass) and G (stiffness)
    std::vector<int> C_i, C_j, G_i, G_j;
    std::vector<double> C_x, G_x;

    for (int t = 0; t < n_tri; t++) {
        // Triangle vertex indices (0-based)
        int v0 = triangles(t, 0) - 1;
        int v1 = triangles(t, 1) - 1;
        int v2 = triangles(t, 2) - 1;

        // Vertex coordinates
        double x0 = vertices(v0, 0), y0 = vertices(v0, 1);
        double x1 = vertices(v1, 0), y1 = vertices(v1, 1);
        double x2 = vertices(v2, 0), y2 = vertices(v2, 1);

        double area;
        if (!triangle_area_2d(x0, y0, x1, y1, x2, y2, area)) continue;

        // --- Mass matrix C (lumped diagonal: area/3 per vertex) ---
        // Consistent mass: C_ij = area/12 for i!=j, area/6 for i==j
        // We use consistent mass (better accuracy for SPDE)
        int tri_verts[3] = {v0, v1, v2};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double val = (i == j) ? area / 6.0 : area / 12.0;
                C_i.push_back(tri_verts[i]);
                C_j.push_back(tri_verts[j]);
                C_x.push_back(val);
            }
        }

        // --- Stiffness matrix G ---
        // G_ij = integral(grad_phi_i . grad_phi_j) over triangle
        // For linear elements: grad_phi = (1/2A) * [y_j - y_k, x_k - x_j]
        // where (i, j, k) are cyclic permutations

        // Edge vectors (opposite to each vertex)
        double dx[3], dy[3];
        dx[0] = x2 - x1; dy[0] = y2 - y1;  // opposite v0
        dx[1] = x0 - x2; dy[1] = y0 - y2;  // opposite v1
        dx[2] = x1 - x0; dy[2] = y1 - y0;  // opposite v2

        // G_ij = (1 / (4 * area)) * (dx_i * dx_j + dy_i * dy_j)
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double val = (dx[i] * dx[j] + dy[i] * dy[j]) / (4.0 * area);
                G_i.push_back(tri_verts[i]);
                G_j.push_back(tri_verts[j]);
                G_x.push_back(val);
            }
        }
    }

    // Return triplets (R will assemble into sparse matrix)
    return List::create(
        Named("C_i") = wrap(C_i),
        Named("C_j") = wrap(C_j),
        Named("C_x") = wrap(C_x),
        Named("G_i") = wrap(G_i),
        Named("G_j") = wrap(G_j),
        Named("G_x") = wrap(G_x),
        Named("n") = n_verts
    );
}

// ---------------------------------------------------------------------------
// Parallel FEM assembly using RcppParallel.
// Each thread accumulates triplets for its chunk of triangles,
// then results are merged. Significant speedup for >50K triangles.
// ---------------------------------------------------------------------------

struct FemWorker : public RcppParallel::Worker {
    const RcppParallel::RMatrix<double> vertices;
    const RcppParallel::RMatrix<int> triangles;

    // Shared output triplets, appended once per chunk under a lock.
    std::vector<int>    out_C_i, out_C_j, out_G_i, out_G_j;
    std::vector<double> out_C_x, out_G_x;
    std::mutex          merge_mutex;

    FemWorker(NumericMatrix verts, IntegerMatrix tris)
        : vertices(verts), triangles(tris) {}

    void operator()(std::size_t begin, std::size_t end) {
        // Chunk-local buffers: the hot loop touches no shared state.
        std::vector<int>    C_i, C_j, G_i, G_j;
        std::vector<double> C_x, G_x;

        for (std::size_t t = begin; t < end; t++) {
            int v0 = triangles(t, 0) - 1;
            int v1 = triangles(t, 1) - 1;
            int v2 = triangles(t, 2) - 1;

            double x0 = vertices(v0, 0), y0 = vertices(v0, 1);
            double x1 = vertices(v1, 0), y1 = vertices(v1, 1);
            double x2 = vertices(v2, 0), y2 = vertices(v2, 1);

            double area;
            if (!triangle_area_2d(x0, y0, x1, y1, x2, y2, area)) continue;

            int tri_verts[3] = {v0, v1, v2};

            // Mass matrix
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    double val = (i == j) ? area / 6.0 : area / 12.0;
                    C_i.push_back(tri_verts[i]);
                    C_j.push_back(tri_verts[j]);
                    C_x.push_back(val);
                }
            }

            // Stiffness matrix
            double dx[3], dy[3];
            dx[0] = x2 - x1; dy[0] = y2 - y1;
            dx[1] = x0 - x2; dy[1] = y0 - y2;
            dx[2] = x1 - x0; dy[2] = y1 - y0;

            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) {
                    double val = (dx[i] * dx[j] + dy[i] * dy[j]) / (4.0 * area);
                    G_i.push_back(tri_verts[i]);
                    G_j.push_back(tri_verts[j]);
                    G_x.push_back(val);
                }
            }
        }

        // Append this chunk's triplets to the shared output.
        std::lock_guard<std::mutex> lock(merge_mutex);
        out_C_i.insert(out_C_i.end(), C_i.begin(), C_i.end());
        out_C_j.insert(out_C_j.end(), C_j.begin(), C_j.end());
        out_C_x.insert(out_C_x.end(), C_x.begin(), C_x.end());
        out_G_i.insert(out_G_i.end(), G_i.begin(), G_i.end());
        out_G_j.insert(out_G_j.end(), G_j.begin(), G_j.end());
        out_G_x.insert(out_G_x.end(), G_x.begin(), G_x.end());
    }
};

// [[Rcpp::export]]
List cpp_fem_matrices_parallel(NumericMatrix vertices, IntegerMatrix triangles) {
    int n_verts = vertices.nrow();
    int n_tri = triangles.nrow();

    FemWorker worker(vertices, triangles);
    RcppParallel::parallelFor(0, n_tri, worker);

    return List::create(
        Named("C_i") = wrap(worker.out_C_i),
        Named("C_j") = wrap(worker.out_C_j),
        Named("C_x") = wrap(worker.out_C_x),
        Named("G_i") = wrap(worker.out_G_i),
        Named("G_j") = wrap(worker.out_G_j),
        Named("G_x") = wrap(worker.out_G_x),
        Named("n") = n_verts
    );
}

// ---------------------------------------------------------------------------
// P2 (quadratic) FEM matrices.
// 6-node triangles: 3 vertex nodes + 3 edge midpoint nodes.
// Basis functions are quadratic: phi_i = L_i(2L_i - 1) for vertices,
// phi_ij = 4 L_i L_j for midpoints, where L_i are barycentric coords.
//
// The R layer handles midpoint node creation and index mapping.
// This function takes the full vertex set (original + midpoints) and
// the 6-column triangle connectivity.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
List cpp_fem_matrices_p2(
    NumericMatrix vertices,
    IntegerMatrix triangles6  // N_tri x 6: [v0, v1, v2, m01, m12, m20]
) {
    int n_verts = vertices.nrow();
    int n_tri = triangles6.nrow();

    std::vector<int> C_i, C_j, G_i, G_j;
    std::vector<double> C_x, G_x;

    // Reference element mass matrix for P2 on the unit triangle.
    // M_ref[i][j] = integral(phi_i * phi_j) over ref triangle (area=0.5)
    // Scaled by 2 (so multiply by area, not area/2, at the end)
    // Symmetric 6x6 matrix, pre-computed from exact quadrature.
    // Nodes: 0=(0,0), 1=(1,0), 2=(0,1), 3=mid(0,1), 4=mid(1,2), 5=mid(2,0)
    static const double M_ref[6][6] = {
        { 6, -1, -1,  0, -4,  0},
        {-1,  6, -1,  0,  0, -4},
        {-1, -1,  6, -4,  0,  0},
        { 0,  0, -4, 32, 16, 16},
        {-4,  0,  0, 16, 32, 16},
        { 0, -4,  0, 16, 16, 32}
    };
    // Scale: multiply by area / 180

    for (int t = 0; t < n_tri; t++) {
        // Vertex nodes (0-based)
        int nodes[6];
        for (int k = 0; k < 6; k++) nodes[k] = triangles6(t, k) - 1;

        int v0 = nodes[0], v1 = nodes[1], v2 = nodes[2];

        double x0 = vertices(v0, 0), y0 = vertices(v0, 1);
        double x1 = vertices(v1, 0), y1 = vertices(v1, 1);
        double x2 = vertices(v2, 0), y2 = vertices(v2, 1);

        double area;
        if (!triangle_area_2d(x0, y0, x1, y1, x2, y2, area)) continue;

        // --- Mass matrix ---
        double mass_scale = area / 180.0;
        for (int i = 0; i < 6; i++) {
            for (int j = 0; j < 6; j++) {
                if (M_ref[i][j] != 0.0) {
                    C_i.push_back(nodes[i]);
                    C_j.push_back(nodes[j]);
                    C_x.push_back(M_ref[i][j] * mass_scale);
                }
            }
        }

        // --- Stiffness matrix ---
        // For P2, the stiffness integral is:
        //   G_ij = integral(grad_phi_i . grad_phi_j) dA
        // Using 3-point Gauss quadrature on the reference triangle.
        // Quadrature points (barycentric): (2/3, 1/6, 1/6), (1/6, 2/3, 1/6), (1/6, 1/6, 2/3)
        // Weight: 1/3 each (times area)
        double L_qp[3][3] = {
            {2.0/3.0, 1.0/6.0, 1.0/6.0},
            {1.0/6.0, 2.0/3.0, 1.0/6.0},
            {1.0/6.0, 1.0/6.0, 2.0/3.0}
        };
        double w_qp = 1.0 / 3.0;  // weight per quadrature point (area factored separately)

        // Jacobian of the mapping from reference to physical triangle
        double J11 = x1 - x0, J12 = x2 - x0;
        double J21 = y1 - y0, J22 = y2 - y0;
        double detJ = J11 * J22 - J12 * J21;

        // Inverse transpose of Jacobian (for gradient transformation)
        double invJt11 =  J22 / detJ, invJt12 = -J21 / detJ;
        double invJt21 = -J12 / detJ, invJt22 =  J11 / detJ;

        // Accumulate stiffness via quadrature
        double G_local[6][6] = {};

        for (int q = 0; q < 3; q++) {
            double L0 = L_qp[q][0], L1 = L_qp[q][1], L2 = L_qp[q][2];

            // Derivatives of P2 basis functions w.r.t. barycentric coords
            // phi0 = L0(2L0-1), phi1 = L1(2L1-1), phi2 = L2(2L2-1)
            // phi3 = 4*L0*L1,   phi4 = 4*L1*L2,   phi5 = 4*L2*L0
            //
            // d/dL0: dphi0 = 4L0-1, dphi3 = 4L1, dphi5 = 4L2
            // d/dL1: dphi1 = 4L1-1, dphi3 = 4L0, dphi4 = 4L2
            // d/dL2: dphi2 = 4L2-1, dphi4 = 4L1, dphi5 = 4L0
            //
            // Reference coords: xi = L1, eta = L2, L0 = 1 - xi - eta
            // d/dxi = d/dL1 - d/dL0
            // d/deta = d/dL2 - d/dL0

            double dL0 = 4.0 * L0 - 1.0;
            double dL1 = 4.0 * L1 - 1.0;
            double dL2 = 4.0 * L2 - 1.0;

            // d(phi)/d(xi) and d(phi)/d(eta) for each of 6 basis functions
            double dphi_dxi[6], dphi_deta[6];

            // phi0 = L0(2L0-1): d/dxi = -dL0, d/deta = -dL0
            dphi_dxi[0]  = -dL0;    dphi_deta[0] = -dL0;
            // phi1 = L1(2L1-1): d/dxi = dL1,  d/deta = 0
            dphi_dxi[1]  =  dL1;    dphi_deta[1] = 0.0;
            // phi2 = L2(2L2-1): d/dxi = 0,    d/deta = dL2
            dphi_dxi[2]  = 0.0;     dphi_deta[2] = dL2;
            // phi3 = 4*L0*L1:   d/dxi = 4(L0 - L1) = 4L0-4L1, d/deta = -4L1
            dphi_dxi[3]  = 4.0*(L0 - L1); dphi_deta[3] = -4.0*L1;
            // phi4 = 4*L1*L2:   d/dxi = 4L2,  d/deta = 4L1
            dphi_dxi[4]  = 4.0*L2;  dphi_deta[4] = 4.0*L1;
            // phi5 = 4*L2*L0:   d/dxi = -4L2, d/deta = 4(L0 - L2)
            dphi_dxi[5]  = -4.0*L2; dphi_deta[5] = 4.0*(L0 - L2);

            // Transform to physical gradients: grad_phi = invJ^T * [dphi/dxi, dphi/deta]
            double grad_x[6], grad_y[6];
            for (int k = 0; k < 6; k++) {
                grad_x[k] = invJt11 * dphi_dxi[k] + invJt21 * dphi_deta[k];
                grad_y[k] = invJt12 * dphi_dxi[k] + invJt22 * dphi_deta[k];
            }

            // Accumulate: G_ij += w * (grad_x_i*grad_x_j + grad_y_i*grad_y_j) * |detJ|
            double wdetJ = w_qp * std::abs(detJ);
            for (int i = 0; i < 6; i++) {
                for (int j = 0; j < 6; j++) {
                    G_local[i][j] += wdetJ * (grad_x[i]*grad_x[j] + grad_y[i]*grad_y[j]);
                }
            }
        }

        // Push stiffness triplets
        for (int i = 0; i < 6; i++) {
            for (int j = 0; j < 6; j++) {
                if (std::abs(G_local[i][j]) > 1e-20) {
                    G_i.push_back(nodes[i]);
                    G_j.push_back(nodes[j]);
                    G_x.push_back(G_local[i][j]);
                }
            }
        }
    }

    return List::create(
        Named("C_i") = wrap(C_i),
        Named("C_j") = wrap(C_j),
        Named("C_x") = wrap(C_x),
        Named("G_i") = wrap(G_i),
        Named("G_j") = wrap(G_j),
        Named("G_x") = wrap(G_x),
        Named("n") = n_verts
    );
}

// ---------------------------------------------------------------------------
// Non-stationary FEM: spatially varying kappa and tau.
// Computes weighted mass and stiffness matrices where the weights
// are per-vertex kappa(s) and tau(s) values interpolated within triangles.
//
// Returns three matrices in triplet form:
//   Ck: kappa-weighted mass   integral(kappa(s)^2 * phi_i * phi_j)
//   Gk: kappa-weighted stiffness  integral(kappa(s)^2 * grad_phi_i . grad_phi_j)
//   Ct: tau-weighted mass     integral(tau(s)^2 * phi_i * phi_j)
//
// These are used to build the non-stationary SPDE precision:
//   Q = Ct * (Ck^2 + 2*Gk + Gk * C0^{-1} * Gk)
// where the kappa and tau fields encode spatially varying range and variance.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
List cpp_fem_matrices_nonstationary(
    NumericMatrix vertices,
    IntegerMatrix triangles,
    NumericVector kappa,
    NumericVector tau
) {
    int n_verts = vertices.nrow();
    int n_tri = triangles.nrow();

    // Triplet accumulators
    std::vector<int> Ck_i, Ck_j, Gk_i, Gk_j, Ct_i, Ct_j;
    std::vector<double> Ck_x, Gk_x, Ct_x;

    for (int t = 0; t < n_tri; t++) {
        int v0 = triangles(t, 0) - 1;
        int v1 = triangles(t, 1) - 1;
        int v2 = triangles(t, 2) - 1;

        double x0 = vertices(v0, 0), y0 = vertices(v0, 1);
        double x1 = vertices(v1, 0), y1 = vertices(v1, 1);
        double x2 = vertices(v2, 0), y2 = vertices(v2, 1);

        double area;
        if (!triangle_area_2d(x0, y0, x1, y1, x2, y2, area)) continue;

        int tri_verts[3] = {v0, v1, v2};

        // Per-vertex kappa^2 and tau^2
        double k2[3] = {kappa[v0] * kappa[v0], kappa[v1] * kappa[v1], kappa[v2] * kappa[v2]};
        double t2[3] = {tau[v0] * tau[v0], tau[v1] * tau[v1], tau[v2] * tau[v2]};

        // Weighted mass: integral(w(s) * phi_i * phi_j) over triangle
        // Using exact quadrature for P1 * P1 * P1 on a triangle:
        //   integral(phi_i * phi_j * phi_k) = area * (1 + delta_ij + delta_ik + delta_jk) / 60
        // But for w = sum_k w_k phi_k, the integral becomes:
        //   integral(w * phi_i * phi_j) = area * sum_k w_k * I(i,j,k)
        // where I(i,j,k) = area * (1/60) * [2 if all different, 6 if two same, 12 if all same]
        // Simplified: for the symmetric 3x3 element matrix:
        //   M_ij = area/60 * (w_i*(1+delta_ij) + w_j*(1+delta_ij) + w_k*(1-delta_ij))
        // Actually, the exact formula for integral(w * phi_i * phi_j) with linear w:
        //   = area/12 * (w_i + w_j) for i != j
        //   = area/6 * w_i             for i == j  (approximation)
        // More precisely, for w = w0*phi0 + w1*phi1 + w2*phi2:
        //   integral(w * phi_i * phi_i) = area * (2*w_i + w_j + w_k) / 12
        //   integral(w * phi_i * phi_j) = area * (w_i + w_j + 2*w_k) / 24  [where k is the third vertex]
        // But we use a simpler approximation with triangle-average weight:
        //   w_avg = (w0 + w1 + w2) / 3
        //   M_ij = w_avg * (standard mass element)

        double k2_avg = (k2[0] + k2[1] + k2[2]) / 3.0;
        double t2_avg = (t2[0] + t2[1] + t2[2]) / 3.0;

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double base_mass = (i == j) ? area / 6.0 : area / 12.0;

                // Kappa-weighted mass
                Ck_i.push_back(tri_verts[i]);
                Ck_j.push_back(tri_verts[j]);
                Ck_x.push_back(k2_avg * base_mass);

                // Tau-weighted mass
                Ct_i.push_back(tri_verts[i]);
                Ct_j.push_back(tri_verts[j]);
                Ct_x.push_back(t2_avg * base_mass);
            }
        }

        // Kappa-weighted stiffness: integral(kappa^2 * grad_phi_i . grad_phi_j)
        // Use triangle-average kappa^2
        double dx[3], dy[3];
        dx[0] = x2 - x1; dy[0] = y2 - y1;
        dx[1] = x0 - x2; dy[1] = y0 - y2;
        dx[2] = x1 - x0; dy[2] = y1 - y0;

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double val = k2_avg * (dx[i] * dx[j] + dy[i] * dy[j]) / (4.0 * area);
                Gk_i.push_back(tri_verts[i]);
                Gk_j.push_back(tri_verts[j]);
                Gk_x.push_back(val);
            }
        }
    }

    return List::create(
        Named("Ck_i") = wrap(Ck_i), Named("Ck_j") = wrap(Ck_j), Named("Ck_x") = wrap(Ck_x),
        Named("Gk_i") = wrap(Gk_i), Named("Gk_j") = wrap(Gk_j), Named("Gk_x") = wrap(Gk_x),
        Named("Ct_i") = wrap(Ct_i), Named("Ct_j") = wrap(Ct_j), Named("Ct_x") = wrap(Ct_x),
        Named("n") = n_verts
    );
}

// ---------------------------------------------------------------------------
// Barycentric point-in-triangle test (shared helper)
// ---------------------------------------------------------------------------
struct BaryResult {
    bool inside;
    double l0, l1, l2;
};

static inline BaryResult barycentric(
    double px, double py,
    double x0, double y0,
    double x1, double y1,
    double x2, double y2
) {
    BaryResult r{false, 0.0, 0.0, 0.0};
    double area;
    if (!triangle_area_2d(x0, y0, x1, y1, x2, y2, area)) return r;
    double denom = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2);

    r.l0 = ((y1 - y2) * (px - x2) + (x2 - x1) * (py - y2)) / denom;
    r.l1 = ((y2 - y0) * (px - x2) + (x0 - x2) * (py - y2)) / denom;
    r.l2 = 1.0 - r.l0 - r.l1;

    constexpr double tol = -1e-8;
    if (r.l0 >= tol && r.l1 >= tol && r.l2 >= tol) {
        r.l0 = std::max(0.0, r.l0);
        r.l1 = std::max(0.0, r.l1);
        r.l2 = std::max(0.0, r.l2);
        double sum = r.l0 + r.l1 + r.l2;
        r.l0 /= sum; r.l1 /= sum; r.l2 /= sum;
        r.inside = true;
    }
    return r;
}

// ---------------------------------------------------------------------------
// Triangle adjacency. Edge k of triangle t runs from its vertex k to its
// vertex (k + 1) % 3. Returns adj with adj[3 * t + k] = the triangle on the
// other side of edge k of triangle t, or -1 for a boundary edge.
// `vertex_of(t, k)` gives vertex k of triangle t; vertex ids lie in
// [0, id_bound).
// ---------------------------------------------------------------------------
template <class VertexOf>
static std::vector<int> triangle_adjacency(int n_tri, int id_bound,
                                           VertexOf vertex_of) {
    std::vector<int> adj(static_cast<std::size_t>(n_tri) * 3, -1);

    // Undirected edge -> (triangle, local edge) that is waiting for its twin
    std::unordered_map<int64_t, std::pair<int,int>> open_edges;
    for (int t = 0; t < n_tri; t++) {
        for (int k = 0; k < 3; k++) {
            int v1 = vertex_of(t, k);
            int v2 = vertex_of(t, (k + 1) % 3);
            int lo = std::min(v1, v2);
            int hi = std::max(v1, v2);
            int64_t key = static_cast<int64_t>(lo) * id_bound + hi;

            auto it = open_edges.find(key);
            if (it != open_edges.end()) {
                int other_t = it->second.first;
                int other_k = it->second.second;
                adj[t * 3 + k] = other_t;
                adj[other_t * 3 + other_k] = t;
                open_edges.erase(it);
            } else {
                open_edges[key] = {t, k};
            }
        }
    }
    return adj;
}

// ---------------------------------------------------------------------------
// Bounding-box tree over planar items (triangles or points).
//
// Every node holds the box of its items; the two children split the items at
// the median box centre along the longer side of the node's box. The tree is
// balanced whatever the spacing of the mesh, so a query costs O(log n) for
// graded, non-convex and disconnected meshes alike.
// ---------------------------------------------------------------------------
class BoxTree {
public:
    struct Box {
        double lo[2], hi[2];

        bool contains(double px, double py) const {
            return px >= lo[0] && px <= hi[0] && py >= lo[1] && py <= hi[1];
        }
        double sq_dist(double px, double py) const {
            double dx = std::max({lo[0] - px, px - hi[0], 0.0});
            double dy = std::max({lo[1] - py, py - hi[1], 0.0});
            return dx * dx + dy * dy;
        }
        double centre(int axis) const { return lo[axis] + hi[axis]; }
    };

    explicit BoxTree(std::vector<Box> item_boxes) : boxes(std::move(item_boxes)) {
        items.resize(boxes.size());
        std::iota(items.begin(), items.end(), 0);
        if (!items.empty()) build(0, static_cast<int>(items.size()));
    }

    // First item whose box contains the point and for which hit(item) is
    // true, or -1.
    template <class Hit>
    int find(double px, double py, Hit hit) const {
        return nodes.empty() ? -1 : find_in(0, px, py, hit);
    }

    // Item with the smallest box distance to the point (lowest index on
    // ties), or -1 for an empty tree.
    int nearest(double px, double py) const {
        int best = -1;
        double best_d = std::numeric_limits<double>::infinity();
        if (!nodes.empty()) nearest_in(0, px, py, best, best_d);
        return best;
    }

private:
    static constexpr int kLeafSize = 4;

    struct Node {
        Box box;
        int begin, end;  // range of `items`
        int right;       // right child, or -1 for a leaf; left is node + 1
    };

    std::vector<Box> boxes;
    std::vector<int> items;
    std::vector<Node> nodes;

    int build(int begin, int end) {
        Box box = boxes[items[begin]];
        for (int i = begin + 1; i < end; i++) {
            const Box& b = boxes[items[i]];
            for (int k = 0; k < 2; k++) {
                box.lo[k] = std::min(box.lo[k], b.lo[k]);
                box.hi[k] = std::max(box.hi[k], b.hi[k]);
            }
        }
        int id = static_cast<int>(nodes.size());
        nodes.push_back({box, begin, end, -1});
        if (end - begin <= kLeafSize) return id;

        int axis = (box.hi[0] - box.lo[0] >= box.hi[1] - box.lo[1]) ? 0 : 1;
        int mid = begin + (end - begin) / 2;
        std::nth_element(
            items.begin() + begin, items.begin() + mid, items.begin() + end,
            [this, axis](int a, int b) {
                double ca = boxes[a].centre(axis), cb = boxes[b].centre(axis);
                return ca != cb ? ca < cb : a < b;
            });
        build(begin, mid);
        int right = build(mid, end);
        nodes[id].right = right;
        return id;
    }

    template <class Hit>
    int find_in(int id, double px, double py, Hit& hit) const {
        const Node& node = nodes[id];
        if (!node.box.contains(px, py)) return -1;
        if (node.right < 0) {
            for (int i = node.begin; i < node.end; i++) {
                int item = items[i];
                if (boxes[item].contains(px, py) && hit(item)) return item;
            }
            return -1;
        }
        int found = find_in(id + 1, px, py, hit);
        return found >= 0 ? found : find_in(node.right, px, py, hit);
    }

    void nearest_in(int id, double px, double py,
                    int& best, double& best_d) const {
        const Node& node = nodes[id];
        if (node.right < 0) {
            for (int i = node.begin; i < node.end; i++) {
                int item = items[i];
                double d = boxes[item].sq_dist(px, py);
                if (d < best_d || (d == best_d && item < best)) {
                    best_d = d;
                    best = item;
                }
            }
            return;
        }
        int child[2] = {id + 1, node.right};
        double d[2] = {nodes[child[0]].box.sq_dist(px, py),
                       nodes[child[1]].box.sq_dist(px, py)};
        int first = d[1] < d[0] ? 1 : 0;
        for (int c : {first, 1 - first}) {
            if (d[c] <= best_d) nearest_in(child[c], px, py, best, best_d);
        }
    }
};

// Boxes of the triangles of a planar mesh, each widened by a small fraction
// of its size so that it covers every point the barycentric test accepts.
static BoxTree triangle_tree(const NumericMatrix& vertices,
                             const IntegerMatrix& triangles) {
    constexpr double kMargin = 1e-7;
    std::vector<BoxTree::Box> boxes(triangles.nrow());
    for (int t = 0; t < triangles.nrow(); t++) {
        BoxTree::Box& b = boxes[t];
        for (int k = 0; k < 2; k++) {
            double c0 = vertices(triangles(t, 0) - 1, k);
            double c1 = vertices(triangles(t, 1) - 1, k);
            double c2 = vertices(triangles(t, 2) - 1, k);
            b.lo[k] = std::min({c0, c1, c2});
            b.hi[k] = std::max({c0, c1, c2});
        }
        double margin = kMargin * std::max(b.hi[0] - b.lo[0],
                                           b.hi[1] - b.lo[1]);
        for (int k = 0; k < 2; k++) {
            b.lo[k] -= margin;
            b.hi[k] += margin;
        }
    }
    return BoxTree(std::move(boxes));
}

static BoxTree vertex_tree(const NumericMatrix& vertices) {
    std::vector<BoxTree::Box> boxes(vertices.nrow());
    for (int v = 0; v < vertices.nrow(); v++) {
        double x = vertices(v, 0), y = vertices(v, 1);
        boxes[v] = {{x, y}, {x, y}};
    }
    return BoxTree(std::move(boxes));
}

// Triplets of the projection matrix A, which maps mesh vertices to
// observation locations. Rows of locations outside the mesh hold weight 1 on
// the nearest vertex and are marked in `outside`.
struct ProjectionTriplets {
    std::vector<int> i, j;
    std::vector<double> x;
    LogicalVector outside;
    int n_verts;

    ProjectionTriplets(int n_obs, int n_vertices)
        : outside(n_obs, false), n_verts(n_vertices) {}

    // Barycentric weights l of the vertices (1-based) of triangle t
    void add_inside(int obs, const IntegerMatrix& triangles, int t,
                    const double l[3]) {
        for (int k = 0; k < 3; k++) {
            if (l[k] > 1e-15) add(obs, triangles(t, k) - 1, l[k]);
        }
    }

    void add_outside(int obs, int nearest_vertex) {
        outside[obs] = true;
        add(obs, nearest_vertex, 1.0);
    }

    List to_list() const {
        return List::create(
            Named("i") = wrap(i),
            Named("j") = wrap(j),
            Named("x") = wrap(x),
            Named("outside") = outside,
            Named("nrow") = outside.size(),
            Named("ncol") = n_verts
        );
    }

private:
    void add(int row, int col, double value) {
        i.push_back(row);
        j.push_back(col);
        x.push_back(value);
    }
};

// Projection matrix of a planar mesh: a location inside the mesh gets the
// barycentric weights of its triangle.

// [[Rcpp::export]]
List cpp_projection_matrix(
    NumericMatrix obs_coords,
    NumericMatrix vertices,
    IntegerMatrix triangles
) {
    int n_obs = obs_coords.nrow();

    const BoxTree tri_tree = triangle_tree(vertices, triangles);
    const BoxTree vert_tree = vertex_tree(vertices);
    ProjectionTriplets out(n_obs, vertices.nrow());

    for (int obs = 0; obs < n_obs; obs++) {
        double px = obs_coords(obs, 0);
        double py = obs_coords(obs, 1);

        BaryResult br{false, 0.0, 0.0, 0.0};
        int t = tri_tree.find(px, py, [&](int s) {
            int v0 = triangles(s, 0) - 1;
            int v1 = triangles(s, 1) - 1;
            int v2 = triangles(s, 2) - 1;
            br = barycentric(px, py,
                vertices(v0, 0), vertices(v0, 1),
                vertices(v1, 0), vertices(v1, 1),
                vertices(v2, 0), vertices(v2, 1));
            return br.inside;
        });

        if (t >= 0) {
            const double weight[3] = {br.l0, br.l1, br.l2};
            out.add_inside(obs, triangles, t, weight);
        } else {
            out.add_outside(obs, vert_tree.nearest(px, py));
        }
    }

    return out.to_list();
}

// ---------------------------------------------------------------------------
// FEM matrices for 3D surface meshes (spherical meshes).
// Uses cross-product for triangle area and local tangent-plane gradients.
// ---------------------------------------------------------------------------

// [[Rcpp::export]]
List cpp_fem_matrices_3d(NumericMatrix vertices, IntegerMatrix triangles) {
    int n_verts = vertices.nrow();
    int n_tri = triangles.nrow();

    std::vector<int> C_i, C_j, G_i, G_j;
    std::vector<double> C_x, G_x;

    for (int t = 0; t < n_tri; t++) {
        int v0 = triangles(t, 0) - 1;
        int v1 = triangles(t, 1) - 1;
        int v2 = triangles(t, 2) - 1;

        double x0 = vertices(v0, 0), y0 = vertices(v0, 1), z0 = vertices(v0, 2);
        double x1 = vertices(v1, 0), y1 = vertices(v1, 1), z1 = vertices(v1, 2);
        double x2 = vertices(v2, 0), y2 = vertices(v2, 1), z2 = vertices(v2, 2);

        // Edge vectors, surface area and metric tensor of the triangle
        double e1[3] = {x1 - x0, y1 - y0, z1 - z0};
        double e2[3] = {x2 - x0, y2 - y0, z2 - z0};
        double area, g11, g12, g22;
        if (!triangle_metric_3d(e1, e2, area, g11, g12, g22)) continue;

        // --- Mass matrix C (consistent mass) ---
        int tri_verts[3] = {v0, v1, v2};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double val = (i == j) ? area / 6.0 : area / 12.0;
                C_i.push_back(tri_verts[i]);
                C_j.push_back(tri_verts[j]);
                C_x.push_back(val);
            }
        }

        // --- Stiffness matrix G (tangent-plane gradients) ---
        // Use local 2D parameterization via edge vectors e1, e2.
        // The metric tensor is:
        //   g11 = e1 . e1,  g12 = e1 . e2,  g22 = e2 . e2
        // The inverse metric times |det g|^{1/2} gives the stiffness.
        // det g = (2 * area)^2, taken from the cross-product area.
        double det_g = 4.0 * area * area;

        // Inverse metric
        double inv_g11 = g22 / det_g;
        double inv_g12 = -g12 / det_g;
        double inv_g22 = g11 / det_g;

        // Gradients of barycentric coordinates in (u, v) parametric space:
        // phi0(u,v) = 1 - u - v  → grad = (-1, -1)
        // phi1(u,v) = u          → grad = (1, 0)
        // phi2(u,v) = v          → grad = (0, 1)
        double du[3] = {-1.0,  1.0, 0.0};
        double dv[3] = {-1.0,  0.0, 1.0};

        // G_ij = integral(grad_phi_i . grad_phi_j) dS
        //      = (grad_phi_i^T * g^{-1} * grad_phi_j) * sqrt(det_g) / 2
        double sqrt_det_g = std::sqrt(det_g);
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double dot = (du[i] * inv_g11 + dv[i] * inv_g12) * du[j] +
                             (du[i] * inv_g12 + dv[i] * inv_g22) * dv[j];
                double val = dot * sqrt_det_g / 2.0;
                G_i.push_back(tri_verts[i]);
                G_j.push_back(tri_verts[j]);
                G_x.push_back(val);
            }
        }
    }

    return List::create(
        Named("C_i") = wrap(C_i),
        Named("C_j") = wrap(C_j),
        Named("C_x") = wrap(C_x),
        Named("G_i") = wrap(G_i),
        Named("G_j") = wrap(G_j),
        Named("G_x") = wrap(G_x),
        Named("n") = n_verts
    );
}

// ---------------------------------------------------------------------------
// Projection matrix for 3D surface meshes.
//
// The flat triangles of a mesh do not contain the locations on the surface
// they approximate, so a location is first moved onto the mesh:
//   - sphere centred at the origin (`radial`): along its ray from the centre.
//     The rays through the triangles of a closed mesh cover every direction.
//   - any other surface: to the closest point of the mesh. A location counts
//     as outside when that point lies on the boundary of the mesh and the
//     location is not straight above a triangle.
// ---------------------------------------------------------------------------
namespace {

inline double dot3(const double a[3], const double b[3]) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

class SurfaceLocator {
public:
    struct Hit {
        int triangle = -1;  // -1: outside the mesh
        double l[3] = {0.0, 0.0, 0.0};
    };

    SurfaceLocator(const NumericMatrix& vertices, const IntegerMatrix& triangles)
        : verts(vertices), tris(triangles),
          adj(triangle_adjacency(
              triangles.nrow(), vertices.nrow() + 1,
              [&triangles](int t, int k) { return triangles(t, k); })),
          on_boundary(vertices.nrow(), 0) {
        for (int t = 0; t < tris.nrow(); t++) {
            for (int k = 0; k < 3; k++) {
                if (adj[3 * t + k] >= 0) continue;
                on_boundary[tris(t, k) - 1] = 1;
                on_boundary[tris(t, (k + 1) % 3) - 1] = 1;
            }
        }
    }

    // Triangle crossed by the ray from the origin through p. Of the
    // triangles that accept the ray within the tolerance (neighbours along an
    // edge), the one it lies deepest in is taken.
    Hit along_ray(const double p[3]) const {
        Hit best;
        double best_depth = -kTol;
        for (int t = 0; t < tris.nrow(); t++) {
            Frame f;
            if (!frame(t, f)) continue;
            double n[3] = {f.e1[1] * f.e2[2] - f.e1[2] * f.e2[1],
                           f.e1[2] * f.e2[0] - f.e1[0] * f.e2[2],
                           f.e1[0] * f.e2[1] - f.e1[1] * f.e2[0]};
            double height = dot3(n, f.v0), rise = dot3(n, p);
            if (!(height * rise > 0.0)) continue;  // ray leaves the other way
            double scale = height / rise;
            double q[3] = {scale * p[0], scale * p[1], scale * p[2]};
            double l[3];
            plane_weights(f, q, l);
            double depth = std::min({l[0], l[1], l[2]});
            if (depth >= best_depth) {
                best_depth = depth;
                best.triangle = t;
                std::copy(l, l + 3, best.l);
            }
        }
        if (best.triangle >= 0) clamp(best.l);
        return best;
    }

    // Triangle holding the point of the mesh closest to p.
    Hit closest(const double p[3]) const {
        Hit best;
        double best_d = std::numeric_limits<double>::infinity();
        bool outside = false;
        for (int t = 0; t < tris.nrow(); t++) {
            Frame f;
            if (!frame(t, f)) continue;
            double l[3];
            plane_weights(f, p, l);
            if (std::min({l[0], l[1], l[2]}) >= -kTol) {
                clamp(l);
                keep_closer(p, t, l, false, best, best_d, outside);
                continue;
            }
            for (int k = 0; k < 3; k++) {
                int next = (k + 1) % 3;
                int a = tris(t, k) - 1, b = tris(t, next) - 1;
                double ab[3], ap[3];
                for (int c = 0; c < 3; c++) {
                    ab[c] = verts(b, c) - verts(a, c);
                    ap[c] = p[c] - verts(a, c);
                }
                double s = dot3(ap, ab) / dot3(ab, ab);
                s = std::min(1.0, std::max(0.0, s));
                double w[3] = {0.0, 0.0, 0.0};
                w[k] = 1.0 - s;
                w[next] = s;
                bool boundary = s <= 0.0 ? on_boundary[a] != 0
                              : s >= 1.0 ? on_boundary[b] != 0
                              : adj[3 * t + k] < 0;
                keep_closer(p, t, w, boundary, best, best_d, outside);
            }
        }
        if (outside) best.triangle = -1;
        return best;
    }

    int nearest_vertex(const double p[3]) const {
        double best_d = std::numeric_limits<double>::infinity();
        int best = 0;
        for (int v = 0; v < verts.nrow(); v++) {
            double d[3] = {p[0] - verts(v, 0), p[1] - verts(v, 1),
                           p[2] - verts(v, 2)};
            double d2 = dot3(d, d);
            if (d2 < best_d) { best_d = d2; best = v; }
        }
        return best;
    }

private:
    // Barycentric weights down to -kTol count as inside the triangle.
    static constexpr double kTol = 1e-6;

    const NumericMatrix& verts;
    const IntegerMatrix& tris;
    std::vector<int> adj;
    std::vector<char> on_boundary;

    struct Frame {
        double v0[3], e1[3], e2[3];
        double area, g11, g12, g22;
    };

    // False when the triangle is degenerate.
    bool frame(int t, Frame& f) const {
        for (int c = 0; c < 3; c++) {
            f.v0[c] = verts(tris(t, 0) - 1, c);
            f.e1[c] = verts(tris(t, 1) - 1, c) - f.v0[c];
            f.e2[c] = verts(tris(t, 2) - 1, c) - f.v0[c];
        }
        return triangle_metric_3d(f.e1, f.e2, f.area, f.g11, f.g12, f.g22);
    }

    // Barycentric weights of the orthogonal projection of p onto the plane
    // of the triangle. The determinant of the metric is (2 * area)^2.
    static void plane_weights(const Frame& f, const double p[3], double l[3]) {
        double d[3] = {p[0] - f.v0[0], p[1] - f.v0[1], p[2] - f.v0[2]};
        double dp1 = dot3(d, f.e1), dp2 = dot3(d, f.e2);
        double det = 4.0 * f.area * f.area;
        l[1] = (f.g22 * dp1 - f.g12 * dp2) / det;
        l[2] = (f.g11 * dp2 - f.g12 * dp1) / det;
        l[0] = 1.0 - l[1] - l[2];
    }

    static void clamp(double l[3]) {
        double sum = 0.0;
        for (int k = 0; k < 3; k++) {
            l[k] = std::max(0.0, l[k]);
            sum += l[k];
        }
        for (int k = 0; k < 3; k++) l[k] /= sum;
    }

    // Replace `best` when the point of triangle t with weights l is closer
    // to p.
    void keep_closer(const double p[3], int t, const double l[3], bool boundary,
                     Hit& best, double& best_d, bool& outside) const {
        double d[3];
        for (int c = 0; c < 3; c++) {
            d[c] = p[c];
            for (int k = 0; k < 3; k++) d[c] -= l[k] * verts(tris(t, k) - 1, c);
        }
        double d2 = dot3(d, d);
        if (d2 < best_d) {
            best_d = d2;
            outside = boundary;
            best.triangle = t;
            std::copy(l, l + 3, best.l);
        }
    }
};

}  // namespace

// [[Rcpp::export]]
List cpp_projection_matrix_3d(
    NumericMatrix obs_coords,
    NumericMatrix vertices,
    IntegerMatrix triangles,
    bool radial
) {
    int n_obs = obs_coords.nrow();
    const SurfaceLocator locator(vertices, triangles);
    ProjectionTriplets out(n_obs, vertices.nrow());

    for (int obs = 0; obs < n_obs; obs++) {
        const double p[3] = {obs_coords(obs, 0), obs_coords(obs, 1),
                             obs_coords(obs, 2)};
        const SurfaceLocator::Hit hit =
            radial ? locator.along_ray(p) : locator.closest(p);
        if (hit.triangle >= 0) {
            out.add_inside(obs, triangles, hit.triangle, hit.l);
        } else {
            out.add_outside(obs, locator.nearest_vertex(p));
        }
    }

    return out.to_list();
}

// ---------------------------------------------------------------------------
// Delaunay point insertion on the unit sphere.
//
// The Delaunay triangulation of points on a sphere is their convex hull: a
// triangle (a, b, c), counter-clockwise seen from outside, is Delaunay when
// no other point lies on the outer side of the plane through a, b and c
// (that side cuts the triangle's circumscribed cap out of the sphere). A new
// point is located by walking over the triangulation, splits the triangle
// (or the edge) it falls on, and the edges opposite to it are flipped until
// every one passes that plane test (Lawson 1977; the same scheme as Renka's
// STRIPACK, 1997).
// ---------------------------------------------------------------------------
namespace {

struct Vec3 {
    double x, y, z;
};

inline Vec3 operator-(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}
inline double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double triple(const Vec3& a, const Vec3& b, const Vec3& c) {
    return dot(cross(a, b), c);
}

class SphereTriangulation {
public:
    std::vector<Vec3> pts;
    std::vector<int> tri;  // 3 vertex ids per triangle, CCW seen from outside

    SphereTriangulation(std::vector<Vec3> points, std::vector<int> triangles)
        : pts(std::move(points)), tri(std::move(triangles)) {
        // Orient every triangle counter-clockwise seen from outside
        for (int t = 0; t < n_tri(); t++) {
            if (triple(pts[tri[3 * t]], pts[tri[3 * t + 1]],
                       pts[tri[3 * t + 2]]) < 0.0) {
                std::swap(tri[3 * t + 1], tri[3 * t + 2]);
            }
        }
        adj = triangle_adjacency(
            n_tri(), static_cast<int>(pts.size()) + 1,
            [this](int t, int k) { return tri[3 * t + k]; });
        for (int a : adj) {
            if (a < 0) stop("sphere mesh is not a closed surface");
        }
    }

    int n_tri() const { return static_cast<int>(tri.size() / 3); }

    // Insert point p (unit length). Returns the id of its vertex: a new
    // vertex, or an existing one lying within `merge_tol` of p.
    int insert(const Vec3& p, double merge_tol) {
        int t = locate(p);
        last_ = t;

        for (int k = 0; k < 3; k++) {
            int v = tri[3 * t + k];
            Vec3 d = pts[v] - p;
            if (dot(d, d) <= merge_tol * merge_tol) return v;
        }

        int edge = -1;
        double lowest = kOnEdgeTol;
        for (int k = 0; k < 3; k++) {
            double h = edge_height(t, k, p);
            if (h < lowest) { lowest = h; edge = k; }
        }

        int v = static_cast<int>(pts.size());
        pts.push_back(p);
        std::vector<int> pending;
        if (edge >= 0) {
            split_edge(t, edge, v, pending);
        } else {
            split_triangle(t, v, pending);
        }
        legalize(v, pending);
        return v;
    }

private:
    std::vector<int> adj;  // adj[3t + k]: triangle across edge (k, k + 1)
    int last_ = 0;         // triangle of the previous insertion: walk start

    // A point counts as inside a triangle down to this height below an edge
    // plane, and as lying on an edge up to kOnEdgeTol above it (unit sphere).
    static constexpr double kInsideTol = 1e-13;
    static constexpr double kOnEdgeTol = 1e-11;
    // An edge is flipped when the opposite vertex lies above the triangle's
    // plane by more than this multiple of the rounding error of the test.
    static constexpr double kFlipTol = 1e-14;

    // Signed distance of p from the plane through the origin and edge k of
    // triangle t; positive on the triangle's side.
    double edge_height(int t, int k, const Vec3& p) const {
        Vec3 n = cross(pts[tri[3 * t + k]], pts[tri[3 * t + (k + 1) % 3]]);
        return dot(n, p) / std::sqrt(dot(n, n));
    }

    // Triangle containing p: walk from the previous insertion across the
    // edge p lies furthest beyond; exhaustive search if the walk does not
    // arrive.
    int locate(const Vec3& p) const {
        int t = last_;
        const int max_steps = n_tri() + 8;
        for (int step = 0; step < max_steps; step++) {
            int worst = -1;
            double worst_h = -kInsideTol;
            for (int k = 0; k < 3; k++) {
                double h = edge_height(t, k, p);
                if (h < worst_h) { worst_h = h; worst = k; }
            }
            if (worst < 0) return t;
            t = adj[3 * t + worst];
        }
        int best = 0;
        double best_h = -2.0;
        for (int s = 0; s < n_tri(); s++) {
            double h = std::min({edge_height(s, 0, p), edge_height(s, 1, p),
                                 edge_height(s, 2, p)});
            if (h > best_h) { best_h = h; best = s; }
        }
        return best;
    }

    void set_triangle(int t, int v0, int v1, int v2, int a0, int a1, int a2) {
        tri[3 * t] = v0; tri[3 * t + 1] = v1; tri[3 * t + 2] = v2;
        adj[3 * t] = a0; adj[3 * t + 1] = a1; adj[3 * t + 2] = a2;
    }

    int new_triangle() {
        tri.insert(tri.end(), 3, -1);
        adj.insert(adj.end(), 3, -1);
        return n_tri() - 1;
    }

    // Local index of the edge of triangle t that runs from vertex `from` to
    // vertex `to`.
    int edge_index(int t, int from, int to) const {
        for (int k = 0; k < 3; k++) {
            if (tri[3 * t + k] == from && tri[3 * t + (k + 1) % 3] == to) {
                return k;
            }
        }
        stop("inconsistent triangle adjacency in sphere mesh");
        return -1;  // not reached
    }

    // Make `neighbour` the triangle across the edge from -> to of triangle t.
    void relink(int t, int from, int to, int neighbour) {
        adj[3 * t + edge_index(t, from, to)] = neighbour;
    }

    // Replace triangle t = (a, b, c) by (v, a, b), (v, b, c), (v, c, a).
    void split_triangle(int t, int v, std::vector<int>& pending) {
        int a = tri[3 * t], b = tri[3 * t + 1], c = tri[3 * t + 2];
        int n_ab = adj[3 * t], n_bc = adj[3 * t + 1], n_ca = adj[3 * t + 2];
        int t1 = new_triangle();
        int t2 = new_triangle();
        set_triangle(t,  v, a, b, t2, n_ab, t1);
        set_triangle(t1, v, b, c, t,  n_bc, t2);
        set_triangle(t2, v, c, a, t1, n_ca, t);
        relink(n_bc, c, b, t1);
        relink(n_ca, a, c, t2);
        pending.insert(pending.end(), {t, t1, t2});
    }

    // v lies on edge e = (a, b) of triangle t = (a, b, c), shared with
    // n = (b, a, d). Replace the two triangles by (v, b, c), (v, c, a),
    // (v, d, b), (v, a, d).
    void split_edge(int t, int e, int v, std::vector<int>& pending) {
        int a = tri[3 * t + e];
        int b = tri[3 * t + (e + 1) % 3];
        int c = tri[3 * t + (e + 2) % 3];
        int n = adj[3 * t + e];
        int f = edge_index(n, b, a);
        int d = tri[3 * n + (f + 2) % 3];
        int n_bc = adj[3 * t + (e + 1) % 3], n_ca = adj[3 * t + (e + 2) % 3];
        int n_ad = adj[3 * n + (f + 1) % 3], n_db = adj[3 * n + (f + 2) % 3];
        int t2 = new_triangle();
        int t4 = new_triangle();
        set_triangle(t,  v, b, c, n,  n_bc, t2);
        set_triangle(t2, v, c, a, t,  n_ca, t4);
        set_triangle(n,  v, d, b, t4, n_db, t);
        set_triangle(t4, v, a, d, t2, n_ad, n);
        relink(n_ca, a, c, t2);
        relink(n_ad, d, a, t4);
        pending.insert(pending.end(), {t, t2, n, t4});
    }

    // True when the edge (u, w) shared by (p, u, w) and (w, u, d) has to be
    // replaced by (p, d): d lies on the outer side of the plane through
    // p, u, w, and both new triangles keep their orientation.
    bool should_flip(const Vec3& p, const Vec3& u, const Vec3& w,
                     const Vec3& d) const {
        Vec3 pu = u - p, pw = w - p, pd = d - p;
        double lu = std::sqrt(dot(pu, pu));
        double lw = std::sqrt(dot(pw, pw));
        double ld = std::sqrt(dot(pd, pd));
        if (!(triple(pu, pw, pd) > kFlipTol * (lu * lw + lw * ld + ld * lu))) {
            return false;
        }
        return triple(p, u, d) > 0.0 && triple(p, d, w) > 0.0;
    }

    // Restore the Delaunay property around the new vertex v. Every triangle
    // in `pending` has v as its first vertex; the edge to test is the one
    // opposite to v.
    void legalize(int v, std::vector<int>& pending) {
        const Vec3 p = pts[v];
        long flips_left = 4L * n_tri() + 16;
        while (!pending.empty() && flips_left > 0) {
            int t = pending.back();
            pending.pop_back();
            int u = tri[3 * t + 1], w = tri[3 * t + 2];
            int n = adj[3 * t + 1];
            int f = edge_index(n, w, u);
            int d = tri[3 * n + (f + 2) % 3];
            if (!should_flip(p, pts[u], pts[w], pts[d])) continue;

            int n_ud = adj[3 * n + (f + 1) % 3], n_dw = adj[3 * n + (f + 2) % 3];
            int n_pu = adj[3 * t], n_wp = adj[3 * t + 2];
            set_triangle(t, v, u, d, n_pu, n_ud, n);
            set_triangle(n, v, d, w, t, n_dw, n_wp);
            relink(n_ud, d, u, t);
            relink(n_wp, v, w, n);
            pending.push_back(t);
            pending.push_back(n);
            flips_left--;
        }
    }
};

}  // namespace

// Insert `points` (rows of unit vectors) into the triangulation of the unit
// sphere given by `vertices` and `triangles` (1-based). Returns the vertices
// (existing ones first, in their order), the new triangles (1-based) and,
// for every row of `points`, the 1-based index of its vertex. A point within
// `merge_tol` (chord length) of a vertex takes that vertex.
// [[Rcpp::export]]
List cpp_sphere_insert(
    NumericMatrix vertices,
    IntegerMatrix triangles,
    NumericMatrix points,
    double merge_tol
) {
    int n_verts = vertices.nrow();
    int n_tri = triangles.nrow();
    int n_pts = points.nrow();

    std::vector<Vec3> pts(n_verts);
    for (int i = 0; i < n_verts; i++) {
        pts[i] = {vertices(i, 0), vertices(i, 1), vertices(i, 2)};
    }
    std::vector<int> tri(static_cast<std::size_t>(n_tri) * 3);
    for (int t = 0; t < n_tri; t++) {
        for (int k = 0; k < 3; k++) tri[3 * t + k] = triangles(t, k) - 1;
    }

    SphereTriangulation mesh(std::move(pts), std::move(tri));
    IntegerVector index(n_pts);
    for (int i = 0; i < n_pts; i++) {
        if ((i & 1023) == 0) checkUserInterrupt();
        Vec3 p = {points(i, 0), points(i, 1), points(i, 2)};
        index[i] = mesh.insert(p, merge_tol) + 1;
    }

    int n_out = static_cast<int>(mesh.pts.size());
    NumericMatrix out_vertices(n_out, 3);
    for (int i = 0; i < n_out; i++) {
        out_vertices(i, 0) = mesh.pts[i].x;
        out_vertices(i, 1) = mesh.pts[i].y;
        out_vertices(i, 2) = mesh.pts[i].z;
    }
    IntegerMatrix out_triangles(mesh.n_tri(), 3);
    for (int t = 0; t < mesh.n_tri(); t++) {
        for (int k = 0; k < 3; k++) {
            out_triangles(t, k) = mesh.tri[3 * t + k] + 1;
        }
    }

    return List::create(
        Named("vertices") = out_vertices,
        Named("triangles") = out_triangles,
        Named("index") = index
    );
}
