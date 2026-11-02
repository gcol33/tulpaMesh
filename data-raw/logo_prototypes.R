# Three logo prototypes for tulpaMesh, written to dev_notes/logo-proto/.
#   lattice.svg   the hex lattice tulpa_mesh() places at max_edge, bent away
#                 like a globe, drifting one lattice step per cycle
#   geodesic.svg  tulpa_mesh_sphere() turning 72 degrees about a 5-fold axis,
#                 so each cycle ends on the mesh it started from
#   coast.svg     Ruppert-refined constrained mesh of Iceland over a sea lattice
# Run from the package root: Rscript data-raw/logo_prototypes.R

suppressMessages(devtools::load_all(quiet = TRUE))
suppressMessages(library(sf))

out_dir <- "dev_notes/logo-proto"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

CX <- 260; CY <- 300
pal <- list(border = "#2B3A4A", paper = "#F5F6F8", name = "#2E6F9E",
            blue = "#2E6F9E", red = "#B5342B", green = "#3F7A3D",
            grey = "#5C6166", teal = "#2A7A7A")
n_frames <- 16

hex_poly <- function(r) {
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.2f,%.2f", CX + r * cos(a), CY + r * sin(a)), collapse = " ")
}

num <- function(x, digits = 0) {
  s <- formatC(x, format = "f", digits = digits)
  if (digits > 0) s <- sub("\\.?0+$", "", s)
  s[s == "-0" | s == ""] <- "0"
  s
}

polyline_d <- function(lines, digits = 0) {
  paste(vapply(lines, function(p) {
    paste0("M", paste(num(p[, 1], digits), num(p[, 2], digits),
                      sep = ",", collapse = "L"))
  }, ""), collapse = "")
}

# One SMIL-animated path in the moving layer and its first frame in the still
# layer; `frames` holds n_frames + 1 path strings, the last one a full period on.
anim_path <- function(frames, dur, attrs) {
  sprintf(paste0('<g class="moving"><path d="%s" %s><animate attributeName="d" ',
                 'values="%s" dur="%ss" repeatCount="indefinite" calcMode="linear"/>',
                 '</path></g><g class="still"><path d="%s" %s/></g>'),
          frames[1], attrs, paste(frames, collapse = ";"), dur, frames[1], attrs)
}

name_text <- paste0(
  '<text x="260" y="462" text-anchor="middle" ',
  'font-family="Georgia, \'Times New Roman\', serif" font-weight="bold" ',
  'font-style="italic" font-size="68" fill="', pal$name, '" stroke="',
  pal$paper, '" stroke-width="9" stroke-linejoin="round" ',
  'paint-order="stroke">tulpaMesh</text>')

pulse_css <- paste0(
  ".pulse{transform-box:fill-box;transform-origin:center;",
  "animation:pulse 3s ease-in-out infinite}",
  "@keyframes pulse{0%,100%{transform:scale(1);opacity:1}",
  "50%{transform:scale(1.2);opacity:.45}}")

pulse_dots <- function(xy, r, fill, period = 3) {
  delay <- -seq(0, period, length.out = nrow(xy) + 1)[-1]
  delay <- sample(delay)
  paste(sprintf('<circle class="pulse" cx="%s" cy="%s" r="%s" fill="%s" style="animation-delay:%.2fs"/>',
                num(xy[, 1], 1), num(xy[, 2], 1), r, fill, delay), collapse = "")
}

svg_doc <- function(body, defs = "", css = "", reduced_css = "") {
  paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600" role="img" ',
    'aria-label="tulpaMesh logo"><title>tulpaMesh logo</title><style>',
    '.still{display:none}', css,
    '@media (prefers-reduced-motion: reduce){.moving{display:none}',
    '.still{display:inline}', reduced_css, '}</style>',
    '<defs><clipPath id="hex"><polygon points="', hex_poly(288), '"/></clipPath>',
    defs, '</defs>',
    '<polygon points="', hex_poly(288), '" fill="', pal$paper, '"/>',
    '<g clip-path="url(#hex)">', body, '</g>', name_text,
    '<polygon points="', hex_poly(291), '" fill="none" stroke="', pal$border,
    '" stroke-width="18" stroke-linejoin="round"/></svg>')
}

fade_mask <- function(id, y_from, y_to) {
  paste0(
    '<linearGradient id="', id, 'g" gradientUnits="userSpaceOnUse" x1="0" y1="',
    y_from, '" x2="0" y2="', y_to, '"><stop offset="0" stop-color="#fff"/>',
    '<stop offset="1" stop-color="#000"/></linearGradient>',
    '<mask id="', id, '" maskUnits="userSpaceOnUse" x="0" y="0" width="520" height="600">',
    '<rect width="520" height="600" fill="url(#', id, 'g)"/></mask>')
}

# Lattice lines through the points of tulpaMesh's own hex lattice: rows plus
# the two 60-degree families, each as a polyline through its lattice points.
lattice_lines <- function(xr, yr, h) {
  pts <- hex_lattice(xr[1], xr[2], yr[1], yr[2], spacing = h)
  rh <- h * sqrt(3) / 2
  out <- list()
  for (theta in c(0, 60, 120) * pi / 180) {
    d <- c(cos(theta), sin(theta)); nrm <- c(-sin(theta), cos(theta))
    key <- round(as.vector(pts %*% nrm) / rh * 2)
    along <- as.vector(pts %*% d)
    for (k in unique(key)) {
      i <- which(key == k)
      if (length(i) < 2) next
      i <- i[order(along[i])]
      out[[length(out) + 1]] <- list(p = pts[i, , drop = FALSE], theta = theta)
    }
  }
  out
}

densify <- function(p, n) {
  if (n <= 1) return(p)
  seg <- lapply(seq_len(nrow(p) - 1), function(j) {
    s <- seq(0, 1, length.out = n + 1)[-(n + 1)]
    cbind(p[j, 1] + s * (p[j + 1, 1] - p[j, 1]), p[j, 2] + s * (p[j + 1, 2] - p[j, 2]))
  })
  rbind(do.call(rbind, seg), p[nrow(p), ])
}

# ---- A: lattice bent away like a globe ------------------------------------

proto_lattice <- function() {
  set.seed(7)
  h <- 58; y0 <- 140; L <- 400; turn <- pi / 2; lift <- 60
  bend <- function(p) {
    t <- pmin(pmax((p[, 2] - y0) / L, 0), 1)
    y <- ifelse(p[, 2] <= y0, p[, 2], y0 + L * sin(t * turn) / turn)
    u <- (p[, 1] - CX) / 260
    cbind(p[, 1], y - lift * u^2 * t^2)
  }
  lines <- lattice_lines(c(-700, 1200), c(-80, y0 + L + h), h)
  lines <- lapply(lines, function(l) {
    l$p <- l$p[l$p[, 2] <= y0 + L + h, , drop = FALSE]
    l$p <- densify(l$p, 3)
    l
  })
  lines <- Filter(function(l) nrow(l$p) >= 2, lines)
  rows <- Filter(function(l) l$theta == 0, lines)
  diag <- Filter(function(l) l$theta != 0, lines)

  rows <- lapply(rows, function(l) {
    p <- bend(l$p); p[p[, 1] >= -40 & p[, 1] <= 560, , drop = FALSE]
  })
  rows <- Filter(function(p) nrow(p) >= 2, rows)

  shifts <- (0:n_frames) / n_frames * h
  keep_range <- function(p) {
    vis <- rep(FALSE, nrow(p))
    for (s in shifts) {
      q <- bend(cbind(p[, 1] + s, p[, 2]))
      vis <- vis | (q[, 1] >= -30 & q[, 1] <= 550)
    }
    if (!any(vis)) return(NULL)
    r <- range(which(vis))
    p[max(1, r[1] - 1):min(nrow(p), r[2] + 1), , drop = FALSE]
  }
  diag <- Filter(Negate(is.null), lapply(diag, function(l) keep_range(l$p)))
  frames <- vapply(shifts, function(s) {
    polyline_d(lapply(diag, function(p) bend(cbind(p[, 1] + s, p[, 2]))))
  }, "")

  line_attrs <- sprintf('fill="none" stroke="%s" stroke-width="2.5" stroke-linejoin="round"', pal$grey)
  obs <- cbind(runif(11, 70, 450), runif(11, 70, 300))
  obs <- obs[order(obs[, 2]), ]
  obs <- bend(obs)
  obs <- obs[sqrt((obs[, 1] - CX)^2 / 1.1 + (obs[, 2] - 230)^2) < 230, , drop = FALSE]

  body <- paste0(
    '<g mask="url(#fade)">',
    sprintf('<path d="%s" %s/>', polyline_d(rows), line_attrs),
    anim_path(frames, 8, line_attrs), '</g>',
    pulse_dots(obs, 11, pal$red))
  svg_doc(body, defs = fade_mask("fade", 300, 390), css = pulse_css,
          reduced_css = ".pulse{animation:none}")
}

# ---- B: geodesic sphere turning about a 5-fold axis ------------------------

proto_geodesic <- function() {
  s <- tulpa_mesh_sphere(subdivisions = 2)
  V <- s$vertices / sqrt(rowSums(s$vertices^2))
  a <- V[1, ]; b <- c(0, 1, 0)
  v <- c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
  vx <- matrix(c(0, v[3], -v[2], -v[3], 0, v[1], v[2], -v[1], 0), 3)
  R0 <- diag(3) + vx + vx %*% vx / (1 + sum(a * b))
  V <- V %*% t(R0)                       # 5-fold axis now points up (+y)
  tilt <- 52 * pi / 180
  Rs <- 262; cy <- 232
  view <- function(theta) {
    Ry <- matrix(c(cos(theta), 0, -sin(theta), 0, 1, 0, sin(theta), 0, cos(theta)), 3)
    Rx <- matrix(c(1, 0, 0, 0, cos(tilt), sin(tilt), 0, -sin(tilt), cos(tilt)), 3)
    V %*% t(Ry) %*% t(Rx)
  }
  thetas <- (0:n_frames) / n_frames * 2 * pi / 5
  P <- lapply(thetas, view)

  limb <- function(p) { p[3] <- 0; p / sqrt(sum(p^2)) }
  clip_edge <- function(p1, p2) {
    if (p1[3] >= 0 && p2[3] >= 0) return(rbind(p1, p2))
    if (p1[3] < 0 && p2[3] < 0) { m <- limb((p1 + p2) / 2); return(rbind(m, m)) }
    t <- p1[3] / (p1[3] - p2[3]); m <- limb(p1 + t * (p2 - p1))
    if (p1[3] < 0) rbind(m, p2) else rbind(p1, m)
  }
  to_screen <- function(q) cbind(CX + Rs * q[, 1], cy - Rs * q[, 2])

  E <- s$edges
  seen <- vapply(seq_len(nrow(E)), function(e) {
    any(vapply(P, function(q) q[E[e, 1], 3] > 0 || q[E[e, 2], 3] > 0, TRUE))
  }, TRUE)
  E <- E[seen, , drop = FALSE]
  frames <- vapply(P, function(q) {
    polyline_d(lapply(seq_len(nrow(E)), function(e) {
      to_screen(clip_edge(q[E[e, 1], ], q[E[e, 2], ]))
    }))
  }, "")

  # The 12 icosahedron vertices are the mesh's only degree-5 nodes.
  dots <- vapply(1:12, function(i) {
    xy <- t(vapply(P, function(q) to_screen(q[i, , drop = FALSE])[1, ], numeric(2)))
    z <- vapply(P, function(q) q[i, 3], 0)
    r <- 11 * pmin(1, pmax(0, z / 0.2))
    if (all(r == 0)) return("")
    anim <- function(attr, vals) {
      sprintf('<animate attributeName="%s" values="%s" dur="12s" repeatCount="indefinite" calcMode="linear"/>',
              attr, paste(vals, collapse = ";"))
    }
    sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s">%s%s%s</circle>',
            num(xy[1, 1], 1), num(xy[1, 2], 1), num(r[1], 1), pal$red,
            anim("cx", num(xy[, 1], 1)), anim("cy", num(xy[, 2], 1)), anim("r", num(r, 1)))
  }, "")
  still_dots <- vapply(1:12, function(i) {
    q <- P[[1]]; z <- q[i, 3]; r <- 11 * min(1, max(0, z / 0.2))
    if (r == 0) return("")
    xy <- to_screen(q[i, , drop = FALSE])
    sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s"/>', num(xy[1], 1), num(xy[2], 1), num(r, 1), pal$red)
  }, "")

  attrs <- sprintf('fill="none" stroke="%s" stroke-width="2.5" stroke-linecap="butt"', pal$blue)
  body <- paste0(
    '<g mask="url(#fade)">',
    sprintf('<circle cx="%d" cy="%d" r="%d" fill="#FFFFFF" stroke="%s" stroke-width="3"/>',
            CX, cy, Rs, pal$grey),
    anim_path(frames, 12, attrs),
    '<g class="moving">', paste(dots, collapse = ""), '</g>',
    '<g class="still">', paste(still_dots, collapse = ""), '</g>',
    '</g>')
  svg_doc(body, defs = fade_mask("fade", 370, 440))
}

# ---- C: refined coastline mesh over a drifting sea lattice -----------------

proto_coast <- function() {
  set.seed(3)
  ice <- rnaturalearth::ne_countries(scale = 10, country = "Iceland", returnclass = "sf")
  ice <- st_transform(st_geometry(ice), 3057)
  polys <- st_cast(ice, "POLYGON")
  main <- polys[which.max(st_area(polys))]
  main <- st_simplify(main, dTolerance = 16000)
  main <- st_cast(main, "POLYGON")[1]
  ring <- st_coordinates(main)[, 1:2]
  ring <- ring[seq_len(nrow(ring) - 1), ]
  bb <- apply(ring, 2, range)
  sc <- 450 / diff(bb[, 1])
  ctr <- c(CX, 236)
  to_vb <- function(p) cbind(ctr[1] + (p[, 1] - mean(bb[, 1])) * sc,
                             ctr[2] - (p[, 2] - mean(bb[, 2])) * sc)
  ring_vb <- to_vb(ring)
  bnd <- st_sfc(st_polygon(list(rbind(ring_vb, ring_vb[1, ]))))
  obs <- st_coordinates(st_sample(st_buffer(bnd, -18), 12))[, 1:2]
  mesh <- tulpa_mesh(obs, boundary = bnd, max_edge = 40, min_angle = 26)
  V <- mesh$vertices; E <- mesh$edges
  mesh_d <- paste(sprintf("M%s,%sL%s,%s", num(V[E[, 1], 1], 1), num(V[E[, 1], 2], 1),
                          num(V[E[, 2], 1], 1), num(V[E[, 2], 2], 1)), collapse = "")
  coast_d <- paste0(polyline_d(list(rbind(ring_vb, ring_vb[1, ])), 1), "Z")

  h <- 46
  sea <- lattice_lines(c(-260, 780), c(-60, 660), h)
  sea <- lapply(sea, function(l) {
    p <- l$p; p[p[, 1] >= -40 - h & p[, 1] <= 560 & p[, 2] >= -40 & p[, 2] <= 640, , drop = FALSE]
  })
  sea <- Filter(function(p) nrow(p) >= 2, sea)
  sea_d <- polyline_d(sea)
  sea_attrs <- 'fill="none" stroke="#C3CBD4" stroke-width="2"'

  body <- paste0(
    '<g class="moving"><path d="', sea_d, '" ', sea_attrs, '>',
    '<animateTransform attributeName="transform" type="translate" from="0 0" to="',
    h, ' 0" dur="8s" repeatCount="indefinite"/></path></g>',
    '<g class="still"><path d="', sea_d, '" ', sea_attrs, '/></g>',
    '<path d="', coast_d, '" fill="#FFFFFF"/>',
    '<path d="', mesh_d, '" fill="none" stroke="', pal$blue,
    '" stroke-width="2.2" stroke-linecap="round"/>',
    '<path d="', coast_d, '" fill="none" stroke="', pal$border,
    '" stroke-width="3.5" stroke-linejoin="round"/>',
    pulse_dots(obs, 10, pal$red))
  svg_doc(body, css = pulse_css, reduced_css = ".pulse{animation:none}")
}

# ---- shaded 3D meshes -------------------------------------------------------

light <- c(-0.45, 0.55, 0.7) / sqrt(sum(c(-0.45, 0.55, 0.7)^2))

ramp <- function(dark, bright, levels = 14) {
  f <- grDevices::colorRamp(c(dark, bright))
  function(s) {
    s <- round(pmin(pmax(s, 0), 1) * (levels - 1)) / (levels - 1)
    grDevices::rgb(f(s), maxColorValue = 255)
  }
}
shade_of <- function(n) 0.18 + 0.82 * pmax(0, as.vector(n %*% light))

cross_rows <- function(a, b) {
  cbind(a[, 2] * b[, 3] - a[, 3] * b[, 2], a[, 3] * b[, 1] - a[, 1] * b[, 3],
        a[, 1] * b[, 2] - a[, 2] * b[, 1])
}

rot_x <- function(a) matrix(c(1, 0, 0, 0, cos(a), sin(a), 0, -sin(a), cos(a)), 3)
rot_y <- function(a) matrix(c(cos(a), 0, -sin(a), 0, 1, 0, sin(a), 0, cos(a)), 3)
rot_z <- function(a) matrix(c(cos(a), sin(a), 0, -sin(a), cos(a), 0, 0, 0, 1), 3)

# Bilinear interpolation of R's volcano heights at grid coordinates (x, y).
volcano_height <- function(x, y) {
  Z <- datasets::volcano
  i <- pmin(pmax(x, 1), nrow(Z) - 1e-9); j <- pmin(pmax(y, 1), ncol(Z) - 1e-9)
  i0 <- floor(i); j0 <- floor(j); di <- i - i0; dj <- j - j0
  Z[cbind(i0, j0)] * (1 - di) * (1 - dj) + Z[cbind(i0 + 1, j0)] * di * (1 - dj) +
    Z[cbind(i0, j0 + 1)] * (1 - di) * dj + Z[cbind(i0 + 1, j0 + 1)] * di * dj
}

tri_d <- function(xy) {
  sprintf("M%s,%sL%s,%sL%s,%sZ", num(xy[, 1]), num(xy[, 2]), num(xy[, 3]),
          num(xy[, 4]), num(xy[, 5]), num(xy[, 6]))
}

# Flat-shaded faces of a convex closed surface (a sphere mesh) seen under a
# sequence of rotations `views`; a face turned away collapses onto the limb
# point under its centroid, so every face keeps three points in every frame.
sphere_faces <- function(V, Tri, views, face_ramp, Rs, cy, dur, stroke) {
  geo <- lapply(views, function(M) {
    q <- V %*% t(M)
    a <- q[Tri[, 1], ]; b <- q[Tri[, 2], ]; c <- q[Tri[, 3], ]
    cen <- (a + b + c) / 3
    n <- cross_rows(b - a, c - a)
    n <- n * sign(rowSums(n * cen)); n <- n / sqrt(rowSums(n^2))
    front <- n[, 3] > 0
    lim <- cen[, 1:2] / sqrt(rowSums(cen[, 1:2]^2))
    sx <- function(p) CX + Rs * p[, 1]; sy <- function(p) cy - Rs * p[, 2]
    xy <- cbind(sx(a), sy(a), sx(b), sy(b), sx(c), sy(c))
    xy[!front, ] <- cbind(sx(lim), sy(lim))[!front, c(1, 2, 1, 2, 1, 2)]
    list(d = tri_d(xy), front = front, s = shade_of(n))
  })
  keep <- Reduce(`|`, lapply(geo, `[[`, "front"))
  faces <- vapply(which(keep), function(f) {
    d <- vapply(geo, function(g) g$d[f], "")
    fill <- vapply(seq_along(geo), function(k) face_ramp[[k]](f, geo[[k]]$s[f]), "")
    sprintf(paste0('<path d="%s" fill="%s"><animate attributeName="d" values="%s" ',
                   'dur="%ss" repeatCount="indefinite"/><animate attributeName="fill" ',
                   'values="%s" dur="%ss" repeatCount="indefinite"/></path>'),
            d[1], fill[1], paste(d, collapse = ";"), dur, paste(fill, collapse = ";"), dur)
  }, "")
  g1 <- geo[[1]]
  still <- vapply(which(g1$front), function(f) {
    sprintf('<path d="%s" fill="%s"/>', g1$d[f], face_ramp[[1]](f, g1$s[f]))
  }, "")
  attrs <- sprintf('stroke="%s" stroke-width="1.6" stroke-linejoin="round"', stroke)
  paste0('<g class="moving" ', attrs, '>', paste(faces, collapse = ""), '</g>',
         '<g class="still" ', attrs, '>', paste(still, collapse = ""), '</g>')
}

proto_shaded <- function() {
  s <- tulpa_mesh_sphere(subdivisions = 2)
  V <- s$vertices / sqrt(rowSums(s$vertices^2))
  a <- V[1, ]; b <- c(0, 1, 0)
  v <- c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
  vx <- matrix(c(0, v[3], -v[2], -v[3], 0, v[1], v[2], -v[1], 0), 3)
  R0 <- diag(3) + vx + vx %*% vx / (1 + sum(a * b))
  thetas <- (0:n_frames) / n_frames * 2 * pi / 5
  views <- lapply(thetas, function(th) rot_x(40 * pi / 180) %*% rot_y(th) %*% R0)
  blue <- ramp("#173A57", "#D6E5F1")
  fr <- rep(list(function(f, s) blue(s)), length(views))
  body <- paste0('<g mask="url(#fade)">',
                 sphere_faces(V, s$triangles, views, fr, Rs = 192, cy = 216, dur = 12,
                              stroke = pal$paper), '</g>')
  svg_doc(body, defs = fade_mask("fade", 440, 460))
}

proto_globe <- function() {
  s <- tulpa_mesh_sphere(subdivisions = 2)
  V <- s$vertices / sqrt(rowSums(s$vertices^2))
  Tri <- s$triangles
  cen <- (V[Tri[, 1], ] + V[Tri[, 2], ] + V[Tri[, 3], ]) / 3
  cen <- cen / sqrt(rowSums(cen^2))
  lonlat <- cbind(atan2(cen[, 2], cen[, 1]), asin(cen[, 3])) * 180 / pi
  s2_was <- sf_use_s2(FALSE); on.exit(sf_use_s2(s2_was), add = TRUE)
  land <- st_union(st_make_valid(rnaturalearth::ne_countries(scale = 110, returnclass = "sf")))
  pts <- st_as_sf(data.frame(lon = lonlat[, 1], lat = lonlat[, 2]),
                  coords = c("lon", "lat"), crs = 4326)
  is_land <- lengths(st_intersects(pts, land)) > 0
  # geo z (north) to view y, geo x (lon 0) to view z, geo y to view x
  A <- matrix(c(0, 0, 1, 1, 0, 0, 0, 1, 0), 3)
  nf <- 16
  thetas <- (0:nf) / nf * 2 * pi
  views <- lapply(thetas, function(th) rot_x(22 * pi / 180) %*% A %*% rot_z(-th))
  sea <- ramp("#173A57", "#D6E5F1"); grn <- ramp("#1F4422", "#CFE4C4")
  fr <- rep(list(function(f, s) if (is_land[f]) grn(s) else sea(s)), length(views))
  body <- paste0('<g mask="url(#fade)">',
                 sphere_faces(V, Tri, views, fr, Rs = 192, cy = 216, dur = 48,
                              stroke = pal$paper), '</g>')
  svg_doc(body, defs = fade_mask("fade", 440, 460))
}

proto_terrain <- function() {
  set.seed(11)
  Z <- datasets::volcano
  nx <- nrow(Z); ny <- ncol(Z)
  height <- volcano_height
  rect <- st_sfc(st_polygon(list(rbind(c(1, 1), c(nx, 1), c(nx, ny), c(1, ny), c(1, 1)))))
  obs <- cbind(runif(9, 10, nx - 10), runif(9, 10, ny - 10))
  mesh <- tulpa_mesh(obs, boundary = rect, max_edge = 7.5)
  P <- cbind(mesh$vertices[, 1] - (nx + 1) / 2, mesh$vertices[, 2] - (ny + 1) / 2,
             (height(mesh$vertices[, 1], mesh$vertices[, 2]) - 94) * 0.45)
  O <- cbind(obs[, 1] - (nx + 1) / 2, obs[, 2] - (ny + 1) / 2,
             (height(obs[, 1], obs[, 2]) - 94) * 0.45 + 0.8)
  # world (x east, y north, z up) to view (x right, y up, z toward viewer)
  el <- 30 * pi / 180; az <- 35 * pi / 180
  M <- rot_x(-(pi / 2 - el)) %*% rot_z(az)
  W <- P %*% t(M); Wo <- O %*% t(M)
  sc <- 600 / diff(range(W[, 1]))
  sx <- function(w) CX + sc * w[, 1]
  sy <- function(w) 230 - sc * w[, 2]
  Tri <- mesh$triangles
  a <- P[Tri[, 1], ]; b <- P[Tri[, 2], ]; c <- P[Tri[, 3], ]
  n <- cross_rows(b - a, c - a); n <- n * sign(n[, 3]); n <- n / sqrt(rowSums(n^2))
  s <- shade_of(n %*% t(M))
  depth <- (W[Tri[, 1], 3] + W[Tri[, 2], 3] + W[Tri[, 3], 3]) / 3
  ord <- order(depth)
  xy <- cbind(sx(W[Tri[, 1], ]), sy(W[Tri[, 1], ]), sx(W[Tri[, 2], ]), sy(W[Tri[, 2], ]),
              sx(W[Tri[, 3], ]), sy(W[Tri[, 3], ]))
  grn <- ramp("#1F4422", "#D3E6C8")
  faces <- sprintf('<path d="%s" fill="%s"/>', tri_d(xy[ord, , drop = FALSE]), grn(s[ord]))
  cat(sprintf("terrain: %d triangles, screen y %0.f..%0.f\n", nrow(Tri),
              min(xy[, c(2, 4, 6)]), max(xy[, c(2, 4, 6)])))

  h <- 46
  sky <- lattice_lines(c(-260, 780), c(-60, 660), h)
  sky <- lapply(sky, function(l) {
    p <- l$p; p[p[, 1] >= -40 - h & p[, 1] <= 560 & p[, 2] >= -40 & p[, 2] <= 640, , drop = FALSE]
  })
  sky_d <- polyline_d(Filter(function(p) nrow(p) >= 2, sky))
  sky_attrs <- 'fill="none" stroke="#D3D9E0" stroke-width="2"'
  vis <- Wo[, 3] > -Inf
  body <- paste0(
    '<g class="moving"><path d="', sky_d, '" ', sky_attrs, '>',
    '<animateTransform attributeName="transform" type="translate" from="0 0" to="',
    h, ' 0" dur="8s" repeatCount="indefinite"/></path></g>',
    '<g class="still"><path d="', sky_d, '" ', sky_attrs, '/></g>',
    '<g stroke="', pal$paper, '" stroke-width="1.4" stroke-linejoin="round">',
    paste(faces, collapse = ""), '</g>',
    pulse_dots(cbind(sx(Wo), sy(Wo))[vis, , drop = FALSE], 9, pal$red))
  svg_doc(body, css = pulse_css, reduced_css = ".pulse{animation:none}")
}

# Terrain covering the hex: the surface is still, the light circles once per
# cycle, so each facet's shade loops back to where it started.
proto_relief <- function() {
  Z <- datasets::volcano
  nx <- nrow(Z); ny <- ncol(Z)
  height <- volcano_height
  rect <- st_sfc(st_polygon(list(rbind(c(1, 1), c(nx, 1), c(nx, ny), c(1, ny), c(1, 1)))))
  set.seed(5)
  mesh <- tulpa_mesh(cbind(runif(30, 3, nx - 3), runif(30, 3, ny - 3)),
                     boundary = rect, max_edge = 4.6)
  zx <- 0.2
  P <- cbind(mesh$vertices[, 1] - (nx + 1) / 2, mesh$vertices[, 2] - (ny + 1) / 2,
             (height(mesh$vertices[, 1], mesh$vertices[, 2]) - 94) * zx)
  Tri <- mesh$triangles

  width <- 640; top <- -20; bottom <- 425
  project <- function(el) {
    M <- rot_x(-(pi / 2 - el)) %*% rot_z(pi / 2)
    W <- P %*% t(M)
    sc <- width / diff(range(W[, 1]))
    list(M = M, W = W, sc = sc, h = sc * diff(range(W[, 2])))
  }
  el <- uniroot(function(e) project(e)$h - (bottom - top), c(0.1, 1.4))$root
  pr <- project(el); W <- pr$W; sc <- pr$sc
  sx <- CX - sc * mean(range(W[, 1])) + sc * W[, 1]
  sy <- top + sc * (max(W[, 2]) - W[, 2])

  a <- P[Tri[, 1], ]; b <- P[Tri[, 2], ]; c <- P[Tri[, 3], ]
  n <- cross_rows(b - a, c - a); n <- n * sign(n[, 3]); n <- n / sqrt(rowSums(n^2))
  depth <- (W[Tri[, 1], 3] + W[Tri[, 2], 3] + W[Tri[, 3], 3]) / 3
  xy <- cbind(sx[Tri[, 1]], sy[Tri[, 1]], sx[Tri[, 2]], sy[Tri[, 2]], sx[Tri[, 3]], sy[Tri[, 3]])
  on_screen <- apply(xy[, c(1, 3, 5)], 1, max) > -10 & apply(xy[, c(1, 3, 5)], 1, min) < 530 &
    apply(xy[, c(2, 4, 6)], 1, min) < 430
  ord <- order(depth); ord <- ord[on_screen[ord]]

  sun_el <- 58 * pi / 180
  azs <- (0:n_frames) / n_frames * 2 * pi
  blue <- ramp("#173A57", "#D6E5F1", levels = 16)
  fills <- sapply(azs, function(az) {
    L <- c(cos(sun_el) * cos(az), cos(sun_el) * sin(az), sin(sun_el))
    blue(0.15 + 0.85 * pmax(0, as.vector(n %*% L)))
  })
  d <- tri_d(xy)
  moving <- sprintf(paste0('<path d="%s" fill="%s"><animate attributeName="fill" values="%s" ',
                           'dur="24s" repeatCount="indefinite"/></path>'),
                    d[ord], fills[ord, 1], apply(fills[ord, , drop = FALSE], 1, paste, collapse = ";"))
  still <- sprintf('<path d="%s" fill="%s"/>', d[ord], fills[ord, 1])
  cat(sprintf("relief: %d faces drawn, elevation %.1f deg\n", length(ord), el * 180 / pi))
  attrs <- sprintf('stroke="%s" stroke-width="1.3" stroke-linejoin="round"', pal$paper)
  body <- paste0('<g mask="url(#fade)">',
                 '<g class="moving" ', attrs, '>', paste(moving, collapse = ""), '</g>',
                 '<g class="still" ', attrs, '>', paste(still, collapse = ""), '</g></g>')
  svg_doc(body, defs = fade_mask("fade", 345, 415))
}

# A disc of terrain on a tilted plane, turning once per cycle under a fixed
# sun: the turn is one rigid rotation inside a vertical squash (orthographic
# view of the ground plane), and each facet's shade follows its rotated normal.
proto_spin <- function() {
  Z <- datasets::volcano
  nx <- nrow(Z); ny <- ncol(Z)
  height <- volcano_height
  c0 <- c(44, 31); rad <- 29.5
  ang <- seq(0, 2 * pi, length.out = 73)[-73]
  circ <- cbind(c0[1] + rad * cos(ang), c0[2] + rad * sin(ang))
  disc <- st_sfc(st_polygon(list(rbind(circ, circ[1, ]))))
  set.seed(5)
  r0 <- sqrt(runif(20)) * (rad - 4); a0 <- runif(20, 0, 2 * pi)
  mesh <- tulpa_mesh(cbind(c0[1] + r0 * cos(a0), c0[2] + r0 * sin(a0)),
                     boundary = disc, max_edge = 5.2)
  V <- mesh$vertices; Tri <- mesh$triangles
  # Heights taper to zero at the rim so the disc's outline stays the same
  # ellipse at every angle of the turn.
  r <- sqrt((V[, 1] - c0[1])^2 + (V[, 2] - c0[2])^2) / rad
  P <- cbind(V[, 1] - c0[1], V[, 2] - c0[2],
             (height(V[, 1], V[, 2]) - 94) * 0.15 * (1 - pmin(r, 1)^3))

  k <- 400 / rad; cy <- 200; el <- 36 * pi / 180
  nfr <- 18; dur <- 40
  L <- c(-0.75, 0.30, 0.55); L <- L / sqrt(sum(L^2))
  blue <- ramp("#173A57", "#D6E5F1", levels = 16)
  frames <- lapply((0:nfr) / nfr * 2 * pi, function(t) {
    M <- rot_x(-(pi / 2 - el)) %*% rot_z(t)
    W <- P %*% t(M)
    a <- W[Tri[, 1], ]; b <- W[Tri[, 2], ]; c <- W[Tri[, 3], ]
    n <- cross_rows(b - a, c - a)
    n <- n * sign(as.vector(n %*% (M %*% c(0, 0, 1))))
    n <- n / sqrt(rowSums(n^2))
    front <- n[, 3] > 0
    sx <- function(p) CX + k * p[, 1]; sy <- function(p) cy - k * p[, 2]
    xy <- cbind(sx(a), sy(a), sx(b), sy(b), sx(c), sy(c))
    cen <- (a + b + c) / 3
    xy[!front, ] <- cbind(sx(cen), sy(cen))[!front, c(1, 2, 1, 2, 1, 2)]
    list(d = tri_d(xy), fill = blue(0.12 + 0.88 * pmax(0, as.vector(n %*% L))),
         depth = cen[, 3])
  })
  ord <- order(Reduce(`+`, lapply(frames, `[[`, "depth")))
  dm <- sapply(frames, `[[`, "d")[ord, ]
  fm <- sapply(frames, `[[`, "fill")[ord, ]
  moving <- sprintf(paste0('<path d="%s" fill="%s"><animate attributeName="d" values="%s" ',
                           'dur="%ds" repeatCount="indefinite"/><animate attributeName="fill" ',
                           'values="%s" dur="%ds" repeatCount="indefinite"/></path>'),
                    dm[, 1], fm[, 1], apply(dm, 1, paste, collapse = ";"), dur,
                    apply(fm, 1, paste, collapse = ";"), dur)
  still <- sprintf('<path d="%s" fill="%s"/>', dm[, 1], fm[, 1])
  cat(sprintf("spin: %d faces\n", nrow(Tri)))
  attrs <- sprintf('stroke="%s" stroke-width="1.3" stroke-linejoin="round"', pal$paper)
  body <- paste0(
    '<g mask="url(#fade)">',
    '<g class="moving" ', attrs, '>', paste(moving, collapse = ""), '</g>',
    '<g class="still" ', attrs, '>', paste(still, collapse = ""), '</g>',
    '</g>')
  svg_doc(body, defs = fade_mask("fade", 350, 418))
}

# The relief's view and fixed sun, with the heights swelling and sinking: a
# wave runs once across the map per cycle and scales each vertex's height
# above or below the mean, so peaks and valleys rise and fall in turn.
proto_swell <- function(amp = 0.45, nfr = 10, dur = 24) {
  Z <- datasets::volcano
  nx <- nrow(Z); ny <- ncol(Z)
  rect <- st_sfc(st_polygon(list(rbind(c(1, 1), c(nx, 1), c(nx, ny), c(1, ny), c(1, 1)))))
  set.seed(5)
  mesh <- tulpa_mesh(cbind(runif(30, 3, nx - 3), runif(30, 3, ny - 3)),
                     boundary = rect, max_edge = 5.8)
  V <- mesh$vertices; Tri <- mesh$triangles
  used <- sort(unique(as.vector(Tri)))
  h0 <- volcano_height(V[, 1], V[, 2]) - mean(Z)
  zx <- 0.2
  phase <- 2 * pi * ((V[, 1] - 1) / (nx - 1) * 0.8 + (V[, 2] - 1) / (ny - 1) * 0.5)
  P0 <- cbind(V[, 1] - (nx + 1) / 2, V[, 2] - (ny + 1) / 2, h0 * zx)

  width <- 640; top <- -20; bottom <- 425
  project <- function(el) {
    M <- rot_x(-(pi / 2 - el)) %*% rot_z(pi / 2)
    W <- P0[used, ] %*% t(M)
    sc <- width / diff(range(W[, 1]))
    list(M = M, W = W, sc = sc, h = sc * diff(range(W[, 2])))
  }
  el <- uniroot(function(e) project(e)$h - (bottom - top), c(0.1, 1.4))$root
  pr <- project(el); M <- pr$M; sc <- pr$sc
  x_off <- CX - sc * mean(range(pr$W[, 1])); y_top <- max(pr$W[, 2])

  sun_el <- 50 * pi / 180; sun_az <- 0.75 * pi
  L <- c(cos(sun_el) * cos(sun_az), cos(sun_el) * sin(sun_az), sin(sun_el))
  blue <- ramp("#173A57", "#D6E5F1", levels = 16)
  frames <- lapply((0:nfr) / nfr * 2 * pi, function(t) {
    P <- P0; P[, 3] <- P0[, 3] * (1 + amp * sin(phase - t))
    W <- P %*% t(M)
    sx <- x_off + sc * W[, 1]; sy <- top + sc * (y_top - W[, 2])
    a <- P[Tri[, 1], ]; b <- P[Tri[, 2], ]; c <- P[Tri[, 3], ]
    n <- cross_rows(b - a, c - a); n <- n * sign(n[, 3]); n <- n / sqrt(rowSums(n^2))
    xy <- cbind(sx[Tri[, 1]], sy[Tri[, 1]], sx[Tri[, 2]], sy[Tri[, 2]], sx[Tri[, 3]], sy[Tri[, 3]])
    list(d = tri_d(xy), fill = blue(0.15 + 0.85 * pmax(0, as.vector(n %*% L))),
         depth = (W[Tri[, 1], 3] + W[Tri[, 2], 3] + W[Tri[, 3], 3]) / 3, xy = xy)
  })
  xs <- do.call(cbind, lapply(frames, function(f) f$xy[, c(1, 3, 5)]))
  ys <- do.call(cbind, lapply(frames, function(f) f$xy[, c(2, 4, 6)]))
  on_screen <- apply(xs, 1, max) > -10 & apply(xs, 1, min) < 530 & apply(ys, 1, min) < 430
  ord <- order(Reduce(`+`, lapply(frames, `[[`, "depth")))
  ord <- ord[on_screen[ord]]
  dm <- sapply(frames, `[[`, "d")[ord, ]
  fm <- sapply(frames, `[[`, "fill")[ord, ]
  moving <- sprintf(paste0('<path d="%s" fill="%s"><animate attributeName="d" values="%s" ',
                           'dur="%ds" repeatCount="indefinite"/><animate attributeName="fill" ',
                           'values="%s" dur="%ds" repeatCount="indefinite"/></path>'),
                    dm[, 1], fm[, 1], apply(dm, 1, paste, collapse = ";"), dur,
                    apply(fm, 1, paste, collapse = ";"), dur)
  still <- sprintf('<path d="%s" fill="%s"/>', dm[, 1], fm[, 1])
  cat(sprintf("swell: %d faces drawn, elevation %.1f deg, top y %.0f..%.0f\n", length(ord),
              el * 180 / pi, min(ys[ord, ]), max(apply(ys[ord, ], 2, min))))
  attrs <- sprintf('stroke="%s" stroke-width="1.3" stroke-linejoin="round"', pal$paper)
  body <- paste0('<g mask="url(#fade)">',
                 '<g class="moving" ', attrs, '>', paste(moving, collapse = ""), '</g>',
                 '<g class="still" ', attrs, '>', paste(still, collapse = ""), '</g></g>')
  svg_doc(body, defs = fade_mask("fade", 345, 415))
}

# The swell with a smaller height change and a slower cycle.
proto_calm <- function() proto_swell(amp = 0.18, nfr = 16, dur = 44)

# The calm swell with a smaller height change still and a slower cycle.
proto_faint <- function() proto_swell(amp = 0.08, nfr = 16, dur = 60)

protos <- commandArgs(trailingOnly = TRUE)
if (!length(protos)) {
  protos <- c("lattice", "geodesic", "coast", "shaded", "terrain", "globe", "relief", "spin", "swell",
              "calm", "faint")
}
for (nm in protos) {
  svg <- get(paste0("proto_", nm))()
  f <- file.path(out_dir, paste0(nm, ".svg"))
  writeLines(svg, f, useBytes = TRUE)
  cat(sprintf("%-9s %6.1f KB  Inf/NaN: %d\n", nm, file.size(f) / 1024,
              lengths(regmatches(svg, gregexpr("Inf|NaN", svg)))))
}
