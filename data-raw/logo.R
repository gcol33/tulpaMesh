# tulpaMesh logo: tulpa_mesh() on R's volcano heights (Maunga Whau), seen from
# the front under a fixed sun. A slow wave crosses the map once per cycle and
# scales each vertex's height above or below the mean, so peaks and valleys
# rise and fall in turn; the facets keep their shape count, the shading follows.
# Writes man/figures/logo.svg. Run from the package root: Rscript data-raw/logo.R

suppressMessages(devtools::load_all(quiet = TRUE))
suppressMessages(library(sf))

CX <- 260; CY <- 300
pal <- list(border = "#2B3A4A", paper = "#F5F6F8", name = "#2E6F9E")

amp <- 0.18
n_frames <- 16
dur <- 44

hex_poly <- function(r) {
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.2f,%.2f", CX + r * cos(a), CY + r * sin(a)), collapse = " ")
}

num <- function(x) {
  s <- formatC(round(x), format = "d")
  s[s == "-0"] <- "0"
  s
}

ramp <- function(dark, bright, levels) {
  f <- grDevices::colorRamp(c(dark, bright))
  function(s) {
    s <- round(pmin(pmax(s, 0), 1) * (levels - 1)) / (levels - 1)
    grDevices::rgb(f(s), maxColorValue = 255)
  }
}

cross_rows <- function(a, b) {
  cbind(a[, 2] * b[, 3] - a[, 3] * b[, 2], a[, 3] * b[, 1] - a[, 1] * b[, 3],
        a[, 1] * b[, 2] - a[, 2] * b[, 1])
}

rot_x <- function(a) matrix(c(1, 0, 0, 0, cos(a), sin(a), 0, -sin(a), cos(a)), 3)
rot_z <- function(a) matrix(c(cos(a), sin(a), 0, -sin(a), cos(a), 0, 0, 0, 1), 3)

# Bilinear interpolation of R's volcano heights at grid coordinates (x, y).
volcano_height <- function(x, y) {
  Z <- datasets::volcano
  i <- pmin(pmax(x, 1), nrow(Z) - 1e-9); j <- pmin(pmax(y, 1), ncol(Z) - 1e-9)
  i0 <- floor(i); j0 <- floor(j); di <- i - i0; dj <- j - j0
  Z[cbind(i0, j0)] * (1 - di) * (1 - dj) + Z[cbind(i0 + 1, j0)] * di * (1 - dj) +
    Z[cbind(i0, j0 + 1)] * (1 - di) * dj + Z[cbind(i0 + 1, j0 + 1)] * di * dj
}

# Triangle paths in relative form, rounded to whole units first so the three
# corners land on the same pixels as an absolute path would.
tri_d <- function(xy) {
  r <- round(xy)
  sprintf("M%s,%sl%s,%s %s,%sz", num(r[, 1]), num(r[, 2]), num(r[, 3] - r[, 1]),
          num(r[, 4] - r[, 2]), num(r[, 5] - r[, 3]), num(r[, 6] - r[, 4]))
}

fade_mask <- function(id, y_from, y_to) {
  paste0(
    '<linearGradient id="', id, 'g" gradientUnits="userSpaceOnUse" x1="0" y1="',
    y_from, '" x2="0" y2="', y_to, '"><stop offset="0" stop-color="#fff"/>',
    '<stop offset="1" stop-color="#000"/></linearGradient>',
    '<mask id="', id, '" maskUnits="userSpaceOnUse" x="0" y="0" width="520" height="600">',
    '<rect width="520" height="600" fill="url(#', id, 'g)"/></mask>')
}

name_text <- paste0(
  '<text x="260" y="462" text-anchor="middle" ',
  'font-family="Georgia, \'Times New Roman\', serif" font-weight="bold" ',
  'font-style="italic" font-size="68" fill="', pal$name, '" stroke="',
  pal$paper, '" stroke-width="9" stroke-linejoin="round" ',
  'paint-order="stroke">tulpaMesh</text>')

svg_doc <- function(body, defs) {
  paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600" role="img" ',
    'aria-label="tulpaMesh logo"><title>tulpaMesh logo</title><style>',
    '.still{display:none}',
    '@media (prefers-reduced-motion: reduce){.moving{display:none}',
    '.still{display:inline}}</style>',
    '<defs><clipPath id="hex"><polygon points="', hex_poly(288), '"/></clipPath>',
    defs, '</defs>',
    '<polygon points="', hex_poly(288), '" fill="', pal$paper, '"/>',
    '<g clip-path="url(#hex)">', body, '</g>', name_text,
    '<polygon points="', hex_poly(291), '" fill="none" stroke="', pal$border,
    '" stroke-width="18" stroke-linejoin="round"/></svg>')
}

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

# Elevation chosen so the projected map spans y = top..bottom at full width.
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
frames <- lapply((0:n_frames) / n_frames * 2 * pi, function(t) {
  P <- P0; P[, 3] <- P0[, 3] * (1 + amp * sin(phase - t))
  W <- P %*% t(M)
  sx <- x_off + sc * W[, 1]; sy <- top + sc * (y_top - W[, 2])
  a <- P[Tri[, 1], ]; b <- P[Tri[, 2], ]; c <- P[Tri[, 3], ]
  n <- cross_rows(b - a, c - a); n <- n * sign(n[, 3]); n <- n / sqrt(rowSums(n^2))
  xy <- cbind(sx[Tri[, 1]], sy[Tri[, 1]], sx[Tri[, 2]], sy[Tri[, 2]], sx[Tri[, 3]], sy[Tri[, 3]])
  list(d = tri_d(xy), fill = blue(0.15 + 0.85 * pmax(0, as.vector(n %*% L))),
       depth = (W[Tri[, 1], 3] + W[Tri[, 2], 3] + W[Tri[, 3], 3]) / 3, xy = xy)
})

# Faces outside the hex in every frame are dropped; the rest are painted back
# to front by their depth averaged over the cycle.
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
attrs <- sprintf('stroke="%s" stroke-width="1.3" stroke-linejoin="round"', pal$paper)
body <- paste0('<g mask="url(#fade)">',
               '<g class="moving" ', attrs, '>', paste(moving, collapse = ""), '</g>',
               '<g class="still" ', attrs, '>', paste(still, collapse = ""), '</g></g>')
svg <- svg_doc(body, defs = fade_mask("fade", 345, 415))

f <- "man/figures/logo.svg"
dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
writeLines(svg, f, useBytes = TRUE)
cat(sprintf("logo: %d faces, %.1f KB, Inf/NaN: %d\n", length(ord), file.size(f) / 1024,
            lengths(regmatches(svg, gregexpr("Inf|NaN", svg)))))
