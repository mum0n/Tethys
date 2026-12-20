# colors.R
# Named colour ramps, palette resolution, and scalar-to-colour mapping.
#
# Palettes are anchor hex colours expanded with grDevices::colorRampPalette.

.PALETTE_ANCHORS = list(
  viridis = c("#440154", "#3b528b", "#21918c", "#5ec962", "#fde725"),
  plasma = c("#0d0887", "#7e03a8", "#cc4778", "#f89441", "#f0f921"),
  inferno = c("#000004", "#420a68", "#932667", "#dd513a", "#fca50a", "#fcffa4"),
  magma = c("#000004", "#3b0f70", "#8c2981", "#de4968", "#fe9f6d", "#fcfdbf"),
  cividis = c("#00224e", "#123570", "#3b496c", "#575d6d", "#707173",
              "#8a8678", "#a59c74", "#c3b369", "#e1cc55", "#fee838"),
  turbo = c("#30123b", "#4145ab", "#4675ed", "#39a2fc", "#1bcfd4",
            "#24eca6", "#61fc6c", "#a4fc3b", "#d1e834", "#f3c63a",
            "#fe9b2d", "#f36315", "#d93806", "#b11901", "#7a0402"),
  RdBu = c("#67001f", "#d6604d", "#fddbc7", "#f7f7f7", "#d1e5f0",
           "#4393c3", "#053061"),
  Blues = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
  YlOrRd = c("#ffffcc", "#ffeda0", "#feb24c", "#f03b20", "#bd0026"),
  haline = c("#291d7c", "#2c5a8c", "#3b9e8c", "#8fd07f", "#f5f5b5"),
  thermal = c("#042333", "#593d9c", "#c33c7b", "#f66c3c", "#f9d057", "#fff6d1"),
  balance = c("#181c43", "#2c4a8a", "#6b9ac4", "#f7f7f7", "#c47c6b",
              "#8a2c2c", "#431818"),
  rainbow = c("#6e40aa", "#f05a71", "#ff8c38", "#d1d945", "#5fbf77",
              "#3fb9b9", "#4c6edb")
)

#' Resolve a colour scheme name to a hex ramp.
#'
#' A character vector of length greater than one is used as a palette
#' directly. A single string is first matched against the named palettes,
#' then interpreted as an R colour (a one-colour palette), and only an
#' unknown name falls back to viridis, as the Julia implementation does for
#' an unknown colour-scheme symbol.
#'
#' @param cmap Palette name, or a character vector of colours.
#' @param n Number of colours to generate.
#' @return Character vector of hex colours.
#' @export
get_cscheme = function(cmap, n = 256) {
  if (is.character(cmap) && length(cmap) > 1) {
    return(cmap)
  }
  key = if (is.character(cmap) && length(cmap) == 1) cmap else "viridis"
  anchors = .PALETTE_ANCHORS[[key]]
  if (!is.null(anchors)) {
    return(grDevices::colorRampPalette(anchors)(n))
  }
  if (is.character(cmap) && length(cmap) == 1) {
    single = tryCatch(grDevices::col2rgb(key), error = function(e) NULL)
    if (!is.null(single)) {
      return(rep(grDevices::rgb(single[1, 1], single[2, 1], single[3, 1],
                               maxColorValue = 255), n))
    }
  }
  grDevices::colorRampPalette(.PALETTE_ANCHORS[["viridis"]])(n)
}

#' Map a scalar to a colour in a ramp.
#'
#' The index into the ramp uses round-half-to-even, matching
#' `_map_val_to_hex` in the Julia implementation. Non-finite values return
#' slate gray (`#64748b`). Values outside `[vmin, vmax]` take the endpoint
#' colours for display only.
#' @export
map_color_from_range = function(cscheme, v, vmin, vmax) {
  if (!is.character(cscheme) || length(cscheme) == 0) {
    stop("cscheme must be a non-empty character vector of colours")
  }
  if (!is.numeric(v) || length(v) != 1) {
    stop("v must be a single numeric value")
  }
  if (!is.finite(v)) {
    return("#64748b")
  }
  if (!is.finite(vmin) || !is.finite(vmax)) {
    stop(sprintf("vmin and vmax must be finite, got (%s, %s)", vmin, vmax))
  }
  n = length(cscheme)
  if (n == 1) {
    return(cscheme[1])
  }
  denom = vmax - vmin
  t = if (abs(denom) <= 1e-12) {
    0.5
  } else if (v < vmin) {
    0.0
  } else if (v > vmax) {
    1.0
  } else {
    (v - vmin) / denom
  }
  idx = 1L + round(t * (n - 1L))
  cscheme[max(1L, min(n, idx))]
}

#' Convert hex colours to an RGB matrix (rows are colours, columns R/G/B).
#' @export
hex_to_rgb = function(hex) {
  t(grDevices::col2rgb(hex)) / 255
}

#' Convert R/G/B values in [0, 1] to hex.
#'
#' All three components must have the same length and lie in `[0, 1]`;
#' out-of-range or non-finite values raise an error, as in the Julia
#' implementation.
#' @export
rgb_to_hex = function(r, g, b) {
  if (!is.numeric(r) || !is.numeric(g) || !is.numeric(b)) {
    stop("r, g, and b must be numeric")
  }
  if (length(r) != length(g) || length(r) != length(b)) {
    stop(sprintf("r, g, and b must have equal lengths, got (%d, %d, %d)",
                 length(r), length(g), length(b)))
  }
  bad = !is.finite(r) | !is.finite(g) | !is.finite(b) |
    r < 0 | r > 1 | g < 0 | g > 1 | b < 0 | b > 1
  if (any(bad)) {
    i = which(bad)[1]
    stop(sprintf(
      "RGB components must be finite and bounded in [0, 1], got (%s, %s, %s) at position %d",
      r[i], g[i], b[i], i))
  }
  grDevices::rgb(r, g, b)
}
