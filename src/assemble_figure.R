# Assemble a multi-panel figure in code (replaces placing panel PDFs in Inkscape/Affinity).
# Copied from the IF repository (fig5-micro.qmd), where it builds Figure 5 and S12/S13.
#
# Usage in a figure page:
#   fig5_panels <- list()
#   ... in each panel chunk:  fig5_panels$a <- store_panel(p)
#   ... final chunk:          assemble_figure(fig5_panels, layout, letters, width, height, pdf_file, png_file)
# Panels are drawn at their own size (w x h in) and scaled as a whole, text included.

# draw_panel(x): draws a ggplot/patchwork, a ComplexHeatmap object or a grob into the current
# viewport (no new page), as its panel chunk printed it to the panel PDF
draw_panel <- function(x) {
  if (inherits(x, c("Heatmap", "HeatmapList"))) ComplexHeatmap::draw(x, newpage = FALSE)
  else if (inherits(x, c("gtable", "grob"))) grid::grid.draw(x)
  else print(x, newpage = FALSE)
}

# store_panel(obj, draw): keeps a copy of obj (later chunks reuse p/plot) and returns a function
# that draws it into the current viewport (no new page)
store_panel <- function(obj, draw = draw_panel) {
  force(obj); force(draw)
  function() draw(obj)
}
# a grob that draws a stored panel, so assemble_figure() can scale it as a grid group
panel_grob <- function(draw_fun) grid::gTree(draw_fun = draw_fun, cl = "assembled_panel")
registerS3method("drawDetails", "assembled_panel", function(x, recording) x$draw_fun(),
                 envir = asNamespace("grid"))

# assemble_figure(): puts stored panels on one page (width x height mm) and writes a PDF and a 600 dpi PNG.
# layout: one row per panel: x, y = top-left corner (mm from the top-left of the page); w, h = size the panel
#   is drawn at (in); scale = drawn size relative to that. letters: label, x, y = left end of the baseline (mm).
# Each panel is drawn at w x h and then scaled as a whole (text included), like placing its PDF in Inkscape.
# text (optional): extra page text, e.g. a title next to a panel letter: label, x, y (as letters), size (pt), fontface.
assemble_figure <- function(panels, layout, letters, width, height, pdf_file, png_file, letter_size = 12,
                            text = NULL) {
  stopifnot(all(layout$panel %in% names(panels)))
  draw_page <- function() {
    grid::grid.newpage()
    for (i in seq_len(nrow(layout))) {
      l <- layout[i, ]
      nm <- paste0("panel_", l$panel)
      # define the panel as a group at its own size, inside the page (groups are clipped to the page) ...
      grid::pushViewport(grid::viewport(x = 0, y = 0, just = c("left", "bottom"),
                                        width = grid::unit(l$w, "in"), height = grid::unit(l$h, "in")))
      grid::grid.define(panel_grob(panels[[l$panel]]), name = nm, coords = FALSE) # coords: not needed, and not computable for panel_grob
      grid::popViewport()
      # ... and draw it in a viewport scaled by l$scale: grid.use scales and moves it from one viewport to the
      # other, matching their justification points, so both are justified bottom-left
      grid::pushViewport(grid::viewport(x = grid::unit(l$x, "mm"),
                                        y = grid::unit(height - l$y - l$h * 25.4 * l$scale, "mm"),
                                        just = c("left", "bottom"),
                                        width = grid::unit(l$w * l$scale, "in"), height = grid::unit(l$h * l$scale, "in")))
      grid::grid.use(nm)
      grid::popViewport()
    }
    grid::grid.text(letters$label, x = grid::unit(letters$x, "mm"), y = grid::unit(height - letters$y, "mm"),
                    just = c("left", "bottom"), gp = grid::gpar(fontsize = letter_size, fontface = "bold"))
    if (!is.null(text)) {
      grid::grid.text(text$label, x = grid::unit(text$x, "mm"), y = grid::unit(height - text$y, "mm"),
                      just = c("left", "bottom"), gp = grid::gpar(fontsize = text$size, fontface = text$fontface))
    }
  }
  grDevices::cairo_pdf(pdf_file, width = width / 25.4, height = height / 25.4)
  draw_page()
  grDevices::dev.off()
  grDevices::png(png_file, width = width, height = height, units = "mm", res = 600, type = "cairo")
  draw_page()
  grDevices::dev.off()
  invisible(NULL)
}
