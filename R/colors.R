#' Various palettes
#'
#' @param pal string specify the palette.
#' @param ncol integer number of colors for gradient color map.
#'
#' @examples
#' color_palette("robinson30")
#'
#' @export
color_palette <- function(
  pal = c("robinson30", "belkina", "BuYlRd2", "BuYlRd3"),
  ncol = 32
)
{
  pal <- match.arg(pal)
  color_pal <- switch(
    pal,
    # Robinson 30 colors from F1000 paper
    robinson30 = c(
      "#DC050C", "#FB8072", "#1965B0", "#7BAFDE", "#882E72", "#B17BA6", "#FF7F00",
      "#FDB462", "#E7298A", "#E78AC3", "#33A02C", "#B2DF8A", "#55A1B1", "#8DD3C7",
      "#A6761D", "#E6AB02", "#7570B3", "#BEAED4", "#666666", "#999999", "#aa8282",
      "#d4b7b7", "#8600bf", "#ba5ce3", "#808000", "#aeae5c", "#1e90ff", "#00bfff",
      "#56ff0d", "#ffff00"),
    # Belkina colors from optSNE paper
    belkina = c(
      "#AC5600", "#021FAC", "#FF2500", "#FF8686", "#00CCFF", "#FF7F00", "#49FBA4",
      "#005800", "#CC9999", "#992CCC", "#009999", "#FFFB01", "#FF48FF", "#000000",
      "#B3B3B3", "#D6246B", "#FFC386", "#824100", "#AC1600", "#1833FF", "#006629",
      "#49FA47"
    ),
    BuYlRd2 = rev(toupper(c(
      "#d73027", "#f46d43", "#fdae61", "#fee090", "#ffffbf",
      "#e0f3f8", "#abd9e9", "#74add1", "#4575b4"))
    ),
    BuYlRd3 = c(
      "#323695", "#13A3F1", "#FFEECC","#FD8D3C", "#A51626"
    )
  )
  if (substring(pal, 1, 6) %in% c("BuYlRd"))
    color_pal <- grDevices::colorRampPalette(color_pal)(ncol)
  color_pal
}

#' Darken a color palette
#'
#' @param color a vector of colors to darken
#' @param factor double coefficient to darken the palette. If it is greater than 1, the colour is
#'   darker, if it is less, the colour is lighter.
#'
#' @references https://gist.github.com/Jfortin1/72ef064469d1703c6b30
#'
#' @examples
#' color_darken(c("red", "orange"))
#'
#' @export
#' @importFrom grDevices rgb col2rgb
color_darken <- function(color, factor=1.4){
  col <- grDevices::col2rgb(color)
  col <- pmin(col/factor, 255)
  col <- grDevices::rgb(t(col), maxColorValue=255)
  col
}
