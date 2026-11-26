#' fb_set_label
#'
#' fb_set_label add the correspondence between integer levels and the text
#' labels for the specified column/marker name of the expression slot. This
#' marker contains the integer level assigned to each row/cell.
#'
#' @param fb a flowBunch.
#' @param col the column/marker name of the expression slot that contains the
#'   integer level assigned to each row/cell.
#' @param df a data frame that contains the integer levels and the corresponding
#'   text labels.
#' @param level the name of column that holds the integer levels.
#' @param label the name of column that holds the text labels.
#'
#' @return the updated flowBunch.
#' @export
#'
#' @examples
#' # None
#'
fb_set_label <- function(
    fb,
    col,
    df,
    level = "level",
    label = "label"
) {
  # FIXME: col %in% fb@panel$fcs_colname
  # FIXME: remove correspondence before adding
  my_label <- fb@label
  my_label <- rbind(fb@label, data.frame(
    fcs_colname = col,
    level = df[,level],
    label = df[,label]
  ))
  fb@label <- my_label
  return(fb)
}
