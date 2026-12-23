#' @param origin A positive integer or character name representing transient state
#' \eqn{\mathit{i}}. Corresponds to row \eqn{\mathit{i}} of matrix \eqn{\mathbf{P}}
#' in the \code{\link{samc-class}} object. When paired with the \code{dest}
#' parameter, multiple values may be provided as a vector. For correlated
#' random-walk (CRW) models, an origin given this way has no specific heading:
#' the headings out of the cell are weighted by the normalized transition values
#' out of the cell. To start with a specific heading, provide a two-column matrix
#' with one row per origin: the cell number in the first column and the heading
#' in the second. The heading is the direction of the first move out of the cell,
#' numbered in the order N, W, E, S (1 to 4) for 4 directions, or NW, N, NE, W, E,
#' SW, S, SE (1 to 8) for 8 directions. The cell must have a move in that heading.
#' When a matrix is paired with the \code{dest} parameter, \code{dest} must have
#' one value for each row of the matrix.
