#' Build Moderators for Suspected Local Dependence
#'
#' Turns groups of items suspected of local dependence into the dummy-coded
#' moderators used by \code{\link{castaneda_q3_model}}, with one row per item
#' pair in the order the model expects.
#'
#' @details
#' A pair is coded 1 on a group's moderator when both of its items belong to that
#' group, and 0 otherwise.
#'
#' The rows follow the upper triangle of the Q3 matrix read column by column, as
#' in \code{q3[upper.tri(q3)]}: (1,2), (1,3), (2,3), (1,4), and so on.
#'
#' With \code{structure = "complex"}, indicators for the involvement of each item
#' except the last are added. These absorb the dependence among Q3 values that
#' share an item. They are needed for a fixed-effect model; Castaneda (2017)
#' recommends the simple structure with a random-effects model.
#'
#' @param groups A list of item groups, or a single vector for one group. Items
#'   can be given by position or by name. The names of the list become the names
#'   of the moderators.
#' @param items The number of items, or a character vector of all item names in
#'   the order in which they appear in the Q3 matrix.
#' @param structure Either \code{"simple"} (the group moderators only) or
#'   \code{"complex"} (also add the item indicators).
#' @return A numeric matrix with one row per item pair and one column per
#'   moderator.
#' @references
#' Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
#' for local item dependence} (Doctoral dissertation, University of California,
#' Merced). \url{https://escholarship.org/uc/item/8ng907hx}
#' @examples
#' # Items 1, 2 and 3 of a five-item test are suspect
#' ld_moderators(c(1, 2, 3), items = 5)
#'
#' # Two groups, also modeling the involvement of each item
#' ld_moderators(list(passage1 = 1:2, passage2 = 3:5), items = 6,
#'               structure = "complex")
#' @export
ld_moderators <- function(groups, items, structure = c("simple", "complex")) {
  structure <- match.arg(structure)
  if (is.character(items)) {
    if (anyDuplicated(items)) stop("Item names must be unique.", call. = FALSE)
  } else if (is.numeric(items) && length(items) == 1L && !is.na(items) &&
             items >= 2 && items == round(items)) {
    items <- paste0("Item", seq_len(items))
  } else {
    stop("`items` must be the number of items (at least 2) or a vector of item names.",
         call. = FALSE)
  }
  J <- length(items)

  if (!is.list(groups)) groups <- list(LD = groups)
  if (!length(groups)) stop("`groups` must contain at least one group.", call. = FALSE)
  if (is.null(names(groups))) names(groups) <- rep("", length(groups))
  unnamed <- is.na(names(groups)) | names(groups) == ""
  names(groups)[unnamed] <- paste0("LD", seq_along(groups))[unnamed]
  if (anyDuplicated(names(groups))) stop("Group names must be unique.", call. = FALSE)

  pairs <- which(upper.tri(matrix(0, J, J)), arr.ind = TRUE)
  in_group <- lapply(names(groups), function(g) {
    id <- groups[[g]]
    idx <- if (is.character(id)) match(id, items) else id
    if (!is.numeric(idx) || !all(idx %in% seq_len(J))) {
      stop(sprintf("Group '%s' contains items that are not in the test.", g),
           call. = FALSE)
    }
    if (length(unique(idx)) < 2L) {
      stop(sprintf("Group '%s' must contain at least two different items.", g),
           call. = FALSE)
    }
    as.numeric(pairs[, 1L] %in% idx & pairs[, 2L] %in% idx)
  })
  X <- do.call(cbind, in_group)
  colnames(X) <- names(groups)

  if (structure == "complex") {
    involved <- lapply(seq_len(J - 1L), function(j) {
      as.numeric(pairs[, 1L] == j | pairs[, 2L] == j)
    })
    Z <- do.call(cbind, involved)
    colnames(Z) <- paste0("item_", items[-J])
    X <- cbind(X, Z)
  }
  rownames(X) <- paste(items[pairs[, 1L]], items[pairs[, 2L]], sep = ":")
  X
}
