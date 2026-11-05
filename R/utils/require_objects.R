# =============================================================================
# R/utils/require_objects.R - upstream object guards for the figure scripts
# =============================================================================
#
# The figure scripts reuse objects computed by the analysis sections; they do
# not recompute any model, bootstrap or test. Each one previously repeated the
# same three-statement guard, and four different ad-hoc restore idioms were in
# use. Both are consolidated here. Behaviour is unchanged: the same objects are
# checked, and restoration still reads the same saved files.
# =============================================================================

#' Stop with a single informative error if upstream objects are absent.
#'
#' @param ... object names, as character strings.
#' @param script name of the analysis script that produces them, for the
#'   error message.
require_objects <- function(..., script = NULL) {
  needed <- unlist(list(...), use.names = FALSE)
  stopifnot(is.character(needed), length(needed) > 0L)

  absent <- needed[!vapply(needed, exists, logical(1), inherits = TRUE)]

  if (length(absent)) {
    stop("Missing upstream objects: ", paste(absent, collapse = ", "),
         if (!is.null(script)) paste0("\nRun ", script, " first.") else "",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Restore one object from a saved .rds file if it is not already in scope.
#'
#' Returns the object. Used as `x <- restore_object("x", out_path("x.rds"))`
#' so that a figure can be drawn either immediately after the analysis or in a
#' fresh session.
#'
#' @param name object name, as a character string.
#' @param path .rds file written by the analysis section that creates it.
#' @param validate optional predicate; if it returns FALSE for an in-scope
#'   object, the object is reloaded from `path`.
restore_object <- function(name, path, validate = NULL) {
  stopifnot(is.character(name), length(name) == 1L,
            is.character(path), length(path) == 1L)

  if (exists(name, inherits = TRUE)) {
    obj <- get(name, inherits = TRUE)
    if (is.null(validate) || isTRUE(validate(obj))) return(obj)
  }

  if (!file.exists(path)) {
    stop("Cannot restore '", name, "': ", path, " does not exist.\n",
         "Run the analysis section that writes it, or see README.md.",
         call. = FALSE)
  }

  message("Restoring '", name, "' from ", basename(path))
  readRDS(path)
}
