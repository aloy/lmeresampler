#' @title Bootstrap Completion
#'
#' @description
#' Finishes the bootstrap process and makes the output readable.
#'
#' @details
#' This function is given \code{model, tstar, B, .f} and uses them to complete
#' the bootstrap process. They are then structured into a list for output and returned.
#'
#' @param tstar The tstar being passed in
#' @inheritParams bootstrap
#'
#' @return list
#' @keywords internal
#' @noRd
.bootstrap.completion <- function(model, tstar, B, .f, type = type, warnings) {
  t0 <- .f(model)

  nsim <- length(tstar)

  # tstar <- do.call("cbind", tstar) # Can these be nested?
  # row.names(tstar) <- names(t0)

  # if((nfail <- sum(bad.runs <- apply(is.na(tstar), 2, all))) > 0) {
  #   warning("some bootstrap runs failed (", nfail, "/", nsim, ")")
  #   fail.msgs <- purrr::map_chr(tstar[bad.runs], .f = attr, FUN.VALUE = character(1),
  #                               "fail.msgs")
  # } else fail.msgs <- NULL

  # prep for stats df

  observed <- t0

  if (!is.numeric(t0) && !is.data.frame(t0)) {
    stop(
      "'.f' must return a numeric vector or a data frame, not an object of class '",
      class(t0)[1],
      "'",
      if (inherits(model, "glmmTMB")) {
        "\n(for glmmTMB fixed effects use e.g. '.f = function(m) fixef(m)$cond')"
      },
      call. = FALSE
    )
  }

  if (all(vapply(tstar, is.character, logical(1)))) {
    stop(
      "all bootstrap refits failed; first error: ",
      attr(tstar[[1]], "factory-error"),
      call. = FALSE
    )
  }

  if (is.numeric(t0)) {
    if (length(t0) == 1) {
      tstar <- tstar[vapply(tstar, is.numeric, FUN.VALUE = logical(1))]
      replicates <- unlist(tstar)
      rep.mean <- mean(replicates)
      se <- sd(replicates)
      bias <- rep.mean - observed
      stats <- dplyr::tibble(observed, rep.mean, se, bias)
    } else {
      # Check for names
      if (type == "reb2") {
        nms <- names(tstar)
      } else {
        nms <- unlist(lapply(tstar, names))
      }

      if (is.null(nms)) {
        warning(
          "Lists of unnamed vectors are converted to data frames.\nPlease create named vectors in .f() if this is not the desired behavior.",
          call. = FALSE
        )
      }

      tstar <- tstar[vapply(tstar, is.numeric, FUN.VALUE = logical(1))]
      replicates <- dplyr::bind_rows(tstar)
      rep.mean <- colMeans(replicates)
      se <- unlist(purrr::map(replicates, sd))
      bias <- rep.mean - observed
      stats <- dplyr::tibble(term = names(t0), observed, rep.mean, se, bias)
    }
  } else {
    if (is.data.frame(t0)) {
      ok <- vapply(tstar, is.data.frame, FUN.VALUE = logical(1))
      tstar <- tstar[ok]
      .ids <- rep(unname(which(ok)), times = vapply(tstar, nrow, FUN.VALUE = 0L))
      replicates <- dplyr::bind_rows(tstar) %>% dplyr::mutate(.n = .ids)
    }
    stats <- NULL
  }

  if (inherits(model, "lme")) {
    data <- model$data
  } else {
    data <- model.frame(model)
  }

  RES <- structure(
    list(
      observed = observed,
      model = model,
      .f = .f,
      replicates = replicates,
      stats = stats,
      B = B,
      data = data,
      seed = .Random.seed,
      type = type,
      call = match.call(),
      message = warnings$message,
      warning = warnings$warning,
      error = warnings$error
    ),
    class = "lmeresamp"
  )

  # attr(RES,"bootFail") <- nfail
  # attr(RES,"boot.fail.msgs") <- fail.msgs
  return(RES)
}
