#' Caterpillar Plot for Random Effects
#'
#' Creates a caterpillar (dot plot with error bars) to display random effects
#' from a gstudy object. Works with both lme4 and brms estimators, providing a
#' unified interface regardless of estimator used.
#'
#' @param x A gstudy object.
#' @param which Which random effect(s) to plot. If NULL (default), plots all
#'   random effects in a multi-panel plot. Can be a character vector of
#'   specific facet names, or a single facet name.
#' @param ci_level Confidence/credible interval level. Default is 0.95.
#' @param sort Logical; if TRUE (default), sort effects by estimate size.
#' @param colors Optional vector of two colors for points and error bars.
#' @param ncol Number of columns for multi-panel plot when which is NULL.
#'   Default is NULL (automatic layout).
#' @param ... Additional arguments (passed to ggplot2 theme functions).
#' @return A ggplot object (invisibly).
#' @export
#' @examples
#' # Fit a G-study with lme4 (default) using the brennan dataset
#' g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan
#' )
#'
#' # Plot all random effects
#' plot_ranef(g)
#'
#' # Plot only one specific random effect
#' plot_ranef(g, which = "Person")
#'
#' \donttest{
#' # Fit G-study with brms for Bayesian credible intervals
#' g_brms <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan,
#'   estimator = "brms",
#'   iter = 2000, cores = 4, refresh = 1000
#' )
#'
#' # Plot with brms (uses posterior credible intervals)
#' plot_ranef(g_brms)
#' }
plot_ranef <- function(x, which = NULL, ci_level = 0.95,
                       sort = TRUE, colors = NULL, ncol = NULL, ...) {
  UseMethod("plot_ranef")
}

#' @rdname plot_ranef
#' @export
plot_ranef.gstudy <- function(x, which = NULL, ci_level = 0.95,
                              sort = TRUE, colors = NULL, ncol = NULL, ...) {
  plot_ranef_impl(x, which = which, ci_level = ci_level, sort = sort,
                  colors = colors, ncol = ncol, ...)
}

#' @rdname plot_ranef
#' @export
plot_ranef.mgstudy <- function(x, which = NULL, ci_level = 0.95,
                               sort = TRUE, colors = NULL, ncol = NULL, ...) {
  plot_ranef_impl(x, which = which, ci_level = ci_level, sort = sort,
                  colors = colors, ncol = ncol, ...)
}

plot_ranef_impl <- function(x, which = NULL, ci_level = 0.95,
                            sort = TRUE, colors = NULL, ncol = NULL, ...) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  if (!inherits(x, "gstudy") && !inherits(x, "mgstudy")) {
    stop("x must be a gstudy or mgstudy object", call. = FALSE)
  }

  if (x$estimator == "aov") {
    message("Caterpillar plots are not available for the method of moments estimator.")
    return(invisible(NULL))
  }

  model <- x$model

  if (x$estimator == "lme4") {
    ranef_data <- prepare_ranef_lme4(model, ci_level = ci_level)
  } else if (x$estimator == "brms") {
    ranef_data <- prepare_ranef_brms(model, ci_level = ci_level)
  } else {
    stop("Unknown estimator: ", x$estimator, call. = FALSE)
  }

  if (is.null(ranef_data) || nrow(ranef_data) == 0) {
    message("No random effects to plot.")
    return(invisible(NULL))
  }

  available_facets <- unique(ranef_data$facet)

  if (!is.null(which)) {
    which <- match.arg(which, available_facets, several.ok = TRUE)
    ranef_data <- ranef_data[ranef_data$facet %in% which, , drop = FALSE]
  }

  if (nrow(ranef_data) == 0) {
    message("No random effects to plot.")
    return(invisible(NULL))
  }

  unique_params <- unique(ranef_data$parameter)
  has_multi_param <- length(unique_params) > 1
  if (has_multi_param) {
    param_label <- sub("_Intercept$", "", ranef_data$parameter)
    ranef_data$panel <- paste0(ranef_data$facet, " (", param_label, ")")
  } else {
    ranef_data$panel <- ranef_data$facet
  }

  # Build per-panel unique level keys so sorting occurs independently within each
  # panel and shared level labels across facets (e.g. "1", "2") never collide.
  sep_token <- "___FACET_SEP___"
  ranef_data$level_key <- paste0(ranef_data$panel, sep_token, ranef_data$level)
  panel_order <- unique(ranef_data$panel)
  ordered_keys <- character(0)
  for (pnl in panel_order) {
    sub_df <- ranef_data[ranef_data$panel == pnl, , drop = FALSE]
    if (sort) {
      sub_df <- sub_df[order(sub_df$estimate), , drop = FALSE]
    }
    ordered_keys <- c(ordered_keys, unique(sub_df$level_key))
  }
  ranef_data$level_key <- factor(ranef_data$level_key, levels = ordered_keys)

  if (is.null(colors)) {
    colors <- c("steelblue", "darkblue")
  }

  p <- ggplot2::ggplot(ranef_data, ggplot2::aes(x = .data$level_key, y = .data$estimate)) +
    ggplot2::geom_pointrange(
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
      color = colors[1],
      size = 0.5,
      fatten = 2
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    ggplot2::scale_x_discrete(labels = function(lbl) sub(paste0("^.*", sep_token), "", lbl)) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Caterpillar Plot of Random Effects",
      x = "Level",
      y = "Estimate"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "none",
      axis.text.y = ggplot2::element_text(size = 8),
      ...
    )

  n_panels <- length(panel_order)
  if (n_panels == 1) {
    if (!is.null(which) && length(which) == 1) {
      p <- p + ggplot2::labs(subtitle = paste("Facet:", panel_order[1]))
    }
  } else if (has_multi_param) {
    p <- p + ggplot2::facet_wrap(~panel, ncol = ncol, scales = "free_y")
  } else {
    p <- p + ggplot2::facet_wrap(~facet, ncol = ncol, scales = "free_y")
  }

  print(p)
  invisible(p)
}

prepare_ranef_lme4 <- function(model, ci_level = 0.95) {
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required.", call. = FALSE)
  }

  rr <- lme4::ranef(model, condVar = TRUE)

  if (length(rr) == 0) {
    return(NULL)
  }

  df_all <- lapply(names(rr), function(facet_name) {
    re_mat <- rr[[facet_name]]
    if (is.null(re_mat)) {
      return(NULL)
    }

    post_var <- attr(re_mat, "postVar")
    if (is.null(post_var)) {
      stop("Conditional variances not available. Ensure condVar = TRUE.",
        call. = FALSE)
    }

    n_params <- ncol(re_mat)
    # lme4 uses an array for joint terms and a list of arrays for separate
    # terms sharing a grouping factor. Both have one diagonal per level.
    blocks <- if (is.list(post_var)) post_var else list(post_var)
    diagonals <- unlist(lapply(blocks, function(block) {
      lapply(seq_len(dim(block)[1]), function(j) block[j, j, ])
    }), recursive = FALSE)
    conditional_variances <- do.call(cbind, diagonals)

    results <- lapply(seq_len(n_params), function(j) {
      estimates <- re_mat[, j]
      ses <- sqrt(pmax(conditional_variances[, j], 0))

      z <- qnorm(1 - (1 - ci_level) / 2)

      param_name <- colnames(re_mat)[j]

      data.frame(
        level = rownames(re_mat),
        estimate = estimates,
        lower = estimates - z * ses,
        upper = estimates + z * ses,
        facet = facet_name,
        parameter = param_name,
        stringsAsFactors = FALSE
      )
    })

    do.call(rbind, results)
  })

  df_all <- Filter(Negate(is.null), df_all)
  if (length(df_all) == 0) {
    return(NULL)
  }
  do.call(rbind, df_all)
}

prepare_ranef_brms <- function(model, ci_level = 0.95) {
  rr <- brms::ranef(model, summary = FALSE)

  if (length(rr) == 0) {
    return(NULL)
  }

  quantiles <- c((1 - ci_level) / 2, 1 - (1 - ci_level) / 2)

  df_all <- lapply(names(rr), function(facet_name) {
    re_array <- rr[[facet_name]]

    if (is.null(re_array) || length(dim(re_array)) < 3) {
      return(NULL)
    }

    dim_info <- dim(re_array)
    n_params <- dim_info[3]

    results <- lapply(seq_len(n_params), function(j) {
      level_names <- dimnames(re_array)[[2]]
      param_name <- dimnames(re_array)[[3]][j]

      estimate <- apply(re_array[, , j], 2, mean)
      lower <- apply(re_array[, , j], 2, quantile, probs = quantiles[1])
      upper <- apply(re_array[, , j], 2, quantile, probs = quantiles[2])

      data.frame(
        level = level_names,
        estimate = estimate,
        lower = lower,
        upper = upper,
        facet = facet_name,
        parameter = param_name,
        stringsAsFactors = FALSE
      )
    })

    do.call(rbind, results)
  })

  df_all <- Filter(Negate(is.null), df_all)
  if (length(df_all) == 0) {
    return(NULL)
  }
  do.call(rbind, df_all)
}
