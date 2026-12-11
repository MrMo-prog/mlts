
#' Plot results of mlts
#'
#' @param fit An object of class `mlts.fit`
#' @param type Type of plot.
#'             type = "fe" (Default)
#'                  Forest-plot of model coefficients.
#'             type = "re"
#'                  Plot of individual (random) effects
#'             type = "int"
#'                  Experimental: Plot within-level interactions.
#'             type = "re.cor"
#'                  Combined plot depicting the distribution of individual parameter
#'                  estimates (posterior summary statistics as provided by `bpe`), as
#'                  well as bivariate scatter plots.
#'             type = "cl_int"
#'                  Plot cross-level interactions between time-invariant covariates
#'                  and dynamic autoregressive or cross-lagged effects.
#'                  Five lines represent moderator values at the mean, +/- 1 SD,
#'                  and +/- 2 SD. For multigroup models, group-specific plots
#'                  are displayed with common axis scales for each interaction.
#' @param what Character. For `type = "fe"`, indicate which parameters should be
#' included in the plot by setting `what` to "all" (the default), or one (or multiple)
#' of "Fixed effect", "Random effect SD", "RE correlation", "Outcome prediction", "RE prediction",
#' "Item intercepts", "Loading", or "Measurement Error SD".
#' @param bpe The Bayesian point estimate is, by default, the median of the
#' posterior distribution (`bpe = "median"`). Set `bpe = "mean"` to use
#' the mean of the posterior distribution as point estimates.
#' @param sort_est Add parameter label for sorting of random effects.
#' @param xlab Title for the x axis.
#' @param ylab Title for the y axis.
#' @param facet_ncol Number of facet columns (see `ggplot2::facet_grid`).
#' @param dot_size numeric, size of the dots that indicate the point estimates.
#' @param dot_color character. indicating the color of the point estimates.
#' @param dot_shape numeric. shape of the dots that indicate the point estimates.
#' @param errorbar_color character. Color of error bars.
#' @param errorbar_width integer. Width of error bars.
#' @param add_true logical. If model was fitted with simulated data using `mlts_sim`,
#' true population parameter values can be plotted as reference by setting the argument ot `TRUE`.
#' @param true_color character. Color of points depicting true population parameter used in the data generation.
#' @param true_shape integer. Shape of points depicting true population parameter used in the data generation.
#' @param true_size integer. Size of points depicting true population parameter used in the data generation.
#' @param hide_xaxis_text logical. Hide x-axis text if set to `TRUE`.
#' @param par_labels character vector. User-specified labels for random effect parameters
#' can be specified.
#' @param labels_as_expressions logical. Should parameter names on plot labels be printed
#' as mathematical expressions? Defaults to `FALSE`. Still experimental.
#' @param ts_in Character. Name of the time-series variable for univariate models
#' (`q = 1`) when using `type = "cl_int"`. Required if the time-series name
#' cannot be retrieved from `fit$standata$y`. Defaults to `NULL`.
#' @details
#' For `type = "cl_int"`, plots are based on posterior means of the
#' population-level intercepts and cross-level regression coefficients,
#' regardless of the `bpe` argument.
#'
#' The lagged predictor is displayed over a range of +/- 2 pooled
#' within-person standard deviations. Moderator values are calculated
#' separately for each group using the covariate values supplied to Stan.
#' Other dynamic predictors and other moderators are held at zero,
#' and person-specific random deviations are excluded.
#'
#' The current implementation assumes first-order dynamic effects and
#' single-digit time-series indices. Credible intervals are not displayed.
#' @return Returns a `ggplot`-object .
#'
#' @export
#'
#' @examples
#' \donttest{
#' # build simple vector-autoregressive mlts model for two time-series variables
#' var_model <- mlts_model(q = 2)
#'
#' # fit model with (artificial) dataset ts_data
#' fit <- mlts_fit(
#'   model = var_model,
#'   data = ts_data,
#'   ts = c("Y1", "Y2"), # time-series variables
#'   id = "ID", # identifier variable
#'   time = "time",
#'   tinterval = 1 # interval for approximation of continuous-time dynamic model,
#' )
#'
#' # inspect model summary
#' mlts_plot(fit, type = "fe", what = "Fixed effect")
#' }
mlts_plot <- function(fit, type = c("fe", "re", "re.cor", "int", "cl_int"), bpe = c("median", "mean"),
                      what = c("all", "Fixed effect", "Random effect SD", "RE correlation",
                               "Outcome prediction", "RE prediction", "Item intercepts",
                               "Loading", "Measurement Error SD"),
                      combine = TRUE, sort_est = NULL, xlab = NULL, ylab = NULL, ts_in = NULL,
                      facet_ncol = 1, dot_size = 1, dot_color = "black", dot_shape = 1,
                      errorbar_color = "black", errorbar_width = 0.3,
                      add_true = FALSE, true_color = "red", true_shape = 22, true_size = 1,
                      hide_xaxis_text = TRUE,
                      par_labels = NULL, labels_as_expressions = FALSE){

  what <- match.arg(what, several.ok = TRUE)
  type <- match.arg(type)
  bpe <- match.arg(bpe)



  if(type == "fe"){ # fixed effect estimates
    if(bpe == "median"){
      fit$pop.pars.summary$bpe = fit$pop.pars.summary$`50%`
      xlab <- ifelse(!is.null(xlab), xlab, "Posterior Median (95% Credibility Interval)")
    } else {
      fit$pop.pars.summary$bpe = fit$pop.pars.summary$mean
      xlab <- ifelse(!is.null(xlab), xlab, "Posterior Mean (95% Credibility Interval)")
    }

    # extract data used for plotting
    p.data <- fit$pop.pars.summary
    # order fix effects
    p.data$Param <- factor(p.data$Param, levels = rev(unique(p.data$Param)))
    # add parameter type used for facets
    p.data$Param_type <- p.data$Type

    # subset data by what
    if(!("all" %in% what)){
      p.data <- p.data[p.data$Type %in% c(what),]
    }

    # order parameter type
    p.data$Param_type <- factor(p.data$Param_type, levels = c(
      "Fixed effect", "Random effect SD", "RE correlation",
      "Outcome prediction", "RE prediction",
      "Item intercepts", "Loading", "Measurement Error SD"
    ))



    # build general plot
    aes <- ggplot2::aes
    if(fit$standata$G == 1){
      P <- ggplot2::ggplot(data = p.data, aes(y = .data$Param, x = .data$bpe)) +
        ggplot2::geom_point(color = dot_color, size = dot_size, shape = dot_shape) +
        ggplot2::geom_errorbar(aes(xmin = .data$`2.5%`, xmax = .data$`97.5%`),
                               color = errorbar_color,
                               width = errorbar_width) +
        ggplot2::facet_wrap(~.data$Param_type, ncol = facet_ncol, scales = "free", shrink = TRUE) +
        ggplot2::labs(x = xlab, y = ylab) +
        ggplot2::scale_x_continuous(n.breaks = 8) +
        ggplot2::theme_bw()
    } else {
      p.data$group = factor(p.data$group, levels = 1:fit$standata$G, labels = fit$standata$group_lab)
      P <- ggplot2::ggplot(data = p.data, aes(y = .data$Param, x = .data$bpe, color = .data$group)) +
        ggplot2::geom_point(size = dot_size, shape = dot_shape,
                            position = ggplot2::position_dodge(width = 0.5)) +
        ggplot2::geom_errorbar(aes(xmin = .data$`2.5%`, xmax = .data$`97.5%`),
                               position = ggplot2::position_dodge(width = 0.5),
                               width = errorbar_width) +
        ggplot2::facet_wrap(~.data$Param_type, ncol = facet_ncol, scales = "free", shrink = TRUE) +
        ggplot2::labs(x = xlab, y = ylab) +
        ggplot2::scale_x_continuous(n.breaks = 8) +
        ggplot2::theme_bw()

    }


    # optional add true scores
    if(add_true == TRUE){
    P <- P + ggplot2::geom_point(aes(x = .data$true.val),
                                 color = true_color,
                                 shape = true_shape,
                                 size = true_size)
    }
  }

  # TODO: monitor_person_pars has to be set to TRUE, add a warning!
  if(type == "re"){ # random effect estimates
    if(is.null(nrow(fit$person.pars.summary))){
      stop("No individual (random) parameter results available. Model needs to be refitted with monitor.person.pars = TRUE in VARfit().")
    }
    xlab <- ifelse(!is.null(xlab), xlab, colnames(fit$person.pars.summary)[2])

    if(bpe == "median"){
      fit$person.pars.summary$bpe = fit$person.pars.summary$`50%`
      ylab <- ifelse(!is.null(ylab), ylab, "Posterior Median (95% Credibility Interval)")
    } else {
      fit$person.pars.summary$bpe = fit$person.pars.summary$mean
      ylab <- ifelse(!is.null(ylab), ylab, "Posterior Mean (95% Credibility Interval)")
    }

    # evaluate model
    infos <- mlts_model_eval(fit$model)

    # extract data used for plotting
    p.data <- fit$person.pars.summary

    # store original column names as a separate variable
    p.data$ID <- p.data[,2]

    # if sorting is requested, change levels of ID variable
    if(!is.null(sort_est)){
      sorted = p.data[p.data$Param == sort_est,]
      sorted = sorted[order(sorted$mean),]
      p.data$ID <- factor(p.data$ID, levels = sorted$ID)
    } else {
      p.data$ID = factor(p.data$ID, levels = sort(unique(p.data$ID)))
    }


    # order random effects
    p.data$Param = factor(p.data$Param, levels = infos$re_pars$Param)

    # build general plot
    aes = ggplot2::aes
    P <- ggplot2::ggplot(data = p.data, ggplot2::aes(x = .data$ID, y = .data$mean)) +
           ggplot2::geom_point() +
           ggplot2::geom_errorbar(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`),
                                  color = errorbar_color,
                                  width = errorbar_width) +
           ggplot2::facet_wrap(~.data$Param, scale = "free", ncol = facet_ncol) +
           ggplot2::theme_bw() +
           ggplot2::labs(y = ylab, x = xlab) +
           ggplot2::theme(axis.text.x = ggplot2::element_text(
             angle = 45, hjust = 1, vjust = 1, size = 7))

     # optional add true scores
     if(add_true == TRUE){
     P <- P + ggplot2::geom_point(aes(y = .data$true.val),
                                  color = true_color,
                                  shape = true_shape,
                                  size = true_size)
     }

     if(hide_xaxis_text){
     P <- P + ggplot2::theme(axis.text.x = ggplot2::element_blank())
     }

  }

  if(type == "re.cor"){ # random effect estimates

    # create a mixture plot depicting the distribution of random effect estimates
    # as histogram on the plot-grid diagnonal as well as scatterplots on the off-diagonal
    # panels

    # evaluate model
    infos <- mlts_model_eval(fit$model)

    # get the data
    if(bpe == "median"){
      fit$person.pars.summary$bpe = fit$person.pars.summary$`50%`
      ylab <- ifelse(!is.null(ylab), ylab, "Posterior Median (95% Credibility Interval)")
    } else {
      fit$person.pars.summary$bpe = fit$person.pars.summary$mean
      ylab <- ifelse(!is.null(ylab), ylab, "Posterior Mean (95% Credibility Interval)")
    }

    # get the labels of included RE params
    p.data = fit$person.pars.summary

    if(!is.null(par_labels)){
      p.data$Param = factor(p.data$Param, levels = par_labels,
                            labels = names(par_labels))
    } else {
      p.data$Param = factor(p.data$Param,
                            levels = infos$re_pars$Param,
                            labels = infos$re_pars$Param)
    }

    re_pars = levels(p.data$Param)
    n_re_pars = length(re_pars)
    # loop plotting over all combinations of re_pars
    re_par_combi = data.frame(
      "RE1" = rep(re_pars, each = n_re_pars),
      "Re2" = rep(re_pars, times = n_re_pars)
    )
    p_list = list()
    sub = c()

    suppressWarnings({
      suppressMessages({

    for(i in 1:nrow(re_par_combi)){

      sub = p.data[p.data$Param %in% unlist(re_par_combi[i,]),]

      if(length(unique(sub$Param)) == 1){
        sub$lab_x = re_par_combi[i,1]
        sub$lab_y = re_par_combi[i,1]
        p_list[[i]] <- ggplot2::ggplot(sub, ggplot2::aes(x = .data$bpe)) +
          ggplot2::geom_histogram(fill = "grey", color = "black") +
          ggplot2::theme_classic() +
          ggplot2::scale_x_continuous(n.breaks = 7) +
          ggplot2::theme(strip.placement = "outside",
                strip.background = ggplot2::element_blank(),
                strip.text = ggplot2::element_text(face = 2),
                axis.title = ggplot2::element_blank())

        if(labels_as_expressions == T){
          p_list[[i]] <- p_list[[i]] +
            ggplot2::facet_grid(cols = ggplot2::vars(.data$lab_x), switch = "y",
                       labeller = ggplot2::label_parsed)
        } else {
          p_list[[i]] <- p_list[[i]] +
            ggplot2::facet_grid(cols = ggplot2::vars(.data$lab_x), switch = "y")
        }

      } else {
        df = data.frame(
          y = sub$bpe[sub$Param == re_par_combi[i,1]],
          x = sub$bpe[sub$Param == re_par_combi[i,2]],
          lab_x = re_par_combi[i,2],
          lab_y = re_par_combi[i,1]
        )
        p_list[[i]] <- ggplot2::ggplot(df, ggplot2::aes(x = .data$x, y = .data$y)) +
          ggplot2::geom_point(color = dot_color, shape = dot_shape, fill = "grey") +
          ggplot2::theme_classic() +
          ggplot2::stat_smooth(method = "lm", se = FALSE) +
          ggplot2::scale_x_continuous(n.breaks = 7) +
          ggplot2::scale_y_continuous(n.breaks = 7) +
          ggplot2::theme(strip.placement = "outside",
                strip.background = ggplot2::element_blank(),
                strip.text = ggplot2::element_text(face = 2),
                axis.title = ggplot2::element_blank()
          )

  #       if(labels_as_expressions == T){
  #         p_list[[i]] <- p_list[[i]] +
  #           ggplot2::facet_grid(#cols = ggplot2::vars(lab_x),
  # #                              rows = ggplot2::vars(lab_y),
  #                               switch = "y",
  #                      labeller = ggplot2::label_parsed)
  #       } else {
  #         p_list[[i]] <- p_list[[i]] +
  #           ggplot2::facet_grid(#cols = ggplot2::vars(lab_x),
  #                             #  rows = ggplot2::vars(lab_y),
  #                               switch = "y")
  #       }
      }
    }

    P = cowplot::plot_grid(plotlist = p_list, align = "hv")

      })
    })

  }


  if(type == "int"){

    stop("Work in progress! Currently not supported.")

    # check if interactions are involved
    if(fit$standata$n_int==0){
      stop("Model does not contain interaction effects on the dynamic within level.")
    }

    # evaluate model
    infos <- mlts_model_eval(fit$model)

    # Interaction plot
    ## unstandardized effects

    ## 1. calculate predicted scores of y using the range of the observed scores
    int_pars = infos$fix_pars_dyn[infos$fix_pars_dyn$isINT == 1,]
    int_y = as.integer(int_pars$Dout)
    int_x1 = as.integer(int_pars$Dpred)
    int_x2 = as.integer(int_pars$Dpred2)

    # range of
#    x_axis =

    ## for now: only plot standardized effects
#    mlts_standardized(fit, what = "both")
    x_axis = seq(-3,3, by = 0.01)


    # general setup for interaction plot
    # 1. extract samples
#    b_samples =

    # 2. specify range to plot
    x_axis <- seq(-3,3, by = 0.01)

    # 3. calculate predicted scores
    # pred_mean <-  b_std[,6] %*% t(x_axis)
    # pred_SDup <-  b_std[,6] %*% t(x_axis) + b_std[,7]%*% t(x_axis)
    # pred_SDdown <-  b_std[,6] %*% t(x_axis) - b_std[,7]%*% t(x_axis)
    #
    # fit_mean <- as.vector(colMeans(pred_mean))
    # fit_SDup <- as.vector(colMeans(pred_SDup))
    # fit_SDdown <- as.vector(colMeans(pred_SDdown))
    #
    # tmp <-data.frame(rep(x_axis,3),c(fit_SDup,fit_mean,fit_SDdown),c(rep("+1SD",length(x_axis)),rep("mean",length(x_axis)),rep("-1SD",length(x_axis))) )
    # names(tmp) <- c("Mindful_attention","Negative_Affect","PA_previous")
    #
    # fit_mean_2.5 <- as.vector(apply(pred_mean,2,function(x) quantile(x, probs=0.025)))
    # fit_mean_97.5 <- as.vector(apply(pred_mean,2,function(x) quantile(x, probs=0.975)))
    # fit_SDupT_2.5 <- as.vector(apply(pred_SDup,2,function(x) quantile(x, probs=0.025)))
    # fit_SDupT_97.5 <- as.vector(apply(pred_SDup,2,function(x) quantile(x, probs=0.975)))
    # fit_SDdownT_2.5 <- as.vector(apply(pred_SDdown,2,function(x) quantile(x, probs=0.025)))
    # fit_SDdownT_97.5 <- as.vector(apply(pred_SDdown,2,function(x) quantile(x, probs=0.975)))
    # tmp$CI2.5 <- c(fit_SDupT_2.5,fit_mean_2.5,fit_SDdownT_2.5)
    # tmp$CI97.5 <- c(fit_SDupT_97.5,fit_mean_97.5,fit_SDdownT_97.5)

  }

  # TODO option einbauen, dass das nacheinander geht mit den plots
  # TODO johnson neyman plot von den CL interaction --> nur für within person interactions
  if (type == "cl_int"){
    ts <- dimnames(fit$standata$y)[[1]]

    if (is.null(ts)){
      if (is.null(ts_in)){
        stop("For models with q = 1 the parameter ts_in is necessary.")
      } else {
        ts <- ts_in
        if(!(ts %in% names(fit$data))){
          stop("Variable name specified in 'ts_in' could not be found in fit$data")
        }
      }
    }

    infos <- mlts_model_eval(fit$model)
    cl_effects <- infos$RE.PREDS[grepl("^phi\\(", infos$RE.PREDS$re_as_dv), ,
                                drop = FALSE]

    # check wether interactions are involved
    if (nrow(cl_effects) == 0){
      stop("Model does not contain cross level interaction effects.")
    }

    G <- fit$standata$G
    draws <- as.matrix(fit$stanfit, pars = c("gammas", "b_re_pred"))


    coeff <- rownames(cl_effects)
    gamma <- cl_effects$re_as_dv
    coeff_g <- vector("list", length = G)
    gamma_g <- vector("list", length = G)
    coeff_draws <- vector("list", length = G)
    gamma_draws <- vector("list", length = G)
    slopes <- vector("list", length = G)
    slope_summary <- vector("list", length = G)
    plot_data <- vector("list", length = G)

    # calculate sd from within person centered values --> not group specific
    ts_sd <- sapply(ts, function(y){
      data <- fit$data[[y]]
      data <- data - ave(data, fit$data$num_id, FUN = function(x) mean(x, na.rm = TRUE))
      return(sd(data, na.rm = TRUE))
    })

    for (g in seq_len(G)){
      w_data <- fit$standata$W[fit$standata$g_id == g, , drop = FALSE]
      group_data <- fit$pop.pars.summary[fit$pop.pars.summary$group == g,
                                            , drop = FALSE]
      coeff_g[[g]] <- group_data[match(coeff, group_data$Param), , drop = FALSE]$Param_stan
      gamma_g[[g]] <- group_data[match(gamma, group_data$Param), , drop = FALSE]$Param_stan
      coeff_draws[[g]] <- draws[, coeff_g[[g]], drop = FALSE]
      gamma_draws[[g]] <- draws[, gamma_g[[g]], drop = FALSE]
      slopes[[g]] <- vector("list", length = ncol(coeff_draws[[g]]))
      slope_summary[[g]] <- vector("list", length = ncol(coeff_draws[[g]]))
      plot_data[[g]] <- vector("list", length = ncol(coeff_draws[[g]]))

      for (i in seq_len(ncol(coeff_draws[[g]]))){
        coefficient <- cl_effects$re_as_dv[i]
        indices <- sub(".*_", "", coefficient)
        predictor_index <- as.integer(substr(indices, 2, 2))
        predictor <- ts[predictor_index]

        # range of x values not group specific for better comparison
        x_values <- seq(from = (- 2*ts_sd[predictor_index]), to = 2*ts_sd[predictor_index], length.out = 100)

        w_index <- cl_effects$pred_no[i] + 1
        w_sd <- stats::sd(w_data[, w_index])
        w_values <- mean(w_data[, w_index]) + c(-2, -1, 0, 1, 2) * w_sd
        level <- c("-2 SD", "-1 SD", "mean", "+1 SD", "+2 SD")

        slopes[[g]][[i]] <- gamma_draws[[g]][, i] + outer(coeff_draws[[g]][, i], w_values)

        estimate <- apply(slopes[[g]][[i]], 2, bpe)
        w <- w_values
        q_pw <- apply(slopes[[g]][[i]], 2, quantile, probs = c(0.025, 0.975))
        lower <- q_pw[1, ]
        upper <- q_pw[2, ]
        moderator <- cl_effects$re_preds[i]
        slope_summary[[g]][[i]] <- data.frame(moderator = moderator,
                                              coefficient = coefficient,
                                              group = g,
                                              level = level,
                                              estimate = estimate,
                                              w = w,
                                              lower = lower,
                                              upper = upper)
        y_values <- outer(x_values, slope_summary[[g]][[i]]$estimate)
        low_temp <- outer(x_values, slope_summary[[g]][[i]]$lower)
        up_temp <- outer(x_values, slope_summary[[g]][[i]]$upper)
        low_values <- pmin(low_temp, up_temp)
        up_values <- pmax(up_temp, low_temp)

        plot_data[[g]][[i]] <- data.frame(moderator = moderator,
                                          coefficient = coefficient,
                                          group = g,
                                          level = rep(level, each = 100),
                                          x = as.vector(x_values),
                                          y = as.vector(y_values),
                                          lower = as.vector(low_values),
                                          upper = as.vector(up_values))
      }
    }

    y_ranges <- vector("list", length(plot_data[[1]]))
    for (pl in seq_along(plot_data[[1]])){
      y_values <- c()
      for (g in seq_len(G)){
        y_values <- c(y_values, plot_data[[g]][[pl]]$lower, plot_data[[g]][[pl]]$upper)
      }
      y_ranges[[pl]] <- range(y_values, na.rm = TRUE)
    }

    group_plots <- vector("list", length = G)
    for (g in seq_len(G)){
      p_list <- list()
      for (pl in seq_along(plot_data[[g]])){
        coefficient <- cl_effects$re_as_dv[pl]
        indices <- sub(".*_", "", coefficient)
        predictor_index <- as.integer(substr(indices, 2, 2))
        predictor <- ts[predictor_index]
        dv <- ts[as.integer(substr(indices, 1, 1))]
        lag <- sub("^phi\\((\\d+)\\).*", "\\1", coefficient)
        x_lab <- paste0(predictor, "(t-", lag, ")", " - Within - Person Deviation")
        y_lab <- paste0("Predicted ", dv, "(t)", " - Within - Person Deviation")
        plot_data[[g]][[pl]]$level <- factor(plot_data[[g]][[pl]]$level, 
        levels = c("-2 SD", "-1 SD", "mean", "+1 SD", "+2 SD"))

        if (G == 1){
          title <- paste(coefficient, "x", cl_effects$re_preds[pl])
        } else {
          title <- paste("Group", fit$standata$group_lab[g], ":", coefficient, "x", cl_effects$re_preds[pl])
        }

        p_list[[pl]] <- ggplot2::ggplot(plot_data[[g]][[pl]],
        ggplot2::aes(x = .data$x, y = .data$y, color = .data$level)) +
        ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$level),
        alpha = 0.2, colour = NA) + ggplot2::geom_line() +
        ggplot2::labs(x = x_lab, y = y_lab, color = cl_effects$re_preds[pl], fill = cl_effects$re_preds[pl],
        title = title) +
        ggplot2::coord_cartesian(ylim = y_ranges[[pl]])
      }
      group_plots[[g]] <- p_list
    }


    ordered_plots <- list()
    for (pl in seq_along(plot_data[[1]])){
      for (g in seq_len(G)){
        ordered_plots[[length(ordered_plots) + 1]] <- group_plots[[g]][[pl]]
      }
    }

    if (combine) {
      P <- cowplot::plot_grid(plotlist = ordered_plots, align = "hv", ncol = G)
    } else {
      if (interactive()) {
        old_ask <- grDevices::devAskNewPage(TRUE)
        on.exit(grDevices::devAskNewPage(old_ask), add = TRUE)
      }
      for (p in ordered_plots) print(p)
      return(invisible(ordered_plots))
    }
  }
  return(P)

}
