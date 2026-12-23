## =========================================================================
## Internal helpers for multiple-imputation (MI) analyses
##
## MiCARA never selects or averages completed datasets. Each analysis is
## repeated on every completed dataset and the per-dataset estimates are
## combined with Rubin's rules (Rubin, 1987) using the Barnard-Rubin (1999)
## small-sample degrees of freedom, as implemented in mice::pool.scalar().
## =========================================================================


#' Decide which metadata table(s) an analysis must be run on
#'
#' @param micara_obj A \code{micara_input} / \code{micara_imputed} object.
#' @param analysis_vars Metadata columns that enter the analysis model.
#' @param pool_imputations Logical; pool across completed datasets.
#' @param verbose Logical.
#' @param caller Character label used in messages.
#'
#' @return A list with elements \code{pooled} (logical), \code{metadata_list}
#'   (list of metadata data frames to analyse), \code{m} (number of completed
#'   datasets available), \code{imputed_vars_used} and \code{reason}.
#' @keywords internal
#' @noRd
.resolve_imputation_plan <- function(micara_obj,
                                     analysis_vars,
                                     pool_imputations = TRUE,
                                     verbose = TRUE,
                                     caller = "analysis") {
    if (!is.logical(pool_imputations) || length(pool_imputations) != 1L ||
        is.na(pool_imputations)) {
        stop("'pool_imputations' must be TRUE or FALSE.", call. = FALSE)
    }

    imputed_metadata <- micara_obj$imputed_metadata
    has_imputations <- isTRUE(micara_obj$imputation_performed) &&
        is.list(imputed_metadata) && length(imputed_metadata) >= 1L

    if (!has_imputations) {
        return(list(
            pooled = FALSE,
            metadata_list = list(micara_obj$metadata),
            m = 1L,
            imputed_vars_used = character(0),
            reason = "no multiply imputed metadata available"
        ))
    }

    m <- length(imputed_metadata)
    analysis_vars <- unique(stats::na.omit(as.character(analysis_vars)))
    imputed_vars_used <- intersect(analysis_vars, micara_obj$imputed_vars)

    ## If none of the analysis variables differ between completed datasets,
    ## all m analyses would be identical: run a single analysis instead.
    varies <- length(imputed_vars_used) > 0L &&
        !.columns_identical_across(imputed_metadata, imputed_vars_used)

    if (!varies) {
        if (verbose) {
            message(
                "[Info] ", caller, ": none of the model covariates differ between ",
                "the ", m, " completed datasets; a single analysis is performed ",
                "(pooling is not required)."
            )
        }
        return(list(
            pooled = FALSE,
            metadata_list = list(imputed_metadata[[1L]]),
            m = m,
            imputed_vars_used = imputed_vars_used,
            reason = "model covariates identical across completed datasets"
        ))
    }

    if (!pool_imputations) {
        warning(
            caller, ": 'pool_imputations = FALSE' analyses only one of the ",
            m, " completed datasets (the one in micara_obj$metadata). SEs, ",
            "p-values and q-values ",
            "then ignore the uncertainty due to missing covariate values; use ",
            "this setting for exploratory runs only.",
            call. = FALSE
        )
        return(list(
            pooled = FALSE,
            metadata_list = list(imputed_metadata[[1L]]),
            m = m,
            imputed_vars_used = imputed_vars_used,
            reason = "pool_imputations = FALSE (first completed dataset only)"
        ))
    }

    list(
        pooled = TRUE,
        metadata_list = imputed_metadata,
        m = m,
        imputed_vars_used = imputed_vars_used,
        reason = NA_character_
    )
}


#' Are the given columns identical in every data frame of a list?
#' @keywords internal
#' @noRd
.columns_identical_across <- function(df_list, columns, rows = NULL) {
    if (length(df_list) <= 1L || length(columns) == 0L) {
        return(TRUE)
    }
    reference <- df_list[[1L]]
    ref_rows <- if (is.null(rows)) seq_len(nrow(reference)) else match(rows, reference$sample_id)

    for (k in seq_along(df_list)[-1L]) {
        current <- df_list[[k]]
        cur_rows <- if (is.null(rows)) seq_len(nrow(current)) else match(rows, current$sample_id)
        for (v in columns) {
            a <- reference[[v]][ref_rows]
            b <- current[[v]][cur_rows]
            if (is.factor(a)) a <- as.character(a)
            if (is.factor(b)) b <- as.character(b)
            if (!identical(a, b)) {
                return(FALSE)
            }
        }
    }
    TRUE
}


#' Recover complete-data t degrees of freedom from a t statistic and p-value
#'
#' ANCOM-BC2 computes two-sided p-values as \code{2 * pt(abs(W), df)} with
#' feature-specific residual (fixed-effects) or Satterthwaite (mixed-model)
#' degrees of freedom, but does not return \code{df}. Because the tail
#' probability is strictly decreasing in \code{df} for fixed \code{|W| > 0},
#' the \code{df} can be recovered exactly by a vectorised bisection on the
#' log scale. Cells where the equation is numerically ill-posed (p-value
#' underflow, \code{W} approximately zero, or missing values) return
#' \code{NA}.
#'
#' @param W Numeric vector (or matrix) of t statistics.
#' @param p Numeric vector (or matrix) of two-sided p-values.
#' @param df_min,df_max Search interval for the degrees of freedom.
#' @param iterations Number of bisection steps.
#' @return Numeric vector/matrix of the same shape as \code{W}. Values above
#'   \code{df_max} are returned as \code{Inf} (normal reference).
#' @keywords internal
#' @noRd
.recover_t_df <- function(W, p, df_min = 0.1, df_max = 1e6, iterations = 60L) {
    dims <- dim(W)
    W <- abs(as.numeric(W))
    p <- as.numeric(p)
    out <- rep(NA_real_, length(W))

    ok <- is.finite(W) & is.finite(p) & W > 1e-8 & p > 1e-300 & p < 1 - 1e-10
    if (any(ok)) {
        w <- W[ok]
        target <- p[ok]
        tail_p <- function(log_df) 2 * stats::pt(w, df = exp(log_df), lower.tail = FALSE)

        lo <- rep(log(df_min), length(w))
        hi <- rep(log(df_max), length(w))
        p_lo <- tail_p(lo) # largest achievable p (smallest df)
        p_hi <- tail_p(hi) # smallest achievable p (largest df)

        res <- rep(NA_real_, length(w))
        above_max <- target <= p_hi
        solvable <- target < p_lo & !above_max

        res[above_max] <- Inf
        if (any(solvable)) {
            l <- lo[solvable]
            h <- hi[solvable]
            tg <- target[solvable]
            ws <- w[solvable]
            for (i in seq_len(iterations)) {
                mid <- (l + h) / 2
                p_mid <- 2 * stats::pt(ws, df = exp(mid), lower.tail = FALSE)
                ## p decreases with df: if p(mid) > target the root lies above mid
                go_up <- p_mid > tg
                l[go_up] <- mid[go_up]
                h[!go_up] <- mid[!go_up]
            }
            res[solvable] <- exp((l + h) / 2)
        }
        out[ok] <- res
    }

    if (!is.null(dims)) dim(out) <- dims
    out
}


#' Pool a matrix of per-imputation estimates with Rubin's rules
#'
#' Each row is one parameter (e.g. one feature-by-coefficient log-fold change)
#' and each column one completed dataset. Pooling is delegated to
#' \code{mice::pool.scalar()} so that the total variance, Barnard-Rubin
#' degrees of freedom and fraction of missing information follow the
#' reference implementation exactly.
#'
#' @param Q Matrix (parameters x imputations) of point estimates.
#' @param U Matrix (parameters x imputations) of within-imputation variances.
#' @param dfcom Numeric vector of complete-data degrees of freedom per
#'   parameter (\code{Inf} for a normal reference distribution).
#' @return A data frame with columns \code{estimate} (pooled point estimate),
#'   \code{se} (square root of the total variance), \code{statistic}
#'   (\code{estimate / se}), \code{df}, \code{p} (two-sided, t reference),
#'   \code{ubar}, \code{b}, \code{riv} (relative increase in variance),
#'   \code{fmi} (fraction of missing information), \code{sign_consistent}
#'   (all per-imputation estimates share the sign of the pooled estimate)
#'   and \code{n_valid} (number of imputations with finite estimates).
#'   Parameters with a missing estimate or variance in any completed dataset
#'   are not pooled (all outputs \code{NA}).
#' @keywords internal
#' @noRd
.pool_rubin_matrix <- function(Q, U, dfcom = Inf) {
    Q <- as.matrix(Q)
    U <- as.matrix(U)
    if (!identical(dim(Q), dim(U))) {
        stop("Internal check failed: estimate and variance matrices differ in shape.", call. = FALSE)
    }
    n_par <- nrow(Q)
    m <- ncol(Q)
    dfcom <- rep_len(as.numeric(dfcom), n_par)
    dfcom[is.na(dfcom)] <- Inf

    if (m < 2L) {
        stop("Internal check failed: at least two completed datasets are required for pooling.", call. = FALSE)
    }

    na_num <- rep(NA_real_, n_par)
    out <- data.frame(
        estimate = na_num,
        se = na_num,
        statistic = na_num,
        df = na_num,
        p = na_num,
        ubar = na_num,
        b = na_num,
        riv = na_num,
        fmi = na_num,
        sign_consistent = rep(NA, n_par),
        n_valid = as.integer(rowSums(is.finite(Q) & is.finite(U)))
    )
    if (!is.null(rownames(Q))) rownames(out) <- rownames(Q)

    poolable <- which(out$n_valid == m)
    for (i in poolable) {
        pooled <- mice::pool.scalar(Q = Q[i, ], U = U[i, ], n = dfcom[i] + 1, k = 1)
        se <- sqrt(pooled$t)
        stat <- if (se > 0) pooled$qbar / se else NA_real_
        out$estimate[i] <- pooled$qbar
        out$se[i] <- se
        out$statistic[i] <- stat
        out$df[i] <- pooled$df
        out$p[i] <- if (is.finite(stat)) 2 * stats::pt(abs(stat), df = pooled$df, lower.tail = FALSE) else NA_real_
        out$ubar[i] <- pooled$ubar
        out$b[i] <- pooled$b
        out$riv[i] <- pooled$r
        out$fmi[i] <- pooled$fmi
        out$sign_consistent[i] <- pooled$qbar != 0 && all(sign(Q[i, ]) == sign(pooled$qbar))
    }
    out
}


#' Pool per-imputation ANCOM-BC2 result tables with Rubin's rules
#'
#' Every coefficient reported by \code{ancombc2()} (columns
#' \code{lfc_<coef>}, \code{se_<coef>}, \code{W_<coef>}, \code{p_<coef>}) is
#' pooled feature by feature with \code{.pool_rubin_matrix()}. The
#' complete-data degrees of freedom are recovered from each imputation's
#' \code{W} and \code{p} and their median is used. Multiplicity is then
#' adjusted across features after pooling. A feature is flagged
#' (\code{diff_<coef>}) when its pooled q-value is at most \code{alpha} and its
#' log-fold change has the same sign in every completed dataset; the robust
#' flag (\code{diff_robust_<coef>}) additionally requires ANCOM-BC2's
#' pseudo-count sensitivity analysis to pass in every completed dataset.
#'
#' @param res_list List of \code{ancombc2()$res} data frames, one per
#'   completed dataset.
#' @param alpha Significance level for the pooled q-values.
#' @param p_adj_method Multiplicity adjustment passed to \code{p.adjust()}.
#' @return A data frame with one row per feature (column \code{taxon}) and, per
#'   coefficient, \code{lfc_}, \code{se_}, \code{df_}, \code{W_}, \code{p_},
#'   \code{q_}, \code{diff_}, \code{fmi_}, \code{sign_consistent_} and, when
#'   the sensitivity analysis was run, \code{robust_fraction_},
#'   \code{passed_ss_} and \code{diff_robust_} columns.
#' @keywords internal
#' @noRd
.pool_ancombc2_res <- function(res_list, alpha = 0.05, p_adj_method = "BH") {
    features <- Reduce(intersect, lapply(res_list, function(r) as.character(r$taxon)))
    column <- function(name) {
        vapply(res_list, function(r) {
            as.numeric(r[[name]][match(features, as.character(r$taxon))])
        }, numeric(length(features)))
    }
    as_matrix <- function(x) matrix(x, nrow = length(features))

    coefs <- sub("^lfc_", "", grep("^lfc_", names(res_list[[1L]]), value = TRUE))
    pooled_res <- data.frame(taxon = features, stringsAsFactors = FALSE)

    for (coef in coefs) {
        Q <- as_matrix(column(paste0("lfc_", coef)))
        SE <- as_matrix(column(paste0("se_", coef)))
        df_used <- .recover_t_df(
            as_matrix(column(paste0("W_", coef))),
            as_matrix(column(paste0("p_", coef)))
        )
        dfcom <- apply(df_used, 1L, function(x) {
            if (all(is.na(x))) Inf else stats::median(x, na.rm = TRUE)
        })

        pooled <- .pool_rubin_matrix(Q, SE^2, dfcom)
        ## unpooled features (missing in some imputation) count as p = 1 in
        ## the adjustment and keep NA in the output
        q <- stats::p.adjust(ifelse(is.na(pooled$p), 1, pooled$p), method = p_adj_method)
        q[is.na(pooled$p)] <- NA_real_
        sign_ok <- pooled$sign_consistent %in% TRUE
        diff <- !is.na(q) & q <= alpha & sign_ok

        pooled_res[[paste0("lfc_", coef)]] <- pooled$estimate
        pooled_res[[paste0("se_", coef)]] <- pooled$se
        pooled_res[[paste0("df_", coef)]] <- pooled$df
        pooled_res[[paste0("W_", coef)]] <- pooled$statistic
        pooled_res[[paste0("p_", coef)]] <- pooled$p
        pooled_res[[paste0("q_", coef)]] <- q
        pooled_res[[paste0("diff_", coef)]] <- diff
        pooled_res[[paste0("fmi_", coef)]] <- pooled$fmi
        pooled_res[[paste0("sign_consistent_", coef)]] <- pooled$sign_consistent

        ss_col <- paste0("passed_ss_", coef)
        if (ss_col %in% names(res_list[[1L]])) {
            passed <- as_matrix(column(ss_col))
            robust_fraction <- rowMeans(passed == 1, na.rm = TRUE)
            robust_fraction[is.nan(robust_fraction)] <- NA_real_
            passed_all <- robust_fraction %in% 1
            pooled_res[[paste0("robust_fraction_", coef)]] <- robust_fraction
            pooled_res[[paste0("passed_ss_", coef)]] <- passed_all
            pooled_res[[paste0("diff_robust_", coef)]] <- diff & passed_all
        }
    }
    pooled_res
}


#' Pool one disease's residual correlations across completed datasets
#'
#' Spearman correlations of the residualised CLR abundances are pooled on the
#' Fisher z scale with Rubin's rules, using the within-imputation variance
#' 1.06 / (residual_df - 2) (Fieller, Hartley and Pearson, 1957) and a normal
#' reference distribution. q-values are recomputed within the disease after
#' pooling. A link is retained when q < \code{q_cutoff},
#' |rho| > \code{r_cutoff} and the correlation has the same sign in every
#' completed dataset. If no sample of the disease had an imputed value, all
#' runs are identical and the first run is returned unchanged.
#'
#' @param runs List of \code{.process_one_disease()} results, one per
#'   completed dataset, all with \code{all_links}.
#' @param q_cutoff,r_cutoff Thresholds as in
#'   \code{compute_residualCLR_correlations()}.
#' @return One disease result in the same layout, with \code{fmi} and
#'   \code{sign_consistent} columns in \code{links} and \code{all_links} and an
#'   \code{n_imputations} element.
#' @keywords internal
#' @noRd
.pool_interaction_runs <- function(runs, q_cutoff, r_cutoff) {
    pooled <- runs[[1L]]
    pooled$n_imputations <- length(runs)

    analysed <- vapply(runs, function(x) identical(x$status, "analysed"), logical(1))
    if (!all(analysed)) {
        return(pooled)
    }

    key <- function(tab) paste(tab$taxon, tab$pathway, sep = "\r")
    pairs <- Reduce(intersect, lapply(runs, function(x) key(x$all_links)))
    rho <- matrix(
        vapply(runs, function(x) x$all_links$rho[match(pairs, key(x$all_links))],
               numeric(length(pairs))),
        nrow = length(pairs)
    )
    first <- pooled$all_links[match(pairs, key(pooled$all_links)), , drop = FALSE]

    identical_runs <- all(apply(rho, 1L, function(x) length(unique(x)) == 1L))
    if (identical_runs) {
        all_links <- first
        all_links$fmi <- rep(0, nrow(all_links))
        all_links$sign_consistent <- rep(TRUE, nrow(all_links))
    } else {
        residual_df <- vapply(runs, function(x) as.numeric(x$residual_df), numeric(1))
        z <- atanh(pmax(pmin(rho, 1 - 1e-12), -1 + 1e-12))
        U <- matrix(1.06 / (residual_df - 2), nrow = nrow(z), ncol = ncol(z), byrow = TRUE)
        pl <- .pool_rubin_matrix(z, U, dfcom = Inf)

        all_links <- data.frame(
            taxon = first$taxon,
            pathway = first$pathway,
            rho = tanh(pl$estimate),
            p = pl$p,
            stringsAsFactors = FALSE
        )
        all_links$q <- stats::p.adjust(all_links$p, method = "BH")
        all_links$direction <- ifelse(
            is.na(all_links$rho), NA_character_,
            ifelse(all_links$rho > 0, "positive",
                ifelse(all_links$rho < 0, "negative", "zero")
            )
        )
        all_links$fmi <- pl$fmi
        all_links$sign_consistent <- pl$sign_consistent
    }
    rownames(all_links) <- NULL

    links <- all_links[
        !is.na(all_links$q) & all_links$q < q_cutoff &
            abs(all_links$rho) > r_cutoff & all_links$sign_consistent %in% TRUE, ,
        drop = FALSE
    ]
    rownames(links) <- NULL

    pooled$all_links <- all_links
    pooled$links <- links
    pooled$n_pairs_tested <- nrow(all_links)
    pooled
}
