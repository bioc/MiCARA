## Pooled residual correlations (Layer 2) across completed datasets

pooled_layer2_fixture <- function(m = 3) {
    d <- make_test_data(abundance_scale = "counts", covariate_missing_frac = 0.2)
    validated <- validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    imputed <- impute_metadata(validated, impute_vars = "BMI", m = m, verbose = FALSE)
    sig <- function(features, type) {
        structure(
            list(
                significant = data.frame(feature = features, disease = "T2D", lfc = 0.5),
                feature_type = type
            ),
            class = "micara_diffab"
        )
    }
    list(
        imputed = imputed,
        taxa = sig(rownames(imputed$taxa), "taxa"),
        pathways = sig(rownames(imputed$pathways), "pathways")
    )
}

test_that("compute_residualCLR_correlations pools correlations across completed datasets", {
    f <- pooled_layer2_fixture(m = 3)

    res <- compute_residualCLR_correlations(
        f$imputed, taxa_diffab = f$taxa, pathway_diffab = f$pathways,
        covariates = c("age", "BMI"), verbose = FALSE
    )

    expect_s3_class(res, "micara_interactions")
    expect_equal(res$T2D$n_imputations, 3L)
    expect_equal(attr(res, "settings")$n_imputations, 3L)
    expect_true(all(c("rho", "q", "fmi", "sign_consistent") %in% names(res$T2D$all_links)))
    expect_true(all(res$T2D$all_links$fmi >= 0 & res$T2D$all_links$fmi <= 1, na.rm = TRUE))
    expect_true(all(res$T2D$links$sign_consistent))
    expect_equal(attr(res, "summary")$n_significant_links, nrow(res$T2D$links))
})

test_that("correlations are not pooled when no imputed variable is a covariate", {
    f <- pooled_layer2_fixture(m = 3)

    res <- compute_residualCLR_correlations(
        f$imputed, taxa_diffab = f$taxa, pathway_diffab = f$pathways,
        covariates = "age", verbose = FALSE
    )

    expect_null(res$T2D$n_imputations)
    expect_equal(attr(res, "settings")$n_imputations, 1L)
})

test_that("pool_imputations = FALSE analyses one completed dataset with a warning", {
    f <- pooled_layer2_fixture(m = 3)

    expect_warning(
        res <- compute_residualCLR_correlations(
            f$imputed, taxa_diffab = f$taxa, pathway_diffab = f$pathways,
            covariates = c("age", "BMI"), pool_imputations = FALSE, verbose = FALSE
        ),
        "exploratory"
    )
    expect_equal(attr(res, "settings")$n_imputations, 1L)
})

test_that(".pool_interaction_runs returns identical runs unchanged", {
    f <- pooled_layer2_fixture(m = 2)
    single <- f$imputed
    single$imputed_metadata <- NULL

    one <- compute_residualCLR_correlations(
        single, taxa_diffab = f$taxa, pathway_diffab = f$pathways,
        covariates = c("age", "BMI"), verbose = FALSE
    )$T2D
    pooled <- .pool_interaction_runs(list(one, one), q_cutoff = 0.05, r_cutoff = 0.2)

    expect_equal(pooled$all_links$rho, one$all_links$rho)
    expect_true(all(pooled$all_links$fmi == 0))
    expect_equal(pooled$n_imputations, 2L)
})
