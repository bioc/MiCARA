## Pooled differential abundance across completed datasets (Rubin's rules)

pooled_fixture <- function(m = 3) {
    d <- make_test_data(abundance_scale = "counts", covariate_missing_frac = 0.2)
    validated <- validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    impute_metadata(validated, impute_vars = "BMI", m = m, verbose = FALSE)
}

test_that("run_diff_abundance pools ANCOM-BC2 across completed datasets", {
    imputed <- pooled_fixture(m = 3)

    res <- quiet_ancombc(run_diff_abundance(
        imputed, feature_type = "taxa", fix_effects = "BMI", rand_effect = NULL,
        reference_level = "healthy", verbose = FALSE
    ))

    expect_s3_class(res, "micara_diffab")
    expect_equal(res$n_imputations, 3L)
    expect_length(res$imputation_res, 3)
    expect_null(res$ancombc2_fit)
    pooled_cols <- paste0(c("lfc_", "se_", "df_", "p_", "q_", "fmi_", "sign_consistent_"), "diseaseT2D")
    expect_true(all(pooled_cols %in% names(res$res)))
    expect_true(all(res$res$fmi_diseaseT2D >= 0 & res$res$fmi_diseaseT2D <= 1, na.rm = TRUE))
    expect_true(all(c("df", "fmi", "robust_fraction") %in% names(res$significant)) ||
        nrow(res$significant) == 0)
})

test_that("pool_imputations = FALSE runs one analysis and warns", {
    imputed <- pooled_fixture(m = 3)

    expect_warning(
        res <- quiet_ancombc(run_diff_abundance(
            imputed, feature_type = "taxa", fix_effects = "BMI", rand_effect = NULL,
            reference_level = "healthy", pool_imputations = FALSE, verbose = FALSE
        )),
        "exploratory"
    )
    expect_equal(res$n_imputations, 1L)
    expect_false(is.null(res$ancombc2_fit))
})

test_that("a model without imputed covariates is fitted once", {
    imputed <- pooled_fixture(m = 3)

    res <- quiet_ancombc(run_diff_abundance(
        imputed, feature_type = "taxa", fix_effects = "age", rand_effect = NULL,
        reference_level = "healthy", verbose = FALSE
    ))
    expect_equal(res$n_imputations, 1L)
})

test_that(".pool_ancombc2_res leaves identical tables unchanged", {
    imputed <- pooled_fixture(m = 2)
    res <- quiet_ancombc(run_diff_abundance(
        imputed, feature_type = "taxa", fix_effects = "BMI", rand_effect = NULL,
        reference_level = "healthy", verbose = FALSE
    ))
    one <- res$imputation_res[[1]]
    pooled <- .pool_ancombc2_res(list(one, one, one))

    expect_equal(pooled$lfc_diseaseT2D, one$lfc_diseaseT2D)
    expect_equal(pooled$se_diseaseT2D, one$se_diseaseT2D)
    expect_true(all(pooled$sign_consistent_diseaseT2D | one$lfc_diseaseT2D == 0, na.rm = TRUE))
})
