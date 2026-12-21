test_that("impute_metadata validates S3 input class", {
    d <- make_test_data()

    # Must fail if passed a raw data frame or list rather than micara_input object
    expect_error(
        impute_metadata(d$metadata),
        "'micara_obj' must be the output of validate_inputs"
    )
})

test_that("impute_metadata exits early when no variables contain missing values", {
    d <- make_test_data()
    validated <- expect_scale_warnings(
        validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    )
    if (is.null(validated$confounders)) validated$confounders <- c("age", "gender", "BMI")

    res <- impute_metadata(validated, verbose = FALSE)

    expect_s3_class(res, "micara_imputed")
    expect_false(res$imputation_performed)
    expect_null(res$mice_fit)
    expect_equal(res$metadata, validated$metadata)
})

test_that("impute_metadata blocks age_category as an imputation target", {
    d <- make_test_data()
    validated <- expect_scale_warnings(
        validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    )

    expect_error(
        impute_metadata(validated, impute_vars = "age_category", verbose = FALSE),
        "'age_category' should not be used as an imputation target"
    )
})

test_that("impute_metadata throws an error if specified impute_vars do not exist", {
    d <- make_test_data()
    validated <- expect_scale_warnings(
        validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    )

    expect_error(
        impute_metadata(validated, impute_vars = "non_existent_col", verbose = FALSE),
        "impute_vars not found in metadata"
    )
})

test_that("impute_metadata throws an error if disease contains missing values", {
    d <- make_test_data(covariate_missing_frac = 0.2)


    validated <- expect_scale_warnings(
        validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    )
    if (is.null(validated$confounders)) validated$confounders <- c("age", "gender", "BMI")

    # Inject NA into disease after validation
    validated$metadata$disease[1] <- NA

    expect_error(
        impute_metadata(validated, impute_vars = "BMI", verbose = FALSE),
        "'disease' contains missing values"
    )
})

test_that("impute_metadata executes MICE successfully and fills missing values", {
    d <- make_test_data(covariate_missing_frac = 0.2)
    expect_true(any(is.na(d$metadata$BMI)))

    validated <- expect_scale_warnings(
        validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    )
    if (is.null(validated$confounders)) validated$confounders <- c("age", "gender", "BMI")

    res <- impute_metadata(validated, impute_vars = "BMI", m = 2, verbose = FALSE)

    expect_s3_class(res, "micara_imputed")
    expect_true(res$imputation_performed)
    expect_false(any(is.na(res$metadata$BMI)))
    expect_s3_class(res$mice_fit, "mids")
})

test_that("impute_metadata imputes user-declared confounders by default", {
    d <- make_test_data(abundance_scale = "counts")
    d$metadata$antibiotics <- rep(c("yes", "no"), length.out = nrow(d$metadata))
    d$metadata$antibiotics[c(2, 5, 9)] <- NA
    
    validated <- validate_inputs(
        d$taxa, d$pathways, d$metadata,
        confounders = c("age", "antibiotics"),
        verbose = FALSE
    )
    res <- impute_metadata(validated, m = 2, verbose = FALSE)
    
    expect_identical(res$imputed_vars, "antibiotics")
    expect_false(anyNA(res$metadata$antibiotics))
})

## ------------------------------------------------------------------------
## Single imputation 
## ------------------------------------------------------------------------

test_that("impute_metadata uses single imputation by default", {
    d <- make_test_data(abundance_scale = "counts", covariate_missing_frac = 0.2)
    validated <- validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    
    expect_warning(
        res <- impute_metadata(validated, impute_vars = "BMI", verbose = FALSE),
        "m >= 5"
    )
    
    expect_equal(res$mice_fit$m, 1)
    expect_false(anyNA(res$metadata$BMI))
})

test_that("impute_metadata checks m and imputation_index", {
    d <- make_test_data(abundance_scale = "counts", covariate_missing_frac = 0.2)
    validated <- validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    
    expect_error(
        impute_metadata(validated, impute_vars = "BMI", m = 2, imputation_index = 3, verbose = FALSE),
        "'imputation_index' must be a whole number between 1 and m"
    )
    expect_error(impute_metadata(validated, m = 0, verbose = FALSE), "'m' must be a single positive")
})

test_that("imputed character covariates stay character", {
    d <- make_test_data(abundance_scale = "counts")
    d$metadata$antibiotics <- rep(c("yes", "no"), length.out = nrow(d$metadata))
    d$metadata$antibiotics[c(2, 5, 9)] <- NA
    validated <- validate_inputs(
        d$taxa, d$pathways, d$metadata,
        confounders = c("age", "antibiotics"), verbose = FALSE
    )
    
    expect_warning(
        res <- impute_metadata(validated, verbose = FALSE),
        "m >= 5"
    )
    
    expect_type(res$metadata$antibiotics, "character")
})

test_that("impute_metadata keeps every completed dataset", {
    d <- make_test_data(abundance_scale = "counts", covariate_missing_frac = 0.2)
    validated <- validate_inputs(d$taxa, d$pathways, d$metadata, verbose = FALSE)
    miss <- is.na(validated$metadata$BMI)
    
    res <- impute_metadata(validated, impute_vars = "BMI", m = 3,
                           imputation_index = 2, verbose = FALSE)
    
    expect_length(res$imputed_metadata, 3)
    expect_identical(res$metadata, res$imputed_metadata[[2]])
    for (k in 1:3) {
        completed <- res$imputed_metadata[[k]]
        expect_false(anyNA(completed$BMI))
        expect_identical(completed$BMI[!miss], validated$metadata$BMI[!miss])
    }
})