## Unit tests for the internal multiple-imputation pooling helpers

test_that(".recover_t_df recovers the degrees of freedom used for t-test p-values", {
    df_true <- c(2, 3, 7.5, 15, 35, 120, 1000, 15.3)
    W <- c(0.4, -1.2, 2.5, 3.1, -0.2, 4, 1.7, 0.05)
    p <- 2 * stats::pt(abs(W), df = df_true, lower.tail = FALSE)

    recovered <- .recover_t_df(W, p)
    expect_equal(recovered, df_true, tolerance = 1e-6)

    ## matrix shape is preserved
    rec_mat <- .recover_t_df(matrix(W, 2), matrix(p, 2))
    expect_equal(dim(rec_mat), c(2L, 4L))
})

test_that(".recover_t_df returns NA or Inf for ill-posed cells", {
    W <- c(NA, 0, 50, 1.5, 2)
    p <- c(0.5, 1, 0, NA, 2 * stats::pnorm(2, lower.tail = FALSE))
    rec <- .recover_t_df(W, p)

    expect_true(is.na(rec[1])) # missing statistic
    expect_true(is.na(rec[2])) # W = 0, p = 1
    expect_true(is.na(rec[3])) # p-value underflow
    expect_true(is.na(rec[4])) # missing p-value
    expect_true(is.infinite(rec[5])) # normal reference
})

test_that(".pool_rubin_matrix reproduces mice::pool.scalar row by row", {
    set.seed(99)
    Q <- matrix(rnorm(20, mean = 0.8, sd = 0.3), nrow = 4)
    U <- matrix(runif(20, 0.01, 0.08), nrow = 4)
    dfcom <- c(Inf, 30, 8, 3)

    pooled <- .pool_rubin_matrix(Q, U, dfcom)

    for (i in seq_len(nrow(Q))) {
        ref <- mice::pool.scalar(Q[i, ], U[i, ], n = dfcom[i] + 1, k = 1)
        expect_equal(pooled$estimate[i], ref$qbar)
        expect_equal(pooled$se[i], sqrt(ref$t))
        expect_equal(pooled$df[i], ref$df)
        expect_equal(pooled$fmi[i], ref$fmi)
        expect_equal(pooled$riv[i], ref$r)
        expect_equal(
            pooled$p[i],
            2 * stats::pt(abs(ref$qbar / sqrt(ref$t)), df = ref$df, lower.tail = FALSE)
        )
    }

    ## Rubin's total variance: T = Ubar + (1 + 1/m) B
    m <- ncol(Q)
    manual_t <- rowMeans(U) + (1 + 1 / m) * apply(Q, 1, stats::var)
    expect_equal(pooled$se^2, manual_t)
})

test_that(".pool_rubin_matrix flags sign consistency and skips incomplete rows", {
    Q <- rbind(
        c(1.0, 1.2, 0.9), # consistent positive
        c(0.4, -0.1, 0.6), # one sign flip
        c(NA, 0.3, 0.2) # not estimable in one imputation
    )
    U <- matrix(0.04, nrow = 3, ncol = 3)

    pooled <- .pool_rubin_matrix(Q, U, dfcom = 20)

    expect_true(pooled$sign_consistent[1])
    expect_false(pooled$sign_consistent[2])
    expect_true(is.na(pooled$estimate[3]))
    expect_true(is.na(pooled$p[3]))
    expect_equal(pooled$n_valid, c(3L, 3L, 2L))
})

test_that("pooling identical completed datasets leaves estimates unchanged", {
    Q <- matrix(rep(c(0.5, -1.3), each = 5), nrow = 2, byrow = TRUE)
    U <- matrix(rep(c(0.02, 0.09), each = 5), nrow = 2, byrow = TRUE)

    pooled <- .pool_rubin_matrix(Q, U, dfcom = c(40, 40))

    expect_equal(pooled$estimate, c(0.5, -1.3))
    expect_equal(pooled$se, sqrt(c(0.02, 0.09)))
    expect_equal(pooled$b, c(0, 0))
})

test_that(".columns_identical_across compares selected columns and rows", {
    md1 <- data.frame(sample_id = c("a", "b", "c"), BMI = c(20, 25, 30), age = c(1, 2, 3))
    md2 <- md1
    md2$BMI[3] <- 31

    expect_true(.columns_identical_across(list(md1, md1), "BMI"))
    expect_false(.columns_identical_across(list(md1, md2), "BMI"))
    expect_true(.columns_identical_across(list(md1, md2), "age"))
    expect_true(.columns_identical_across(list(md1, md2), "BMI", rows = c("a", "b")))
    expect_true(.columns_identical_across(list(md1, md2), character(0)))
})

test_that(".resolve_imputation_plan chooses pooled, single and exploratory analyses", {
    observed <- data.frame(
        sample_id = paste0("s", 1:4),
        disease = c("A", "A", "B", "B"),
        BMI = c(20, NA, 30, NA),
        age = c(30, 40, 50, 60)
    )
    completed <- lapply(1:3, function(k) {
        md <- observed
        md$BMI[is.na(md$BMI)] <- 22 + k
        md
    })

    plain <- structure(list(metadata = observed), class = "micara_input")
    imputed <- structure(
        list(
            metadata = observed,
            imputation_performed = TRUE,
            imputed_vars = "BMI",
            imputed_metadata = completed
        ),
        class = c("micara_imputed", "micara_input")
    )

    ## no imputations available
    plan0 <- .resolve_imputation_plan(plain, "BMI", verbose = FALSE)
    expect_false(plan0$pooled)
    expect_equal(plan0$m, 1L)

    ## imputed covariate in the model -> pooled across all m datasets
    plan1 <- .resolve_imputation_plan(imputed, c("age", "BMI"), verbose = FALSE)
    expect_true(plan1$pooled)
    expect_equal(plan1$m, 3L)
    expect_length(plan1$metadata_list, 3L)
    expect_equal(plan1$imputed_vars_used, "BMI")

    ## imputed covariate not in the model -> one analysis suffices
    plan2 <- .resolve_imputation_plan(imputed, "age", verbose = FALSE)
    expect_false(plan2$pooled)
    expect_length(plan2$metadata_list, 1L)
    expect_false(anyNA(plan2$metadata_list[[1]]$age))

    ## pool_imputations = FALSE -> first completed dataset with a warning
    expect_warning(
        plan3 <- .resolve_imputation_plan(imputed, "BMI", pool_imputations = FALSE, verbose = FALSE),
        "ignore the uncertainty"
    )
    expect_false(plan3$pooled)
    expect_equal(plan3$metadata_list[[1]], completed[[1]])

    expect_error(
        .resolve_imputation_plan(imputed, "BMI", pool_imputations = NA, verbose = FALSE),
        "'pool_imputations' must be TRUE or FALSE"
    )
})
