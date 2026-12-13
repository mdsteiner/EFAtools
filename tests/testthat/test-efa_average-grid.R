# .build_avg_grid() with user values that differ from every preset, so a user value that
# reaches a named type is visible.
grid_of <- function(estimator, type, rotation, ...) {
  args <- list(init_comm = "mac", criterion = 1e-4, criterion_type = "sum", abs_eigen = TRUE,
               max_iter = 500, start_method = "factanal", k_promax = 3, normalize = TRUE,
               P_type = "norm", precision = 1e-4, varimax_type = "kaiser", k_simplimax = 1e-6)
  do.call(.build_avg_grid, c(list(estimator = estimator, type = type, rotation = rotation),
                             utils::modifyList(args, list(...))))
}

test_that(".build_avg_grid takes the named types from the presets and drops duplicate rows", {
  g <- grid_of(c("PAF", "ML", "ULS"), c("EFAtools", "psych", "SPSS"), c("promax", "oblimin"))
  # For ML and ULS, the SPSS rows hold the same settings as the EFAtools rows, so they are
  # fitted once.
  expect_identical(rownames(g), paste0(
    rep(c("ftls_pf", "psch_pf", "spss_pf", "ftls_ml", "psch_ml", "ftls_ls", "psch_ls"),
        each = 2), ".blq2.", c("prmx", "oblq")))

  paf <- g[g$estimator == "PAF" & g$rotation == "promax", ]
  expect_identical(paf$max_iter, c(300, 50, 25))
  expect_identical(paf$criterion_type, c("sum", "sum", "max_individual"))
  expect_identical(paf$abs_eigen, c(TRUE, FALSE, TRUE))
  expect_identical(unique(paf$init_comm), "smc")
  expect_identical(unique(paf$criterion), 1e-3)
  expect_true(all(is.na(g$max_iter[g$estimator != "PAF"])))
  expect_identical(g$start_method[g$estimator == "ML"], rep("psych", 4))

  promax <- g[g$rotation == "promax", ]
  psych_row <- grepl("^psch", rownames(promax))
  expect_identical(promax$P_type, ifelse(psych_row, "unnorm", "norm"))
  expect_identical(promax$varimax_type, ifelse(psych_row, "svd", "kaiser"))
  expect_identical(unique(promax$k_promax), 4)
  # psych normalizes only varimax and promax.
  expect_identical(g$normalize, !(grepl("^psch", rownames(g)) & g$rotation == "oblimin"))
  expect_identical(unique(g$precision), 1e-5)

  orth <- grid_of("ML", c("EFAtools", "psych", "SPSS"), c("varimax", "quartimax"))
  expect_identical(rownames(orth),
                   paste0(rep(c("ftls_ml", "psch_ml"), each = 2), ".rth2.", c("vrmx", "orth")))
  expect_identical(orth$normalize, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(orth$varimax_type, c("kaiser", NA, "svd", NA))

  # k_simplimax has no preset: every type takes the user value.
  smp <- grid_of("ML", c("EFAtools", "psych", "SPSS"), c("simplimax", "oblimin"))
  expect_identical(smp$k_simplimax, c(1e-6, NA, 1e-6, NA))
  expect_identical(rownames(smp),
                   paste0(rep(c("ftls_ml", "psch_ml"), each = 2), ".blq2.", c("smplmx", "oblq")))

  # Without a rotation, the named types differ only in the PAF settings.
  none <- grid_of(c("PAF", "ML", "ULS"), c("EFAtools", "psych", "SPSS"), "none")
  expect_identical(rownames(none), c("ftls_pf", "psch_pf", "spss_pf", "ftls_ml", "ftls_ls"))
})

test_that(".build_avg_grid crosses the user arguments for type none", {
  g <- grid_of(c("PAF", "ML", "ULS"), "none", c("oblimin", "geominQ"),
               init_comm = c("smc", "mac"), criterion = c(1e-3, 1e-4),
               start_method = c("psych", "factanal"), k_promax = c(3, 4),
               P_type = c("norm", "unnorm"), precision = c(1e-4, 1e-5),
               k_simplimax = c(1e-5, 1e-6))
  # PAF: 2 init_comm x 2 criterion x 2 rotations x 2 precision; ML: 2 start_method x
  # 2 rotations x 2 precision; ULS: 2 rotations x 2 precision. The promax and simplimax
  # settings do not apply to these rotations.
  expect_identical(as.vector(table(g$estimator)[c("PAF", "ML", "ULS")]), c(16L, 8L, 4L))
  expect_identical(unique(g$max_iter[g$estimator == "PAF"]), 500)
  expect_setequal(g$start_method[g$estimator == "ML"], c("psych", "factanal"))
  expect_setequal(g$precision, c(1e-4, 1e-5))
})

### test .rot_grid

paf_base <- list(estimator = "PAF", init_comm = c("smc", "mac"), criterion = .001,
                 criterion_type = c("sum", "max_individual"), abs_eigen = c(FALSE, TRUE),
                 max_iter = 500, start_method = NA)
ml_base <- list(estimator = "ML", init_comm = NA, criterion = NA, criterion_type = NA,
                abs_eigen = NA, max_iter = 500, start_method = c("psych", "factanal"))

obl_grid_1 <- .rot_grid(paf_base, c("promax", "simplimax", "oblimin"), "oblq",
                        k_promax = c(3, 4), normalize = TRUE, P_type = c("norm", "unnorm"),
                        precision = 1e-5, varimax_type = c("kaiser", "svd"), k_simplimax = 30)
obl_grid_2 <- .rot_grid(paf_base, c("simplimax", "oblimin"), "oblq",
                        k_promax = c(3, 4), normalize = TRUE, P_type = c("norm", "unnorm"),
                        precision = 1e-5, varimax_type = c("kaiser", "svd"), k_simplimax = 30)
obl_grid_3 <- .rot_grid(paf_base, c("simplimax", "oblimin"), "oblq",
                        k_promax = NA, normalize = TRUE, P_type = NA, precision = 1e-5,
                        varimax_type = NA, k_simplimax = 30)
obl_grid_4 <- .rot_grid(ml_base, "oblimin", "oblq", k_promax = NA, normalize = TRUE,
                        P_type = NA, precision = 1e-5, varimax_type = NA, k_simplimax = NA)

test_that(".rot_grid works for oblique rotations", {
  ### tests for obl_grid_1 with vector-valued PAF arguments
  expect_s3_class(obl_grid_1, "data.frame")
  expect_named(obl_grid_1, c("estimator", "init_comm", "criterion", "criterion_type",
                            "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                            "normalize", "P_type", "precision", "varimax_type",
                            "k_simplimax"))
  expect_equal(nrow(obl_grid_1), 80)
  expect_equal(sum(is.na(obl_grid_1$k_simplimax)), 72)
  expect_equal(sum(is.na(obl_grid_1$k_promax)), 16)
  expect_equal(sum(is.na(obl_grid_1$varimax_type)), 16)
  expect_equal(unique(obl_grid_1$rotation), c("promax", "simplimax", "oblimin"))

  expect_s3_class(obl_grid_2, "data.frame")
  expect_named(obl_grid_2, c("estimator", "init_comm", "criterion", "criterion_type",
                             "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                             "normalize", "P_type", "precision", "varimax_type",
                             "k_simplimax"))
  expect_equal(nrow(obl_grid_2), 16)
  expect_equal(sum(is.na(obl_grid_2$k_promax)), 16)
  expect_equal(sum(is.na(obl_grid_2$varimax_type)), 16)
  expect_equal(unique(obl_grid_2$rotation), c("simplimax", "oblimin"))

  expect_equal(obl_grid_2, obl_grid_3)

  expect_s3_class(obl_grid_4, "data.frame")
  expect_named(obl_grid_4, c("estimator", "init_comm", "criterion", "criterion_type",
                             "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                             "normalize", "P_type", "precision", "varimax_type",
                             "k_simplimax"))
  expect_equal(nrow(obl_grid_4), 2)
  expect_equal(sum(is.na(obl_grid_4$k_simplimax)), 2)
  expect_equal(sum(is.na(obl_grid_4$k_promax)), 2)
  expect_equal(sum(is.na(obl_grid_4$varimax_type)), 2)
  expect_equal(unique(obl_grid_4$rotation), c("oblimin"))
  expect_equal(sum(is.na(obl_grid_4$init_comm)), 2)


})

orth_grid <- function(base, rotation, varimax_type) {
  .rot_grid(base, rotation, "orth", k_promax = NA, normalize = TRUE, P_type = NA,
            precision = 1e-5, varimax_type = varimax_type, k_simplimax = NA)
}
orth_grid_1 <- orth_grid(paf_base, c("varimax", "quartimax"), c("kaiser", "svd"))
orth_grid_2 <- orth_grid(paf_base, "quartimax", c("kaiser", "svd"))
orth_grid_3 <- orth_grid(paf_base, "quartimax", NA)
orth_grid_4 <- orth_grid(ml_base, "quartimax", NA)

test_that(".rot_grid works for orthogonal rotations", {
  ### tests for orth_grid_1 with vector-valued PAF arguments
  expect_s3_class(orth_grid_1, "data.frame")
  expect_named(orth_grid_1, c("estimator", "init_comm", "criterion", "criterion_type",
                             "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                             "normalize", "P_type", "precision", "varimax_type",
                             "k_simplimax"))
  expect_equal(nrow(orth_grid_1), 24)
  expect_equal(sum(is.na(orth_grid_1$varimax_type)), 8)
  expect_equal(sum(is.na(orth_grid_1$k_promax)), 24)
  expect_equal(unique(orth_grid_1$rotation), c("varimax", "quartimax"))

  expect_s3_class(orth_grid_2, "data.frame")
  expect_named(orth_grid_2, c("estimator", "init_comm", "criterion", "criterion_type",
                             "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                             "normalize", "P_type", "precision", "varimax_type",
                             "k_simplimax"))
  expect_equal(nrow(orth_grid_2), 8)
  expect_equal(sum(is.na(orth_grid_2$varimax_type)), 8)
  expect_equal(sum(is.na(orth_grid_2$k_promax)), 8)
  expect_equal(unique(orth_grid_2$rotation), c("quartimax"))

  expect_equal(orth_grid_2, orth_grid_3)

  expect_s3_class(orth_grid_4, "data.frame")
  expect_named(orth_grid_4, c("estimator", "init_comm", "criterion", "criterion_type",
                             "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                             "normalize", "P_type", "precision", "varimax_type",
                             "k_simplimax"))
  expect_equal(nrow(orth_grid_4), 2)
  expect_equal(sum(is.na(orth_grid_4$k_simplimax)), 2)
  expect_equal(sum(is.na(orth_grid_4$k_promax)), 2)
  expect_equal(sum(is.na(orth_grid_4$varimax_type)), 2)
  expect_equal(unique(orth_grid_4$rotation), c("quartimax"))
  expect_equal(sum(is.na(orth_grid_4$init_comm)), 2)

})


### test .type_grid

tg_ob <- .type_grid("PAF", c("smc", "mac"), .001,
                   c("sum", "max_individual"), c(FALSE, TRUE),
                   500, NA, "oblique", c(3, 4), TRUE, c("norm", "unnorm"),
                   1e-5, c("kaiser", "svd"), 30)
tg_ob2 <- .type_grid("PAF", c("smc", "mac"), .001,
                    c("sum", "max_individual"), c(FALSE, TRUE),
                    500, NA, c("oblimin", "promax"), c(3, 4), TRUE, c("norm", "unnorm"),
                    1e-5, c("kaiser", "svd"), 30)
tg_orth <- .type_grid("PAF", c("smc", "mac"), .001,
                    c("sum", "max_individual"), c(FALSE, TRUE),
                    500, NA, "orthogonal", c(3, 4), TRUE, c("norm", "unnorm"),
                    1e-5, c("kaiser", "svd"), 30)
tg_orth2 <- .type_grid("PAF", c("smc", "mac"), .001,
                      c("sum", "max_individual"), c(FALSE, TRUE),
                      500, NA, c("varimax", "quartimax"), c(3, 4), TRUE,
                      c("norm", "unnorm"), 1e-5, c("kaiser", "svd"), 30)
tg_nn <- .type_grid("PAF", c("smc", "mac"), .001,
                      c("sum", "max_individual"), c(FALSE, TRUE),
                      500, NA, "none", c(3, 4), TRUE, c("norm", "unnorm"),
                      1e-5, c("kaiser", "svd"), 30)

test_that(".type_grid works", {
  ### test errors
  expect_error(.type_grid("PAF", NA, NA, NA, NA, NA, NA, c("oblique", "none"), NA,
                          NA, NA, NA, NA, NA),
               class = "efa_rotation_length")
  expect_error(.type_grid("PAF", NA, NA, NA, NA, NA, NA, c("oblique", "varimax"), NA,
                          NA, NA, NA, NA, NA),
               class = "efa_rotation_length")
  expect_error(.type_grid("PAF", NA, NA, NA, NA, NA, NA, c("orthogonal", "varimax"),
                          NA, NA, NA, NA, NA, NA),
               class = "efa_rotation_length")
  expect_error(.type_grid("PAF", NA, NA, NA, NA, NA, NA, c("promax", "varimax"),
                          NA, NA, NA, NA, NA, NA),
               class = "efa_rotation_mismatch")

  expect_s3_class(tg_ob, "data.frame")
  expect_named(tg_ob, c("estimator", "init_comm", "criterion", "criterion_type",
                              "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                              "normalize", "P_type", "precision", "varimax_type",
                              "k_simplimax"))
  expect_equal(nrow(tg_ob), 104)
  expect_equal(sum(is.na(tg_ob$varimax_type)),
               nrow(tg_ob) - sum(tg_ob$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob$k_promax)),
               nrow(tg_ob) - sum(tg_ob$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob$P_type)),
               nrow(tg_ob) - sum(tg_ob$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob$k_simplimax)),
               nrow(tg_ob) - sum(tg_ob$rotation == "simplimax"))
  expect_equal(sort(unique(tg_ob$rotation)),
               sort(c("promax", "oblimin", "quartimin", "simplimax",
                 "bentlerQ", "geominQ")))

  expect_s3_class(tg_ob2, "data.frame")
  expect_named(tg_ob2, c("estimator", "init_comm", "criterion", "criterion_type",
                        "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                        "normalize", "P_type", "precision", "varimax_type",
                        "k_simplimax"))
  expect_equal(nrow(tg_ob2), 72)
  expect_equal(sum(is.na(tg_ob2$varimax_type)),
               nrow(tg_ob2) - sum(tg_ob2$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob2$k_promax)),
               nrow(tg_ob2) - sum(tg_ob2$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob2$P_type)),
               nrow(tg_ob2) - sum(tg_ob2$rotation == "promax"))
  expect_equal(sum(is.na(tg_ob2$k_simplimax)),
               nrow(tg_ob2) - sum(tg_ob2$rotation == "simplimax"))
  expect_equal(unique(tg_ob2$rotation),
               c("promax", "oblimin"))

  expect_s3_class(tg_orth, "data.frame")
  expect_named(tg_orth, c("estimator", "init_comm", "criterion", "criterion_type",
                        "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                        "normalize", "P_type", "precision", "varimax_type",
                        "k_simplimax"))
  expect_equal(nrow(tg_orth), 48)
  expect_equal(sum(is.na(tg_orth$varimax_type)),
               nrow(tg_orth) - sum(tg_orth$rotation == "varimax"))
  expect_equal(sort(unique(tg_orth$rotation)),
               sort(c("varimax", "quartimax", "equamax",
                      "bentlerT", "geominT")))

  expect_s3_class(tg_orth2, "data.frame")
  expect_named(tg_orth2, c("estimator", "init_comm", "criterion", "criterion_type",
                         "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                         "normalize", "P_type", "precision", "varimax_type",
                         "k_simplimax"))
  expect_equal(nrow(tg_orth2), 24)
  expect_equal(sum(is.na(tg_orth2$varimax_type)),
               nrow(tg_orth2) - sum(tg_orth2$rotation == "varimax"))
  expect_equal(unique(tg_orth2$rotation),
               c("varimax", "quartimax"))


  expect_s3_class(tg_nn, "data.frame")
  expect_named(tg_nn, c("estimator", "init_comm", "criterion", "criterion_type",
                           "abs_eigen", "max_iter", "start_method", "rotation", "k_promax",
                           "normalize", "P_type", "precision", "varimax_type",
                           "k_simplimax"))
  expect_equal(nrow(tg_nn), 8)
  expect_true(all(is.na(tg_nn$varimax_type)))
  expect_true(all(tg_nn$rotation == "none"))
  expect_true(all(is.na(tg_nn$k_promax)))
  expect_true(all(is.na(tg_nn$normalize)))
  expect_true(all(is.na(tg_nn$P_type)))
  expect_true(all(is.na(tg_nn$precision)))
  expect_true(all(is.na(tg_nn$k_simplimax)))

})


rm(grid_of, paf_base, ml_base, orth_grid, obl_grid_1, obl_grid_2, obl_grid_3, obl_grid_4,
   orth_grid_1, orth_grid_2, orth_grid_3, orth_grid_4, tg_ob, tg_ob2, tg_orth, tg_orth2, tg_nn)
