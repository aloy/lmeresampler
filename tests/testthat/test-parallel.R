test_that("documented foreach parallel bootstrap example is reproducible", {
  skip_on_cran()
  skip_if_not_installed("foreach")
  skip_if_not_installed("doParallel")
  skip_if_not_installed("lme4")

  rd_path <- testthat::test_path("..", "..", "man", "bootstrap.Rd")
  if (file.exists(rd_path)) {
    rd <- rd_path
  } else {
    rd_db <- tryCatch(tools::Rd_db("lmeresampler"), error = function(e) NULL)
    rd <- rd_db[["bootstrap.Rd"]]
    skip_if(is.null(rd))
  }

  ex_lines <- capture.output(tools::Rd2ex(rd, commentDontrun = TRUE))
  start <- grep("## Running a bootstrap in parallel via foreach", ex_lines)[1]
  stop_idx <- grep("^##D stopCluster\\(cl\\)$", ex_lines)
  stop_idx <- stop_idx[stop_idx > start][1]
  expect_false(is.na(start))
  expect_false(is.na(stop_idx))

  code_lines <- sub("^##D ?", "", ex_lines[start:stop_idx])
  code_lines <- sub("rep\\(250, 2\\)", "rep(5, 2)", code_lines)
  expr <- parse(text = code_lines)

  vcmodA <- lme4::lmer(
    mathAge11 ~ mathAge8 + gender + class + (1 | school),
    data = jsp728
  )

  run_example <- function() {
    on.exit(foreach::registerDoSEQ(), add = TRUE)
    env <- new.env(parent = globalenv())
    env$vcmodA <- vcmodA
    tryCatch(
      eval(expr, envir = env),
      error = function(e) {
        if (exists("cl", envir = env, inherits = FALSE)) {
          try(parallel::stopCluster(env$cl), silent = TRUE)
        }
        stop(e)
      }
    )
    env$b_parallel
  }

  res1 <- run_example()
  res2 <- run_example()

  expect_s3_class(res1, "lmeresamp")
  expect_equal(res1$B, 10)
  expect_identical(res1$replicates, res2$replicates)
  expect_identical(res1$stats, res2$stats)
  expect_false(
    identical(
      unname(as.matrix(res1$replicates[1:5, ])),
      unname(as.matrix(res1$replicates[6:10, ]))
    )
  )
})

test_that("seeded prescheduled foreach bootstrap is reproducible with more tasks than workers", {
  skip_on_cran()
  skip_if_not_installed("foreach")
  skip_if_not_installed("doParallel")
  skip_if_not_installed("lme4")

  vcmodA <- lme4::lmer(
    mathAge11 ~ mathAge8 + gender + class + (1 | school),
    data = jsp728
  )

  run_parallel <- function() {
    `%dopar%` <- foreach::`%dopar%`
    cl <- parallel::makeCluster(2, type = "PSOCK")
    on.exit(foreach::registerDoSEQ(), add = TRUE)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    doParallel::registerDoParallel(cl)
    parallel::clusterSetRNGStream(cl, iseed = 1234)

    foreach::foreach(
      B = rep(5, 4),
      .combine = combine_lmeresamp,
      .export = "vcmodA",
      .packages = c("lmeresampler", "lme4"),
      .options.snow = list(preschedule = TRUE)
    ) %dopar% {
      bootstrap(vcmodA, .f = lme4::fixef, type = "parametric", B = B)
    }
  }

  res1 <- run_parallel()
  res2 <- run_parallel()

  expect_s3_class(res1, "lmeresamp")
  expect_equal(res1$B, 20)
  expect_equal(nrow(res1$replicates), 20)
  expect_identical(res1$replicates, res2$replicates)
  expect_identical(res1$stats, res2$stats)
})
