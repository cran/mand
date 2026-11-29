testthat::test_that("Ver. 3.1 basis API and installed documentation are retained", {
    fml <- formals(mand::rbfunc)
    testthat::expect_identical(names(fml), c("imagedim", "seppix", "hispec", "mask", "brainpos", "..."))
    testthat::expect_identical(fml$hispec, FALSE)
    testthat::expect_null(fml$mask)
    testthat::expect_null(fml$brainpos)
    testthat::expect_true(is.function(mand::basisprod))
    testthat::expect_true(is.function(mand::rec))
    testthat::expect_true(is.function(mand::multirec))
        rd_database <- tryCatch(
            tools::Rd_db("mand"),
            error = function(e) {
                NULL
            }
        )

        if (is.null(rd_database)) {
            testthat::skip(
                paste(
                    "Installed Rd database is unavailable under",
                    "pkgload::load_all(); it will be checked",
                    "in the installed R CMD check environment."
                )
            )
        }
    rd_names <- names(rd_database)
    rbfunc_name <- rd_names[basename(rd_names) == "rbfunc.Rd"]
    basisprod_name <- rd_names[basename(rd_names) == "basisprod.Rd"]
    rec_name <- rd_names[basename(rd_names) == "rec.Rd"]
    multirec_name <- rd_names[basename(rd_names) == "multirec.Rd"]
    testthat::expect_length(rbfunc_name, 1L)
    testthat::expect_length(basisprod_name, 1L)
    testthat::expect_length(rec_name, 1L)
    testthat::expect_length(multirec_name, 1L)
    rd_text <- function(name) {
        paste(capture.output(tools::Rd2txt(rd_database[[name]])), collapse = " ")
    }
    rbfunc_text <- rd_text(rbfunc_name)
    basisprod_text <- rd_text(basisprod_name)
    rec_text <- rd_text(rec_name)
    multirec_text <- rd_text(multirec_name)
    testthat::expect_true(grepl("Additional Ver. 3.1 basis options", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("current", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("legacy", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("compact", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("format version 2", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("wendland_c2", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("bspline_linear", rbfunc_text, fixed = TRUE))
    testthat::expect_true(grepl("compact", basisprod_text, fixed = TRUE))
    testthat::expect_true(grepl("compact", rec_text, fixed = TRUE))
    testthat::expect_true(grepl("compact", multirec_text, fixed = TRUE))
})
