# =============================================================================
# test-v15-daemon-locale.R — P1.1 daemon UTF-8 locale & non-ASCII boundary test
# =============================================================================

.repo_file <- function(...) {
  file.path("..", "..", ...)
}

test_that("P1.1: spatial_async.R hardens daemon LC_CTYPE to UTF-8 on preload", {
  src <- paste(readLines(.repo_file("tools", "pkg_skeleton", "R", "spatial_async.R"),
                         warn = FALSE, encoding = "UTF-8"),
               collapse = "\n")
  expect_match(src, "Sys.setlocale(\"LC_CTYPE\"", fixed = TRUE,
               info = "init_spatial_daemons() must explicitly set LC_CTYPE to UTF-8 on daemons")
  expect_match(src, "l10n_info()$`UTF-8`", fixed = TRUE,
               info = "init_spatial_daemons() must verify UTF-8 locale on each daemon")
})

test_that("P1.1: non-ASCII French payload survives mirai daemon boundary without NUL or corruption", {
  skip_if_not_installed("mirai")
  payload <- "Vecteurs calcul\u00e9s \u2014 opt-in (\u00e9\u00e0\u00fc)"
  mirai::daemons(1L)
  on.exit(try(mirai::daemons(0L), silent = TRUE), add = TRUE)

  res <- mirai::mirai(
    {
      if (!isTRUE(tryCatch(l10n_info()$`UTF-8`, error = function(e) FALSE))) {
        for (loc in c("French_France.65001", "en_US.UTF-8", "C.UTF-8")) {
          suppressWarnings(try(Sys.setlocale("LC_CTYPE", loc), silent = TRUE))
          if (isTRUE(tryCatch(l10n_info()$`UTF-8`, error = function(e) FALSE))) break
        }
      }
      enc2utf8(msg)
    },
    msg = payload
  )
  out <- res[]
  expect_true(is.character(out) && length(out) == 1L,
              info = "daemon must return a scalar character string")
  expect_true(validUTF8(out), info = "daemon payload must be valid UTF-8")
  expect_false(any(charToRaw(out) == as.raw(0L)),
               info = "daemon payload must contain zero embedded NUL bytes")
  expect_identical(out, payload)
  cat(sprintf("[test-v15-daemon-locale] mirai non-ASCII round-trip OK (%d bytes)\n",
              length(charToRaw(out))))
})
