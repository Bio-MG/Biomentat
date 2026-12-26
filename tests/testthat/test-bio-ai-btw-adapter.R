# =============================================================================
# test-bio-ai-btw-adapter.R — Pilot B ([sapho] Hidden Gem): btw read-only adapter
# =============================================================================

source_project_file("tools/pkg_skeleton/R/bio_ai_btw_adapter.R")

test_that("bio_ai_btw_summarize_object rejects unsafe classes", {
  f <- function() Sys.getenv("OPENAI_API_KEY")
  e <- new.env(parent = emptyenv())
  expect_match(bio_ai_btw_summarize_object(f, label = "fn"), "rejected: unsafe")
  expect_match(bio_ai_btw_summarize_object(e, label = "env"), "rejected: unsafe")
  expect_match(bio_ai_btw_summarize_object(~ x + y, label = "fml"), "rejected: unsafe")
})

test_that("bio_ai_btw_summarize_object redacts PII columns and caps output length", {
  df <- data.frame(
    gene = c("TP53", "BRCA1", "MYC"),
    logFC = c(2.1, -1.5, 0.8),
    patient_id = c("P001", "P002", "P003"),
    email = c("a@example.com", "b@example.com", "c@example.com"),
    stringsAsFactors = FALSE
  )

  txt_fb <- bio_ai_btw_summarize_object(df, label = "de", use_btw = FALSE, max_chars = 600L)
  expect_false(grepl("P001|a@example\\.com|patient_id|email", txt_fb))
  expect_match(txt_fb, "TP53|gene")
  expect_match(txt_fb, "redacted")

  if (bio_ai_btw_available()) {
    txt_btw <- bio_ai_btw_summarize_object(df, label = "de", use_btw = TRUE, max_chars = 600L)
    expect_false(grepl("P001|a@example\\.com|patient_id|email", txt_btw))
    expect_lte(nchar(txt_btw), 600L)
  }
})

test_that("bio_ai_btw_build_session_context combines allowlisted summaries safely", {
  ctx <- bio_ai_btw_build_session_context(
    list(
      de_table = data.frame(gene = c("G1", "G2"), logFC = c(1.2, -0.7), stringsAsFactors = FALSE),
      counts_dim = matrix(1:12, nrow = 3L, ncol = 4L),
      bad_closure = function() 1
    ),
    use_btw = FALSE,
    max_total_chars = 1000L
  )
  expect_match(ctx, "### de_table")
  expect_match(ctx, "### counts_dim")
  expect_match(ctx, "rejected: unsafe")
  expect_lte(nchar(ctx), 1000L)
  expect_identical(bio_ai_btw_build_session_context(list()), "")
})
