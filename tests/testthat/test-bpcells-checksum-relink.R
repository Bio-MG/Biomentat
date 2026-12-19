# =============================================================================
# test-bpcells-checksum-relink.R — Gate #20 BPCells Checksum & Relink Tests
# =============================================================================
# Verifies:
#   1. Deterministic, path-independent directory/file checksums via
#      ts_session_asset_checksum() (NULL on missing/empty dirs, 1-byte sensitivity).
#   2. Relocated BPCells asset discovery and relink via
#      ts_session_checkpoint_validate(..., search_dirs = ...) +
#      ts_session_checkpoint_restore_plan() + ts_session_checkpoint_restore_apply().
#   3. Tampered asset detection (status = "checksum_mismatch", honest loss).
#   4. Live Seurat + BPCells matrix relink via sc_bpcells_relink_matrix_dir().
# =============================================================================

local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."), winslash = "/")
  source(file.path(root, "tools", "pkg_skeleton", "R", "session_checkpoint.R"), local = FALSE)
  source(file.path(root, "tools", "pkg_skeleton", "R", "sc_bpcells.R"), local = FALSE)
})

.bp_relink_scratch_store <- function() {
  d <- tempfile(pattern = "ts_bp_store_")
  dir.create(d, recursive = TRUE)
  d
}

.bp_relink_tiny_layers <- function(layer3 = ts_session_checkpoint_layer3()) {
  list(
    layer1 = list(sc_obj = list(stub = "tiny_sc")),
    layer2 = ts_session_checkpoint_layer2(
      pipeline_steps_completed = c("qc", "norm"),
      business_state = list(has_data = TRUE, object_class = "Seurat")
    ),
    layer3 = layer3,
    dataset_ids = "ds_bp_relink"
  )
}

.bp_make_mock_bpcells_dir <- function(dir_path) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
  writeBin(as.raw(c(1L, 2L, 3L, 4L, 5L)), file.path(dir_path, "val"))
  writeBin(as.raw(c(10L, 20L, 30L)), file.path(dir_path, "index"))
  writeLines("version=1", file.path(dir_path, "version"))
  dir_path
}

test_that("ts_session_asset_checksum is deterministic across copies, 1-byte sensitive, and NULL on empty/missing dirs", {
  empty_dir <- tempfile(pattern = "ts_cs_empty_")
  dir.create(empty_dir, recursive = TRUE)
  on.exit(unlink(empty_dir, recursive = TRUE, force = TRUE), add = TRUE)
  expect_null(ts_session_asset_checksum(empty_dir, kind = "dir"))
  expect_null(ts_session_asset_checksum(tempfile(pattern = "ts_cs_missing_"), kind = "dir"))

  root1 <- tempfile(pattern = "ts_cs_a_")
  root2 <- tempfile(pattern = "ts_cs_b_")
  on.exit(unlink(c(root1, root2), recursive = TRUE, force = TRUE), add = TRUE)
  d1 <- .bp_make_mock_bpcells_dir(file.path(root1, "bp_mat"))
  d2 <- .bp_make_mock_bpcells_dir(file.path(root2, "relocated_name"))

  cs1 <- ts_session_asset_checksum(d1, kind = "dir")
  cs2 <- ts_session_asset_checksum(d2, kind = "dir")
  expect_true(is.character(cs1) && length(cs1) == 1L && nzchar(cs1))
  expect_identical(cs1, cs2)

  # 1-byte edit changes checksum
  writeBin(as.raw(c(1L, 2L, 3L, 4L, 99L)), file.path(d2, "val"))
  cs3 <- ts_session_asset_checksum(d2, kind = "dir")
  expect_false(identical(cs1, cs3))
})

test_that("moved BPCells asset is relinked by checksum across validate, plan, and apply", {
  store <- .bp_relink_scratch_store()
  orig_root <- tempfile(pattern = "ts_bp_orig_")
  search_root <- tempfile(pattern = "ts_bp_search_")
  on.exit(unlink(c(store, orig_root, search_root), recursive = TRUE, force = TRUE), add = TRUE)

  bp_orig <- .bp_make_mock_bpcells_dir(file.path(orig_root, "bpcells_counts"))
  expected_cs <- ts_session_asset_checksum(bp_orig, kind = "dir")

  layers <- .bp_relink_tiny_layers(
    layer3 = ts_session_checkpoint_layer3(list(
      bpcells_dir = list(path = bp_orig, kind = "dir")
    ))
  )
  ck <- ts_session_checkpoint_write(layers, dir = store, trigger = "manual")
  expect_true(ck$ok)

  # Move the directory to a new nested location under search_root
  bp_moved <- file.path(search_root, "archive", "ds_bp_relink", "bpcells_counts_moved")
  dir.create(dirname(bp_moved), recursive = TRUE)
  expect_true(file.rename(bp_orig, bp_moved))
  expect_false(dir.exists(bp_orig))

  # Without search_dirs -> missing
  v_miss <- ts_session_checkpoint_validate(ck$id, dir = store)
  expect_identical(v_miss$assets$bpcells_dir$status, "missing")
  expect_false(v_miss$assets$bpcells_dir$recoverable)

  # With search_dirs -> relinked
  v_ok <- ts_session_checkpoint_validate(ck$id, dir = store, search_dirs = search_root)
  expect_true(v_ok$valid)
  expect_length(v_ok$losses, 0L)
  expect_identical(v_ok$assets$bpcells_dir$status, "relinked")
  expect_true(isTRUE(v_ok$assets$bpcells_dir$checksum_match))
  expect_identical(v_ok$assets$bpcells_dir$checksum, expected_cs)
  expect_identical(v_ok$assets$bpcells_dir$relinked_path,
                   normalizePath(bp_moved, winslash = "/", mustWork = FALSE))

  plan <- ts_session_checkpoint_restore_plan(ck$id, dir = store, search_dirs = search_root)
  expect_true(plan$ok)
  expect_identical(plan$assets$bpcells_dir$resolution, "relinked")
  expect_identical(plan$assets$bpcells_dir$relinked_path,
                   normalizePath(bp_moved, winslash = "/", mustWork = FALSE))

  res <- ts_session_checkpoint_restore_apply(plan, list(sc_obj_epoch = 0L, bulk_obj_epoch = 0L))
  expect_true(res$ok)
  expect_identical(res$container$session_checkpoint_assets$bpcells_dir$resolution, "relinked")
  expect_identical(res$container$session_checkpoint_assets$bpcells_dir$relinked_path,
                   normalizePath(bp_moved, winslash = "/", mustWork = FALSE))
})

test_that("tampered BPCells asset triggers checksum_mismatch and honest loss", {
  store <- .bp_relink_scratch_store()
  orig_root <- tempfile(pattern = "ts_bp_tamper_")
  on.exit(unlink(c(store, orig_root), recursive = TRUE, force = TRUE), add = TRUE)

  bp_dir <- .bp_make_mock_bpcells_dir(file.path(orig_root, "bpcells_counts"))
  layers <- .bp_relink_tiny_layers(
    layer3 = ts_session_checkpoint_layer3(list(
      bpcells_dir = list(path = bp_dir, kind = "dir")
    ))
  )
  ck <- ts_session_checkpoint_write(layers, dir = store, trigger = "manual")
  expect_true(ck$ok)

  # Tamper with file inside original dir
  writeBin(as.raw(c(9L, 9L, 9L)), file.path(bp_dir, "val"))

  v <- ts_session_checkpoint_validate(ck$id, dir = store, search_dirs = orig_root)
  expect_true(v$valid)
  expect_identical(v$assets$bpcells_dir$status, "checksum_mismatch")
  expect_false(isTRUE(v$assets$bpcells_dir$checksum_match))
  expect_false(v$assets$bpcells_dir$recoverable)
  expect_true(any(grepl("checksum mismatch", v$losses, fixed = TRUE)))

  plan <- ts_session_checkpoint_restore_plan(ck$id, dir = store, search_dirs = orig_root)
  expect_identical(plan$items[["asset:bpcells_dir"]]$resolution, "lost")
  res <- ts_session_checkpoint_restore_apply(plan, list())
  expect_false("bpcells_dir" %in% names(res$container$session_checkpoint_assets))
})

test_that("sc_bpcells_relink_matrix_dir rebinds moved BPCells matrix on Seurat object and rejects wrong checksum", {
  skip_if_not_installed("BPCells")
  skip_if_not_installed("Seurat")
  skip_if_not_installed("Matrix")

  set.seed(42)
  mat <- Matrix::rsparsematrix(30, 12, density = 0.25)
  mat@x <- abs(round(mat@x * 10)) + 1
  rownames(mat) <- paste0("Gene", seq_len(nrow(mat)))
  colnames(mat) <- paste0("Cell", seq_len(ncol(mat)))

  d_orig <- tempfile(pattern = "ts_bp_live_")
  d_moved <- tempfile(pattern = "ts_bp_moved_")
  on.exit(unlink(c(d_orig, d_moved), recursive = TRUE, force = TRUE), add = TRUE)

  BPCells::write_matrix_dir(mat, dir = d_orig, overwrite = TRUE)
  expected_cs <- ts_session_asset_checksum(d_orig, kind = "dir")
  disk_mat <- BPCells::open_matrix_dir(d_orig)
  seu <- Seurat::CreateSeuratObject(counts = disk_mat)

  # Move directory
  expect_true(file.rename(d_orig, d_moved))

  # Wrong checksum must raise sc_bpcells_error
  expect_error(
    sc_bpcells_relink_matrix_dir(seu, d_moved, expected_checksum = "deadbeef"),
    class = "sc_bpcells_error"
  )

  # Matching checksum relinks cleanly and preserves exact counts
  relinked <- sc_bpcells_relink_matrix_dir(seu, d_moved, expected_checksum = expected_cs)
  expect_true(isTRUE(relinked$relinked))
  expect_identical(relinked$checksum, expected_cs)
  rebound_counts <- as.matrix(SeuratObject::LayerData(relinked$object, assay = "RNA", layer = "counts"))
  expect_equal(unname(rebound_counts), unname(as.matrix(mat)))
})
