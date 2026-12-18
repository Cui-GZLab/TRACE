test_that("trace_data accepts demo metadata and aligns samples", {
  expression <- matrix(1:12, nrow = 3,
                       dimnames = list(paste0("G", 1:3), c("S2", "S1", "S4", "S3")))
  auc <- matrix(0.5, nrow = 1, ncol = 4,
                dimnames = list("R__A_B", c("S1", "S2", "S3", "S4")))
  metadata <- data.frame(Sample = c("S1", "S2", "S3", "S4"),
                         Stage = c("A", "A", "B", "B"), Time = c(1, 1, 2, 2),
                         row.names = c("S1", "S2", "S3", "S4"))
  targets <- data.frame(Regulon = "R", TFs = "G1", Freq = 2)
  input <- trace_data(expression, auc, metadata, targets, "G1", stages = c("A", "B"))
  expect_s3_class(input, "trace_data")
  expect_equal(colnames(input$expression_tpm), c("S2", "S1", "S4", "S3"))
  expect_equal(colnames(input$regulon_auc), colnames(input$expression_tpm))
  expect_equal(input$metadata$stage, c("A", "A", "B", "B"))
})

test_that("trace_data rejects non-matching samples", {
  expression <- matrix(1, dimnames = list("G", "S1"))
  auc <- matrix(1, dimnames = list("R", "S2"))
  metadata <- data.frame(Sample = "S1", Stage = "A")
  targets <- data.frame(Regulon = "R", TFs = "G", Freq = 2)
  expect_error(trace_data(expression, auc, metadata, targets, "G", stages = c("A", "B")),
               "No shared samples")
})
