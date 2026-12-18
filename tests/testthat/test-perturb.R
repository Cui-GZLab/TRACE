make_perturbation_example <- function() {
  data.frame(A = "R", B = c("T1", "T2"), C = c("U1", "U2"),
             Auc.ave_0 = 0.5, Exp.scale_0 = c(0.8, 0.6),
             Norm.Freq.tf.fullchain_0 = c(0.75, 0.5),
             Auc.ave_1 = c(0.4, 0.25), Exp.scale_1 = c(0.9, 0.7),
             Norm.Freq.tf.fullchain_1 = c(1, 0.5),
             check.names = FALSE)
}

test_that("robust perturbation scoring assigns second-order targets correctly", {
  result <- calculate_perturbation(make_perturbation_example(), c("A", "B", "C"),
                                   compatibility = "robust")
  first <- result[result$Stage == "A", ]
  expect_equal(first$perturb.score, 0.606875)
  expect_equal(first$Target1, "T1")
  expect_equal(first$T1importance, 0.735)
})

test_that("demo perturbation mode reproduces incomplete-set indexing", {
  result <- calculate_perturbation(make_perturbation_example(), c("A", "B", "C"),
                                   compatibility = "demo")
  first <- result[result$Stage == "A", ]
  expect_equal(first$perturb.score, 0.6375)
  expect_equal(first$Target1, "T1")
  expect_equal(first$T1importance, 0.7875)
})

test_that("single-target zero-importance behavior is explicit", {
  example <- make_perturbation_example()[1, ]
  example$Exp.scale_0 <- 0
  example$Norm.Freq.tf.fullchain_0 <- 0
  example$Exp.scale_1 <- 0
  example$Norm.Freq.tf.fullchain_1 <- 0
  demo <- calculate_perturbation(example, c("A", "B", "C"), compatibility = "demo")
  robust <- calculate_perturbation(example, c("A", "B", "C"), compatibility = "robust")
  expect_true(is.na(demo$Target1[demo$Stage == "A"]))
  expect_equal(robust$Target1[robust$Stage == "A"], "T1")
})

test_that("demo mode retains the previous target after an undefined comparison", {
  example <- rbind(make_perturbation_example(), make_perturbation_example()[1, ])
  example$A <- c("R1", "R1", "R2")
  example$B[3] <- "T3"
  example$C[3] <- "U3"
  example[3, c("Exp.scale_0", "Norm.Freq.tf.fullchain_0",
               "Exp.scale_1", "Norm.Freq.tf.fullchain_1")] <- 0
  demo <- calculate_perturbation(example, c("A", "B", "C"), compatibility = "demo")
  robust <- calculate_perturbation(example, c("A", "B", "C"), compatibility = "robust")
  expect_equal(demo$Target1[demo$Stage == "A" & demo$TFs == "R2"], "T1")
  expect_equal(demo$T1importance[demo$Stage == "A" & demo$TFs == "R2"], 0.7875)
  expect_equal(robust$Target1[robust$Stage == "A" & robust$TFs == "R2"], "T3")
  expect_equal(robust$T1importance[robust$Stage == "A" & robust$TFs == "R2"], 0)
})

test_that("demo top-regulator selection removes incomplete rows before ranking", {
  perturbation <- data.frame(
    Stage = "A", TFs = c("R1", "R2", "R3"),
    perturb.score = c(3, 2, 1), Target1 = c("T1", NA, "T3"),
    T1importance = c(3, 2, 1), stringsAsFactors = FALSE
  )
  keep_all <- select_key_regulators(perturbation, top_n = 2, stages = "A")
  complete <- select_key_regulators(perturbation, top_n = 2, stages = "A", complete_only = TRUE)
  expect_equal(keep_all$TFs, c("R1", "R2"))
  expect_equal(complete$TFs, c("R1", "R3"))
})
