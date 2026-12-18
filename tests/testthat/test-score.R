test_that("link scoring supports power and linear regulon terms", {
  links <- data.frame(Regulon = c("R", "R"), TFs = c("A", "B"),
                      Freq.tf = 2, pre = "S1", nex = "S2",
                      Exp.scale = c(0.5, 1), Auc.ave = 0.5,
                      Change = c(0.02, -0.02))
  power <- score_regulon_links(links, score_mode = "power")
  linear <- score_regulon_links(links, score_mode = "linear")
  expect_equal(power$Score, 0.02 + links$Exp.scale + 10^0.5)
  expect_equal(linear$Score, 0.02 + links$Exp.scale + 10 * 0.5)
  expect_true(all(power$selected))
})

test_that("target selection honors n_targets", {
  links <- data.frame(Regulon = c("R", "R"), TFs = c("A", "B"),
                      Freq.tf = 2, pre = "S1", nex = "S2",
                      Exp.scale = c(1, 0.5), Auc.ave = 0.5,
                      Change = c(0.02, 0.02))
  scored <- score_regulon_links(links, n_targets = 1)
  expect_equal(sum(scored$selected), 1)
  expect_equal(scored$TFs[scored$selected], "A")
})

test_that("impulse evaluation returns positive finite values", {
  value <- eval_impulse(c(1, 2, 3, 1, 0, 1), c(-1, 0, 1, 2))
  expect_length(value, 4)
  expect_true(all(is.finite(value)))
  expect_true(all(value >= 10^(-10)))
})
