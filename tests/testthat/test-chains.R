test_that("complete chains are recursively connected", {
  first <- data.frame(Regulon = c("R", "R"), TFs = c("T1", "T2"),
                      pre = "A", nex = "B", selected = TRUE,
                      Exp.ave = 1, Change = 0.1, Auc.ave = 0.5,
                      Freq.tf = 2, Exp.scale = 1, Change.adj = 0.1, Score = 2)
  second <- data.frame(Regulon = c("T1", "T2"), TFs = c("U1", "U2"),
                       pre = "B", nex = "C", selected = TRUE,
                       Exp.ave = 1, Change = 0.1, Auc.ave = 0.5,
                       Freq.tf = 2, Exp.scale = 1, Change.adj = 0.1, Score = 2)
  chains <- build_dynamic_chains(rbind(first, second), c("A", "B", "C"))
  expect_equal(nrow(chains$chains), 2)
  expect_equal(chains$chains$Score.all, c(4, 4))
  frequencies <- recalculate_chain_frequencies(chains, c("A", "B", "C"))
  expect_true(all(c("Norm.Freq.tf.fullchain_0", "Norm.Freq.tf.fullchain_1") %in% colnames(frequencies)))
})
