test_that(".SimulateJC agrees with closed-form JC on a two-tip tree", {
  set.seed(1)
  tr <- ape::read.tree(text = "(t1:0.3,t2:0.4);")
  for (k in c(2L, 5L)) {
    sim <- .SimulateJC(tr, 40000, k = k)
    tt <- 0.7
    expected <- 1 / k + (1 - 1 / k) * exp(-k * tt / (k - 1))
    expect_equal(mean(sim[1, ] == sim[2, ]), expected, tolerance = 0.01)
  }
})

test_that(".SimulateJC simulates parents before children", {
  set.seed(2)
  tr <- ape::read.tree(text = "((t1:0.01,t2:0.01):2,(t3:0.01,t4:0.01):0.01);")
  tr <- TreeTools::Preorder(tr)
  nTip <- 4L
  st <- .SimulateJC(tr, 20000, nodeStates = TRUE)
    long <- which(tr$edge.length == 2)
  a <- tr$edge[long, 1]
  b <- tr$edge[long, 2]
  expect_equal(
    mean(st[a, ] == st[b, ]),
    0.5 + 0.5 * exp(-2 * 2),
    tolerance = 0.02
  )
  expect_equal(mean(st[nTip + 1L, ]), 0.5, tolerance = 0.02)
  expect_equal(mean(st[seq_len(nTip), ]), 0.5, tolerance = 0.02)
  pair <- which(tr$edge[, 2] == 1L)
  expect_gt(mean(st[tr$edge[pair, 1], ] == st[1, ]), 0.97)
})

test_that(".SimulateJC returns tip rows only by default", {
  tr <- ape::rtree(6, tip.label = paste0("t", 1:6))
  sim <- .SimulateJC(tr, 3, k = 3L)
  expect_identical(dim(sim), c(6L, 3L))
  expect_true(all(sim %in% 0:2))
})
