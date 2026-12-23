test_that("the startup message gives the GCMSprime fund details and can be silenced", {
  notice <- tryCatch(.onAttach(NULL, "GCMSprime"), packageStartupMessage = identity)
  expect_s3_class(notice, "packageStartupMessage")
  for (detail in c("https://icts.kuleuven.be/apps/fondsen/4001939/en/donate",
                   "KU Leuven", "BE45 7340 1941 7789", "+++400/0030/88578+++",
                   "dedicated contract", "tom.wenseleers@kuleuven.be")) {
    expect_match(conditionMessage(notice), detail, fixed = TRUE)
  }
  expect_silent(suppressPackageStartupMessages(.onAttach(NULL, "GCMSprime")))
})
