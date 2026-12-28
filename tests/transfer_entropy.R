check_te <- function(folder = "output/transfer_entropy") {
  read_table <- function(name) read.csv(file.path(folder, paste0(name, ".csv")))
  bouts <- read_table("bouts")
  events <- read_table("events")
  units <- read_table("recordings")
  tests <- read_table("tests")
  keep <- subset(bouts, eligible)
  key <- function(d) paste(d$name, d$bout)
  group <- function(d) paste(d$focal_species, d$type)
  stopifnot(all(bouts$eligible == (bouts$duration > 600)), nrow(keep) == 119,
            identical(as.integer(table(group(keep))), c(20L, 29L, 40L, 30L)),
            identical(as.integer(table(group(unique(keep[c("focal_species","type","name")])))),
                      c(20L, 18L, 40L, 16L)))
  check <- function(x, y) stopifnot(length(x) == length(y), all(abs(x - y) < 1e-10))
  stopifnot(all(is.finite(events$net)), !anyDuplicated(events$seed),
            setequal(events$variable, c("x", "y", "step", "pause", "heading", "turn")))
  check(events$net, events$ante_post - events$post_ante)
  for (h in unique(events$history)) {
    test <- subset(tests, history == h)
    stopifnot(nrow(test) == 24L, all(test$alternative == "two.sided"))
    check(test$p_holm, p.adjust(test$p.value, "holm"))
    for (v in unique(events$variable)) {
      e <- subset(events, history == h & variable == v)
      u <- subset(units, history == h & variable == v)
      stopifnot(nrow(e) == 119, setequal(key(e), key(keep)), nrow(u) == 94, !anyDuplicated(u$name))
      check(e$observations, e$steps + (v %in% c("x", "y")) - (v == "turn"))
      check(u$net, tapply(e$net, e$name, mean)[u$name])
      for (g in unique(group(u))) {
        r <- t.test(u$net[group(u) == g])
        row <- test[test$variable == v & group(test) == g, ]
        check(c(row$estimate, row$p.value), c(r$estimate, r$p.value))
      }
    }
  }
  message("PASS: continuous bouts, within-recording averages and two-sided TE tests")
}

check_te()
