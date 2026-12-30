
##
## Cost-Effectiveness Analysis: Who Should Be Offered PrEP, and at What Price?
## EpiModel Gallery (https://github.com/EpiModel/EpiModel-Gallery)
##
## Description: An HIV epidemic on a dynamic partnership network, followed for
##   the lifetime of everyone in it. PrEP is offered to people with at least 3,
##   2, 1, or 0 partners in the last 6 months. The simulation counts people;
##   prices are applied to the counts afterward. The analysis finds the highest
##   price at which each step up in eligibility is worth paying for, how much
##   of the benefit goes to people who never take PrEP, what the partner count
##   adds to a lottery with the same number of places, and how certain the
##   answers are.
##
## Authors: Samuel M. Jenness (Emory University),
##          Gregory Knowlton (University of Minnesota; original example, 2021)
## Date: December 2026
##

# Load EpiModel
suppressMessages(library(EpiModel))

# Standard Gallery unit test lines
rm(list = ls())
eval(parse(text = print(commandArgs(TRUE)[1])))

if (interactive() || exists("run_full")) {
  N <- 3000
  nsims <- 100
  ncores <- 10
  policy.years <- 40
  total.years <- 125
} else {
  N <- 500
  nsims <- 3
  ncores <- 1
  policy.years <- 3
  total.years <- 10
}

source("examples/cost-effectiveness/module-fx.R")


# 1. Inputs -------------------------------------------------------------------

# US death rates per person-year at ages 0 to 100 (same source as the
# si-vital-dynamics example), and the chance of being alive at ages 18 to 100
deaths.per.100k <- c(588.45, 24.8, 11.7, 14.55, 47.85, 88.2, 105.65, 127.2,
                     154.3, 206.5, 309.3, 495.1, 736.85, 1051.15, 1483.45,
                     2294.15, 3642.95, 6139.4, 13938.3)
death.rates <- rep(deaths.per.100k / 1e5, times = c(1, 4, rep(5, 16), 16))
survival <- cumprod(c(1, exp(-death.rates[19:100])))

# Average utility of US adults by age: under 25, 25-34, ..., 65-74, 75 and over
utility.age <- rep(c(0.919, 0.911, 0.841, 0.816, 0.815, 0.824, 0.811),
                   times = c(25, 10, 10, 10, 10, 10, 26))

# Average number of ongoing partners by activity group
mean.degree <- c(lower = 0.5, higher = 1.8, retired = 0)

# Uncertain inputs: one row per simulation. Each input is drawn once from each
# of nsims equal slices of its distribution (a Latin hypercube), so that even a
# modest number of simulations covers its whole range evenly. The effectiveness
# of PrEP is one minus a rate ratio of 0.25 (95% CI, 0.10 to 0.61).
set.seed(2026)
slices <- function() (sample(nsims) - runif(nsims)) / nsims
inputs <- data.frame(
  sim = seq_len(nsims),
  inf.prob = qunif(slices(), 0.0065, 0.0085),
  outside.rate = qunif(slices(), 0.003, 0.005),
  prep.eff = 1 - qlnorm(slices(), log(0.25), 0.46),
  treat.delay = qunif(slices(), 3, 5),
  treat.cost = qgamma(slices(), shape = 44, scale = 25000 / 44),
  utility.loss = qnorm(slices(), 0.11, 0.0077)
)


# 2. Population and network ---------------------------------------------------

# Attributes of n people, including the numbers that fix their luck in advance
draw_people <- function(n, age) {
  data.frame(
    age = age,
    activity = ifelse(age >= 65, "retired",
                      ifelse(runif(n) < 0.2, "higher", "lower")),
    status = "s",
    infTime = NA,
    willing = rbinom(n, 1, 0.5),
    lifespan = rexp(n),
    resistance = rexp(n),
    delay = rexp(n),
    lottery = runif(n),
    hazard = 0,
    exposure = 0,
    onPrep = 0
  )
}

# The starting population: ages in proportion to survival, and HIV at about
# the prevalence at which the epidemic without PrEP holds steady
draw_population <- function(N) {
  age <- sample(18:100, N, replace = TRUE, prob = survival) + runif(N)
  people <- draw_people(N, age)
  prevalence <- c(lower = 0.16, higher = 0.40, retired = 0.20)
  hiv <- which(runif(N) < prevalence[people$activity])
  people$status[hiv] <- ifelse(runif(length(hiv)) < 0.87, "t", "i")
  people$infTime[hiv] <- 1
  people
}

# People who turn 18 while transmission is being modeled. They arrive in the
# month after their birthday.
draw_newcomers <- function(N, months) {
  n <- rpois(1, N / sum(survival) * months / 12)
  cbind(at = sample(1 + seq_len(months), n, replace = TRUE),
        draw_people(n, 18 + runif(n) / 12))
}

# Partnerships last 6 months on average. The departure rate belongs to the
# people who form partnerships, ages 18 to 64, weighted by how many there are
# at each age. A plain average over ages 0 to 100 would be 9 times as high.
d.rate <- weighted.mean(death.rates[19:65], survival[1:47]) / 12
coef.diss <- dissolution_coefs(~offset(edges), duration = 6, d.rate = d.rate)

# Half of the partnership ends held by the higher-activity group are with each
# other. A partnership has two ends, so that is a quarter as many partnerships.
formation <- ~edges +
  nodefactor("activity", levels = I("higher")) +
  nodematch("activity", diff = TRUE, levels = I("higher")) +
  nodefactor("activity", levels = I("retired"))

fit_network <- function(people) {
  nw <- network_initialize(nrow(people))
  for (a in names(people)) {
    nw <- set_vertex_attribute(nw, a, people[[a]])
  }
  ends <- table(people$activity)[c("lower", "higher")] *
    mean.degree[c("lower", "higher")]
  target.stats <- round(c(sum(ends) / 2, ends[["higher"]],
                          ends[["higher"]] / 4, 0))
  suppressWarnings(suppressMessages(
    netest(nw, formation, target.stats, coef.diss, verbose = FALSE)
  ))
}

# Check the network on one population before running any epidemic
set.seed(1)
people <- draw_population(N)
est <- fit_network(people)
dx <- netdx(est, nsims = ifelse(N > 1000, 10, 2), nsteps = 120,
            ncores = ncores, verbose = FALSE,
            set.control.tergm = control.simulate.formula.tergm(
              MCMC.burnin.min = 1e4))
print(dx)

# Everyone who was partnered over 6 months, from the cumulative edgelist of a
# simulation with a network and nothing else
sim.nw <- suppressMessages(netsim(
  est, param.net(), init.net(),
  control.net(type = NULL, nsteps = 13, resimulate.network = TRUE,
              tergmLite = TRUE, cumulative.edgelist = TRUE,
              truncate.el.cuml = Inf, save.cumulative.edgelist = TRUE,
              set.control.tergm = control.simulate.formula.tergm(
                MCMC.burnin.min = 1e4),
              save.transmat = FALSE, verbose = FALSE)
))
el <- sim.nw$cumulative.edgelist$sim1
el <- as.matrix(unique(el[is.na(el$stop) | el$stop >= 8, c("head", "tail")]))
partners <- tabulate(el, nbins = N)

# Group number of each person: people connected by any chain of partnerships
# share a group, and a chain stops at anyone who is off
find_groups <- function(el, off) {
  el <- el[!off[el[, 1]] & !off[el[, 2]], , drop = FALSE]
  group <- seq_len(N)
  repeat {
    low <- pmin(group[el[, 1]], group[el[, 2]])
    new <- pmin(group, tapply(c(low, low, group), c(el, seq_len(N)), min))
    if (all(new == group)) {
      return(replace(group, off, NA))
    }
    group <- as.vector(new)
  }
}

# The same number of PrEP places, given two ways to people who can take them.
# People on HIV treatment do not transmit, so they also interrupt a chain.
treated <- people$status == "t"
can <- people$status == "s" & people$activity != "retired" &
  people$willing == 1
by.partners <- can & partners >= 3
by.lottery <- seq_len(N) %in% sample(which(can), sum(by.partners))
largest <- function(on.prep) max(table(find_groups(el, treated | on.prep)))
connected <- c(none = largest(rep(FALSE, N)), lottery = largest(by.lottery),
               partners = largest(by.partners))
connected

# Draw both on one layout, leaving out people with no link to the largest group
draw_network <- function(on.prep, main) {
  group <- find_groups(el, treated | on.prep)
  big <- which(group == as.numeric(names(which.max(table(group)))))
  inside <- el[, 1] %in% big & el[, 2] %in% big
  plot(xy, type = "n", axes = FALSE, xlab = "", ylab = "", asp = 1, main = main)
  segments(xy[el[, 1], 1], xy[el[, 1], 2], xy[el[, 2], 1], xy[el[, 2], 2],
           col = ifelse(inside, "#e34948", "#d9e0e6"),
           lwd = ifelse(inside, 1.1, 0.7))
  fill <- ifelse(seq_len(N) %in% big, "#e34948", "#b3bfca")
  fill[treated] <- "#1d9a8a"
  fill[on.prep] <- "#6250d6"
  points(xy, pch = 21, lwd = 0.4, col = "white", bg = fill,
         cex = ifelse(on.prep, 1.1, 0.7))
}
group <- find_groups(el, rep(FALSE, N))
shown <- which(group == as.numeric(names(which.max(table(group)))))
xy <- matrix(NA, N, 2)
shown.nw <- network_initialize(length(shown))
keep <- el[, 1] %in% shown
shown.nw <- add.edges(shown.nw, match(el[keep, 1], shown),
                      match(el[keep, 2], shown))
xy[shown, ] <- network.layout.fruchtermanreingold(shown.nw, NULL)
par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
draw_network(by.lottery, paste(sum(by.lottery), "PrEP places by lottery"))
draw_network(by.partners, paste(sum(by.partners), "places by partner count"))


# 3. Strategies ---------------------------------------------------------------

# The first five form a ladder: each step offers PrEP to more people. The last
# two change how the first step is run: the same number of places given out by
# lottery, and the same rule withdrawn after 20 years.
ladder <- c("No PrEP", "3+ partners", "2+ partners", "1+ partners", "Everyone")
strategies <- data.frame(
  strategy = c(ladder, "Lottery", "Withdrawn"),
  prep.rule = c("none", rep("partners", 4), "lottery", "partners"),
  prep.min = c(0, 3, 2, 1, 0, 0, 3),
  years = c(rep(policy.years, 6), policy.years / 2)
)

# Step 1 sets up the population, and steps 2 to 13 are a year without PrEP under
# any strategy, so the policy starts at step 14. The policy and transmission run
# for policy.years, and everyone alive is followed until total.years after the
# start of the policy. The prep module stays in the model after end.horizon
# because it has to take people off PrEP: removing a module leaves the
# attributes it sets as they were.
start <- 14
end.horizon <- start + 12 * policy.years
nsteps <- start + 12 * total.years - 1

control <- control.net(
  type = NULL,
  nsims = 1,
  ncores = 1,
  nsteps = nsteps,
  care.FUN = care,
  prep.FUN = prep,
  infection.FUN = infect,
  age_die.FUN = age_die,
  arrive.FUN = arrive,
  tally.FUN = tally,
  module.order = c("resim_nets.FUN", "summary_nets.FUN", "care.FUN",
                   "prep.FUN", "infection.FUN", "age_die.FUN", "arrive.FUN",
                   "nwupdate.FUN", "tally.FUN", "prevalence.FUN"),
  end.horizon = list(at = end.horizon,
                     modules = c("resim_nets.FUN", "summary_nets.FUN",
                                 "infection.FUN", "arrive.FUN")),
  resimulate.network = TRUE,
  tergmLite = TRUE,
  cumulative.edgelist = TRUE,
  truncate.el.cuml = 5,
  set.control.tergm = control.simulate.formula.tergm(MCMC.burnin.min = 1e4),
  save.transmat = FALSE,
  verbose = FALSE
)

# One strategy in one population. Every strategy starts from the same seed.
run_strategy <- function(est, newcomers, x, s, places = 0) {
  param <- param.net(
    inf.prob = x$inf.prob,
    act.rate = 5,
    outside.rate = x$outside.rate,
    mean.degree = mean.degree,
    treat.delay = x$treat.delay,
    prep.eff = x$prep.eff,
    prep.rule = s$prep.rule,
    prep.min = s$prep.min,
    prep.places = places,
    prep.start = start,
    prep.end = start + 12 * s$years - 1,
    death.rates = death.rates,
    death.rr.treated = 1.8,
    death.untreated = 0.03,
    utility.age = utility.age,
    newcomers = newcomers
  )
  set.seed(x$sim)
  sim <- suppressMessages(netsim(est, param, init.net(), control))
  as.data.frame(sim)
}

# Add up the months of each year: events, and person-years in each state
by_year <- function(d) {
  d <- d[d$time > 1, setdiff(names(d), c("sim", "s.num", "i.num", "num"))]
  year <- (d$time - start) %/% 12 + 1
  out <- rowsum(as.matrix(d[names(d) != "time"]), year, na.rm = TRUE)
  events <- grepl("flow", colnames(out))
  out[, !events] <- out[, !events] / 12
  data.frame(year = as.numeric(rownames(out)), out, row.names = NULL)
}

# One simulation: one population and one draw of the uncertain inputs, taken
# through all seven strategies
one_simulation <- function(i) {
  x <- inputs[i, ]
  set.seed(1e4 + x$sim)
  est <- fit_network(draw_population(N))
  newcomers <- draw_newcomers(N, end.horizon - 2)
  places <- 0
  out <- vector("list", nrow(strategies))
  for (j in seq_len(nrow(strategies))) {
    s <- strategies[j, ]
    d <- run_strategy(est, newcomers, x, s, places)
    if (s$strategy == "3+ partners") {
      places <- ifelse(is.na(d$prep), 0, d$prep)
    }
    out[[j]] <- cbind(strategy = s$strategy, sim = x$sim, by_year(d))
  }
  do.call(rbind, out)
}

future::plan("multisession", workers = ncores)
runs <- future.apply::future_lapply(seq_len(nsims), one_simulation,
                                    future.seed = TRUE)
future::plan("sequential")
runs <- do.call(rbind, runs)
runs$strategy <- factor(runs$strategy, strategies$strategy)
# To try other prices in a later session, save the runs and the inputs:
# saveRDS(list(runs = runs, inputs = inputs), "x.rds")


# 4. The epidemics ------------------------------------------------------------

colors <- c("No PrEP" = "#7f8e9c", "3+ partners" = "#35248a",
            "2+ partners" = "#6250d6", "1+ partners" = "#9388e6",
            "Everyone" = "#bfb8f2", "Lottery" = "#eda100",
            "Withdrawn" = "#e34948")
policy <- runs[runs$year >= 1, ]
on <- policy[policy$year <= policy.years, ]

# Epidemic without PrEP, among adults under 65: new infections per 100
# person-years at risk, and the percent living with HIV
base <- on[on$strategy == "No PrEP", ]
epidemic <- data.frame(
  years = c("1 to 10", "11 to 20", "21 to 30", "31 to 40"),
  t(sapply(0:3, function(k) {
    d <- base[ceiling(base$year / (policy.years / 4)) == k + 1, ]
    c(incidence = 100 * sum(d$si.flow.under65) / sum(d$at.risk),
      prevalence = 100 * sum(d$under65.hiv) / sum(d$under65.hiv + d$at.risk))
  }))
)
epidemic

# The network inside the simulations: mean degree against its targets
degree <- aggregate(cbind(degree.lower, degree.higher) ~ strategy, on, mean)
degree

# Infections and people on PrEP by year, averaged over simulations
by.strategy <- function(v) tapply(policy[[v]], policy[c("year", "strategy")], mean)
par(mfrow = c(1, 2), mar = c(4, 4, 2, 1), mgp = c(2.4, 0.8, 0), las = 1)
matplot(by.strategy("prep")[seq_len(policy.years), ladder], type = "l", lty = 1,
        lwd = 2.5, col = colors[ladder], xlab = "Year of the policy",
        ylab = "People on PrEP", main = "PrEP", bty = "l")
smooth <- function(m, k = min(5, policy.years)) {
  apply(m, 2, function(x) stats::filter(x, rep(1 / k, k)))
}
new.hiv <- smooth(by.strategy("si.flow")[seq_len(policy.years), ladder])
matplot(new.hiv, ylim = c(0, max(new.hiv, na.rm = TRUE)), type = "l",
        lty = 1, lwd = 2.5, col = colors[ladder],
        xlab = "Year of the policy", ylab = "New infections per year",
        main = "HIV infections (5-year average)", bty = "l")
legend("bottomleft", ladder, col = colors[ladder], lwd = 2.5, bty = "n",
       cex = 0.8)


# 5. Prices, applied after the simulation -------------------------------------

prep.price <- c(generic = 790, branded = 17230)
care.cost <- c(under65 = 9154, over65 = 22356)
wtp <- 1e5
discount <- 0.03

# Discounted person-years in each state, per strategy and simulation. All of
# the PrEP is counted, whoever the infections and QALYs are counted for.
count_up <- function(d, rate = discount, who = c("willing", "unwilling")) {
  w <- (1 + rate)^-(d$year - 0.5)
  pick <- function(v) rowSums(d[paste(v, who, sep = ".")])
  counts <- data.frame(
    prep = d$prep * w,
    treated = pick("treated") * w,
    untreated = pick("untreated") * w,
    over65 = pick("over65") * w,
    under65 = (pick("alive") - pick("over65")) * w,
    utility = pick("utility") * w,
    infections = pick("si.flow"),
    unwilling = d$si.flow.unwilling
  )
  out <- aggregate(counts, d[c("sim", "strategy")], sum)
  out[order(out$strategy, out$sim), ]
}

# QALYs, and every cost except PrEP. Then the value of the outcomes: QALYs at
# the willingness to pay, less those costs. PrEP is the one price left out.
put_prices <- function(counts, x = inputs, threshold = wtp) {
  i <- match(counts$sim, x$sim)
  hiv <- counts$treated + counts$untreated
  counts$qaly <- counts$utility - x$utility.loss[i] * hiv
  counts$other <- counts$treated * x$treat.cost[i] +
    counts$under65 * care.cost[["under65"]] +
    counts$over65 * care.cost[["over65"]]
  counts$value <- threshold * counts$qaly - counts$other
  counts
}
totals <- put_prices(count_up(policy))

# The highest price worth paying for a year of PrEP: the value a larger
# program adds, divided by the person-years of PrEP it adds. The interval is
# for simulation error, from the paired differences between strategies. It is a
# little too wide, because the inputs are spread evenly and not at random.
top_price <- function(more, less, d = totals) {
  a <- d[d$strategy == more, ]
  b <- d[d$strategy == less, ]
  dv <- a$value - b$value
  dp <- a$prep - b$prep
  price <- mean(dv) / mean(dp)
  se <- sd(dv - price * dp) / sqrt(length(dv)) / mean(dp)
  data.frame(program = more, compared.with = less, price = price,
             lower = price - 1.96 * se, upper = price + 1.96 * se)
}
steps <- do.call(rbind, unname(Map(top_price, ladder[-1], ladder[-5])))
steps

# The first step worked out, from the averages over simulations
means <- aggregate(cbind(infections, unwilling, prep, qaly, other, value) ~
                     strategy, totals, mean)
rownames(means) <- means$strategy
first <- means["3+ partners", -1] - means["No PrEP", -1]
(wtp * first$qaly - first$other) / first$prep

# What the shared luck is worth: how many times as many simulations unrelated
# populations would need for the same precision on each step
value <- tapply(totals$value, totals[c("sim", "strategy")], sum)
on.prep <- tapply(totals$prep, totals[c("sim", "strategy")], sum)
extra.sims <- sapply(1:4, function(k) {
  net <- value - steps$price[k] * on.prep
  (var(net[, k]) + var(net[, k + 1])) / var(net[, k + 1] - net[, k])
})
extra.sims


# 6. The value of each step ---------------------------------------------------

users <- tapply(on$prep, on$strategy, mean)
plot_steps <- function(steps, users) {
  lim <- c(300, 1.5e5)
  par(mfrow = c(1, 1), mar = c(4.2, 5.2, 1, 1), mgp = c(3.8, 0.7, 0), las = 1)
  plot(NA, xlim = c(0, max(users) * 1.02), ylim = lim, log = "y", bty = "n",
       xaxs = "i", yaxs = "i", yaxt = "n", xlab = "",
       ylab = "Price per person-year on PrEP")
  title(xlab = paste("People on PrEP, in a population of",
                     format(N, big.mark = ",")), mgp = c(2.4, 1, 0))
  ticks <- c(300, 1000, 3000, 10000, 30000, 1e5)
  axis(2, ticks, paste0("$", format(ticks, big.mark = ",", trim = TRUE,
                               scientific = FALSE)),
       lwd = 0)
  abline(h = ticks, col = "#e7ecf0")
  for (k in seq_len(nrow(steps))) {
    x <- users[ladder[k + 0:1]]
    top <- max(steps$price[k], lim[1])
    rect(x[1], lim[1], x[2], top, col = colors[ladder[k + 1]],
         border = "white", lwd = 2)
    segments(mean(x), max(steps$lower[k], lim[1]), y1 = steps$upper[k],
             lwd = 1.5)
    text(mean(x), max(steps$upper[k], lim[1]) * 1.25, cex = 0.85,
         paste0(ladder[k + 1], "\n$",
                format(round(steps$price[k], -2), big.mark = ",")), adj = c(0.5, 0))
  }
  abline(h = prep.price, col = "#e34948", lwd = 2, lty = c(2, 1))
  text(max(users), prep.price, adj = c(1, -0.5), col = "#e34948", cex = 0.85,
       paste0(c("Generic: $", "Branded: $"), format(prep.price, big.mark = ",", trim = TRUE)))
}
plot_steps(steps, users)


# 7. The standard cost-effectiveness table ------------------------------------

# dampack is optional: install.packages("dampack")
compared <- means[c(ladder, "Lottery"), ]
if (requireNamespace("dampack", quietly = TRUE)) {
  frontier <- lapply(prep.price, function(price) {
    dampack::calculate_icers(cost = compared$other + price * compared$prep,
                             effect = compared$qaly,
                             strategies = rownames(compared))
  })
  print(frontier)
} else {
  message("Install the dampack package to print the ICER tables.")
}

# PrEP for everyone at the generic price, compared with no PrEP, if the analysis
# stopped counting at the end of each year. The spending comes first, and the
# savings on treatment and the QALYs come later.
stop.at <- t(sapply(seq_len(policy.years), function(y) {
  d <- put_prices(count_up(policy[policy$year <= y, ]))
  d$cost <- d$other + prep.price[["generic"]] * d$prep
  m <- aggregate(cbind(cost, qaly) ~ strategy, d, mean)
  unlist(m[m$strategy == "Everyone", -1] - m[m$strategy == "No PrEP", -1])
}))
which(stop.at[, "cost"] < 0)[1]
stop.at[min(10, policy.years), "cost"] / stop.at[min(10, policy.years), "qaly"]


# 8. Who benefits -------------------------------------------------------------

# Infections averted among people who would and would not take PrEP
averted <- data.frame(
  program = rownames(means)[-1],
  total = means["No PrEP", "infections"] - means$infections[-1],
  unwilling = means["No PrEP", "unwilling"] - means$unwilling[-1]
)
averted$willing <- averted$total - averted$unwilling
averted$share.unwilling <- averted$unwilling / averted$total
averted

# The same steps when only people willing to take PrEP are counted
totals.willing <- put_prices(count_up(policy, who = "willing"))
steps.willing <- do.call(rbind, unname(
  Map(top_price, ladder[-1], ladder[-5], MoreArgs = list(d = totals.willing))
))
steps.willing

# The same number of places, by partner count and by lottery
places <- rbind(top_price("3+ partners", "No PrEP"),
                top_price("Lottery", "No PrEP"))
places


# 9. What happens after a program ends ----------------------------------------

# The same rule, kept or withdrawn after half of the policy period:
# infections averted by the end of each year
cumulative <- apply(by.strategy("si.flow")[seq_len(policy.years), ], 2, cumsum)
gain <- cumulative[, "No PrEP"] - cumulative[, c("3+ partners", "Withdrawn")]
par(mfrow = c(1, 1), mar = c(4, 4.5, 1, 1), mgp = c(2.6, 0.7, 0), las = 1)
matplot(gain, type = "l", lty = 1, lwd = 2.5, bty = "l",
        col = colors[c("3+ partners", "Withdrawn")],
        xlab = "Year of the policy", ylab = "Infections averted to date")
abline(v = policy.years / 2, lty = 3)
legend("topleft", c("Runs throughout", "Ends halfway"), lwd = 2.5, bty = "n",
       col = colors[c("3+ partners", "Withdrawn")])
gain[policy.years * c(0.5, 1), ]

# What a year of PrEP is worth in the program that ends
withdrawn <- rbind(top_price("3+ partners", "No PrEP"),
                   top_price("Withdrawn", "No PrEP"))
withdrawn


# 10. Uncertainty -------------------------------------------------------------

# Two different things vary between simulations: the inputs and luck. More
# simulations remove the effect of luck on an average, and only better evidence
# narrows the inputs. A regression of the counts on the inputs that affect the
# epidemic separates them: its fitted values are the counts expected from each
# set of inputs. The inputs that are prices need no regression, because they
# are applied after the simulation.
epi.inputs <- c("inf.prob", "outside.rate", "prep.eff", "treat.delay")
z <- as.data.frame(scale(inputs[epi.inputs]))
fit_step <- function(more, less) {
  a <- totals[totals$strategy == more, ]
  b <- totals[totals$strategy == less, ]
  care <- function(d) {
    d$under65 * care.cost[["under65"]] + d$over65 * care.cost[["over65"]]
  }
  change <- cbind(
    base = wtp * (a$utility - b$utility) - (care(a) - care(b)),
    hiv = a$treated + a$untreated - b$treated - b$untreated,
    treated = a$treated - b$treated,
    prep = a$prep - b$prep
  )
  lm(change ~ ., data = z)
}
fits <- Map(fit_step, ladder[-1], ladder[-5])

# Value of a step from its expected counts and a set of prices
step_value <- function(counts, utility.loss, treat.cost) {
  counts[, "base"] - wtp * utility.loss * counts[, "hiv"] -
    treat.cost * counts[, "treated"]
}
dv <- sapply(fits, function(fit) {
  step_value(fitted(fit), inputs$utility.loss, inputs$treat.cost)
})
dp <- sapply(fits, function(fit) fitted(fit)[, "prep"])

# The top price of each step across the inputs: median and 90% interval
input.range <- t(apply(dv / dp, 2, quantile, c(0.5, 0.05, 0.95)))
input.range

# Share of the inputs for which each program is the best buy, by price
best_buy <- function(price, dv, dp) {
  benefit <- cbind(0, t(apply(dv - price * dp, 1, cumsum)))
  tabulate(max.col(benefit, ties.method = "first"), 5) / nrow(benefit)
}
price.grid <- 10^seq(log10(300), log10(1e5), length.out = 120)
prob <- t(sapply(price.grid, best_buy, dv = dv, dp = dp))
colnames(prob) <- ladder
par(mfrow = c(1, 1), mar = c(4, 4.5, 2.5, 1), mgp = c(2.6, 0.7, 0), las = 1)
matplot(price.grid, 100 * prob, type = "l", lty = 1, lwd = 2.5, log = "x",
        col = colors[ladder], bty = "l", xaxt = "n",
        xlab = "Price per person-year on PrEP",
        ylab = "Sets of inputs for which it is the best buy (%)")
axis(1, c(300, 1000, 3000, 10000, 30000, 1e5),
     c("$300", "$1,000", "$3,000", "$10,000", "$30,000", "$100,000"))
abline(v = prep.price, col = "#e34948", lty = c(2, 1))
legend("top", ladder, col = colors[ladder], lwd = 2.5, bty = "n", cex = 0.85,
       horiz = TRUE, inset = c(0, -0.13), xpd = TRUE)

# Which inputs move the top price of the first two steps: each at its 5th and
# 95th percentile with the others at their means
move <- function(step, input) {
  new <- as.data.frame(matrix(0, 2, ncol(z), dimnames = list(NULL, names(z))))
  price <- data.frame(utility.loss = rep(mean(inputs$utility.loss), 2),
                      treat.cost = mean(inputs$treat.cost))
  if (input %in% epi.inputs) {
    new[[input]] <- quantile(z[[input]], c(0.05, 0.95))
  } else {
    price[[input]] <- quantile(inputs[[input]], c(0.05, 0.95))
  }
  counts <- predict(fits[[step]], new)
  step_value(counts, price$utility.loss, price$treat.cost) / counts[, "prep"]
}
drivers <- do.call(rbind, lapply(names(inputs)[-1], function(input) {
  data.frame(input = input,
             t(quantile(inputs[[input]], c(0.05, 0.95), names = FALSE)),
             t(move("3+ partners", input)), t(move("2+ partners", input)))
}))
names(drivers) <- c("input", "low", "high", "first.low", "first.high",
                    "second.low", "second.high")
drivers

# The top prices at other values of a QALY and other discount rates
settings <- data.frame(wtp = c(5e4, 1e5, 1.5e5, 2e5, 1e5, 1e5),
                       rate = c(0.03, 0.03, 0.03, 0.03, 0.015, 0.05))
by.setting <- mapply(function(w, r) {
  d <- put_prices(count_up(policy, rate = r), threshold = w)
  unlist(Map(function(a, b) top_price(a, b, d)$price, ladder[-1], ladder[-5]))
}, settings$wtp, settings$rate)
cbind(settings, t(by.setting))
