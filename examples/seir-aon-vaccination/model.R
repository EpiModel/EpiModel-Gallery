
##
## Measles and Clustered Vaccine Refusal: an SEIR Model with an
## All-or-Nothing Vaccine
## EpiModel Gallery (https://github.com/EpiModel/EpiModel-Gallery)
##
## Authors: Samuel M. Jenness, Connor M. Van Meter (Emory University)
## Date: October 2018; rewritten January 2027
##

# Load EpiModel
suppressMessages(library(EpiModel))

# Standard Gallery unit test lines
rm(list = ls())
eval(parse(text = print(commandArgs(TRUE)[1])))

# Full settings run when the script is sourced interactively, or with
#   Rscript examples/seir-aon-vaccination/model.R "run_full <- TRUE"
if (interactive() || exists("run_full")) {
  nsims <- 200
  nsims_grid <- 100
  ncores <- 10
  nsteps <- 365
  nsteps_dx <- 100
  chain_day1 <- 2e6
} else {
  nsims <- 2
  nsims_grid <- 1
  ncores <- 2
  nsteps <- 12
  nsteps_dx <- 12
  chain_day1 <- 1e5
}

# Load custom module functions
source("examples/seir-aon-vaccination/module-fx.R")


# 1. Ten Schools --------------------------------------------------------------

# 1,500 children in 10 schools of 150. A child is in close contact with 15
# others on an average day, 80% of them at their own school, and a contact
# lasts 20 days on average.
n_schools <- 10
school_size <- 150
n <- n_schools * school_size
mean_degree <- 15
within_school <- 0.8
contact_days <- 20

nw <- network_initialize(n)
nw <- set_vertex_attribute(nw, "school", rep(1:n_schools, each = school_size))

# Within each school, children are ranked from the most to the least hesitant
# about vaccination. A school with 8 unvaccinated children has ranks 1 to 8
# unvaccinated.
nw <- set_vertex_attribute(nw, "hesitancy", rep(1:school_size, n_schools))

edges <- n * mean_degree / 2
coef_diss <- dissolution_coefs(~offset(edges), contact_days)
fit_schools <- function(within_school) {
  set.seed(2025)
  netest(nw, formation = ~edges + nodematch("school"),
         target.stats = c(edges, within_school * edges),
         coef.diss = coef_diss, verbose = FALSE)
}
est <- fit_schools(within_school)

# The network of day 1, and each daily update after it, comes from a Markov
# chain over pairs of children. A chain that is too short leaves the network
# short of its targets, and the defaults are too short here, so both lengths
# are set by hand.
first_chain <- control.simulate.formula(MCMC.burnin = chain_day1)
chain_length <- function(steps_per_child) {
  control.simulate.formula.tergm(MCMC.burnin.min = steps_per_child * n,
                                 MCMC.burnin.max = steps_per_child * n)
}

# Check the network that the simulations will use: contacts per child, the
# share within school, and how long contacts last.
dx <- netdx(est, nsims = ncores, ncores = ncores, nsteps = nsteps_dx,
            set.control.ergm = first_chain,
            set.control.tergm = chain_length(100), verbose = FALSE)
print(dx)


# 2. Who Is Unvaccinated -------------------------------------------------------

# How unvaccinated children are divided among schools is summarized by the
# share of children who are unvaccinated in the school of the average
# unvaccinated child (the isolation index). It equals the overall share when
# they are spread evenly, and 1 when they are all in schools of their own.
# clustering_index() rescales it to run from 0 to 1.
isolation <- function(unvax) sum(unvax^2) / (school_size * sum(unvax))
clustering_index <- function(unvax) {
  overall <- sum(unvax) / n
  (isolation(unvax) - overall) / (1 - overall)
}

# Number of unvaccinated children in each school, lowest coverage first, for
# a given overall coverage and clustering. The shares follow a beta
# distribution, and its spread is chosen to match the clustering index after
# rounding to whole children.
unvaccinated_by_school <- function(coverage, clustering) {
  u <- 1 - coverage
  total <- round(u * n)
  whole <- function(x) {
    k <- floor(x)
    extra <- order(k - x)[seq_len(total - sum(k))]
    k[extra] <- k[extra] + 1
    k
  }
  if (clustering == 0) {
    return(whole(rep(total / n_schools, n_schools)))
  }
  place <- (n_schools:1 - 0.5) / n_schools
  counts <- lapply(seq(0.005, 0.7, 0.005), function(rho) {
    share <- qbeta(place, u * (1 / rho - 1), (1 - u) * (1 / rho - 1))
    whole(total * share / sum(share))
  })
  miss <- abs(sapply(counts, clustering_index) - clustering)
  counts[[which.min(miss)]]
}

# In California in 2010, 2.3% of kindergartners had a personal belief
# exemption, and the average child with one went to a school where 15.6% did
# (Buttenheim et al. 2012).
california <- (0.156 - 0.023) / (1 - 0.023)

# 95% coverage in both communities: 75 of 1,500 children are unvaccinated.
even <- unvaccinated_by_school(0.95, 0)
clustered <- unvaccinated_by_school(0.95, california)
rbind(even, clustered)
c(even = isolation(even), clustered = isolation(clustered))

# What matters for transmission is how many of an unvaccinated child's
# contacts are also unvaccinated. The expected share, given the schools:
unvax_contacts <- function(unvax, within_school) {
  same <- (unvax - 1) / (school_size - 1)
  other <- (sum(unvax) - unvax) / (n - school_size)
  weighted.mean(within_school * same + (1 - within_school) * other, unvax)
}
c(even = unvax_contacts(even, within_school),
  clustered = unvax_contacts(clustered, within_school))


# 3. Clustering That School Records Cannot Show --------------------------------

# In a third community every school has the same coverage, as in the even one,
# but unvaccinated children spend more time with each other. The share of
# their contacts who are unvaccinated is set to the share in the community
# with clustered schools. It takes two more terms in the network model:
# nodefactor() keeps the mean number of contacts of unvaccinated children at
# 15. It counts each child's end of a contact, so its target is 75 x 15.
# nodematch() sets how many contacts join two of them. levels = 2 picks the
# second value of unvax, which is 1.
nw_friends <- set_vertex_attribute(
  nw, "unvax",
  as.numeric(get_vertex_attribute(nw, "hesitancy") <=
               even[get_vertex_attribute(nw, "school")])
)
fit_friends <- function(within_school, pattern = clustered) {
  unvax_ends <- sum(even) * mean_degree
  both_unvax <- unvax_ends * unvax_contacts(pattern, within_school) / 2
  set.seed(2026)
  netest(nw_friends,
         formation = ~edges + nodematch("school") + nodefactor("unvax") +
           nodematch("unvax", diff = TRUE, levels = 2),
         target.stats = round(c(edges, within_school * edges, unvax_ends,
                                both_unvax)),
         coef.diss = coef_diss, verbose = FALSE)
}
est_friends <- fit_friends(within_school)

# Contacts between two unvaccinated children are few, and need a longer chain.
dx_friends <- netdx(est_friends, nsims = ncores, ncores = ncores,
                    nsteps = nsteps_dx, set.control.ergm = first_chain,
                    set.control.tergm = chain_length(300), verbose = FALSE)
print(dx_friends)


# 4. Parameters and Scenarios --------------------------------------------------

param_base <- list(
  inf.prob = 0.16,               # transmission per contact per day
  latent.mean = 10,              # days from infection to infectiousness
  infectious.mean = 8,           # days
  duration.cv = 0.2,             # spread of both durations, sd / mean
  vaccine.efficacy = 0.97,       # two doses of MMR
  vaccine.leaky = 0              # 0 all-or-nothing, 1 leaky
)

# Run one scenario: the number of unvaccinated children in each school, the
# network, and any parameters to change. The first case is a random
# unvaccinated child unless first.case.pool says otherwise. Every scenario
# starts from the same seed, future.use.plan gives each simulation its own
# random number stream, and initialize_children() draws each child's luck
# before anything else. Simulation s therefore has the same children with the
# same luck in every scenario, and the same contacts whenever the network
# model is the same.
future::plan("multisession", workers = ncores)
run_scenario <- function(unvax, sims = nsims, network = est, changes = list(),
                         steps = nsteps) {
  param <- modifyList(param_base, list(unvax.by.school = unvax,
                                       first.case.pool = unvax))
  param <- modifyList(param, changes)
  friends <- "unvax" %in% list.vertex.attributes(network$newnetwork)
  control <- control.net(
    type = NULL, nsteps = steps, nsims = sims, future.use.plan = TRUE,
    tergmLite = TRUE, resimulate.network = TRUE,
    set.control.ergm = first_chain,
    set.control.tergm = chain_length(if (friends) 300 else 100),
    initialize.FUN = initialize_children,
    vaccinate.FUN = vaccinate,
    resim_nets.FUN = update_contacts,
    progress.FUN = progress,
    infection.FUN = infect,
    module.order = c("vaccinate.FUN", "resim_nets.FUN", "summary_nets.FUN",
                     "progress.FUN", "infection.FUN", "nwupdate.FUN",
                     "prevalence.FUN"),
    save.other = "attr", verbose = FALSE
  )
  set.seed(2027)
  netsim(network, do.call(param.net, param), init.net(i.num = 0), control)
}

# One row per simulation. Cases include the first case; risks leave it out.
# An exposed child whose vaccine works is not a case, so cases can be zero.
outcomes <- function(sim) {
  rows <- lapply(sim$attr, function(a) {
    infected <- !is.na(a$infTime)
    first <- infected & is.na(a$infector)
    vax <- a$vaccinated == 1
    data.frame(
      cases = sum(infected),
      unvax.risk = mean(infected[!vax & !first]),
      vax.risk = mean(infected[vax & !first]),
      ongoing = any(a$status %in% c("e", "i"))
    )
  })
  do.call(rbind, rows)
}

# The share of introductions that reach a given number of cases, with its 95%
# binomial confidence interval. percent() rounds halves up.
percent <- function(x) paste0(round(100 * mean(x) + 1e-9), "%")
chance <- function(reached) {
  ci <- round(100 * binom.test(sum(reached), length(reached))$conf.int)
  paste0(percent(reached), " (", ci[1], " to ", ci[2], ")")
}
outbreak_table <- function(results) {
  rows <- lapply(results, function(z) {
    data.frame(
      median = median(z$cases),
      mean = round(mean(z$cases), 1),
      "3+ cases" = percent(z$cases >= 3),
      "20+ cases" = chance(z$cases >= 20),
      "unvax infected" = percent(z$unvax.risk),
      "vax infected" = sprintf("%.1f%%", 100 * mean(z$vax.risk)),
      check.names = FALSE
    )
  })
  do.call(rbind, rows)
}


# 5. Check: the Basic Reproduction Number --------------------------------------

# With nobody vaccinated, how many children does the first case infect? For
# measles, 12 to 18 is the range usually cited (Guerra et al. 2017).
sim_r0 <- run_scenario(rep(school_size, n_schools), steps = 20)
direct <- sapply(sim_r0$attr, function(a) {
  first <- which(!is.na(a$infTime) & is.na(a$infector))
  sum(a$infector == first, na.rm = TRUE)
})
r0 <- mean(direct)
c(R0 = r0, se = sd(direct) / sqrt(nsims),
  herd.immunity.coverage = (1 - 1 / r0) / param_base$vaccine.efficacy)


# 6. Part 1: the Same Coverage, Three Communities ------------------------------

# Measles reaches the same child in all three communities: one of those who
# are unvaccinated in all of them, chosen at random in each simulation.
shared <- pmin(even, clustered)
same_child <- list(first.case.pool = shared)
sim_main <- list(
  "Spread evenly" = run_scenario(even, changes = same_child),
  "Clustered in schools" = run_scenario(clustered, changes = same_child),
  "Clustered among friends" = run_scenario(even, network = est_friends,
                                           changes = same_child)
)
res_main <- lapply(sim_main, outcomes)
outbreak_table(res_main)

# The chance that an outbreak reaches a given size or more.
colors <- c("#7f8e9c", "#1a6b54", "#c25b12")
sizes <- 1:110
par(mfrow = c(1, 1), mar = c(4, 4, 1, 1), mgp = c(2.5, 0.8, 0))
plot(NULL, xlim = c(1, 110), ylim = c(0, 100), las = 1, bty = "l",
     xlab = "Number of cases",
     ylab = "Introductions with at least that many (%)")
for (k in seq_along(res_main)) {
  reach <- sapply(sizes, function(x) 100 * mean(res_main[[k]]$cases >= x))
  lines(sizes, reach, type = "s", lwd = 3, col = colors[k])
}
legend("topright", legend = names(res_main), col = colors, lwd = 3, bty = "n")

# With clustered schools, an unvaccinated child is also more likely to attend
# a school with many others. If measles reaches any unvaccinated child:
res_any <- outcomes(run_scenario(clustered))
outbreak_table(list("Clustered in schools, any unvaccinated child" = res_any))

# In the third community, unvaccinated children find each other in any school.
# Here they find each other only in their own. circle is the school of an
# unvaccinated child and 0 for everyone else, and levels = -1 leaves out the
# 0s. Contacts between unvaccinated children in different schools are left to
# chance, and the target for those in the same school is set so that the share
# of their contacts who are unvaccinated is about the same as before. The
# longer SAN search finds a network that meets the targets exactly, which
# keeps the fit fast.
circle <- ifelse(get_vertex_attribute(nw_friends, "unvax") == 1,
                 get_vertex_attribute(nw_friends, "school"), 0)
nw_circle <- set_vertex_attribute(nw_friends, "circle", circle)
unvax_ends <- sum(even) * mean_degree
same_school <- unvax_contacts(clustered, within_school) -
  (1 - within_school) * sum(even) / n
set.seed(2026)
est_circle <- netest(nw_circle,
                     formation = ~edges + nodematch("school") +
                       nodefactor("unvax") + nodematch("circle", levels = -1),
                     target.stats = round(c(edges, within_school * edges,
                                            unvax_ends,
                                            unvax_ends * same_school / 2)),
                     coef.diss = coef_diss, verbose = FALSE,
                     set.control.ergm = control.ergm(
                       SAN = control.san(SAN.maxit = 20, SAN.nsteps = 2^21)
                     ))
res_circle <- outcomes(run_scenario(even, network = est_circle,
                                    changes = same_child))
outbreak_table(list("Clustered among friends at school" = res_circle))


# 7. Part 2: How Much Coverage Is Enough? --------------------------------------

# Five levels of coverage by four of clustering in schools. California's
# schools in 2010 are at 0.14. Measles reaches a random unvaccinated child.
coverages <- c(0.90, 0.92, 0.94, 0.95, 0.97)
clusterings <- c(0, 0.07, 0.14, 0.21)
grid <- expand.grid(coverage = coverages, clustering = clusterings)
grid_unvax <- Map(unvaccinated_by_school, grid$coverage, grid$clustering)
res_grid <- lapply(grid_unvax, function(u) {
  outcomes(run_scenario(u, sims = nsims_grid))
})
grid$isolation <- sapply(grid_unvax, isolation)
grid$large <- sapply(res_grid, function(z) mean(z$cases >= 20))
xtabs(round(100 * large) ~ clustering + coverage, data = grid)

# The Overview compares two of these cells, so run them longer. Their first
# introductions are the ones in the table.
res_longer <- lapply(
  list("97% coverage, clustered as in California" = c(0.97, 0.14),
       "90% coverage, spread evenly" = c(0.90, 0)),
  function(x) {
    outcomes(run_scenario(unvaccinated_by_school(x[1], x[2]),
                          sims = 4 * nsims_grid))
  }
)
outbreak_table(res_longer)


# 8. Part 3: Where the Next 30 Vaccinations Go ---------------------------------

# In the community with clustered schools, vaccinate 30 of the 75
# unvaccinated children, which raises coverage from 95% to 97% however they
# are chosen. take() removes k children from the schools in `from`, in
# proportion to how many are unvaccinated there.
take <- function(unvax, k, from) {
  eligible <- replace(unvax, -from, 0)
  share <- k * eligible / sum(eligible)
  extra <- order(floor(share) - share)[seq_len(k - sum(floor(share)))]
  out <- floor(share)
  out[extra] <- out[extra] + 1
  unvax - out
}
plans <- list(
  "No more vaccinations" = clustered,
  "30 in the other nine" = take(clustered, 30, 2:n_schools),
  "30 across all ten" = take(clustered, 30, 1:n_schools),
  "30 in School 1" = take(clustered, 30, 1)
)
do.call(rbind, plans)

# The same children are exposed under every plan: a random one of the 75 who
# were unvaccinated to begin with. If that child is among the 30 and the
# vaccine works, measles never gets in.
res_plans <- c(
  list("No more vaccinations" = res_any),
  lapply(plans[-1], function(u) {
    outcomes(run_scenario(u, changes = list(first.case.pool = clustered)))
  })
)
plan_table <- data.frame(
  blocked = sapply(res_plans, function(z) percent(z$cases == 0)),
  small = sapply(res_plans, function(z) percent(z$cases > 0 & z$cases < 20)),
  large = sapply(res_plans, function(z) chance(z$cases >= 20)),
  mean.cases = sapply(res_plans, function(z) round(mean(z$cases), 1))
)
plan_table


# 9. Part 4: All-or-Nothing or Leaky -------------------------------------------

# The same 97% can mean two things. All-or-nothing: 97 of 100 vaccinated
# children are fully protected and 3 are not protected at all. Leaky: for
# every vaccinated child, exposure counts for 3% of what it would without the
# vaccine.
leaky <- c(same_child, list(vaccine.leaky = 1))
res_leaky <- list(
  "Spread evenly" = outcomes(run_scenario(even, changes = leaky)),
  "Clustered in schools" = outcomes(run_scenario(clustered, changes = leaky))
)
res_vaccines <- c(res_main[1:2], res_leaky)
names(res_vaccines) <- paste0(rep(c("All-or-nothing", "Leaky"), each = 2), ", ",
                              tolower(names(res_vaccines)))
outbreak_table(res_vaccines)

# Risk of infection for a vaccinated child, by days of contact with
# infectious children (two contacts on one day count as two).
exposure_days <- 0:60
risk <- function(susceptibility) {
  1 - (1 - param_base$inf.prob)^(susceptibility * exposure_days)
}
risk_aon <- (1 - param_base$vaccine.efficacy) * risk(1)
risk_leaky <- risk(1 - param_base$vaccine.efficacy)


# 10. Do the Results Hold Up? --------------------------------------------------

# Each row changes one assumption and reruns Part 1: the three communities
# with the same starting child, and the one with clustered schools again with
# any of its unvaccinated children. The network of friends is fitted anew, so
# that it always matches the clustered schools.
run_check <- function(within = within_school, pattern = clustered, ...) {
  any_child <- list(...)
  same <- c(list(first.case.pool = pmin(even, pattern)), any_child)
  fit <- fit_schools(within)
  fit_f <- fit_friends(within, pattern)
  sims <- list(
    "Spread evenly" = run_scenario(even, nsims_grid, fit, same),
    "Clustered in schools" = run_scenario(pattern, nsims_grid, fit, same),
    "Clustered in schools, any child" =
      run_scenario(pattern, nsims_grid, fit, any_child),
    "Clustered among friends" = run_scenario(even, nsims_grid, fit_f, same)
  )
  lapply(sims, outcomes)
}
half <- unvaccinated_by_school(0.95, california / 2)
res_checks <- list(
  "Half as much clustering" = run_check(pattern = half),
  "Less transmissible (R0 about 10)" = run_check(inf.prob = 0.11),
  "More transmissible (R0 about 15)" = run_check(inf.prob = 0.23),
  "70% of contacts within school" = run_check(within = 0.7),
  "90% of contacts within school" = run_check(within = 0.9)
)
check_table <- t(sapply(res_checks, function(x) {
  sapply(x, function(z) chance(z$cases >= 20))
}))
check_table
future::plan("sequential")
