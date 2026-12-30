
##
## Cost-Effectiveness Analysis: Who Should Be Offered PrEP, and at What Price?
## EpiModel Gallery (https://github.com/EpiModel/EpiModel-Gallery)
##
## Authors: Samuel M. Jenness (Emory University),
##          Gregory Knowlton (University of Minnesota; original example, 2021)
## Date: December 2026
##

# Every person is created with four numbers drawn in advance: how much hazard
# of death they survive (lifespan), how much exposure to HIV they withstand
# (resistance), how long an infection goes undiagnosed (delay), and a place in
# the lottery (lottery). None of the modules below decides anything at random,
# so a person's luck is the same under every strategy and only their exposure
# differs. The network model is the only source of chance once a run starts.


# 1. HIV treatment ------------------------------------------------------------

care <- function(dat, at) {
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  delay <- get_attr(dat, "delay")
  treat.delay <- get_param(dat, "treat.delay")

  # Treated people do not transmit
  starts <- which(status == "i" & at - infTime >= 12 * treat.delay * delay)
  status[starts] <- "t"

  dat <- set_attr(dat, "status", status)
  dat <- set_epi(dat, "it.flow", length(starts))
  return(dat)
}


# 2. PrEP ---------------------------------------------------------------------

prep <- function(dat, at) {
  rule <- get_param(dat, "prep.rule")
  onPrep <- get_attr(dat, "onPrep")

  # People who can take PrEP: HIV-negative, sexually active, and willing
  can <- get_attr(dat, "status") == "s" &
    get_attr(dat, "activity") != "retired" & get_attr(dat, "willing") == 1
  if (rule == "none" || at < get_param(dat, "prep.start") ||
      at > get_param(dat, "prep.end")) {
    can[] <- FALSE
  }
  onPrep[!can] <- 0

  # Rule 1. At a visit every 3 months, offer PrEP to people with at least
  # prep.min partners in the last 6 months, counted from the cumulative
  # edgelist: this month (partnerships that are ongoing) and, with truncate = 5,
  # those last active in the 5 months before. Two people who part and reunite
  # within the 6 months count as two partnerships, which is rare here. People
  # who no longer meet the rule stop.
  if (rule == "partners") {
    visit <- which(can & (get_attr(dat, "unique_id") + at) %% 3 == 0)
    if (length(visit) > 0) {
      partners <- rep(0, length(visit))
      deg <- get_cumulative_degree(dat, visit, truncate = 5)
      partners[match(deg$index_pid, visit)] <- deg$degree
      onPrep[visit] <- as.numeric(partners >= get_param(dat, "prep.min"))
    }
  }

  # Rule 2. A fixed number of places each month, filled by lottery. People keep
  # their ticket for life, and each month the places go to the lowest tickets
  # among those who can take PrEP.
  if (rule == "lottery") {
    places <- get_param(dat, "prep.places")[at]
    ticket <- get_attr(dat, "lottery")
    onPrep <- as.numeric(can & rank(ifelse(can, ticket, Inf)) <= places)
  }

  dat <- set_attr(dat, "onPrep", onPrep)
  dat <- set_epi(dat, "prep", sum(onPrep))
  return(dat)
}


# 3. Infection ----------------------------------------------------------------

infect <- function(dat, at) {
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  activity <- get_attr(dat, "activity")
  onPrep <- get_attr(dat, "onPrep")
  exposure <- get_attr(dat, "exposure")

  # Number of untreated partners with HIV
  n.partners <- rep(0, length(status))
  del <- discord_edgelist(dat, at, network = 1, infstat = "i")
  if (!is.null(del)) {
    n.partners <- tabulate(del$sus, nbins = length(status))
  }

  # This month's hazard: acts with those partners, plus partners from outside
  # the modeled population in proportion to a person's usual number of partners
  protected <- 1 - get_param(dat, "prep.eff") * onPrep
  acts <- n.partners * get_param(dat, "act.rate")
  outside <- get_param(dat, "outside.rate") / 12 *
    get_param(dat, "mean.degree")[activity]
  hazard <- -acts * log(1 - get_param(dat, "inf.prob") * protected) +
    outside * protected

  # Infection occurs when a person's exposure to date passes their resistance
  exposure <- exposure + hazard
  new <- which(status == "s" & exposure >= get_attr(dat, "resistance"))
  status[new] <- "i"
  infTime[new] <- at

  dat <- set_attr(dat, "exposure", exposure)
  dat <- set_attr(dat, "status", status)
  dat <- set_attr(dat, "infTime", infTime)

  # Count them all, by willingness to take PrEP, and under 65. A few people are
  # infected after 65, by a partner they already had.
  willing <- get_attr(dat, "willing")[new]
  dat <- set_epi(dat, "si.flow", length(new))
  dat <- set_epi(dat, "si.flow.willing", sum(willing == 1))
  dat <- set_epi(dat, "si.flow.unwilling", sum(willing == 0))
  dat <- set_epi(dat, "si.flow.under65", sum(activity[new] != "retired"))
  return(dat)
}


# 4. Aging and death ----------------------------------------------------------

age_die <- function(dat, at) {
  active <- get_attr(dat, "active")
  exitTime <- get_attr(dat, "exitTime")
  status <- get_attr(dat, "status")
  activity <- get_attr(dat, "activity")
  age <- get_attr(dat, "age") + 1 / 12
  activity[age >= 65] <- "retired"

  # Background mortality by age, multiplied for people on HIV treatment, with
  # an added rate for people whose HIV is untreated
  rate <- get_param(dat, "death.rates")[pmin(floor(age), 100) + 1]
  rate <- rate * ifelse(status == "t", get_param(dat, "death.rr.treated"), 1)
  rate <- rate + ifelse(status == "i", get_param(dat, "death.untreated"), 0)
  hazard <- get_attr(dat, "hazard") + rate / 12
  dead <- which(active == 1 & hazard >= get_attr(dat, "lifespan"))
  active[dead] <- 0
  exitTime[dead] <- at

  dat <- set_attr(dat, "age", age)
  dat <- set_attr(dat, "activity", activity)
  dat <- set_attr(dat, "hazard", hazard)
  dat <- set_attr(dat, "active", active)
  dat <- set_attr(dat, "exitTime", exitTime)
  dat <- set_epi(dat, "d.flow", length(dead))
  return(dat)
}


# 5. Arrivals -----------------------------------------------------------------

arrive <- function(dat, at) {
  # The same 18-year-olds arrive in the same month under every strategy
  new <- get_param(dat, "newcomers")
  new <- new[new$at == at, ]
  n <- nrow(new)
  if (n > 0) {
    dat <- append_core_attr(dat, at, n)
    for (a in setdiff(names(new), "at")) {
      dat <- append_attr(dat, a, new[[a]], n)
    }
  }
  dat <- set_epi(dat, "a.flow", n)
  return(dat)
}


# 6. Tally --------------------------------------------------------------------

tally <- function(dat, at) {
  alive <- get_attr(dat, "active") == 1
  status <- get_attr(dat, "status")
  age <- floor(get_attr(dat, "age"))
  willing <- get_attr(dat, "willing")
  utility <- get_param(dat, "utility.age")[pmin(age, 100) + 1]

  # Count people, not dollars. Counts are kept separately for people who are
  # and are not willing to take PrEP. Prices are applied after the simulation.
  for (g in 0:1) {
    who <- alive & willing == g
    tag <- c(".unwilling", ".willing")[g + 1]
    dat <- set_epi(dat, paste0("alive", tag), sum(who))
    dat <- set_epi(dat, paste0("over65", tag), sum(who & age >= 65))
    dat <- set_epi(dat, paste0("untreated", tag), sum(who & status == "i"))
    dat <- set_epi(dat, paste0("treated", tag), sum(who & status == "t"))
    dat <- set_epi(dat, paste0("utility", tag), sum(utility[who]))
  }

  # Checks on the epidemic and on the network inside the simulation
  activity <- get_attr(dat, "activity")
  degree <- tabulate(get_edgelist(dat, 1), nbins = length(status))
  dat <- set_epi(dat, "degree.lower", mean(degree[activity == "lower"]))
  dat <- set_epi(dat, "degree.higher", mean(degree[activity == "higher"]))
  dat <- set_epi(dat, "at.risk", sum(alive & status == "s" &
                                       activity != "retired"))
  dat <- set_epi(dat, "under65.hiv", sum(alive & status != "s" & age < 65))
  return(dat)
}
