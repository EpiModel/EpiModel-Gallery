
##
## Measles and Clustered Vaccine Refusal: an SEIR Model with an
## All-or-Nothing Vaccine
## EpiModel Gallery (https://github.com/EpiModel/EpiModel-Gallery)
##
## Authors: Samuel M. Jenness, Connor M. Van Meter (Emory University)
## Date: October 2018; rewritten January 2027
##


# Initialization Module -----------------------------------------------------

initialize_children <- function(x, param, init, control, s) {
  # EpiModel's own initialization, with one step before it: a set of random
  # numbers between 0 and 1 for every child, which decide everything about the
  # child that is left to chance. Drawing the first network uses random
  # numbers too, and how many depends on the network model, so the children
  # come first. No module draws random numbers later, apart from the network.
  # Two scenarios started from the same seed then have the same children with
  # the same luck, and the same contacts if their network model is the same.

  n <- network.size(x$newnetwork)
  luck <- c("response", "resistance", "latent", "infectious", "source", "first")
  draws <- matrix(runif(n * length(luck)), nrow = n)

  dat <- initialize.net(x, param, init, control, s)
  for (k in seq_along(luck)) {
    dat <- set_attr(dat, paste0(luck[k], ".luck"), draws[, k])
  }
  return(dat)
}


# Vaccination Module --------------------------------------------------------

vaccinate <- function(dat, at) {
  # Runs once, at step 2, the first step in which modules run: vaccinates the
  # children, decides whom the vaccine protects, and places the first case.

  if (at > 2) {
    return(dat)
  }

  ## Attributes ##
  school <- get_attr(dat, "school")
  hesitancy <- get_attr(dat, "hesitancy")
  response <- get_attr(dat, "response.luck")
  first.luck <- get_attr(dat, "first.luck")
  n <- length(school)

  ## Parameters ##
  unvax.by.school <- get_param(dat, "unvax.by.school")
  vaccine.efficacy <- get_param(dat, "vaccine.efficacy")
  vaccine.leaky <- get_param(dat, "vaccine.leaky")
  first.case.pool <- get_param(dat, "first.case.pool")
  latent.mean <- get_param(dat, "latent.mean")
  infectious.mean <- get_param(dat, "infectious.mean")
  duration.cv <- get_param(dat, "duration.cv")

  ## Durations if infected, in whole days, from a gamma distribution ##
  days <- function(luck, mean) {
    shape <- 1 / duration.cv^2
    pmax(1, round(qgamma(luck, shape = shape, rate = shape / mean)))
  }
  latent.days <- days(get_attr(dat, "latent.luck"), latent.mean)
  infectious.days <- days(get_attr(dat, "infectious.luck"), infectious.mean)

  ## Vaccination ##
  # hesitancy ranks the children of a school, 1 for the last who would be
  # vaccinated. Raising coverage in a school vaccinates more children and
  # changes nobody who was already vaccinated.
  vaccinated <- as.numeric(hesitancy > unvax.by.school[school])

  ## What the vaccine does ##
  # All-or-nothing: full protection in a share of recipients, none in the
  # rest. Leaky: in every recipient, exposure counts for less.
  susceptibility <- rep(1, n)
  if (vaccine.leaky == 0) {
    susceptibility[vaccinated == 1 & response < vaccine.efficacy] <- 0
  } else {
    susceptibility[vaccinated == 1] <- 1 - vaccine.efficacy
  }
  status <- ifelse(susceptibility == 0, "v", "s")

  ## The first case ##
  # Measles reaches one child, drawn at random from the most hesitant in each
  # school. With the pool equal to unvax.by.school, that is any unvaccinated
  # child. A pool taken from another scenario exposes the same child as in
  # that scenario, and a child who has been vaccinated since is infected only
  # if the vaccine does not protect them.
  eligible <- which(hesitancy <= first.case.pool[school])
  first <- eligible[which.min(first.luck[eligible])]
  infTime <- rep(NA, n)
  if (response[first] >= 1 - susceptibility[first]) {
    infTime[first] <- at - latent.days[first]
    status[first] <- "e"
  }

  ## Save attributes ##
  dat <- set_attr(dat, "status", status)
  dat <- set_attr(dat, "infTime", infTime)
  dat <- set_attr(dat, "vaccinated", vaccinated)
  dat <- set_attr(dat, "susceptibility", susceptibility)
  dat <- set_attr(dat, "resistance", qexp(get_attr(dat, "resistance.luck")))
  dat <- set_attr(dat, "exposure", rep(0, n))
  dat <- set_attr(dat, "infector", rep(NA, n))
  dat <- set_attr(dat, "latent.days", latent.days)
  dat <- set_attr(dat, "infectious.days", infectious.days)

  return(dat)
}


# Contact Network Module ----------------------------------------------------

update_contacts <- function(dat, at) {
  # EpiModel's own module for updating the network, resim_nets(), called only
  # while someone is infected. Most introductions end within weeks. Once
  # nobody is incubating or infectious, nothing more can happen, and skipping
  # the network for the rest of the run saves most of the computing time.

  status <- get_attr(dat, "status")
  if (any(status %in% c("e", "i"))) {
    dat <- resim_nets(dat, at)
  }
  return(dat)
}


# Progression Module --------------------------------------------------------

progress <- function(dat, at) {
  # Latent to infectious, and infectious to recovered, on the days set by
  # each child's own durations. Runs before transmission, so a child infects
  # others on exactly infectious.days days.

  ## Attributes ##
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  latent.days <- get_attr(dat, "latent.days")
  infectious.days <- get_attr(dat, "infectious.days")

  ## Transitions ##
  days.since <- at - infTime
  idsInf <- which(status == "e" & days.since >= latent.days)
  idsRec <- which(status == "i" & days.since >= latent.days + infectious.days)
  status[idsInf] <- "i"
  status[idsRec] <- "r"
  dat <- set_attr(dat, "status", status)

  ## Summary statistics ##
  dat <- set_epi(dat, "ei.flow", length(idsInf))
  dat <- set_epi(dat, "ir.flow", length(idsRec))

  return(dat)
}


# Infection Module ----------------------------------------------------------

infect <- function(dat, at) {
  # Each child's exposure adds up over the days spent in contact with
  # infectious children, and infection follows when it passes the child's
  # resistance, drawn once from an exponential distribution with mean 1. The
  # probability that an unvaccinated child escapes n contact-days is then
  # (1 - inf.prob)^n, the same as flipping a coin for every contact on every
  # day.

  ## Attributes ##
  status <- get_attr(dat, "status")
  infTime <- get_attr(dat, "infTime")
  exposure <- get_attr(dat, "exposure")
  resistance <- get_attr(dat, "resistance")
  susceptibility <- get_attr(dat, "susceptibility")
  infector <- get_attr(dat, "infector")
  source.luck <- get_attr(dat, "source.luck")

  ## Parameters ##
  inf.prob <- get_param(dat, "inf.prob")
  hazard <- -log(1 - inf.prob)

  ## Contacts between an infectious and a susceptible child ##
  el <- get_edgelist(dat, network = 1)
  pairs <- rbind(el, el[, 2:1])
  from <- pairs[, 1]
  to <- pairs[, 2]
  keep <- which(status[from] == "i" & status[to] == "s")
  from <- from[keep]
  to <- to[keep]

  ## Exposure and infection ##
  contacts <- tabulate(to, nbins = length(status))
  exposure <- exposure + hazard * susceptibility * contacts
  idsNew <- which(status == "s" & exposure > resistance)
  for (id in idsNew) {
    sources <- from[to == id]
    infector[id] <- sources[ceiling(source.luck[id] * length(sources))]
  }
  status[idsNew] <- "e"
  infTime[idsNew] <- at

  ## Save attributes ##
  dat <- set_attr(dat, "status", status)
  dat <- set_attr(dat, "infTime", infTime)
  dat <- set_attr(dat, "exposure", exposure)
  dat <- set_attr(dat, "infector", infector)

  ## Summary statistics ##
  dat <- set_epi(dat, "se.flow", length(idsNew))
  dat <- set_epi(dat, "s.num", sum(status == "s"))
  dat <- set_epi(dat, "e.num", sum(status == "e"))
  dat <- set_epi(dat, "i.num", sum(status == "i"))
  dat <- set_epi(dat, "r.num", sum(status == "r"))
  dat <- set_epi(dat, "v.num", sum(status == "v"))

  return(dat)
}
