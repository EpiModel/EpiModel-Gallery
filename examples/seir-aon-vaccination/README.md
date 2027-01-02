# Measles and Clustered Vaccine Refusal

## Description

Three communities of 1,500 children in 10 schools have all vaccinated 95% of their children against measles, about the level that herd immunity is said to need. In the first, unvaccinated children are spread evenly over the schools. In the second they are clustered in a few schools, as personal belief exemptions were in California's kindergartens in 2010. In the third every school reports 95%, but unvaccinated children spend more of their time with each other. The example follows the same introduction of measles in all three. The page opens with an interactive replay of 100 introductions, side by side.

1. **Clustering in a network.** All three communities are TERGMs with the same mean degree, contact duration, and share of contacts within school. Clustering by school changes who is vaccinated. Clustering among friends changes the network, with `nodefactor()` and `nodematch()` terms on vaccination status, and leaves every school's coverage as it was. A model in which each school mixes at random cannot tell that community from the first.

2. **All-or-nothing and leaky vaccines.** Each child has a susceptibility. An all-or-nothing vaccine sets it to 0 in 97% of recipients and leaves the rest at 1. A leaky vaccine sets it to 0.03 in every recipient, so each day of contact adds 3% of the usual exposure.

3. **The same luck in every scenario.** Each child's response to the vaccine, resistance to infection, and durations are drawn once, before the network is simulated, so scenarios that start from the same seed differ only in what was changed.

The page has four parts. *Part 1* compares the three communities, and then asks what changes if unvaccinated children find each other only at their own school. *Part 2* maps the chance of an outbreak of 20 or more cases over five levels of coverage and four of clustering, in an interactive explorer. *Part 3* asks where 30 more vaccinations would do the most good. *Part 4* compares all-or-nothing and leaky versions of a 97% effective vaccine. The last section reruns the comparison under other assumptions.

The annotated tutorial, with the results, is on the [Gallery website](https://epimodel.github.io/EpiModel-Gallery/examples/seir-aon-vaccination/).

## Model Structure

| Status | Description |
|--------|-------------|
| `s` | Susceptible: unvaccinated, vaccine failures, and with a leaky vaccine everyone who is vaccinated |
| `e` | Infected, not yet contagious (mean 10 days) |
| `i` | Contagious (mean 8 days) |
| `r` | Recovered, immune |
| `v` | Fully protected by an all-or-nothing vaccine |

A contact with a contagious child adds `-log(1 - inf.prob)` times the child's susceptibility to their exposure each day. A child is infected when total exposure passes a resistance drawn once from an exponential distribution with mean 1, which is equivalent to a Bernoulli trial for every contact on every day.

## Modules

| Module | Purpose |
|--------|---------|
| `initialize_children` | Replaces `initialize.net()`: draws each child's luck, then calls it |
| `vaccinate` | Runs once: vaccinates all but the most hesitant children of each school, sets susceptibility, and places the first case |
| `update_contacts` | Calls EpiModel's `resim_nets()` only while someone is infected |
| `progress` | Infected to contagious to recovered, after each child's own durations |
| `infect` | Adds up exposure over contacts, infects, and records who infected whom |

The network updates first each day, then progression, then infection, so a child is contagious for exactly the number of days drawn.

## Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `inf.prob` | Transmission per contact per day; gives a basic reproduction number of about 12 | 0.16 |
| `latent.mean`, `infectious.mean` | Mean days from infection to contagiousness, and contagious | 10, 8 |
| `duration.cv` | Standard deviation of both durations relative to the mean | 0.2 |
| `vaccine.efficacy` | Efficacy of two doses | 0.97 |
| `vaccine.leaky` | 0 for all-or-nothing, 1 for leaky | 0 |
| `unvax.by.school` | Number of unvaccinated children in each school | by scenario |
| `first.case.pool` | Number of children in each school, most hesitant first, from whom the first case is drawn | `unvax.by.school` |

The network has a mean degree of 15, with 80% of contacts within school and a mean contact duration of 20 days. Nobody responds to the outbreak: there is no exclusion from school and no vaccination campaign.

## Running the Example

`Rscript examples/seir-aon-vaccination/model.R "run_full <- TRUE"` runs the full settings from the repository root. Without the argument, `Rscript` uses small continuous-integration settings.

## Next Steps

- Use the real number of unvaccinated children in each school of a district
- Add a response: exclusion of unvaccinated classmates, or a vaccination campaign once a case is found
- Add households, where siblings usually share vaccination status; see [RSV](../rsv)
- Add a leaky vaccine with waning immunity and vital dynamics; see [SEIRS with Leaky Vaccination](../seirs-leaky-vaccination)

## Author

Samuel M. Jenness and Connor M. Van Meter, Emory University
