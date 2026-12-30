# Cost-Effectiveness of HIV PrEP: Who Should Be Offered It, and at What Price?

## Description

A cost-effectiveness analysis of HIV pre-exposure prophylaxis (PrEP) on a dynamic partnership network. PrEP is offered to people with at least 3, 2, 1, or 0 partners in the last 6 months, everyone in the population is followed for life, and the analysis finds the highest price at which each step up in eligibility is worth paying for. It is a template for the economic evaluation of any intervention in EpiModel, built on four ideas:

1. **The simulation counts people, not dollars.** The modules record PrEP use and person-time by HIV status and age, along with the sum of age-specific utilities. Prices, discounting, and the value of a QALY are applied to those counts afterward, so a new price needs no new simulation. An interactive chart on the website does this in the browser.

2. **Eligibility comes from partnership history.** `get_cumulative_degree()` counts each person's partners over the last 6 months from the cumulative edgelist, which a compartmental model cannot do. A lottery with the same number of PrEP places shows what the partner count is worth.

3. **Transmission and follow-up have separate horizons.** The policy and transmission run for 40 years. The `end.horizon` control then removes the network, infection, and arrival modules, and the simulation follows the survivors for another 85 years at little cost, because an infection averted late in the program still saves decades of treatment.

4. **Every strategy uses the same people and the same luck.** Each person's lifespan, resistance to infection, time to treatment, and place in the lottery are drawn when they are created, and no custom module decides anything at random. Differences between strategies are then much less noisy than with unrelated simulations.

The annotated tutorial, with the results, is on the [Gallery website](https://epimodel.github.io/EpiModel-Gallery/examples/cost-effectiveness/).

## Model Structure

| Status | Description |
|--------|-------------|
| `s` | HIV-negative; may be on PrEP |
| `i` | HIV, untreated; transmits |
| `t` | HIV, on treatment; does not transmit |

The population of 3,000 adults has a lower- and a higher-activity group, enters at 18, stops forming partnerships at 65, and dies at US rates for age, with added mortality for people with HIV. Half of the population would accept PrEP if offered, and infections averted in the other half measure the indirect benefit. One time step is one month.

| Strategy | Who is offered PrEP |
|----------|---------------------|
| No PrEP | Nobody |
| 3+, 2+, 1+ partners | HIV-negative adults under 65 with at least that many partners in the last 6 months |
| Everyone | All HIV-negative adults under 65 |
| Lottery | As many people as the 3+ program has each month, in the order of a lottery drawn once |
| Withdrawn | The 3+ program, ended after 20 years |

## Modules

| Module | Purpose |
|--------|---------|
| `care` | Starts HIV treatment after each person's delay |
| `prep` | Offers and stops PrEP by partner count or lottery, and counts the people on it |
| `infect` | Adds up each person's exposure and infects them when it passes their resistance |
| `age_die` | Aging, sexual retirement at 65, and death |
| `arrive` | Adds the same 18-year-olds in the same month under every strategy |
| `tally` | Counts people, person-time, and utility |

## Running

```bash
# CI mode (3 simulations of a small population, under a minute)
Rscript examples/cost-effectiveness/model.R

# Full settings (100 simulations of 7 strategies, about 20 minutes on ten cores)
Rscript examples/cost-effectiveness/model.R "run_full <- TRUE"
```

The incremental cost-effectiveness tables use the `dampack` package, which is optional for `model.R` and needed to render `index.qmd`: `install.packages("dampack")`.

## Notes

- Six uncertain inputs are drawn once per simulation, and a regression on the inputs separates uncertainty about them from chance.
- `dissolution_coefs(d.rate = )` uses the death rate of the people who form partnerships (ages 18 to 64), weighted by the number alive at each age. A plain average over all ages is about 9 times as high and makes partnerships last too long.
- The inputs come from published sources, but the model is illustrative and is not calibrated to any city.

## Authors

Samuel M. Jenness, Emory University, and Gregory Knowlton, University of Minnesota, who wrote the original version of this example in October 2021.
