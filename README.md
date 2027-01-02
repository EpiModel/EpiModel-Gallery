# EpiModel Gallery

[![Test Gallery Models](https://github.com/EpiModel/EpiModel-Gallery/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/EpiModel/EpiModel-Gallery/actions/workflows/tests.yml)

### 📖 **[Browse the Gallery Website &rarr;](https://epimodel.github.io/EpiModel-Gallery/)**

A curated collection of tutorials for extending the [EpiModel](https://github.com/statnet/EpiModel) platform to model infectious disease dynamics over networks. Each example demonstrates how to build custom modules for stochastic network models using exponential random graph models (ERGMs), with fully annotated walkthroughs on the [Gallery website](https://epimodel.github.io/EpiModel-Gallery/).

EpiModel provides built-in SIS/SIR models out of the box, but its module API supports arbitrarily complex epidemic systems. The learning curve for writing custom modules can be steep, so these examples teach by example -- from adding a single compartment to multi-stage disease models with interventions and cost-effectiveness analysis. The examples are organized from beginner-friendly fundamentals through intermediate extensions to full applied disease models.


## Gallery Examples

**Fundamentals**

| Example | Description |
|---------|-------------|
| [SEIR/SEIRS: Adding an Exposed State](https://epimodel.github.io/EpiModel-Gallery/examples/seir-exposed-state/) | Adding an exposed (latent) compartment to SIR, with optional waning immunity |
| [SI with Vital Dynamics](https://epimodel.github.io/EpiModel-Gallery/examples/si-vital-dynamics/) | SI with aging, births, deaths, and age-specific mortality |

**Interventions**

| Example | Description |
|---------|-------------|
| [Measles and Clustered Vaccine Refusal](https://epimodel.github.io/EpiModel-Gallery/examples/seir-aon-vaccination/) | Measles SEIR in three communities with the same 95% coverage; refusal spread evenly, clustered in schools, or clustered among friends with `nodematch()`; coverage needed by clustering, where the next vaccinations go, and all-or-nothing against leaky vaccines |
| [SEIRS with Leaky Vaccination](https://epimodel.github.io/EpiModel-Gallery/examples/seirs-leaky-vaccination/) | SEIRS with leaky vaccination (reduced transmission probability) and vital dynamics |
| [Test and Treat](https://epimodel.github.io/EpiModel-Gallery/examples/sis-test-and-treat/) | SIS with screening and antibiotic treatment for bacterial STIs |
| [Time-Varying Vaccination](https://epimodel.github.io/EpiModel-Gallery/examples/sir-time-varying-vaccination/) | SIR with phased, pulse, and reactive (prevalence-triggered) vaccination schedules |
| [Contact Tracing](https://epimodel.github.io/EpiModel-Gallery/examples/seir-contact-tracing/) | COVID-like SEIR with presymptomatic and asymptomatic transmission, symptom-based isolation, and cumulative-edgelist contact tracing; tracing speed and coverage, contact yield, and quarantine burden |
| [Partner Notification](https://epimodel.github.io/EpiModel-Gallery/examples/sis-partner-notification/) | Chlamydia-like SIS in heterosexual young adults with main and casual layers; patient referral and expedited partner therapy on the cumulative edgelist, scenarios resumed from a shared burn-in, and repeat infection by source |

**Intermediate Extensions**

| Example | Description |
|---------|-------------|
| [Competing Strains](https://epimodel.github.io/EpiModel-Gallery/examples/sis-competing-strains/) | SIS with two pathogen strains differing in infectiousness and duration |
| [Social Diffusion](https://epimodel.github.io/EpiModel-Gallery/examples/social-diffusion/) | SI framework repurposed for social diffusion with threshold and dose-response contagion |
| [Behavioral Risk Compensation](https://epimodel.github.io/EpiModel-Gallery/examples/behavioral-risk-compensation/) | SIR with within-infection contact reduction; shows how ignoring stage-specific behavior biases calibrated transmissibility and NPI projections |
| [Rabies on a Raccoon Network](https://epimodel.github.io/EpiModel-Gallery/examples/rabies-raccoon-network/) | Zoonotic SEI over an observed wildlife contact network (weekly proximity-logger contacts among 24 adult raccoons) as a `netcensus` layer; time of year of a hypothetical introduction and the share immune |

**Full Disease Models**

| Example | Description |
|---------|-------------|
| [HIV](https://epimodel.github.io/EpiModel-Gallery/examples/hiv/) | HIV with acute/chronic/AIDS stages and antiretroviral therapy (ART) |
| [Syphilis](https://epimodel.github.io/EpiModel-Gallery/examples/syphilis/) | Multi-stage syphilis with diagnosis, treatment, and recovery |
| [RSV (Age-Stratified, Multilayer)](https://epimodel.github.io/EpiModel-Gallery/examples/rsv/) | Age-stratified SEIR over a family + community multilayer network, with elderly vaccination, infant prophylaxis, and NPIs |
| [Tuberculosis (Households and Community)](https://epimodel.github.io/EpiModel-Gallery/examples/tuberculosis/) | TB with fast and slow latency, reinfection, and age structure over household cliques (netclique) plus regular and casual contact layers; where transmission happens and household contact investigation versus community-wide screening |
| [Norovirus in a Nursing Home](https://epimodel.github.io/EpiModel-Gallery/examples/norovirus-nursing-home/) | Norovirus in a 96-bed nursing home in 8-hour shifts, with an interactive replay of outbreaks with and without control measures: rooms, units, and staff teams as netclique layers, care contacts from a weekly roster, and an environmental reservoir on each unit |

**Advanced Extensions**

| Example | Description |
|---------|-------------|
| [Cost-Effectiveness of HIV PrEP](https://epimodel.github.io/EpiModel-Gallery/examples/cost-effectiveness/) | HIV PrEP offered by number of recent partners, in an open population followed for life; the highest price worth paying for each step up in eligibility, a lottery comparator, indirect benefits, paired simulations, and an interactive price chart |

Each example contains `model.R` (network estimation and simulation), `module-fx.R` (custom module functions), and `index.qmd` (annotated tutorial on the website).


## Getting Started

The recommended way to learn is through the [Gallery website](https://epimodel.github.io/EpiModel-Gallery/), which presents each example as an annotated tutorial with model diagrams, code walkthroughs, and output plots. Start with the Fundamentals section and work through the examples in order.

To run the code yourself:

### Prerequisites

- **R** >= 4.5
- **EpiModel** >= 2.7.0 (required by every example)
- **dampack** (optional; prints the ICER tables in the [cost-effectiveness](examples/cost-effectiveness) example)

Install everything needed to run all examples in one step:

```r
install.packages(c("EpiModel", "dampack"))
```

`EpiModel` alone runs every example; without `dampack`, the cost-effectiveness example skips its ICER tables.

### Running an Example

Clone the repository, then run any example from the project root:

```r
source("examples/si-vital-dynamics/model.R")
```

Or from the command line:

```bash
Rscript examples/si-vital-dynamics/model.R
```

### Running All Examples

```bash
bash test.sh
```

This runs each example's `model.R` and reports pass/fail with timing.


## Contributing

Contributions of new gallery examples are welcome! To contribute:

1. Fork this repository on GitHub.
2. Create a new subdirectory under `examples/` named descriptively (e.g., `sir-vaccination/`) containing:
   - `model.R` -- main script for network estimation and simulation
   - `module-fx.R` -- custom module functions plugged into `control.net()` (omit if your example uses only EpiModel's built-in modules)
   - `index.qmd` -- annotated Quarto tutorial (see existing examples for the format)
   - `thumbnail.png` -- thumbnail image for the gallery listing
3. Include the standard unit test lines near the top of `model.R` (see existing examples).
4. Add the example to the sidebar in `_quarto.yml` and give it an entry in `home/examples.yml`, which places it on the home page's cards, filters, and learning path.
5. Verify your example passes: `bash test.sh`
6. Verify the website builds: `quarto render`
7. Submit a Pull Request.


## Citation

If using EpiModel for teaching or research, please include a citation:

> Jenness SM, Goodreau SM and Morris M. EpiModel: An R Package for Mathematical Modeling of Infectious Disease over Networks. *Journal of Statistical Software.* 2018; 84(8): 1-47. doi: 10.18637/jss.v084.i08


## License

[MIT](LICENSE)
