# Changelog

## v3.0.0 (2026-12-15)

Breaking: `bite_steps_quad_decay` gives different, corrected results (see "Fixed"), and its `bite_decay`
keyword is removed in favour of `p_extra_bite`.

The version in `Project.toml` now matches the release tag. It had stayed at 0.1.6 through the GitHub releases
v1.0.0 to v2.0.1.

### Fixed
- `bite_steps_quad_decay` chose hosts by walking every mosquito through one shared random host order per
  step. The first hosts in that order therefore received a large share of all bites taken in the step
  (hundreds of bites on a single host with 1000 mosquitoes), the gonotrophic cycle never limited feeding
  (all mosquitoes fed in phase), and the number of extra bites per cycle grew with the number of hosts.
  Attack rates and outbreak probabilities were roughly halved as a result. Every bite now chooses its host
  independently (host type with probability proportional to summed weights, individual proportional to its
  own weight), mosquitoes feed once per gonotrophic cycle with random phases, and extra bites follow
  `p_extra_bite`.
- Seeded birds now get the full infectious period (previously one biting step less than later cases).
- `mosq_ever_total` counts individual mosquitoes (a replacement newborn is a new individual), not slots.

### Added
- `bite_steps_tracked`: the bipartite model of `bite_steps` with infection counts by transmission generation
  (`human_generations[2]` is the realised reproduction number of the index human) and a `seeding` keyword
  (`:uniform` or `:exposure`) for how the index human is chosen. `bite_steps` itself is unchanged.
- `r0_analytic_bipartite`: expected reproduction numbers for the bipartite model. `R0` is the basic
  reproduction number: the dominant eigenvalue of the next-generation matrix, `R0_uniform * (1 + cv2)`, which
  is also the mean offspring of an index human drawn in proportion to its bite probability. `R0_uniform` is the
  mean offspring of an index human drawn uniformly at random. Also returns `R_hv` and `cv2`.
- `p_extra_bite` keyword: probability of a further bite after each bite within a meal, so bites per meal are
  geometric with mean `1 / (1 - p_extra_bite)`. Replaces `bite_decay`.
- Per-individual host weights are honoured (previously only the first element of each `*_probs` vector was
  used).
- Infection counts by transmission generation (`bird_generations`, `mosquito_generations`,
  `human_generations`, `horse_generations`) in the return value. With one seeded bird, `bird_generations[2]`
  is the realised host-to-host reproduction number of the index case.
- `mosq_individuals_total` in the return value: mosquitoes that lived during the run (initial population
  plus replacements), the denominator for a per-individual mosquito attack rate.
- Optional `transmission_log` (who infected whom) and the exported element types `BiteEdge` and
  `TransmissionEvent`.
- `r0_analytic`: expected `R_hv`, `R_vh`, `R0` and spillover per index bird under the same mechanics, for
  validation and experimental design.
- `bite_steps_quad_decay` returns a `NamedTuple`; the first eight fields keep their previous order, so
  positional destructuring of earlier versions still works.
- `bite_steps_host_vector`: host–vector (bipartite) transmission with the mechanics of
  `bite_steps_quad_decay`. Bites choose hosts in proportion to per-host weights such as exposure; hosts have
  latent and infectious periods and mosquitoes an extrinsic incubation period. The index case can be drawn
  uniformly or in proportion to exposure. It returns time series, final size, infections by generation and
  the extinction step.
- `r0_host_vector` and `p_major_host_vector`: R0 and the branching-process probability of a major outbreak for
  `bite_steps_host_vector`, after a uniform or an exposure-weighted introduction.
- `r0_analytic` also returns `cv2_bird` and `R0_uniform`. `R0` is the basic reproduction number: the dominant
  eigenvalue of the next-generation matrix, `R0_uniform * (1 + cv2_bird)`, which is also the mean offspring of
  an index bird drawn in proportion to its weight. `R0_uniform = R_hv * R_vh` is the mean offspring of an index
  bird drawn uniformly at random; the two are equal when all birds have the same weight.
  `R0_geometric = sqrt(R0)`.
- `bite_steps_quad_decay` keywords:
  - `seed_bird_ids` chooses the index birds;
  - `stop_when_extinct` ends a run once nothing is infected, with the same result as the full run.
  A new return field, `extinction_step`, gives the step at which that happened.
- Age-dependent mosquito survival: a `mosquito_survival` keyword in `bite_steps_quad_decay`,
  `bite_steps_host_vector`, `r0_analytic`, `r0_host_vector` and `p_major_host_vector`.
  - `mosquito_survival[a + 1]` is the probability that a mosquito of age `a` survives to age `a + 1`. The last
    entry applies to every later age and must be below 1.
  - `[p]` is constant daily survival `p`; `[ones(Λ); 0.0]` is the fixed life span `Λ`.
  - Initial ages are drawn from the stable age distribution.
  - Without the keyword, mosquitoes keep the fixed `mosquito_life_span`, and a seeded run gives the same result
    as before.
  - In the host–vector functions and `r0_analytic`, `mosquito_life_span` is now optional; give exactly one of
    the two.
  - `r0_analytic` and `r0_host_vector` also return `mosquito_mean_lifetime`.

### Deprecated
- `calculate_r0`: it returns the smallest count above the seed (or a ratio of the two smallest positive
  counts), not a reproduction number. Use the generation counts or `r0_analytic`. It still works and will be
  removed in a later release.

### Removed
- `bite_decay` keyword of `bite_steps_quad_decay` (passing it raises an `ArgumentError` naming the
  replacement).
- `Plots` as a package dependency (unused by `src/`; the demo scripts still use it).
