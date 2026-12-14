module Bites

import Random, Distributions, Statistics

"""
    infect(human_prob::Float64, mosquito_prob::Float64, transmission_prob::Float64)::Bool

Determines whether a transmission event occurs given the probability of an infected host being bitten, the probability of a susceptible host being bitten, and the transmission probability.

Returns `true` if transmission occurs, `false` otherwise.

## Parameters
* `human_prob` - Probability that the human (or other host) is involved in a bite event. Float64.
* `mosquito_prob` - Probability that the mosquito is involved in a bite event. Float64.
* `transmission_prob` - Probability of transmission given a bite event between infected and susceptible individuals. Float64.
"""
function infect(human_prob::Float64, mosquito_prob::Float64, transmission_prob::Float64)::Bool
    this_p = human_prob * mosquito_prob * transmission_prob
    if this_p <= 0
      return false
    elseif this_p >= 1
      return true
    else
      return Random.rand(Distributions.Bernoulli(this_p))
    end
end

"""
    one_way_bites(infecteds::Array{Float64, 1}, susceptibles::Array{Float64, 1}, transmission_prob::Float64)::Array{Bool, 1}

Simulates one-way transmission from infected individuals to susceptible individuals.

Returns a boolean array indicating which susceptible individuals become infected.

## Parameters
* `infecteds` - Array of probabilities for infected individuals. Float64 array.
* `susceptibles` - Array of probabilities for susceptible individuals. Float64 array.
* `transmission_prob` - Probability of transmission given contact. Float64.
"""
function one_way_bites(infecteds::Array{Float64, 1}, susceptibles::Array{Float64, 1}, transmission_prob::Float64)::Array{Bool, 1}
  result = zeros(Bool, length(susceptibles)) 
  if length(infecteds) > 0
    for i in 1:length(infecteds)
        susceptible_indexes = collect(1:length(susceptibles)) 
        if length(susceptible_indexes) > 0
            for s in susceptible_indexes
                if infect(infecteds[i], susceptibles[s], transmission_prob)
                    result[s] = true
                end
            end
        end
    end
  end
  return result
end

export bite_steps, bite_steps_quad, bite_steps_quad_decay
"""
    bite_steps(n_steps::Int64, n_humans::Int64, n_mosquitoes::Int64, human_infection_time::Int64, mosquito_life_span::Int64, human_probs::Array{Float64, 1}, mosquito_probs::Array{Float64, 1}, transmission_prob::Float64)::Tuple{Array{Int64, 1}, Array{Int64, 1}, Array{Int64, 1}}

Returns a Tuple containing (1) an array with number of infected mosquitoes at each time step, (2) an array with number of infected humans at each time step, and (3) an array with number of recovered humans at each time step.
"""
function bite_steps(n_steps::Int64, n_humans::Int64, n_mosquitoes::Int64, human_infection_time::Int64, mosquito_life_span::Int64, human_probs::Array{Float64, 1}, mosquito_probs::Array{Float64, 1}, transmission_prob::Float64)::Tuple{Array{Int64, 1}, Array{Int64, 1}, Array{Int64, 1}}

  # vectors of infections statuses as follows: 0 = susceptible, >0 = infected, <0 = recovered. Everyone starts susceptible
  status_humans = zeros(Int, n_humans)
  status_mosquitoes = zeros(Int, n_mosquitoes)

  # vector of mosquito ages
  age_mosquitoes = Random.rand(Distributions.DiscreteUniform(0, mosquito_life_span), n_mosquitoes)

  # creating first infection
  status_humans[Random.rand(1:n_humans, 1)[1]] = 1

  n_human_infections = Vector{Int64}(undef, n_steps)
  n_mosquito_infections = Vector{Int64}(undef, n_steps)

  n_human_recovered = Vector{Int64}(undef, n_steps)

  n_human_infections[1] = 1
  n_mosquito_infections[1] = 0
  n_human_recovered[1] = 0


for s = 2:n_steps

    # update statuses based on time n_steps
    status_humans[findall(status_humans .> 0)] .+= 1
    status_humans[findall(status_humans .> human_infection_time)] .= -1

    # all mosquitoes age by 1 step
    age_mosquitoes .+= 1
    # mosquitoes over max age die and are reborn (under assumption of stable population) as susceptible
    status_mosquitoes[findall(age_mosquitoes .> mosquito_life_span)] .= 0
    age_mosquitoes[findall(age_mosquitoes .> mosquito_life_span)] .= 0

    # find indexes of infected humans (status>0)
    i_hs = findall(status_humans .> 0)
    # find indexes of susceptible mosquitoes (status == 0)
    s_ms = findall(status_mosquitoes .==0)
    
  # human-to-mosquito infections
    new_mosquito_infections = one_way_bites(human_probs[i_hs], mosquito_probs[s_ms], transmission_prob)
    if sum(new_mosquito_infections) > 0
        status_mosquitoes[s_ms[new_mosquito_infections]] .= 1
    end

    n_mosquito_infections[s] = sum(status_mosquitoes .> 0)

  s_hs = findall(status_humans .== 0)
  i_ms = findall(status_mosquitoes .==1)

    # mosquito-human infections
    new_human_infections = one_way_bites(mosquito_probs[i_ms], human_probs[s_hs], transmission_prob)
    if sum(new_human_infections) > 0
        status_humans[s_hs[new_human_infections]] .= 1
    end

    n_human_infections[s] = sum(status_humans.>0)
    n_human_recovered[s] = sum(status_humans.<0)
    
  end

  return n_mosquito_infections, n_human_infections, n_human_recovered

end

"""
  bite_steps_quad(
    n_steps::Int64,
    n_birds::Int64,
    n_mosquitoes::Int64,
    n_humans::Int64,
    n_horses::Int64,
    bird_infection_time::Int64,
    human_infection_time::Int64,
    horse_infection_time::Int64,
    mosquito_life_span::Int64,
    bird_probs::Array{Float64, 1},
    mosquito_probs::Array{Float64, 1},
    human_probs::Array{Float64, 1},
    horse_probs::Array{Float64, 1},
    p_bird_to_mosquito::Float64,
    p_mosquito_to_bird::Float64,
    p_mosquito_to_human::Float64,
    p_mosquito_to_horse::Float64;
    seed_birds::Int=1,
    seed_mosquitoes::Int=0,
    seed_humans::Int=0,
    seed_horses::Int=0,
    bird_incubation_time::Int=10,
    mosquito_incubation_time::Int=4,
    human_prob::Union{Float64, AbstractVector{<:Float64}, Nothing}=nothing,
  )

Simulates a quadripartite West Nile–style system with birds (reservoir), mosquitoes (vector), and dead-end hosts (humans and horses). Newly infected birds and mosquitoes enter a latent state for `bird_incubation_time` or `mosquito_incubation_time` steps before becoming infectious; infectious duration then follows the respective `*_infection_time`. Optionally weight humans via `human_prob` (scalar or per-human vector) when normalizing mosquito target selection across bird/human/horse hosts. Returns a tuple of infection and recovery time series ordered as (mosquito_infections, bird_infections, human_infections, horse_infections, bird_recovered, human_recovered, horse_recovered).
"""
function bite_steps_quad(n_steps::Int64, n_birds::Int64, n_mosquitoes::Int64, n_humans::Int64, n_horses::Int64, bird_infection_time::Int64, human_infection_time::Int64, horse_infection_time::Int64, mosquito_life_span::Int64, bird_probs::Array{Float64, 1}, mosquito_probs::Array{Float64, 1}, human_probs::Array{Float64, 1}, horse_probs::Array{Float64, 1}, p_bird_to_mosquito::Float64, p_mosquito_to_bird::Float64, p_mosquito_to_human::Float64, p_mosquito_to_horse::Float64; seed_birds::Int=1, seed_mosquitoes::Int=0, seed_humans::Int=0, seed_horses::Int=0, bird_incubation_time::Int=10, mosquito_incubation_time::Int=4, human_prob::Union{Float64, AbstractVector{<:Float64}, Nothing}=nothing)

  status_birds = zeros(Int, n_birds)
  latent_birds = zeros(Int, n_birds)

  status_mosquitoes = zeros(Int, n_mosquitoes)
  latent_mosquitoes = zeros(Int, n_mosquitoes)
  status_humans = zeros(Int, n_humans)
  status_horses = zeros(Int, n_horses)

  infected_ever = falses(n_mosquitoes)
  mosq_ever_total = 0

  age_mosquitoes = Random.rand(Distributions.DiscreteUniform(0, mosquito_life_span), n_mosquitoes)

  human_weight = if human_prob === nothing
    n_humans > 0 ? ones(Float64, n_humans) : Float64[]
  elseif human_prob isa Number
    fill(Float64(human_prob), n_humans)
  else
    Float64.(human_prob)
  end
  if length(human_weight) != n_humans
    error("human_prob must have length n_humans when provided as a vector")
  end

  host_weight_bird = n_birds > 0 ? 1.0 : 0.0
  host_weight_human = n_humans > 0 ? Statistics.mean(human_weight) : 0.0
  host_weight_horse = n_horses > 0 ? 1.0 : 0.0

  if human_prob === nothing
    bird_group_weight = 1.0
    human_group_weight = 1.0
    horse_group_weight = 1.0
  else
    total_host_weight = host_weight_bird + host_weight_human + host_weight_horse
    bird_group_weight = total_host_weight > 0 ? host_weight_bird / total_host_weight : 0.0
    human_group_weight = total_host_weight > 0 ? host_weight_human / total_host_weight : 0.0
    horse_group_weight = total_host_weight > 0 ? host_weight_horse / total_host_weight : 0.0
  end

  if seed_birds > 0 && n_birds > 0
    status_birds[Random.rand(1:n_birds, min(seed_birds, n_birds))] .= 1
  end
  if seed_mosquitoes > 0 && n_mosquitoes > 0
    seeded_idx = Random.rand(1:n_mosquitoes, min(seed_mosquitoes, n_mosquitoes))
    status_mosquitoes[seeded_idx] .= 1
    infected_ever[seeded_idx] .= true
    mosq_ever_total += length(seeded_idx)
  end
  if seed_humans > 0 && n_humans > 0
    status_humans[Random.rand(1:n_humans, min(seed_humans, n_humans))] .= 1
  end
  if seed_horses > 0 && n_horses > 0
    status_horses[Random.rand(1:n_horses, min(seed_horses, n_horses))] .= 1
  end


  n_bird_infections = Vector{Int64}(undef, n_steps)
  n_mosquito_infections = Vector{Int64}(undef, n_steps)
  n_human_infections = Vector{Int64}(undef, n_steps)
  n_horse_infections = Vector{Int64}(undef, n_steps)

  n_bird_recovered = Vector{Int64}(undef, n_steps)
  n_human_recovered = Vector{Int64}(undef, n_steps)
  n_horse_recovered = Vector{Int64}(undef, n_steps)

  n_bird_infections[1] = sum(status_birds .> 0) + sum(latent_birds .> 0)
  n_mosquito_infections[1] = sum(status_mosquitoes .> 0) + sum(latent_mosquitoes .> 0)
  n_human_infections[1] = sum(status_humans .> 0)
  n_horse_infections[1] = sum(status_horses .> 0)

  n_bird_recovered[1] = sum(status_birds .< 0)
  n_human_recovered[1] = sum(status_humans .< 0)
  n_horse_recovered[1] = sum(status_horses .< 0)

  for s = 2:n_steps

    status_birds[findall(status_birds .> 0)] .+= 1
    status_birds[findall(status_birds .> bird_infection_time)] .= -1

    status_humans[findall(status_humans .> 0)] .+= 1
    status_humans[findall(status_humans .> human_infection_time)] .= -1

    status_horses[findall(status_horses .> 0)] .+= 1
    status_horses[findall(status_horses .> horse_infection_time)] .= -1

    age_mosquitoes .+= 1
    dead_ms = findall(age_mosquitoes .> mosquito_life_span)
    if !isempty(dead_ms)
      status_mosquitoes[dead_ms] .= 0
      latent_mosquitoes[dead_ms] .= 0
      age_mosquitoes[dead_ms] .= 0
    end

    expiring_birds = findall(latent_birds .== 1)
    latent_birds[findall(latent_birds .> 0)] .-= 1
    if !isempty(expiring_birds)
      status_birds[expiring_birds] .= 1
    end

    expiring_ms = findall(latent_mosquitoes .== 1)
    latent_mosquitoes[findall(latent_mosquitoes .> 0)] .-= 1
    if !isempty(expiring_ms)
      status_mosquitoes[expiring_ms] .= 1
    end

    i_bs = findall(status_birds .> 0)
    s_ms = findall((status_mosquitoes .== 0) .& (latent_mosquitoes .== 0))
    if !isempty(i_bs) && !isempty(s_ms)
      new_mosquito_infections = one_way_bites(bird_probs[i_bs], mosquito_probs[s_ms], p_bird_to_mosquito)
      if sum(new_mosquito_infections) > 0
        if mosquito_incubation_time > 0
          latent_mosquitoes[s_ms[new_mosquito_infections]] .= mosquito_incubation_time
        else
          status_mosquitoes[s_ms[new_mosquito_infections]] .= 1
        end
      end
    end

    i_ms = findall(status_mosquitoes .> 0)

    s_bs = findall((status_birds .== 0) .& (latent_birds .== 0))
    if !isempty(i_ms) && !isempty(s_bs)
      new_bird_infections = one_way_bites(mosquito_probs[i_ms], bird_probs[s_bs] .* bird_group_weight, p_mosquito_to_bird)
      if sum(new_bird_infections) > 0
        if bird_incubation_time > 0
          latent_birds[s_bs[new_bird_infections]] .= bird_incubation_time
        else
          status_birds[s_bs[new_bird_infections]] .= 1
        end
      end
    end

    s_hs = findall(status_humans .== 0)
    if !isempty(i_ms) && !isempty(s_hs)
      human_targets = human_probs[s_hs] .* human_group_weight .* (human_weight[s_hs])
      new_human_infections = one_way_bites(mosquito_probs[i_ms], human_targets, p_mosquito_to_human)
      if sum(new_human_infections) > 0
        status_humans[s_hs[new_human_infections]] .= 1
      end
    end

    s_horses = findall(status_horses .== 0)
    if !isempty(i_ms) && !isempty(s_horses)
      new_horse_infections = one_way_bites(mosquito_probs[i_ms], horse_probs[s_horses] .* horse_group_weight, p_mosquito_to_horse)
      if sum(new_horse_infections) > 0
        status_horses[s_horses[new_horse_infections]] .= 1
      end
    end

    n_bird_infections[s] = sum(status_birds .> 0) + sum(latent_birds .> 0)
    n_mosquito_infections[s] = sum(status_mosquitoes .> 0) + sum(latent_mosquitoes .> 0)
    n_human_infections[s] = sum(status_humans .> 0)
    n_horse_infections[s] = sum(status_horses .> 0)

    n_bird_recovered[s] = sum(status_birds .< 0)
    n_human_recovered[s] = sum(status_humans .< 0)
    n_horse_recovered[s] = sum(status_horses .< 0)

  end

  return n_mosquito_infections, n_bird_infections, n_human_infections, n_horse_infections, n_bird_recovered, n_human_recovered, n_horse_recovered

end

"""
    BiteEdge

Element type of the optional `network_edges` log of [`bite_steps_quad_decay`](@ref): one record per bite,
`(step, mosquito, target_type, target, success)`, where `success` is `true` if the bite transmitted WNV in
either direction.
"""
const BiteEdge = NamedTuple{(:step, :mosquito, :target_type, :target, :success), Tuple{Int, Int, Symbol, Int, Bool}}

"""
    TransmissionEvent

Element type of the optional `transmission_log` of [`bite_steps_quad_decay`](@ref): one record per infection,
`(step, source_type, source, target_type, target)`, i.e. who infected whom.
"""
const TransmissionEvent = NamedTuple{(:step, :source_type, :source, :target_type, :target), Tuple{Int, Symbol, Int, Symbol, Int}}

export BiteEdge, TransmissionEvent

# Cumulative per-individual weights of one host type, for drawing an individual with probability
# proportional to its weight. Uniform weights take the O(1) path.
struct HostWeights
  n::Int
  total::Float64
  uniform::Bool
  cum::Vector{Float64}
end

function HostWeights(w::AbstractVector{<:Real}, n::Int, name::AbstractString)
  n == 0 && return HostWeights(0, 0.0, true, Float64[])
  length(w) == n || throw(ArgumentError("$(name) has length $(length(w)) but the population size is $(n)"))
  any(x -> x < 0, w) && throw(ArgumentError("$(name) must be non-negative"))
  cum = cumsum(Float64.(w))
  total = cum[end]
  uniform = total > 0 && all(x -> x == w[1], w)
  return HostWeights(n, total, uniform, cum)
end

@inline function pick_individual(hw::HostWeights)
  hw.uniform && return rand(1:hw.n)
  idx = searchsortedlast(hw.cum, rand() * hw.total) + 1
  return min(idx, hw.n)
end

# counts[g + 1] += 1, growing the vector as needed (generation 0 lives at index 1)
@inline function count_generation!(counts::Vector{Int}, g::Int)
  while length(counts) <= g
    push!(counts, 0)
  end
  counts[g + 1] += 1
  return counts
end

# After extinction at step s nothing changes: infected counts stay 0 and recovered counts stay put.
function fill_after_extinction!(s::Int, n_steps::Int, infected::NTuple{4, Vector{Int64}}, recovered::NTuple{3, Vector{Int64}})
  for t in (s + 1):n_steps
    for v in infected
      v[t] = 0
    end
    for v in recovered
      v[t] = v[s]
    end
  end
  return nothing
end

# Mosquito replacements in the r steps after the current one: a mosquito of age a is replaced each time its age
# passes life_span, i.e. fld(a + r, life_span + 1) times.
remaining_births(age::Vector{Int}, life_span::Int, r::Int) = r > 0 ? sum(a -> fld(a + r, life_span + 1), age; init=0) : 0

# Mosquito survival schedule: s[a + 1] is the probability that a mosquito of age a (steps since emergence)
# survives to age a + 1; ages past the end of the vector use its last entry, which must therefore be below 1.
# A fixed life span Λ (replacement on reaching age Λ + 1) is the schedule [ones(Λ); 0.0].
function check_mosquito_survival(mosquito_survival::AbstractVector{<:Real})
  s = Vector{Float64}(mosquito_survival)
  isempty(s) && throw(ArgumentError("mosquito_survival is empty"))
  all(x -> 0 <= x <= 1, s) || throw(ArgumentError("mosquito_survival must lie in [0, 1]"))
  s[end] < 1 || throw(ArgumentError("the last entry of mosquito_survival applies to every later age, so it must be below 1"))
  return s
end

function survival_schedule(mosquito_life_span, mosquito_survival)
  if mosquito_survival === nothing
    mosquito_life_span === nothing && throw(ArgumentError("give mosquito_life_span or mosquito_survival"))
    mosquito_life_span >= 0 || throw(ArgumentError("mosquito_life_span must be non-negative"))
    return vcat(ones(Int(mosquito_life_span)), 0.0)
  end
  mosquito_life_span === nothing || throw(ArgumentError("give either mosquito_life_span or mosquito_survival, not both"))
  return check_mosquito_survival(mosquito_survival)
end

# Survivorship from emergence, l[x + 1] = P(alive at age x), up to and including the first age at which it is
# `tol` or less. The stable age distribution of a population whose deaths are replaced by newborns is l / sum(l).
function survivorship(s::Vector{Float64}; tol::Float64=1e-12, max_age::Int=1_000_000)
  l = [1.0]
  while l[end] > tol
    length(l) > max_age && throw(ArgumentError("mosquito_survival implies mosquitoes older than $(max_age) steps; lower its last entry"))
    a = length(l) - 1
    push!(l, l[end] * s[min(a + 1, length(s))])
  end
  return l
end

# n ages drawn from the stable age distribution
function draw_stable_ages(l::Vector{Float64}, n::Integer)
  cum = cumsum(l)
  return [min(searchsortedfirst(cum, rand() * cum[end]), length(l)) - 1 for _ in 1:n]
end

@inline function survives_step(s::Vector{Float64}, age::Int)
  p = @inbounds s[min(age + 1, length(s))]
  return p >= 1.0 || (p > 0.0 && rand() < p)
end

# With a survival schedule, replacements after an early stop are random: simulate the ageing of the r steps left.
function simulate_remaining_births!(age::Vector{Int}, s::Vector{Float64}, r::Int)
  births = 0
  for _ in 1:r
    @inbounds for m in eachindex(age)
      if survives_step(s, age[m])
        age[m] += 1
      else
        age[m] = 0
        births += 1
      end
    end
  end
  return births
end

# Infectious meals K of a mosquito infected at a blood meal, at an age drawn from the stable age distribution.
# Returns P(K >= j) for j = 1, 2, ...: it feeds every L steps and is infectious from the k_min-th meal after
# infection, so K >= j if it survives (k_min + j - 1) * L more steps. Averaged over the age at infection, which
# is proportional to l, that is the sum of l from age (k_min + j - 1) * L on, divided by sum(l).
function infectious_meal_tails(l::Vector{Float64}, L::Int, k_min::Int)
  total = sum(l)
  suffix = reverse(cumsum(reverse(l)))   # suffix[x + 1] = sum of l over ages x and older
  tails = Float64[]
  j = 1
  while true
    c = (k_min + j - 1) * L
    c + 1 > length(l) && break
    t = suffix[c + 1] / total
    t > 0 || break
    push!(tails, t)
    j += 1
  end
  return tails
end

"""
  bite_steps_quad_decay(
    n_steps::Int64,
    n_birds::Int64,
    n_mosquitoes::Int64,
    n_humans::Int64,
    n_horses::Int64,
    bird_infection_time::Int64,
    human_infection_time::Int64,
    horse_infection_time::Int64,
    mosquito_life_span::Int64,
    bird_probs::Array{Float64, 1},
    mosquito_probs::Array{Float64, 1},
    human_probs::Array{Float64, 1},
    horse_probs::Array{Float64, 1},
    p_bird_to_mosquito::Float64,
    p_mosquito_to_bird::Float64,
    p_mosquito_to_human::Float64,
    p_mosquito_to_horse::Float64;
    seed_birds::Int=1,
    seed_mosquitoes::Int=0,
    seed_humans::Int=0,
    seed_horses::Int=0,
    gonotrophic_length::Int=4,
    p_extra_bite::Float64=0.0,
    collect_bite_counts::Bool=false,
    bite_cycle_counts::Dict{Int, Int}=Dict{Int, Int}(),
    network_edges::Union{Nothing, Vector{BiteEdge}}=nothing,
    transmission_log::Union{Nothing, Vector{TransmissionEvent}}=nothing,
    bird_incubation_time::Int=10,
    mosquito_incubation_time::Int=4,
    human_prob=nothing,
    seed_bird_ids=nothing,
    stop_when_extinct::Bool=false,
    mosquito_survival=nothing,
  )

Quadripartite West Nile virus simulation (birds = reservoir, mosquitoes = vector, humans and horses =
dead-end hosts) with an explicit mosquito gonotrophic cycle and independent host choice for every bite.

## Biting model
Each mosquito has a gonotrophic cycle of `gonotrophic_length` steps with a random phase (so feeding is spread
evenly over steps, and newborn mosquitoes draw a fresh phase). On the first step of each cycle the mosquito takes
one blood meal. A meal consists of one bite plus, after every bite, a further bite with probability
`p_extra_bite` (so bites per meal are geometric with mean `1 / (1 - p_extra_bite)`; `p_extra_bite` is the
quantity that mixed blood-meal data estimate). Every bite chooses its host independently of all other bites and
mosquitoes: host type with probability proportional to the summed weights of that type (`sum(bird_probs)`,
`sum(human_probs)`, `sum(horse_probs)`), and the individual within the type with probability proportional to
its own weight. With uniform weights the share of bites that land on birds is therefore
`n_birds * bird_probs[1] / (n_birds * bird_probs[1] + n_humans * human_probs[1] + n_horses * horse_probs[1])`.
`mosquito_probs` is accepted for signature compatibility but not used (all mosquitoes bite at the same rate).

## Infection model
Newly infected birds and mosquitoes are latent for `bird_incubation_time` / `mosquito_incubation_time` steps,
then infectious: birds for `bird_infection_time` steps, mosquitoes until death. Humans and horses are infected
for `*_infection_time` steps and never transmit. Mosquitoes live `mosquito_life_span + 1` steps (or as set by
`mosquito_survival`, below) and are replaced by susceptible newborns. Seeded birds become infectious on the
first biting step (step 2) and get the full infectious period, so the index case is comparable with later cases.

## Mosquito survival
By default every mosquito lives exactly `mosquito_life_span + 1` steps. With `mosquito_survival` survival is
random and may depend on age, and `mosquito_life_span` is ignored. `mosquito_survival[a + 1]` is the probability
that a mosquito of age `a` (steps since emergence) survives to age `a + 1`. Ages past the end of the vector use
its last entry, which must be below 1. A constant daily survival probability `p` is `[p]`, and the fixed life
span `Λ` is `[ones(Λ); 0.0]`. Initial ages are drawn from the stable age distribution, which is proportional to
survivorship, so the age structure does not change during a run.

## Seeding and early stopping
`seed_birds` index birds are drawn uniformly at random. To choose them yourself (for example in proportion to
exposure), pass their indices in `seed_bird_ids`; `seed_birds` is then ignored. With `stop_when_extinct=true`
the run stops at the first step at which no bird or mosquito is latent or infectious and no human or horse is
infected. Nothing can change after that step, so the remaining steps are filled in and the result is the same as
that of the full run with the same random state; this saves most of the time spent on introductions that fail.
With `mosquito_survival`, the mosquito replacements after the stop are random and are simulated, so
`mosq_individuals_total` then has the full run's distribution but not its exact value; every other field is
unchanged. It cannot be combined with `collect_bite_counts` or `network_edges`, whose logs would be cut short.

## Returns
A `NamedTuple`; the first eight fields are, in order, the values returned by earlier versions, so
`mosq, bird, hum, horse, bird_rec, hum_rec, horse_rec, mosq_ever = bite_steps_quad_decay(...)` still works:

- `n_mosquito_infections`, `n_bird_infections`, `n_human_infections`, `n_horse_infections`: infected (latent +
  infectious) counts per step;
- `n_bird_recovered`, `n_human_recovered`, `n_horse_recovered`: recovered counts per step;
- `mosq_ever_total`: number of individual mosquitoes infected over the run (a replacement newborn is a new
  individual);
- `bird_generations`, `mosquito_generations`, `human_generations`, `horse_generations`: number of infections
  by transmission generation, `v[g + 1]` being generation `g`. Seeded individuals are generation 0; a mosquito
  infected by a generation-`g` bird is generation `g`; a host infected by a generation-`g` mosquito is
  generation `g + 1`. With one seeded bird, `bird_generations[2]` is the realised host-to-host reproduction
  number of the index case and `mosquito_generations[1]` the number of mosquitoes it infected; averaged over
  replicates these estimate `R0_uniform` and `R_hv` of [`r0_analytic`](@ref) (with equal bird weights
  `R0_uniform` is `R0`);
- `mosq_individuals_total`: mosquito individuals that lived during the run (initial population plus
  replacements), the denominator for a per-individual mosquito attack rate;
- `extinction_step`: the first step at which nothing was infected any more (0 if transmission was still going
  on at `n_steps`).

## Optional logging
- `collect_bite_counts=true` with a `Dict{Int,Int}` in `bite_cycle_counts`: histogram of bites per blood meal;
- `network_edges`: a `Vector{BiteEdge}` that receives one record per bite;
- `transmission_log`: a `Vector{TransmissionEvent}` that receives one record per infection (who infected whom).
All three containers are emptied at the start of the run.

## Migration from versions before 0.2
`bite_decay` has been removed. Earlier versions walked every mosquito through one shared random host order per
step, which concentrated bites on the first hosts in that order, and the chance of extra bites grew with the
number of hosts. Replace `bite_decay=δ` with `p_extra_bite=q`, where `q` is the probability of a further bite
after each bite (`q = 0` means exactly one bite per cycle).
"""
function bite_steps_quad_decay(n_steps::Int64, n_birds::Int64, n_mosquitoes::Int64, n_humans::Int64, n_horses::Int64, bird_infection_time::Int64, human_infection_time::Int64, horse_infection_time::Int64, mosquito_life_span::Int64, bird_probs::Array{Float64, 1}, mosquito_probs::Array{Float64, 1}, human_probs::Array{Float64, 1}, horse_probs::Array{Float64, 1}, p_bird_to_mosquito::Float64, p_mosquito_to_bird::Float64, p_mosquito_to_human::Float64, p_mosquito_to_horse::Float64; seed_birds::Int=1, seed_mosquitoes::Int=0, seed_humans::Int=0, seed_horses::Int=0, gonotrophic_length::Int=4, p_extra_bite::Float64=0.0, collect_bite_counts::Bool=false, bite_cycle_counts::Dict{Int, Int}=Dict{Int, Int}(), network_edges::Union{Nothing, Vector{BiteEdge}}=nothing, transmission_log::Union{Nothing, Vector{TransmissionEvent}}=nothing, bird_incubation_time::Int=10, mosquito_incubation_time::Int=4, human_prob::Union{Float64, AbstractVector{<:Float64}, Nothing}=nothing, seed_bird_ids::Union{Nothing, AbstractVector{<:Integer}}=nothing, stop_when_extinct::Bool=false, mosquito_survival::Union{Nothing, AbstractVector{<:Real}}=nothing, bite_decay=nothing)

  bite_decay === nothing || throw(ArgumentError("`bite_decay` has been removed; use `p_extra_bite` (probability of a further bite after each bite within a gonotrophic cycle). See the `bite_steps_quad_decay` docstring."))
  n_steps >= 1 || throw(ArgumentError("n_steps must be at least 1"))
  gonotrophic_length >= 1 || throw(ArgumentError("gonotrophic_length must be at least 1"))
  (0.0 <= p_extra_bite < 1.0) || throw(ArgumentError("p_extra_bite must be in [0, 1)"))
  if stop_when_extinct && (collect_bite_counts || network_edges !== nothing)
    throw(ArgumentError("stop_when_extinct=true would cut the bite logs short; do not combine it with collect_bite_counts or network_edges"))
  end
  if seed_bird_ids !== nothing
    all(i -> 1 <= i <= n_birds, seed_bird_ids) || throw(ArgumentError("seed_bird_ids must lie in 1:n_birds"))
    allunique(seed_bird_ids) || throw(ArgumentError("seed_bird_ids must be distinct"))
  end
  surv = mosquito_survival === nothing ? nothing : check_mosquito_survival(mosquito_survival)

  birds_w = HostWeights(bird_probs, n_birds, "bird_probs")
  humans_w = HostWeights(human_probs, n_humans, "human_probs")
  horses_w = HostWeights(horse_probs, n_horses, "horse_probs")
  total_w = birds_w.total + humans_w.total + horses_w.total
  bird_cut = birds_w.total
  human_cut = birds_w.total + humans_w.total

  # status: 0 = susceptible, >0 = infectious (steps since becoming infectious), <0 = recovered
  status_birds = zeros(Int, n_birds)
  latent_birds = zeros(Int, n_birds)
  status_mosquitoes = zeros(Int, n_mosquitoes)
  latent_mosquitoes = zeros(Int, n_mosquitoes)
  status_humans = zeros(Int, n_humans)
  status_horses = zeros(Int, n_horses)

  age_mosquitoes = surv === nothing ? Random.rand(Distributions.DiscreteUniform(0, mosquito_life_span), n_mosquitoes) :
                   draw_stable_ages(survivorship(surv), n_mosquitoes)
  L = gonotrophic_length
  cycle_day = Random.rand(0:(L - 1), n_mosquitoes)   # phase within the gonotrophic cycle; feeds when it wraps to 0
  births_after(r) = surv === nothing ? remaining_births(age_mosquitoes, mosquito_life_span, r) :
                    simulate_remaining_births!(age_mosquitoes, surv, r)

  # transmission generation of each infected individual (-1 = never infected)
  gen_birds = fill(-1, n_birds)
  gen_mosquitoes = fill(-1, n_mosquitoes)
  bird_generations = Int[]
  mosquito_generations = Int[]
  human_generations = Int[]
  horse_generations = Int[]
  mosq_ever_total = 0
  mosq_births = 0

  # (the uniform draw is made only when no ids are given, so seeded runs reproduce earlier versions)
  seed_ids = seed_bird_ids !== nothing ? collect(Int, seed_bird_ids) :
             (seed_birds > 0 && n_birds > 0) ? Random.randperm(n_birds)[1:min(seed_birds, n_birds)] : Int[]
  for idx in seed_ids
    latent_birds[idx] = 1      # infectious from step 2 with the full infectious period
    gen_birds[idx] = 0
    count_generation!(bird_generations, 0)
  end
  if seed_mosquitoes > 0 && n_mosquitoes > 0
    for m in Random.randperm(n_mosquitoes)[1:min(seed_mosquitoes, n_mosquitoes)]
      status_mosquitoes[m] = 1
      gen_mosquitoes[m] = 0
      count_generation!(mosquito_generations, 0)
      mosq_ever_total += 1
    end
  end
  if seed_humans > 0 && n_humans > 0
    for idx in Random.randperm(n_humans)[1:min(seed_humans, n_humans)]
      status_humans[idx] = 1
      count_generation!(human_generations, 0)
    end
  end
  if seed_horses > 0 && n_horses > 0
    for idx in Random.randperm(n_horses)[1:min(seed_horses, n_horses)]
      status_horses[idx] = 1
      count_generation!(horse_generations, 0)
    end
  end

  collect_bite_counts && empty!(bite_cycle_counts)
  network_edges === nothing || empty!(network_edges)
  transmission_log === nothing || empty!(transmission_log)

  n_bird_infections = Vector{Int64}(undef, n_steps)
  n_mosquito_infections = Vector{Int64}(undef, n_steps)
  n_human_infections = Vector{Int64}(undef, n_steps)
  n_horse_infections = Vector{Int64}(undef, n_steps)
  n_bird_recovered = Vector{Int64}(undef, n_steps)
  n_human_recovered = Vector{Int64}(undef, n_steps)
  n_horse_recovered = Vector{Int64}(undef, n_steps)

  n_bird_infections[1] = count(>(0), status_birds) + count(>(0), latent_birds)
  n_mosquito_infections[1] = count(>(0), status_mosquitoes) + count(>(0), latent_mosquitoes)
  n_human_infections[1] = count(>(0), status_humans)
  n_horse_infections[1] = count(>(0), status_horses)
  n_bird_recovered[1] = count(<(0), status_birds)
  n_human_recovered[1] = count(<(0), status_humans)
  n_horse_recovered[1] = count(<(0), status_horses)

  infected_series = (n_bird_infections, n_mosquito_infections, n_human_infections, n_horse_infections)
  recovered_series = (n_bird_recovered, n_human_recovered, n_horse_recovered)
  extinction_step = sum(v[1] for v in infected_series) == 0 ? 1 : 0
  stopped = stop_when_extinct && extinction_step == 1
  if stopped
    fill_after_extinction!(1, n_steps, infected_series, recovered_series)
    mosq_births += births_after(n_steps - 1)
  end

  for s = 2:n_steps
    stopped && break

    # infectious periods run their course
    @inbounds for i in 1:n_birds
      if status_birds[i] > 0
        status_birds[i] += 1
        status_birds[i] > bird_infection_time && (status_birds[i] = -1)
      end
    end
    @inbounds for i in 1:n_humans
      if status_humans[i] > 0
        status_humans[i] += 1
        status_humans[i] > human_infection_time && (status_humans[i] = -1)
      end
    end
    @inbounds for i in 1:n_horses
      if status_horses[i] > 0
        status_horses[i] += 1
        status_horses[i] > horse_infection_time && (status_horses[i] = -1)
      end
    end

    # mosquitoes age; those that die (past the life span, or by the survival schedule) are replaced by
    # susceptible newborns with a fresh cycle phase
    @inbounds for m in 1:n_mosquitoes
      if surv === nothing
        age_mosquitoes[m] += 1
        dies = age_mosquitoes[m] > mosquito_life_span
      else
        dies = !survives_step(surv, age_mosquitoes[m])
        dies || (age_mosquitoes[m] += 1)
      end
      if dies
        age_mosquitoes[m] = 0
        mosq_births += 1
        status_mosquitoes[m] = 0
        latent_mosquitoes[m] = 0
        gen_mosquitoes[m] = -1
        cycle_day[m] = rand(0:(L - 1))
      end
    end

    # latent individuals become infectious
    @inbounds for i in 1:n_birds
      if latent_birds[i] == 1
        latent_birds[i] = 0
        status_birds[i] = 1
      elseif latent_birds[i] > 1
        latent_birds[i] -= 1
      end
    end
    @inbounds for m in 1:n_mosquitoes
      if latent_mosquitoes[m] == 1
        latent_mosquitoes[m] = 0
        status_mosquitoes[m] = 1
      elseif latent_mosquitoes[m] > 1
        latent_mosquitoes[m] -= 1
      end
    end

    # blood meals: a mosquito whose cycle wraps around this step feeds; each bite picks its own host
    @inbounds for m in 1:n_mosquitoes
      cycle_day[m] += 1
      cycle_day[m] < L && continue
      cycle_day[m] = 0
      total_w > 0 || continue
      n_bites = 0
      while true
        n_bites += 1
        u = rand() * total_w
        success = false
        if u < bird_cut
          idx = pick_individual(birds_w)
          if status_mosquitoes[m] > 0 && status_birds[idx] == 0 && latent_birds[idx] == 0
            success = rand() < p_mosquito_to_bird
            if success
              if bird_incubation_time > 0
                latent_birds[idx] = bird_incubation_time
              else
                status_birds[idx] = 1
              end
              g = gen_mosquitoes[m] + 1
              gen_birds[idx] = g
              count_generation!(bird_generations, g)
              transmission_log === nothing || push!(transmission_log, (step=s, source_type=:mosquito, source=m, target_type=:bird, target=idx))
            end
          elseif status_birds[idx] > 0 && status_mosquitoes[m] == 0 && latent_mosquitoes[m] == 0
            success = rand() < p_bird_to_mosquito
            if success
              if mosquito_incubation_time > 0
                latent_mosquitoes[m] = mosquito_incubation_time
              else
                status_mosquitoes[m] = 1
              end
              mosq_ever_total += 1
              g = gen_birds[idx]
              gen_mosquitoes[m] = g
              count_generation!(mosquito_generations, g)
              transmission_log === nothing || push!(transmission_log, (step=s, source_type=:bird, source=idx, target_type=:mosquito, target=m))
            end
          end
          network_edges === nothing || push!(network_edges, (step=s, mosquito=m, target_type=:bird, target=idx, success=success))
        elseif u < human_cut
          idx = pick_individual(humans_w)
          if status_mosquitoes[m] > 0 && status_humans[idx] == 0
            success = rand() < p_mosquito_to_human
            if success
              status_humans[idx] = 1
              count_generation!(human_generations, gen_mosquitoes[m] + 1)
              transmission_log === nothing || push!(transmission_log, (step=s, source_type=:mosquito, source=m, target_type=:human, target=idx))
            end
          end
          network_edges === nothing || push!(network_edges, (step=s, mosquito=m, target_type=:human, target=idx, success=success))
        else
          idx = pick_individual(horses_w)
          if status_mosquitoes[m] > 0 && status_horses[idx] == 0
            success = rand() < p_mosquito_to_horse
            if success
              status_horses[idx] = 1
              count_generation!(horse_generations, gen_mosquitoes[m] + 1)
              transmission_log === nothing || push!(transmission_log, (step=s, source_type=:mosquito, source=m, target_type=:horse, target=idx))
            end
          end
          network_edges === nothing || push!(network_edges, (step=s, mosquito=m, target_type=:horse, target=idx, success=success))
        end
        rand() < p_extra_bite || break
      end
      if collect_bite_counts
        bite_cycle_counts[n_bites] = get(bite_cycle_counts, n_bites, 0) + 1
      end
    end

    n_bird_infections[s] = count(>(0), status_birds) + count(>(0), latent_birds)
    n_mosquito_infections[s] = count(>(0), status_mosquitoes) + count(>(0), latent_mosquitoes)
    n_human_infections[s] = count(>(0), status_humans)
    n_horse_infections[s] = count(>(0), status_horses)
    n_bird_recovered[s] = count(<(0), status_birds)
    n_human_recovered[s] = count(<(0), status_humans)
    n_horse_recovered[s] = count(<(0), status_horses)

    if extinction_step == 0 && n_bird_infections[s] + n_mosquito_infections[s] + n_human_infections[s] + n_horse_infections[s] == 0
      extinction_step = s
      if stop_when_extinct
        fill_after_extinction!(s, n_steps, infected_series, recovered_series)
        mosq_births += births_after(n_steps - s)
        stopped = true
      end
    end

  end

  return (
    n_mosquito_infections = n_mosquito_infections,
    n_bird_infections = n_bird_infections,
    n_human_infections = n_human_infections,
    n_horse_infections = n_horse_infections,
    n_bird_recovered = n_bird_recovered,
    n_human_recovered = n_human_recovered,
    n_horse_recovered = n_horse_recovered,
    mosq_ever_total = mosq_ever_total,
    bird_generations = bird_generations,
    mosquito_generations = mosquito_generations,
    human_generations = human_generations,
    horse_generations = horse_generations,
    mosq_individuals_total = n_mosquitoes + mosq_births,
    extinction_step = extinction_step,
  )

end

# squared coefficient of variation of per-individual weights (population variance); 0 for a scalar weight
weights_cv2(::Real) = 0.0
function weights_cv2(w::AbstractVector{<:Real})
  isempty(w) && return 0.0
  m = Statistics.mean(w)
  m > 0 || return 0.0
  return Statistics.mean(x -> (x - m)^2, w) / m^2
end

export r0_analytic
"""
    r0_analytic(; n_birds, n_mosquitoes, n_humans=0, n_horses=0,
                bird_weight, human_weight=0.0, horse_weight=0.0,
                p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human=0.0, p_mosquito_to_horse=0.0,
                bird_infection_time, mosquito_life_span=nothing, mosquito_survival=nothing,
                mosquito_incubation_time, gonotrophic_length, p_extra_bite=0.0)

Expected next-generation quantities of [`bite_steps_quad_decay`](@ref) in a fully susceptible population
(Ross–Macdonald-type calculation that follows the discrete-step mechanics of the simulation). Weights may be
scalars (uniform within the type) or the per-individual vectors passed to the simulation. Give exactly one of
`mosquito_life_span` (every mosquito lives `mosquito_life_span + 1` steps) and `mosquito_survival` (age-specific
survival per step, as in [`bite_steps_quad_decay`](@ref)). A mosquito is infected at an age drawn from the
stable age distribution and takes an infectious meal every `gonotrophic_length` steps from the end of its
extrinsic incubation for as long as it survives.

Returns a `NamedTuple` with
- `R_hv`: mosquitoes infected by one infectious bird of average weight;
- `R_vh`: birds infected by one infected mosquito (averaged over its age at infection);
- `R0 = R0_uniform * (1 + cv2_bird)`: the basic reproduction number, host to host (bird → mosquito → bird). A
  bird of weight `w` is bitten, and so infects mosquitoes, in proportion to `w`, and an infectious mosquito's
  bites land on birds in proportion to their weights, so the next-generation matrix has rank one and `R0` is
  its dominant eigenvalue. It is also the mean offspring of an index bird chosen in proportion to its weight,
  and the growth factor per host generation in the early epidemic. `R0_geometric = sqrt(R0)` is the
  per-generation (host→vector→host) convention;
- `R0_uniform = R_hv * R_vh`: mean host-to-host offspring of an index bird **chosen uniformly at random**,
  which `bird_generations[2]` of a single-seed simulation with uniform seeding estimates. It equals `R0` when
  all birds have the same weight;
- `spillover_human`, `spillover_horse`: humans/horses infected by the mosquitoes that one infectious bird of
  average weight infects;
- `share_bird`, `share_human`, `share_horse`: proportion of bites landing on each host type;
- `bites_per_mosquito_per_step`, `infectious_meals_per_infected_mosquito`;
- `mosquito_mean_lifetime`: expected number of steps a mosquito is alive, counting the step it emerges
  (`mosquito_life_span + 1` for a fixed life span, `1 / (1 - p)` for constant daily survival `p`);
- `cv2_bird`: squared coefficient of variation of the bird weights across individuals (0 for a scalar weight).

Assumes `mosquito_incubation_time >= 1` (with no incubation a mosquito can transmit within the meal that
infected it, which this calculation does not count).
"""
function r0_analytic(; n_birds::Int, n_mosquitoes::Int, n_humans::Int=0, n_horses::Int=0,
    bird_weight, human_weight=0.0, horse_weight=0.0,
    p_bird_to_mosquito::Real, p_mosquito_to_bird::Real, p_mosquito_to_human::Real=0.0, p_mosquito_to_horse::Real=0.0,
    bird_infection_time::Int, mosquito_life_span::Union{Int, Nothing}=nothing,
    mosquito_survival::Union{Nothing, AbstractVector{<:Real}}=nothing, mosquito_incubation_time::Int,
    gonotrophic_length::Int, p_extra_bite::Real=0.0)

  l = survivorship(survival_schedule(mosquito_life_span, mosquito_survival))

  total_weight(w::Real, n::Int) = n > 0 ? Float64(w) * n : 0.0
  total_weight(w::AbstractVector, n::Int) = n > 0 ? Float64(sum(w)) : 0.0

  W_b = total_weight(bird_weight, n_birds)
  W_h = total_weight(human_weight, n_humans)
  W_o = total_weight(horse_weight, n_horses)
  W = W_b + W_h + W_o
  share_b = W > 0 ? W_b / W : 0.0
  share_h = W > 0 ? W_h / W : 0.0
  share_o = W > 0 ? W_o / W : 0.0

  L = max(gonotrophic_length, 1)
  bites_per_meal = 1 / (1 - p_extra_bite)
  bites_per_step = bites_per_meal / L

  # bites received by one bird per step, and mosquitoes infected by one bird over its infectious period
  bites_on_bird = n_birds > 0 ? bites_per_step * share_b * n_mosquitoes / n_birds : 0.0
  R_hv = bird_infection_time * bites_on_bird * p_bird_to_mosquito

  # a mosquito is infected on a feeding day at an age drawn from the stable age distribution; it feeds again at
  # ages a + kL and is infectious once k*L >= incubation, for as long as it survives (with a fixed life span:
  # age uniform on 0..life_span, meals while the age is <= life_span)
  k_min = cld(mosquito_incubation_time, L)
  meals = sum(infectious_meal_tails(l, L, k_min); init=0.0)

  R_vh = meals * bites_per_meal * share_b * p_mosquito_to_bird
  spill_h = R_hv * meals * bites_per_meal * share_h * p_mosquito_to_human
  spill_o = R_hv * meals * bites_per_meal * share_o * p_mosquito_to_horse

  # bites land on birds in proportion to their weights, so the next-generation matrix has rank one and its
  # dominant eigenvalue is the uniform-index value times 1 + CV^2 of the weights
  cv2_b = n_birds > 0 ? weights_cv2(bird_weight) : 0.0
  R0_uniform = R_hv * R_vh
  R0 = R0_uniform * (1 + cv2_b)

  return (
    R_hv = R_hv,
    R_vh = R_vh,
    R0 = R0,
    R0_geometric = sqrt(R0),
    spillover_human = spill_h,
    spillover_horse = spill_o,
    share_bird = share_b,
    share_human = share_h,
    share_horse = share_o,
    bites_per_mosquito_per_step = bites_per_step,
    infectious_meals_per_infected_mosquito = meals,
    mosquito_mean_lifetime = sum(l),
    cv2_bird = cv2_b,
    R0_uniform = R0_uniform,
  )
end

# k distinct hosts drawn in proportion to their weights (sequentially, without replacement)
function pick_weighted_distinct(w::AbstractVector{<:Real}, k::Integer)
  hw = HostWeights(w, length(w), "host_weights")
  npos = count(>(0), w)
  k <= npos || throw(ArgumentError("cannot draw $(k) distinct hosts in proportion to exposure: only $(npos) have a positive weight"))
  ids = Int[]
  while length(ids) < k
    i = pick_individual(hw)
    i in ids || push!(ids, i)
  end
  return ids
end

export bite_steps_host_vector, r0_host_vector, p_major_host_vector

"""
    bite_steps_host_vector(n_steps, host_weights, n_mosquitoes; host_latent_time, host_infectious_time,
        mosquito_incubation_time, mosquito_life_span=nothing, mosquito_survival=nothing, p_host_to_mosquito,
        p_mosquito_to_host, gonotrophic_length=4, p_extra_bite=0.0, seeding=:uniform, n_seed=1, seed_ids=nothing,
        transmission_log=nothing, network_edges=nothing, stop_when_extinct=(network_edges === nothing))

Host–vector (bipartite) transmission, for example people and *Aedes* mosquitoes, with the biting and infection
mechanics of [`bite_steps_quad_decay`](@ref). It calls that function with the hosts in the reservoir ("bird")
slot and no dead-end hosts.

- Each mosquito feeds once per `gonotrophic_length` steps, with a random phase. A meal is one bite plus, after
  each bite, a further bite with probability `p_extra_bite`.
- Every bite chooses its host independently, with probability proportional to `host_weights` (for example
  each person's exposure), so unequal weights make the biting network heterogeneous.
- A bite by an infectious mosquito on a susceptible host infects the host with probability
  `p_mosquito_to_host`. A bite by a susceptible mosquito on an infectious host infects the mosquito with
  probability `p_host_to_mosquito`.
- Hosts are latent for `host_latent_time` steps (intrinsic incubation), then infectious for
  `host_infectious_time` steps, then immune. Mosquitoes are latent for `mosquito_incubation_time` steps
  (extrinsic incubation), then infectious until they die. Dead mosquitoes are replaced by susceptible
  newborns. Give exactly one of:
  - `mosquito_life_span`: every mosquito lives `mosquito_life_span + 1` steps;
  - `mosquito_survival`: the probability of surviving each step, by age. `mosquito_survival[a + 1]` applies at
    age `a`, and its last entry (below 1) to every later age; `[p]` is constant daily survival `p`. See
    [`bite_steps_quad_decay`](@ref).
- Index cases are infectious from step 2 for the full infectious period. They are chosen in one of three ways:
  - `seeding=:uniform` draws `n_seed` of them uniformly at random (an imported case is a random resident);
  - `seeding=:exposure` draws them in proportion to `host_weights`;
  - `seed_ids` sets them directly.

With `stop_when_extinct=true` (the default unless `network_edges` is given) a run stops as soon as nothing is
infected, and the rest of the time series is filled in. The result is the same as that of the full run.

## Returns
A `NamedTuple` with
- `n_host_infected`, `n_host_recovered`, `n_mosquito_infected`: counts per step (infected = latent +
  infectious);
- `final_size`: hosts ever infected, index cases included;
- `host_generations`, `mosquito_generations`: infections by transmission generation, where `v[g + 1]` is
  generation `g`. Index hosts are generation 0; a mosquito infected by a generation-`g` host is generation `g`;
  a host infected by that mosquito is generation `g + 1`. With one index case, `host_generations[2]` is its
  realised host-to-host reproduction number;
- `seed_ids`: the index hosts;
- `extinction_step`: the first step with nothing infected (0 if transmission was still going on at
  `n_steps`);
- `mosq_ever_total`, `mosq_individuals_total`: as in [`bite_steps_quad_decay`](@ref).

`transmission_log` and `network_edges` work as in [`bite_steps_quad_decay`](@ref), with hosts recorded as
`:bird`. See [`r0_host_vector`](@ref) and [`p_major_host_vector`](@ref) for the matching analytic results.
"""
function bite_steps_host_vector(n_steps::Integer, host_weights::AbstractVector{<:Real}, n_mosquitoes::Integer;
    host_latent_time::Integer, host_infectious_time::Integer, mosquito_incubation_time::Integer,
    mosquito_life_span::Union{Integer, Nothing}=nothing,
    mosquito_survival::Union{Nothing, AbstractVector{<:Real}}=nothing,
    p_host_to_mosquito::Real, p_mosquito_to_host::Real,
    gonotrophic_length::Integer=4, p_extra_bite::Real=0.0, seeding::Symbol=:uniform, n_seed::Integer=1,
    seed_ids::Union{Nothing, AbstractVector{<:Integer}}=nothing,
    transmission_log::Union{Nothing, Vector{TransmissionEvent}}=nothing,
    network_edges::Union{Nothing, Vector{BiteEdge}}=nothing,
    stop_when_extinct::Bool=(network_edges === nothing))

  sched = survival_schedule(mosquito_life_span, mosquito_survival)   # exactly one of the two
  # a fixed life span keeps the deterministic ageing of earlier versions (same results for the same seed)
  surv = mosquito_survival === nothing ? nothing : sched
  n_hosts = length(host_weights)
  n_hosts >= 1 || throw(ArgumentError("host_weights is empty"))
  ids = if seed_ids !== nothing
    collect(Int, seed_ids)
  elseif seeding === :uniform
    1 <= n_seed <= n_hosts || throw(ArgumentError("n_seed must be between 1 and the number of hosts"))
    Random.randperm(n_hosts)[1:n_seed]
  elseif seeding === :exposure
    pick_weighted_distinct(host_weights, n_seed)
  else
    throw(ArgumentError("seeding must be :uniform or :exposure"))
  end

  o = bite_steps_quad_decay(Int(n_steps), n_hosts, Int(n_mosquitoes), 0, 0,
    Int(host_infectious_time), 0, 0, mosquito_life_span === nothing ? 0 : Int(mosquito_life_span),
    Vector{Float64}(host_weights), Float64[], Float64[], Float64[],
    Float64(p_host_to_mosquito), Float64(p_mosquito_to_host), 0.0, 0.0;
    seed_bird_ids=ids, gonotrophic_length=Int(gonotrophic_length), p_extra_bite=Float64(p_extra_bite),
    bird_incubation_time=Int(host_latent_time), mosquito_incubation_time=Int(mosquito_incubation_time),
    stop_when_extinct=stop_when_extinct, transmission_log=transmission_log, network_edges=network_edges,
    mosquito_survival=surv)

  return (
    n_host_infected = o.n_bird_infections,
    n_host_recovered = o.n_bird_recovered,
    n_mosquito_infected = o.n_mosquito_infections,
    final_size = o.n_bird_recovered[end] + o.n_bird_infections[end],
    host_generations = o.bird_generations,
    mosquito_generations = o.mosquito_generations,
    seed_ids = ids,
    extinction_step = o.extinction_step,
    mosq_ever_total = o.mosq_ever_total,
    mosq_individuals_total = o.mosq_individuals_total,
  )
end

"""
    r0_host_vector(host_weights, n_mosquitoes; host_infectious_time, mosquito_life_span=nothing,
        mosquito_survival=nothing, mosquito_incubation_time, p_host_to_mosquito, p_mosquito_to_host,
        gonotrophic_length=4, p_extra_bite=0.0)

[`r0_analytic`](@ref) for [`bite_steps_host_vector`](@ref). Give exactly one of `mosquito_life_span` and
`mosquito_survival`. Returns a `NamedTuple` with
- `R_hv`: mosquitoes infected by an infectious host of average weight;
- `R_vh`: hosts infected by one infected mosquito;
- `R0 = R0_uniform * (1 + cv2)`: the basic reproduction number (dominant eigenvalue of the next-generation
  matrix), equal to the mean offspring of an index host drawn in proportion to its weight;
- `R0_uniform = R_hv * R_vh`: mean host-to-host offspring of an index host drawn uniformly at random;
- `cv2`: squared coefficient of variation of the host weights;
- `bites_per_mosquito_per_step`, `bites_per_host_per_step`, `infectious_meals_per_infected_mosquito`,
  `mosquito_mean_lifetime` (steps alive, counting the step of emergence).

Requires `mosquito_incubation_time >= 1`.
"""
function r0_host_vector(host_weights::AbstractVector{<:Real}, n_mosquitoes::Integer; host_infectious_time::Integer,
    mosquito_life_span::Union{Integer, Nothing}=nothing,
    mosquito_survival::Union{Nothing, AbstractVector{<:Real}}=nothing, mosquito_incubation_time::Integer,
    p_host_to_mosquito::Real, p_mosquito_to_host::Real, gonotrophic_length::Integer=4, p_extra_bite::Real=0.0)

  mosquito_incubation_time >= 1 || throw(ArgumentError("the analytic results need mosquito_incubation_time >= 1"))
  isempty(host_weights) && throw(ArgumentError("host_weights is empty"))
  a = r0_analytic(; n_birds=length(host_weights), n_mosquitoes=Int(n_mosquitoes), bird_weight=host_weights,
    p_bird_to_mosquito=p_host_to_mosquito, p_mosquito_to_bird=p_mosquito_to_host,
    bird_infection_time=Int(host_infectious_time),
    mosquito_life_span=(mosquito_life_span === nothing ? nothing : Int(mosquito_life_span)),
    mosquito_survival=mosquito_survival,
    mosquito_incubation_time=Int(mosquito_incubation_time), gonotrophic_length=Int(gonotrophic_length),
    p_extra_bite=p_extra_bite)
  return (
    R_hv = a.R_hv,
    R_vh = a.R_vh,
    R0 = a.R0,
    R0_uniform = a.R0_uniform,
    cv2 = a.cv2_bird,
    bites_per_mosquito_per_step = a.bites_per_mosquito_per_step,
    bites_per_host_per_step = a.bites_per_mosquito_per_step * n_mosquitoes / length(host_weights),
    infectious_meals_per_infected_mosquito = a.infectious_meals_per_infected_mosquito,
    mosquito_mean_lifetime = a.mosquito_mean_lifetime,
  )
end

"""
    p_major_host_vector(host_weights, n_mosquitoes; host_infectious_time, mosquito_life_span=nothing,
        mosquito_survival=nothing, mosquito_incubation_time, p_host_to_mosquito, p_mosquito_to_host,
        gonotrophic_length=4, p_extra_bite=0.0, tol=1e-12, maxiter=1_000_000)

Probability that a single introduction starts a major outbreak in [`bite_steps_host_vector`](@ref). Give exactly
one of `mosquito_life_span` and `mosquito_survival`. It comes from the branching process that approximates the
early epidemic, while everyone is still susceptible:

- an infectious host of weight `w` infects a Poisson number of mosquitoes with mean
  `R_hv * w / mean(host_weights)`;
- a mosquito is infected at an age drawn from the stable age distribution (uniform on `0:mosquito_life_span`
  for a fixed life span) and takes `K` infectious meals: those at least `mosquito_incubation_time` steps after
  the infecting meal that it lives to take. With `mosquito_survival`, `K` is random even given the age;
- each meal is a geometric number of bites (mean `1 / (1 - p_extra_bite)`). Each bite lands on host `j` with
  probability proportional to its weight and infects that host with probability `p_mosquito_to_host`.

Returns `(uniform, exposure, mosquito)`, the outbreak probability after three kinds of introduction:
- an index host drawn uniformly at random;
- an index host drawn in proportion to its weight;
- a single newly infected mosquito.

The extinction probabilities are the smallest fixed point of the offspring generating functions, found by
iterating from zero. Near the threshold, convergence is slow.
"""
function p_major_host_vector(host_weights::AbstractVector{<:Real}, n_mosquitoes::Integer; host_infectious_time::Integer,
    mosquito_life_span::Union{Integer, Nothing}=nothing,
    mosquito_survival::Union{Nothing, AbstractVector{<:Real}}=nothing, mosquito_incubation_time::Integer,
    p_host_to_mosquito::Real, p_mosquito_to_host::Real, gonotrophic_length::Integer=4, p_extra_bite::Real=0.0,
    tol::Real=1e-12, maxiter::Integer=1_000_000)

  r = r0_host_vector(host_weights, n_mosquitoes; host_infectious_time, mosquito_life_span, mosquito_survival,
    mosquito_incubation_time, p_host_to_mosquito, p_mosquito_to_host, gonotrophic_length, p_extra_bite)
  n = length(host_weights)
  W = Float64(sum(host_weights))
  W > 0 || return (uniform = 0.0, exposure = 0.0, mosquito = 0.0)

  # group hosts with equal weights (e.g. everyone in a census section)
  vals = Float64[]
  cnts = Int[]
  for x in sort(Vector{Float64}(host_weights))
    if !isempty(vals) && vals[end] == x
      cnts[end] += 1
    else
      push!(vals, x)
      push!(cnts, 1)
    end
  end
  share_hosts = cnts ./ n               # P(a random host has this weight)
  share_bites = cnts .* vals ./ W       # P(a bite lands on a host with this weight)
  λ = r.R_hv .* vals ./ (W / n)         # mean mosquitoes infected by such a host

  L = Int(gonotrophic_length)
  k_min = cld(Int(mosquito_incubation_time), L)
  # distribution of infectious meals over mosquitoes: pK[j + 1] = P(K = j), from the tails P(K >= j)
  tails = infectious_meal_tails(survivorship(survival_schedule(mosquito_life_span, mosquito_survival)), L, k_min)
  J = length(tails)
  pK = zeros(J + 1)
  pK[1] = 1 - (J > 0 ? tails[1] : 0.0)
  for j in 1:J
    pK[j + 1] = tails[j] - (j < J ? tails[j + 1] : 0.0)
  end
  q = Float64(p_extra_bite)
  pgf_meal(z) = (1 - q) * z / (1 - q * z)               # bites per meal: geometric on 1, 2, ...

  Q = zeros(length(vals))   # extinction probability of the chain started by an infected host of each weight
  S = 0.0                   # ... by a newly infected mosquito
  for it in 1:maxiter
    θ = 1 - p_mosquito_to_host * (1 - sum(share_bites .* Q))   # one bite does not lead to a lasting chain
    S_new = evalpoly(pgf_meal(θ), pK)                          # E[pgf_meal(θ)^K]
    Q_new = exp.(-λ .* (1 - S_new))
    converged = abs(S_new - S) < tol && maximum(abs.(Q_new .- Q)) < tol
    S, Q = S_new, Q_new
    converged && break
    it == maxiter && @warn "p_major_host_vector did not converge in $(maxiter) iterations (R0 near 1?)"
  end
  return (uniform = 1 - sum(share_hosts .* Q), exposure = 1 - sum(share_bites .* Q), mosquito = 1 - S)
end

export bite_steps_tracked, r0_analytic_bipartite
"""
    bite_steps_tracked(n_steps, n_humans, n_mosquitoes, human_infection_time, mosquito_life_span,
                       human_probs, mosquito_probs, transmission_prob; seeding=:uniform)

Same mechanics as [`bite_steps`](@ref) (bipartite human–mosquito network, one seeded human, no incubation,
mosquitoes infectious until they die and are replaced), with two additions:

- every infection records its transmission generation (the index human is generation 0; a mosquito inherits the
  generation of the human that infected it; a human infected by that mosquito is one generation later), so
  `human_generations[2]` is the realised host-to-host reproduction number of the index case;
- `seeding` chooses the index human: `:uniform` (every human equally likely, as in `bite_steps`) or `:exposure`
  (probability proportional to `human_probs`, i.e. the index case is reached the way infection arrives along a
  bite).

When several infectious individuals could infect the same susceptible in a step, the infector is the first
success in a random order.

Returns a `NamedTuple` with `n_mosquito_infections`, `n_human_infections`, `n_human_recovered` (as in
`bite_steps`), `human_generations`, `mosquito_generations` (counts by generation, generation `g` at index
`g + 1`), `index_human` and `index_human_prob`.

Note that, as in `bite_steps`, a human is infectious during `human_infection_time - 1` biting steps.
"""
function bite_steps_tracked(n_steps::Int64, n_humans::Int64, n_mosquitoes::Int64, human_infection_time::Int64, mosquito_life_span::Int64, human_probs::Array{Float64, 1}, mosquito_probs::Array{Float64, 1}, transmission_prob::Float64; seeding::Symbol=:uniform)

  seeding in (:uniform, :exposure) || throw(ArgumentError("seeding must be :uniform or :exposure, got :$seeding"))

  status_humans = zeros(Int, n_humans)          # 0 susceptible, >0 infected (steps since infection), <0 recovered
  infected_mosquitoes = falses(n_mosquitoes)
  gen_humans = fill(-1, n_humans)
  gen_mosquitoes = fill(-1, n_mosquitoes)
  human_generations = Int[]
  mosquito_generations = Int[]
  bump!(v, g) = (while length(v) < g + 1; push!(v, 0); end; v[g + 1] += 1; nothing)

  age_mosquitoes = Random.rand(Distributions.DiscreteUniform(0, mosquito_life_span), n_mosquitoes)

  index_human = if seeding === :exposure && sum(human_probs) > 0
    Random.rand(Distributions.Categorical(human_probs ./ sum(human_probs)))
  else
    Random.rand(1:n_humans)
  end
  status_humans[index_human] = 1
  gen_humans[index_human] = 0
  bump!(human_generations, 0)

  n_human_infections = zeros(Int64, n_steps)
  n_mosquito_infections = zeros(Int64, n_steps)
  n_human_recovered = zeros(Int64, n_steps)
  n_human_infections[1] = 1

  i_hs = Int[]; i_ms = Int[]

  for s = 2:n_steps

    @inbounds for h in 1:n_humans
      if status_humans[h] > 0
        status_humans[h] += 1
        status_humans[h] > human_infection_time && (status_humans[h] = -1)
      end
    end

    @inbounds for m in 1:n_mosquitoes
      age_mosquitoes[m] += 1
      if age_mosquitoes[m] > mosquito_life_span
        age_mosquitoes[m] = 0
        infected_mosquitoes[m] = false
        gen_mosquitoes[m] = -1
      end
    end

    # human-to-mosquito
    empty!(i_hs)
    @inbounds for h in 1:n_humans
      status_humans[h] > 0 && push!(i_hs, h)
    end
    if !isempty(i_hs)
      @inbounds for m in 1:n_mosquitoes
        infected_mosquitoes[m] && continue
        Random.shuffle!(i_hs)
        for h in i_hs
          if Random.rand() < human_probs[h] * mosquito_probs[m] * transmission_prob
            infected_mosquitoes[m] = true
            gen_mosquitoes[m] = gen_humans[h]
            bump!(mosquito_generations, gen_humans[h])
            break
          end
        end
      end
    end
    n_mosquito_infections[s] = count(infected_mosquitoes)

    # mosquito-to-human (mosquitoes infected this step can already transmit, as in bite_steps)
    empty!(i_ms)
    @inbounds for m in 1:n_mosquitoes
      infected_mosquitoes[m] && push!(i_ms, m)
    end
    if !isempty(i_ms)
      @inbounds for h in 1:n_humans
        status_humans[h] == 0 || continue
        Random.shuffle!(i_ms)
        for m in i_ms
          if Random.rand() < human_probs[h] * mosquito_probs[m] * transmission_prob
            status_humans[h] = 1
            gen_humans[h] = gen_mosquitoes[m] + 1
            bump!(human_generations, gen_humans[h])
            break
          end
        end
      end
    end

    n_human_infections[s] = count(>(0), status_humans)
    n_human_recovered[s] = count(<(0), status_humans)

  end

  return (
    n_mosquito_infections = n_mosquito_infections,
    n_human_infections = n_human_infections,
    n_human_recovered = n_human_recovered,
    human_generations = human_generations,
    mosquito_generations = mosquito_generations,
    index_human = index_human,
    index_human_prob = human_probs[index_human],
  )
end

"""
    r0_analytic_bipartite(human_probs, mosquito_probs; transmission_prob, human_infection_time, mosquito_life_span)

Expected next-generation quantities of [`bite_steps`](@ref) / [`bite_steps_tracked`](@ref) in a fully
susceptible population, following the discrete-step mechanics (a human is infectious during
`human_infection_time - 1` biting steps; a mosquito infected at a uniformly distributed age bites for
`(mosquito_life_span + 2) / 2` further steps on average, including the step in which it was infected).

Returns a `NamedTuple` with
- `R_hv`: mosquitoes infected by an index human of average bite probability;
- `R0 = R0_uniform * (1 + cv2)`: the basic reproduction number (dominant eigenvalue of the next-generation
  matrix), equal to the mean number of humans infected, via mosquitoes, by an index human chosen with
  probability proportional to its bite probability (what `human_generations[2]` estimates with
  `seeding = :exposure`);
- `R0_uniform`: the same for an index human chosen uniformly at random (`seeding = :uniform`);
- `cv2 = mean(p^2) / mean(p)^2 - 1`: squared coefficient of variation of the human bite probabilities.

Linear in the per-step probabilities (no saturation), so it is an upper bound that is tight when individual
per-step infection probabilities are small.
"""
function r0_analytic_bipartite(human_probs::AbstractVector{<:Real}, mosquito_probs::AbstractVector{<:Real}; transmission_prob::Real, human_infection_time::Int, mosquito_life_span::Int)
  Sp = sum(human_probs); Sp2 = sum(abs2, human_probs)
  Sq = sum(mosquito_probs); Sq2 = sum(abs2, mosquito_probs)
  n_h = length(human_probs)
  T_h = max(human_infection_time - 1, 0)
  D_m = (mosquito_life_span + 2) / 2
  p_uniform = n_h > 0 ? Sp / n_h : 0.0
  p_exposure = Sp > 0 ? Sp2 / Sp : 0.0    # mean bite probability of an index human drawn in proportion to it
  # index human with bite probability p infects T_h * tp * p * q_j of mosquito j, which then infects D_m * tp * q_j * Sp humans
  host_to_host(p) = T_h * D_m * transmission_prob^2 * p * Sq2 * Sp
  return (
    R_hv = T_h * transmission_prob * p_uniform * Sq,
    R0 = host_to_host(p_exposure),
    R0_uniform = host_to_host(p_uniform),
    cv2 = p_uniform > 0 ? p_exposure / p_uniform - 1 : NaN,
  )
end

export distribute_bite_probabilities
"""
    distribute_bite_probabilities(D1, D2, N1::Int64, N2::Int64, expected_bites::Float64)::Tuple{Array{Float64, 1}, Array{Float64, 1}}

Returns a Tuple containing (1) per mosquito probabilities of being bitten for each person, and (2) per person probabilities of biting for each mosquito, with the per mosquito probabilities of being bitten for each person adjusted to the desired expected bites value.

## Parameters
* `D1` The distribution from which the human probabilities of being bitten should be drawn. A distribution from the Distributions.jl package. 
* `D2` The distribution from which the mosquito probabilities of biting should be drawn. A distribution from the Distributions.jl package. 
* `N1` The number of humans in the population. Int64.
* `N2` The number of mosquitoes in the population. Int64.
* `expected_bites` The expected number of total bites (total links in the bipartite network). Float64.
"""
function distribute_bite_probabilities(D1, D2, N1::Int64, N2::Int64, expected_bites::Float64)::Tuple{Array{Float64, 1}, Array{Float64, 1}}

  probs1 = Random.rand(D1, N1)
  probs2 = Random.rand(D2, N2)

  this_expected_bites = Float64(0)

  for i in probs1, j in probs2
    this_expected_bites += i * j
  end

  if this_expected_bites == 0
    return probs1 .* 0, probs2 .* 0
  end

  scale = expected_bites / this_expected_bites
  probs1 = probs1 .* scale

  return probs1, probs2

end

export calculate_r0
"""
      calculate_r0(n_reps::Int64, infection_ts::Array{Int64,2}, seed_cases::Int64)

!!! warning "Deprecated"
    This function does not compute a reproduction number. With `seed_cases > 0` it returns, per replicate, the
    smallest infected count that ever exceeds the seed (typically 2 or 3), and with `seed_cases == 0` the ratio
    `(second-smallest positive count - smallest positive count) / smallest positive count`. It is kept for
    backward compatibility and will be removed. Use the `bird_generations` / `mosquito_generations` outputs of
    [`bite_steps_quad_decay`](@ref) (realised reproduction numbers) or [`r0_analytic`](@ref) instead.

Returns a named Tuple containing (1) the mean over replicates of the quantity described above, (2) its value for each replicate, (3) its running mean over successive numbers of replicates.

## Parameters
* `n_reps` The number of repetitions in the simulation. Int64. 
* `infection_ts` The matrix time series of number of infected cases at each time step. A two-dimensional array of Int64 with dimensions equal to number of repetitions and number of time steps.
* `seed_cases` Number of infected cases seeded into the population at the beginning of each repetition. If `seed_cases=0`, then the first cases will be detected in the data. (For example, if we seed 1 infected human case into the population, then we would use `seed_cases=1` for the human R0 and `seed_cases=0` for the mosquito R0.)
"""
function calculate_r0(n_reps::Int64, infection_ts::Array{Int64,2}, seed_cases::Int64)

  Base.depwarn("calculate_r0 does not compute a reproduction number; use the generation counts returned by bite_steps_quad_decay or r0_analytic", :calculate_r0)

  R0s = zeros(Float64, n_reps)

  if seed_cases > 0
    for i in 1:n_reps
      x = infection_ts[i,:]
      if maximum(x) > seed_cases
        R0s[i] = minimum(x[x.>seed_cases])
      else
        R0s[i] = 0
      end
    end  
  else
    for i in 1:n_reps
      x = infection_ts[i,:]
      if maximum(x) > 1
        this_min = minimum(x[x.>0])
        if sum(x.>this_min)>0
          this_next_min = minimum(x[x.>this_min])
          R0s[i] = (this_next_min - this_min) / this_min
        else
          R0s[i] = 0
        end
      else
        R0s[i] = 0
      end
    end
  end

  R0 = Statistics.mean(R0s)

  converge_check = similar(R0s)
  for i in 1:n_reps
    converge_check[i] = Statistics.mean(R0s[1:i])
  end

  return (R0=R0, R0_reps = R0s, converge_check = converge_check)

end



end
