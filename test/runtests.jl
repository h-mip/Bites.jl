using Bites
using Test
import Random, Distributions, Statistics

@testset "Bites.jl" begin
    Random.seed!(123)
    n_steps = 30
    n_reps = 10
    n_humans = 10
    n_mosquitoes = 40
    transmission_prob = .99
    human_infection_time = 3
    mosquito_life_span = 20
    mosquito_probs = fill(1/n_humans, n_mosquitoes)
    human_probs = fill(1/n_mosquitoes, n_humans)

    n_human_infections_reps = Array{Int64}(undef, n_reps, n_steps)
    n_mosquito_infections_reps = Array{Int64}(undef, n_reps, n_steps)
    n_human_recovered_reps = Array{Int64}(undef, n_reps, n_steps)
  
    # bite_steps
    for r in 1:n_reps
      n_mosquito_infections_reps[r, :], n_human_infections_reps[r, :], n_human_recovered_reps[r, :] = bite_steps(n_steps, n_humans, n_mosquitoes, human_infection_time, mosquito_life_span, human_probs, mosquito_probs, transmission_prob)
    end

    @test length(n_mosquito_infections_reps[1,:]) == n_steps
    @test length(n_human_infections_reps[1,:]) == n_steps
    @test length(n_human_recovered_reps[1,:]) == n_steps

    # distribute bites
    expected_bites = 2.0
    p1, p2 = distribute_bite_probabilities(Distributions.Uniform(0,1), Distributions.Uniform(0,1), 100, 400, expected_bites)
    this_expected_bites = Float64(0)
    for i in p1, j in p2
      this_expected_bites += i*j
    end
    @test abs(expected_bites - this_expected_bites) < .0001

    p1, p2 = distribute_bite_probabilities(Distributions.Normal(.9, 2), Distributions.Uniform(0,1), 100, 400, expected_bites)
    this_expected_bites = Float64(0)
    for i in p1, j in p2
      this_expected_bites += i*j
    end
    @test abs(expected_bites - this_expected_bites) < .0001

    p1, p2 = distribute_bite_probabilities(Distributions.Exponential(4), Distributions.Uniform(0,1), 100, 400, expected_bites)
    this_expected_bites = Float64(0)
    for i in p1, j in p2
      this_expected_bites += i*j
    end
    @test abs(expected_bites - this_expected_bites) < .0001

    p1, p2 = distribute_bite_probabilities(Distributions.Exponential(4), Distributions.Exponential(5), 100, 400, expected_bites)
    this_expected_bites = Float64(0)
    for i in p1, j in p2
      this_expected_bites += i*j
    end
    @test abs(expected_bites - this_expected_bites) < .0001

    # calculate_r0
    R0_result_h = calculate_r0(n_reps, n_human_infections_reps, 1)

    R0_result_m = calculate_r0(n_reps, n_mosquito_infections_reps, 0)
    
    @test length(R0_result_m.R0) == 1
    @test length(R0_result_m.R0_reps) == n_reps
    @test length(R0_result_m.converge_check) == n_reps
    @test length(R0_result_h.R0) == 1
    @test length(R0_result_h.R0_reps) == n_reps
    @test length(R0_result_h.converge_check) == n_reps

    # bite_steps_quad
    n_birds = 5
    n_horses = 2
    bird_infection_time = 3
    horse_infection_time = 4

    bird_probs = fill(0.8, n_birds)
    horse_probs = fill(0.5, n_horses)

    p_bird_to_mosquito = 0.9
    p_mosquito_to_bird = 0.9
    p_mosquito_to_human = 0.9
    p_mosquito_to_horse = 0.9

    Random.seed!(1234)
    n_mosq_q, n_bird_q, n_human_q, n_horse_q, n_bird_rec_q, n_human_rec_q, n_horse_rec_q = bite_steps_quad(
      n_steps, n_birds, n_mosquitoes, n_humans, n_horses, bird_infection_time, human_infection_time, horse_infection_time, mosquito_life_span,
      bird_probs, mosquito_probs, human_probs, horse_probs, p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human, p_mosquito_to_horse;
      seed_birds=1, seed_mosquitoes=0, seed_humans=0, seed_horses=0)

    @test length(n_mosq_q) == n_steps
    @test length(n_bird_q) == n_steps
    @test length(n_human_q) == n_steps
    @test length(n_horse_q) == n_steps
    @test length(n_bird_rec_q) == n_steps
    @test length(n_human_rec_q) == n_steps
    @test length(n_horse_rec_q) == n_steps

    @test maximum(n_human_q) > 0
    @test maximum(n_mosq_q) > 0
    @test maximum(n_bird_q) > 0

    # dead-end check: seeding humans should not infect mosquitoes
    n_mosq_dead, n_bird_dead, _, _, _, _, _ = bite_steps_quad(
      n_steps, n_birds, n_mosquitoes, n_humans, n_horses, bird_infection_time, human_infection_time, horse_infection_time, mosquito_life_span,
      bird_probs, mosquito_probs, human_probs, horse_probs, p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human, p_mosquito_to_horse;
      seed_birds=0, seed_mosquitoes=0, seed_humans=1, seed_horses=0)

    @test maximum(n_mosq_dead) == 0
    @test maximum(n_bird_dead) == 0

    @testset "Incubation delays" begin
      Random.seed!(321)
      n_steps = 6
      n_birds = 1
      n_mosquitoes = 1
      n_humans = 1
      n_horses = 0

      bird_probs = [1.0]
      mosquito_probs = [1.0]
      human_probs = [1.0]
      horse_probs = Float64[]

      p_bird_to_mosquito = 1.0
      p_mosquito_to_bird = 1.0
      p_mosquito_to_human = 1.0
      p_mosquito_to_horse = 1.0

      n_mosq_latent, n_bird_latent, n_human_latent, _, _, _, _ = bite_steps_quad(
        n_steps, n_birds, n_mosquitoes, n_humans, n_horses, 3, 3, 3, 10,
        bird_probs, mosquito_probs, human_probs, horse_probs,
        p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human, p_mosquito_to_horse;
        seed_birds=1,
        seed_mosquitoes=0,
        bird_incubation_time=0,
        mosquito_incubation_time=2,
      )

      @test n_mosq_latent[2] == 1 # mosquito infected but latent
      @test n_human_latent[3] == 0 # cannot transmit while latent
      @test n_human_latent[4] >= 1 # becomes infectious after incubation
    end

    @testset "Human probability weighting" begin
      Random.seed!(11)
      n_steps = 4
      n_birds = 0
      n_mosquitoes = 1
      n_humans = 1
      n_horses = 0

      bird_probs = Float64[]
      mosquito_probs = [1.0]
      human_probs = [1.0]
      horse_probs = Float64[]

      p_bird_to_mosquito = 1.0
      p_mosquito_to_bird = 1.0
      p_mosquito_to_human = 1.0
      p_mosquito_to_horse = 1.0

      _, _, n_human_zero, _, _, _, _ = bite_steps_quad(
        n_steps, n_birds, n_mosquitoes, n_humans, n_horses, 1, 1, 1, 10,
        bird_probs, mosquito_probs, human_probs, horse_probs,
        p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human, p_mosquito_to_horse;
        seed_birds=0,
        seed_mosquitoes=1,
        seed_humans=0,
        human_prob=0.0,
      )

      @test maximum(n_human_zero) == 0 # downweighted humans are not targeted

      _, _, n_human_default, _, _, _, _ = bite_steps_quad(
        n_steps, n_birds, n_mosquitoes, n_humans, n_horses, 1, 1, 1, 10,
        bird_probs, mosquito_probs, human_probs, horse_probs,
        p_bird_to_mosquito, p_mosquito_to_bird, p_mosquito_to_human, p_mosquito_to_horse;
        seed_birds=0,
        seed_mosquitoes=1,
        seed_humans=0,
      )

      @test maximum(n_human_default) > 0 # default behavior preserves human infections
    end

    @testset "bite_steps_quad_decay: independent host choice" begin
      Random.seed!(2026)
      nb = nh = no = 1000
      nm = 1000
      edges = BiteEdge[]
      counts = Dict{Int, Int}()
      out = bite_steps_quad_decay(40, nb, nm, nh, no, 7, 5, 5, 20,
        fill(0.5, nb), fill(1.0, nm), fill(0.5, nh), fill(0.1, no), 0.8, 0.8, 0.8, 0.8;
        seed_birds=1, bird_incubation_time=1, mosquito_incubation_time=3,
        gonotrophic_length=3, p_extra_bite=0.5, collect_bite_counts=true, bite_cycle_counts=counts, network_edges=edges)

      # positional destructuring of the first eight values still works
      ts_m, ts_b, ts_h, ts_o, rec_b, rec_h, rec_o, ever = out
      @test length(ts_b) == 40
      @test ts_b[1] == 1
      @test out.n_bird_infections === ts_b

      # bites land on host types in proportion to summed weights (0.5 : 0.5 : 0.1)
      share(t) = count(e -> e.target_type == t, edges) / length(edges)
      @test isapprox(share(:bird), 0.5 / 1.1; atol=0.02)
      @test isapprox(share(:human), 0.5 / 1.1; atol=0.02)
      @test isapprox(share(:horse), 0.1 / 1.1; atol=0.01)

      # feeding is spread over steps: a third of mosquitoes feed each step, two bites per meal on average
      per_step = [count(e -> e.step == s, edges) for s in 2:40]
      @test all(abs.(per_step .- nm / 3 * 2) .< 0.25 * nm / 3 * 2)

      # no host receives a pile of bites within one step
      worst = 0
      for s in 2:40
        load = Dict{Tuple{Symbol, Int}, Int}()
        for e in edges
          e.step == s || continue
          load[(e.target_type, e.target)] = get(load, (e.target_type, e.target), 0) + 1
        end
        worst = max(worst, maximum(values(load)))
      end
      @test worst <= 12

      # bites per meal are geometric with mean 1 / (1 - p_extra_bite), independent of the number of hosts
      meals = sum(values(counts))
      @test isapprox(sum(k * v for (k, v) in counts) / meals, 2.0; atol=0.1)
      @test isapprox(counts[1] / meals, 0.5; atol=0.05)
      @test !haskey(counts, 0)
      counts_small = Dict{Int, Int}()
      bite_steps_quad_decay(40, 100, nm, 50, 100, 7, 5, 5, 20,
        fill(0.5, 100), fill(1.0, nm), fill(0.5, 50), fill(0.1, 100), 0.8, 0.8, 0.8, 0.8;
        gonotrophic_length=3, p_extra_bite=0.5, collect_bite_counts=true, bite_cycle_counts=counts_small)
      @test isapprox(sum(k * v for (k, v) in counts_small) / sum(values(counts_small)), 2.0; atol=0.1)

      # generation bookkeeping adds up
      @test out.bird_generations[1] == 1
      @test sum(out.bird_generations) == ts_b[end] + rec_b[end]
      @test sum(out.mosquito_generations) == ever
      @test out.mosq_individuals_total >= nm
      @test isapprox(out.mosq_individuals_total, nm * (1 + 39 / 21); rtol=0.05)   # one cohort of 1000 turns over every 21 steps
      @test sum(out.human_generations) == ts_h[end] + rec_h[end]
      @test sum(out.horse_generations) == ts_o[end] + rec_o[end]

      # transmission log holds every non-seed infection
      tl = TransmissionEvent[]
      Random.seed!(7)
      out2 = bite_steps_quad_decay(60, 500, 500, 500, 500, 7, 5, 5, 20,
        fill(0.5, 500), fill(1.0, 500), fill(0.5, 500), fill(0.1, 500), 0.8, 0.8, 0.8, 0.8;
        bird_incubation_time=1, mosquito_incubation_time=3, gonotrophic_length=3, p_extra_bite=0.5, transmission_log=tl)
      @test length(tl) == (sum(out2.bird_generations) - 1) + sum(out2.mosquito_generations) + sum(out2.human_generations) + sum(out2.horse_generations)

      # per-individual weights: a zero-weight host is never bitten, a heavy one gets its share
      edges_w = BiteEdge[]
      wb = fill(1.0, 100)
      wb[1] = 0.0
      wb[2] = 50.0
      bite_steps_quad_decay(30, 100, 200, 0, 0, 7, 5, 5, 20, wb, fill(1.0, 200), Float64[], Float64[], 0.8, 0.8, 0.8, 0.8;
        gonotrophic_length=2, network_edges=edges_w)
      @test count(e -> e.target == 1, edges_w) == 0
      @test isapprox(count(e -> e.target == 2, edges_w) / length(edges_w), 50 / 148; atol=0.05)

      # dead-end hosts never start a chain
      out3 = bite_steps_quad_decay(30, 50, 100, 50, 50, 7, 5, 5, 20,
        fill(0.5, 50), fill(1.0, 100), fill(0.5, 50), fill(0.5, 50), 1.0, 1.0, 1.0, 1.0;
        seed_birds=0, seed_humans=1, seed_horses=1, gonotrophic_length=2)
      @test maximum(out3.n_mosquito_infections) == 0
      @test maximum(out3.n_bird_infections) == 0

      # removed / invalid keywords fail loudly
      args = (5, 10, 10, 10, 10, 7, 5, 5, 20, fill(0.5, 10), fill(1.0, 10), fill(0.5, 10), fill(0.1, 10), 0.8, 0.8, 0.8, 0.8)
      @test_throws ArgumentError bite_steps_quad_decay(args...; bite_decay=0.001)
      @test_throws ArgumentError bite_steps_quad_decay(args...; p_extra_bite=1.0)
      @test_throws ArgumentError bite_steps_quad_decay(args...; gonotrophic_length=0)
    end

    @testset "r0_analytic agrees with realised generations" begin
      N = 20_000
      M = 20_000
      ana = r0_analytic(; n_birds=N, n_mosquitoes=M, n_humans=N, n_horses=N,
        bird_weight=0.5, human_weight=0.5, horse_weight=0.1,
        p_bird_to_mosquito=0.8, p_mosquito_to_bird=0.8, p_mosquito_to_human=0.8, p_mosquito_to_horse=0.8,
        bird_infection_time=7, mosquito_life_span=20, mosquito_incubation_time=3, gonotrophic_length=3, p_extra_bite=0.5)
      @test isapprox(ana.share_bird, 0.5 / 1.1)
      @test isapprox(ana.bites_per_mosquito_per_step, 2 / 3)
      @test isapprox(ana.infectious_meals_per_infected_mosquito, 3.0)

      # large population so that depletion is negligible; 40 steps cover every first-generation infection
      nreps = 400
      g0_mosq = zeros(nreps)
      g1_birds = zeros(nreps)
      g1_humans = zeros(nreps)
      for r in 1:nreps
        Random.seed!(1000 + r)
        o = bite_steps_quad_decay(40, N, M, N, N, 7, 5, 5, 20,
          fill(0.5, N), fill(1.0, M), fill(0.5, N), fill(0.1, N), 0.8, 0.8, 0.8, 0.8;
          seed_birds=1, bird_incubation_time=1, mosquito_incubation_time=3, gonotrophic_length=3, p_extra_bite=0.5)
        g0_mosq[r] = length(o.mosquito_generations) >= 1 ? o.mosquito_generations[1] : 0
        g1_birds[r] = length(o.bird_generations) >= 2 ? o.bird_generations[2] : 0
        g1_humans[r] = length(o.human_generations) >= 2 ? o.human_generations[2] : 0
      end
      se(x) = Statistics.std(x) / sqrt(length(x))
      @test abs(Statistics.mean(g0_mosq) - ana.R_hv) < 4 * se(g0_mosq) + 0.05
      @test abs(Statistics.mean(g1_birds) - ana.R0_uniform) < 4 * se(g1_birds) + 0.1
      @test abs(Statistics.mean(g1_humans) - ana.spillover_human) < 4 * se(g1_humans) + 0.1
      # equal weights: no heterogeneity correction
      @test ana.cv2_bird == 0.0
      @test ana.R0 == ana.R0_uniform
      @test ana.R0_geometric == sqrt(ana.R0)
    end

    @testset "bite_steps_quad_decay: chosen index cases and early stop" begin
      args = (80, 300, 600, 0, 0, 5, 0, 0, 20, fill(1.0, 300), Float64[], Float64[], Float64[], 0.6, 0.6, 0.0, 0.0)
      kw = (bird_incubation_time=2, mosquito_incubation_time=3, gonotrophic_length=2)

      # the chosen bird is the index case and the source of the first transmission
      tl = TransmissionEvent[]
      Random.seed!(11)
      o = bite_steps_quad_decay(args...; kw..., seed_bird_ids=[7], transmission_log=tl)
      @test o.bird_generations[1] == 1
      @test o.n_bird_infections[1] == 1
      @test isempty(tl) || (first(tl).source_type == :bird && first(tl).source == 7)
      two = bite_steps_quad_decay(args...; kw..., seed_bird_ids=[2, 9])
      @test two.bird_generations[1] == 2
      @test_throws ArgumentError bite_steps_quad_decay(args...; seed_bird_ids=[0])
      @test_throws ArgumentError bite_steps_quad_decay(args...; seed_bird_ids=[3, 3])
      @test_throws ArgumentError bite_steps_quad_decay(args...; stop_when_extinct=true, network_edges=BiteEdge[])
      @test_throws ArgumentError bite_steps_quad_decay(args...; stop_when_extinct=true, collect_bite_counts=true)

      # stopping at extinction gives exactly the full run's result for the same random state
      n_extinct = 0
      for s in 1:40
        Random.seed!(s)
        full = bite_steps_quad_decay(args...; kw...)
        Random.seed!(s)
        fast = bite_steps_quad_decay(args...; kw..., stop_when_extinct=true)
        @test full == fast
        n_extinct += full.extinction_step > 0
      end
      @test n_extinct > 0
      # nothing seeded: extinct at step 1
      Random.seed!(3)
      z1 = bite_steps_quad_decay(args...; seed_birds=0, stop_when_extinct=true)
      Random.seed!(3)
      z2 = bite_steps_quad_decay(args...; seed_birds=0)
      @test z1 == z2
      @test z1.extinction_step == 1
    end

    @testset "bite_steps_host_vector: heterogeneous R0 and outbreak probability" begin
      se(x) = Statistics.std(x) / sqrt(length(x))
      p = (host_infectious_time=5, mosquito_life_span=20, mosquito_incubation_time=3,
           p_host_to_mosquito=0.3, p_mosquito_to_host=0.3, gonotrophic_length=3, p_extra_bite=0.3)

      # 80% of hosts with weight 1 and 20% with weight 9: mean 2.6, E[w^2] = 17
      N = 20_000
      M = 10_000
      w = vcat(fill(1.0, 16_000), fill(9.0, 4_000))
      ana = r0_host_vector(w, M; p...)
      @test isapprox(ana.cv2, 17 / 2.6^2 - 1)
      @test isapprox(ana.R0, ana.R0_uniform * (1 + ana.cv2))
      @test isapprox(ana.bites_per_host_per_step, ana.bites_per_mosquito_per_step * M / N)
      hom = r0_host_vector(fill(2.6, N), M; p...)
      @test isapprox(hom.R0_uniform, ana.R0_uniform)  # the mean offspring of a random host ignores the spread
      @test hom.R0 == hom.R0_uniform

      # index case drawn uniformly: mean offspring R0_uniform; drawn in proportion to exposure: R0 = R0_uniform * (1 + cv2)
      nreps = 500
      g_unif = zeros(nreps)
      g_expo = zeros(nreps)
      gen1(o) = length(o.host_generations) >= 2 ? o.host_generations[2] : 0
      for r in 1:nreps
        Random.seed!(5000 + r)
        g_unif[r] = gen1(bite_steps_host_vector(40, w, M; p..., host_latent_time=1, seeding=:uniform))
        Random.seed!(9000 + r)
        g_expo[r] = gen1(bite_steps_host_vector(40, w, M; p..., host_latent_time=1, seeding=:exposure))
      end
      @test abs(Statistics.mean(g_unif) - ana.R0_uniform) < 4 * se(g_unif) + 0.05
      @test abs(Statistics.mean(g_expo) - ana.R0) < 4 * se(g_expo) + 0.1
      @test Statistics.mean(g_expo) - Statistics.mean(g_unif) > 4 * hypot(se(g_unif), se(g_expo))

      # seeding options
      o = bite_steps_host_vector(5, w, M; p..., host_latent_time=1, seed_ids=[3])
      @test o.seed_ids == [3]
      @test o.host_generations[1] == 1
      only_last = zeros(10)
      only_last[10] = 1.0
      @test bite_steps_host_vector(5, only_last, 50; p..., host_latent_time=1, seeding=:exposure).seed_ids == [10]
      @test_throws ArgumentError bite_steps_host_vector(5, only_last, 50; p..., host_latent_time=1, seeding=:exposure, n_seed=2)
      @test_throws ArgumentError bite_steps_host_vector(5, w, M; p..., host_latent_time=1, seeding=:random)

      # outbreak probability: branching process against simulation, both seedings
      # (R0 of a random host about 1.0, heterogeneous R0 about 2.5)
      Nb = 4_000
      Mb = 4_400
      wb = vcat(fill(1.0, 3_200), fill(9.0, 800))
      pm = p_major_host_vector(wb, Mb; p...)
      hom_pm = p_major_host_vector(fill(2.6, Nb), Mb; p...)
      @test isapprox(hom_pm.uniform, hom_pm.exposure)
      @test pm.exposure > pm.uniform
      nb = 600
      major_u = zeros(nb)
      major_e = zeros(nb)
      for r in 1:nb
        Random.seed!(20_000 + r)
        major_u[r] = bite_steps_host_vector(600, wb, Mb; p..., host_latent_time=1, seeding=:uniform).final_size > 200
        Random.seed!(30_000 + r)
        major_e[r] = bite_steps_host_vector(600, wb, Mb; p..., host_latent_time=1, seeding=:exposure).final_size > 200
      end
      @test abs(Statistics.mean(major_u) - pm.uniform) < 4 * se(major_u) + 0.03
      @test abs(Statistics.mean(major_e) - pm.exposure) < 4 * se(major_e) + 0.03
      # below threshold there are no major outbreaks
      sub = p_major_host_vector(fill(1.0, 1000), 100; p...)
      @test sub.uniform == 0.0 || sub.uniform < 1e-6
    end

    @testset "age-dependent mosquito survival" begin
      se(x) = Statistics.std(x) / sqrt(length(x))
      base = (host_infectious_time=5, mosquito_incubation_time=3, p_host_to_mosquito=0.3, p_mosquito_to_host=0.3,
              gonotrophic_length=3, p_extra_bite=0.3)
      # senescence: Gompertz-type hazard 0.02 * exp(0.1 a), held constant from age 40 on
      gomp = [exp(-0.02 * (exp(0.1 * (a + 1)) - exp(0.1 * a)) / 0.1) for a in 0:40]
      w = vcat(fill(1.0, 1_600), fill(9.0, 400))
      M = 2_000

      # a fixed life span written as a survival schedule gives the same analytic results
      fixed = r0_host_vector(w, M; base..., mosquito_life_span=20)
      sched = r0_host_vector(w, M; base..., mosquito_survival=[ones(20); 0.0])
      @test isapprox(sched.R0, fixed.R0; rtol=1e-12)
      @test isapprox(sched.infectious_meals_per_infected_mosquito, fixed.infectious_meals_per_infected_mosquito; rtol=1e-12)
      @test sched.mosquito_mean_lifetime == fixed.mosquito_mean_lifetime == 21
      pf = p_major_host_vector(w, M; base..., mosquito_life_span=20)
      ps = p_major_host_vector(w, M; base..., mosquito_survival=[ones(20); 0.0])
      @test isapprox(ps.uniform, pf.uniform; atol=1e-10)
      @test isapprox(ps.exposure, pf.exposure; atol=1e-10)

      # constant daily survival p: p^(k_min L) / (1 - p^L) infectious meals (here k_min = 1, L = 3), mean life 1 / (1 - p)
      c = r0_host_vector(w, M; base..., mosquito_survival=[0.9])
      @test isapprox(c.infectious_meals_per_infected_mosquito, 0.9^3 / (1 - 0.9^3); rtol=1e-9)
      @test isapprox(c.mosquito_mean_lifetime, 10.0; rtol=1e-9)

      # exactly one of life span and schedule; a schedule lies in [0, 1] and ends below 1
      @test_throws ArgumentError r0_host_vector(w, M; base..., mosquito_survival=[0.9, 1.0])
      @test_throws ArgumentError r0_host_vector(w, M; base..., mosquito_survival=[1.2, 0.5])
      @test_throws ArgumentError r0_host_vector(w, M; base..., mosquito_survival=Float64[])
      @test_throws ArgumentError r0_host_vector(w, M; base..., mosquito_life_span=20, mosquito_survival=[0.9])
      @test_throws ArgumentError r0_host_vector(w, M; base...)
      @test_throws ArgumentError bite_steps_host_vector(5, w, M; base..., host_latent_time=1)
      @test_throws ArgumentError bite_steps_quad_decay(5, 10, 10, 0, 0, 5, 0, 0, 20, fill(1.0, 10), Float64[], Float64[],
        Float64[], 0.3, 0.3, 0.0, 0.0; mosquito_survival=[1.0])

      # initial ages follow the stable age distribution, so births per step are n_mosquitoes / mean lifetime from the
      # first step; replacements simulated after an early stop agree with the full run
      life = r0_host_vector(w, M; base..., mosquito_survival=gomp).mosquito_mean_lifetime
      nm = 20_000
      q = (10, nm, 0, 0, 5, 0, 0, 0, fill(1.0, 10), Float64[], Float64[], Float64[], 0.3, 0.3, 0.0, 0.0)
      Random.seed!(7)
      b5 = bite_steps_quad_decay(6, q...; seed_birds=0, mosquito_survival=gomp).mosq_individuals_total - nm
      @test abs(b5 - 5 * nm / life) < 0.05 * 5 * nm / life
      Random.seed!(8)
      bf = bite_steps_quad_decay(301, q...; seed_birds=0, mosquito_survival=gomp).mosq_individuals_total - nm
      Random.seed!(8)
      bs = bite_steps_quad_decay(301, q...; seed_birds=0, mosquito_survival=gomp, stop_when_extinct=true).mosq_individuals_total - nm
      @test abs(bf - 300 * nm / life) < 0.01 * 300 * nm / life
      @test abs(bs - 300 * nm / life) < 0.01 * 300 * nm / life

      # early stop: every field but mosq_individuals_total equals the full run's
      args = (80, 300, 600, 0, 0, 5, 0, 0, 20, fill(1.0, 300), Float64[], Float64[], Float64[], 0.6, 0.6, 0.0, 0.0)
      kw = (bird_incubation_time=2, mosquito_incubation_time=3, gonotrophic_length=2, mosquito_survival=gomp)
      epi(o) = Base.structdiff(o, NamedTuple{(:mosq_individuals_total,)})
      n_extinct = 0
      for s in 1:40
        Random.seed!(s)
        full = bite_steps_quad_decay(args...; kw...)
        Random.seed!(s)
        fast = bite_steps_quad_decay(args...; kw..., stop_when_extinct=true)
        @test epi(full) == epi(fast)
        n_extinct += full.extinction_step > 0
      end
      @test n_extinct > 0

      # realised R0 of a random index case against the analytic R0
      N = 10_000
      ana = r0_host_vector(fill(1.0, N), N; base..., mosquito_survival=gomp)
      nreps = 800
      g1 = zeros(nreps)
      for r in 1:nreps
        Random.seed!(100_000 + r)
        o = bite_steps_host_vector(80, fill(1.0, N), N; base..., mosquito_survival=gomp, host_latent_time=1)
        g1[r] = length(o.host_generations) >= 2 ? o.host_generations[2] : 0
      end
      @test abs(Statistics.mean(g1) - ana.R0_uniform) < 4 * se(g1) + 0.05

      # outbreak probability: branching process against simulation, both seedings
      # (R0 of a random host about 1.3, heterogeneous R0 about 3.2)
      wb = vcat(fill(1.0, 800), fill(9.0, 200))
      Mb = 1_500
      pm = p_major_host_vector(wb, Mb; base..., mosquito_survival=gomp)
      nb = 500
      major_u = zeros(nb)
      major_e = zeros(nb)
      for r in 1:nb
        Random.seed!(80_000 + r)
        major_u[r] = bite_steps_host_vector(600, wb, Mb; base..., mosquito_survival=gomp, host_latent_time=1, seeding=:uniform).final_size > 50
        Random.seed!(90_000 + r)
        major_e[r] = bite_steps_host_vector(600, wb, Mb; base..., mosquito_survival=gomp, host_latent_time=1, seeding=:exposure).final_size > 50
      end
      @test abs(Statistics.mean(major_u) - pm.uniform) < 4 * se(major_u) + 0.03
      @test abs(Statistics.mean(major_e) - pm.exposure) < 4 * se(major_e) + 0.03
    end


    @testset "bite_steps_tracked: generations and seeding" begin
        Random.seed!(42)
        n_h, n_m = 200, 800
        hp, mp = distribute_bite_probabilities(Distributions.Exponential(1.0), 0.001:0.001, n_h, n_m, 300.0)
        res = bite_steps_tracked(200, n_h, n_m, 3, 20, hp, mp, 0.1)
        @test res.human_generations[1] == 1
        @test sum(res.human_generations) == res.n_human_infections[end] + res.n_human_recovered[end]
        @test length(res.n_human_infections) == 200
        @test_throws ArgumentError bite_steps_tracked(10, n_h, n_m, 3, 20, hp, mp, 0.1; seeding=:nope)

        # exposure-weighted seeding picks better-connected index cases
        idx_u = [bite_steps_tracked(2, n_h, n_m, 3, 20, hp, mp, 0.1).index_human_prob for _ in 1:4000]
        idx_e = [bite_steps_tracked(2, n_h, n_m, 3, 20, hp, mp, 0.1; seeding=:exposure).index_human_prob for _ in 1:4000]
        @test isapprox(Statistics.mean(idx_u), Statistics.mean(hp); rtol=0.1)
        @test isapprox(Statistics.mean(idx_e), sum(abs2, hp) / sum(hp); rtol=0.1)

        # analytic expectation agrees with realised generation-1 counts (large, sparse population: little saturation)
        Random.seed!(7)
        n_h, n_m = 2000, 4000
        hp, mp = distribute_bite_probabilities(Distributions.Uniform(0.5, 1.5), 0.001:0.001, n_h, n_m, 4000.0)
        ana = r0_analytic_bipartite(hp, mp; transmission_prob=0.2, human_infection_time=3, mosquito_life_span=20)
        gen1(s) = Statistics.mean(begin
            r = bite_steps_tracked(40, n_h, n_m, 3, 20, hp, mp, 0.2; seeding=s)
            length(r.human_generations) > 1 ? r.human_generations[2] : 0
        end for _ in 1:3000)
        @test isapprox(gen1(:uniform), ana.R0_uniform; rtol=0.12)
        @test isapprox(gen1(:exposure), ana.R0; rtol=0.12)
        @test ana.R0 > ana.R0_uniform
        @test ana.R0 ≈ ana.R0_uniform * (1 + ana.cv2)
        @test ana.cv2 ≈ Statistics.var(hp; corrected=false) / Statistics.mean(hp)^2
    end

end
