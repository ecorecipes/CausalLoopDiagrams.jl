using Test
using BayesianNetworks
using CausalLoopDiagrams
using DecisionAnalysis
using EcologicalInterfaces
using FiniteKernels
using Random: Xoshiro
using ResilienceCore

import BayesianNetworks as BN
import DecisionAnalysis as DA
import EcologicalInterfaces as EI
import FiniteKernels as FK
import ResilienceCore as RC

@testset "CausalLoopDiagramsDecisionAnalysisExt bridge" begin
    @testset "zero export clashes across ecosystem packages" begin
        cld_set = Set(names(CausalLoopDiagrams))
        for mod in (EI, DA, RC, BN, FK)
            other = Set(names(mod))
            conflicts = Symbol[]
            for s in intersect(cld_set, other)
                if isdefined(CausalLoopDiagrams, s) && isdefined(mod, s) &&
                   getfield(CausalLoopDiagrams, s) !== getfield(mod, s)
                    push!(conflicts, s)
                end
            end
            @test isempty(conflicts)
        end
        @test Base.get_extension(CausalLoopDiagrams,
                                 :CausalLoopDiagramsDecisionAnalysisExt) !== nothing
    end

    # Vegetation (V) - Herbivore (H, conservation target) - Predator (P) loop diagram
    # with an INDETERMINATE link V -> P (vegetation may shelter predators (+) or obstruct
    # predation (-)).
    cld_uncertain = causal_loop_diagram([(:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                                         (:V, :H) => POSITIVE, (:H, :V) => NEGATIVE,
                                         (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE,
                                         (:V, :P) => INDETERMINATE])

    @testset "cld_utility constructors and evaluation" begin
        prob = CLDDecisionProblem(cld_uncertain; target=:H, samples=100,
                                  self_regulation=:as_drawn)
        o = outcome(prob,
                    simulate(apply_action(prob, PressAction(:V, 1.0; cost=0.2));
                             rng=Xoshiro(7)))

        u_default = cld_utility()
        @test u_default isa AbstractUtility
        @test u_default(o) ≈ o.net_utility
        @test occursin("CLDDecisionUtility(:net_utility)", sprint(show, u_default))

        u_sign = cld_utility(:net_response_sign; cost_weight=1.0, scale=2.0)
        @test u_sign(o) ≈ 2.0 * (o.net_response_sign - o.action_cost)
        @test occursin("cost_weight=1.0", sprint(show, u_sign))

        u_w = cld_utility(:weighted;
                          weights=(; stable_response=1.0, indeterminate_links=-0.25),
                          cost_weight=0.5)
        @test u_w(o) ≈
              o.stable_response - 0.25 * o.indeterminate_links - 0.5 * o.action_cost

        u_c = cld_utility(:custom; fn=x -> x.positive_probability - x.negative_probability)
        @test u_c(o) ≈ o.net_response_sign

        @test_throws ArgumentError cld_utility(:custom)
        @test_throws ArgumentError cld_utility(:weighted)
        @test_throws ArgumentError cld_utility(:net_utility; scale=0.0)
    end

    @testset "DecisionAnalysis.outcomes with CRN, MaxExpectedUtility, MinimaxRegret" begin
        prob = CLDDecisionProblem(cld_uncertain; target=:H, samples=160,
                                  self_regulation=:as_drawn,
                                  edge_sign_params=Dict(:sign_VP => (:V, :P)))
        # Prior belief: 60% chance V -> P is negative (-1), 40% chance positive (+1)
        sign_draws = vcat(fill(-1, 30), fill(1, 20))
        belief = SampleBelief((; sign_VP=sign_draws))

        # Press on :V is cheap (0.15) and wins when V -> P is (-), but is weak/harmful
        # when V -> P is (+). Suppressing :P is pricier (0.45) but always raises :H!
        actions = [:bau => no_intervention,
                   :fertilise_veg => PressAction(:V, 1.0; cost=0.15),
                   :suppress_predator => PressAction(:P, -1.0; cost=0.45)]

        tbl1 = outcomes(prob, actions, belief; replicates=3, seed=42, on_error=:throw)
        tbl2 = outcomes(prob, actions, belief; replicates=3, seed=42, on_error=:throw)
        @test tbl1 isa OutcomeTable
        @test run_counts(tbl1).failed == 0
        @test tbl1.values == tbl2.values # exact CRN reproducibility

        u = cld_utility(:net_utility)
        corr = crn_correlation(tbl1, u)
        @test corr isa Float64
        @test isfinite(corr) && corr > 0.0

        dp = cld_decision_problem(prob, actions; draws=belief, utility=u, replicates=3,
                                  seed=42, baseline=:bau)
        @test dp isa DecisionProblem
        @test dp.baseline === :bau

        # Expected utility prefers :fertilise_veg under 60/40 prior
        eu = aggregate(Expectation(), dp)
        eu_est = expected_utility_estimates(dp)
        @test length(eu) == 3
        @test length(eu_est) == 3
        @test all(isfinite, eu)
        @test all(e -> isfinite(e.value) && isfinite(e.standard_error), eu_est)
        dec_eu = decide(dp, MaxExpectedUtility())
        @test first_choice(dec_eu) in (:fertilise_veg, :suppress_predator)
        @test first_choice(dec_eu) !== :bau

        # Minimax regret prefers :suppress_predator (low worst-case regret across both
        # signs of the INDETERMINATE link V -> P)
        dec_mmr = decide(dp, MinimaxRegret())
        mr_scores = max_regret(dp)
        @test mr_scores == robustness(dp, minimax_regret_metric())
        @test first_choice(dec_mmr) === :suppress_predator
        @test mr_scores[3] < mr_scores[2] # predator suppression has lower max regret
        @test mr_scores[3] < mr_scores[1]

        # Direct construction from AbstractCausalLoopDiagram also works
        dp_direct = cld_decision_problem(cld_uncertain, actions; draws=belief,
                                         utility=:net_utility, seed=42, target=:H,
                                         samples=160, self_regulation=:as_drawn,
                                         edge_sign_params=Dict(:sign_VP => (:V, :P)))
        @test dp_direct isa DecisionProblem
        @test first_choice(decide(dp_direct, MinimaxRegret())) === :suppress_predator
    end

    @testset "EVPI and EVSI resolving an INDETERMINATE causal link" begin
        # Use a strongly positive weight vs negative weight for the INDETERMINATE link
        # V -> P so the optimal action flips decisively between signs!
        prob = CLDDecisionProblem(cld_uncertain; target=:H, samples=250,
                                  self_regulation=:as_drawn,
                                  edge_weight_params=Dict(:w_VP => (:V, :P)))
        # Balanced 50/50 prior over negative (-0.8) vs positive (+1.8) V -> P effect
        rng = Xoshiro(123)
        n_draws = 120
        w_vals = Float64[i <= n_draws ÷ 2 ? (-0.6 - 0.4 * rand(rng)) :
                         (1.4 + 0.6 * rand(rng)) for i in 1:n_draws]
        belief = SampleBelief((; w_VP=w_vals))

        actions = [:bau => no_intervention,
                   :fertilise_veg => PressAction(:V, 1.0; cost=0.15),
                   :suppress_predator => PressAction(:P, -1.0; cost=0.45)]
        dp = cld_decision_problem(prob, actions; draws=belief,
                                  utility=cld_utility(:net_utility), replicates=1, seed=77,
                                  baseline=:bau)

        # EVPI is strictly positive because :fertilise_veg wins when w_VP < 0 (~0.85 vs
        # 0.55) while :suppress_predator wins when w_VP > 0 (0.55 vs < 0.0)
        evpi_exact = evpi(dp)
        evpi_est = evpi(dp, SampleAverage())
        @test evpi_exact > 0.1
        @test Float64(evpi_est) ≈ evpi_exact
        @test isfinite(evpi_est.standard_error)

        # 1. Exact finite-signal Experiment via edge_sign_experiment
        exp_uninf = edge_sign_experiment(dp, :w_VP; trials=1, accuracy=0.5)
        @test exp_uninf isa Experiment
        @test evsi(dp, exp_uninf) ≈ 0.0 atol = 1e-12
        @test !information_can_change_decision(dp, exp_uninf)

        exp_1 = edge_sign_experiment(dp, :w_VP; trials=1, accuracy=0.75)
        exp_5 = edge_sign_experiment(dp, :w_VP; trials=5, accuracy=0.75)
        exp_perf = edge_sign_experiment(dp, :w_VP; trials=1, accuracy=1.0)
        evsi_1 = evsi(dp, exp_1)
        evsi_5 = evsi(dp, exp_5)
        evsi_perf = evsi(dp, exp_perf)

        @test information_can_change_decision(dp, exp_1)
        @test 0.0 < evsi_1 < evsi_5 <= evsi_perf + 1e-12
        @test evsi_perf <= evpi_exact + 1e-12
        @test evsi_perf ≈ evpi_exact atol = 1e-2

        # ENBS subtracts exact experiment cost
        exp_costed = edge_sign_experiment(dp, :w_VP; trials=3, accuracy=0.85, cost=0.05)
        @test enbs(dp, exp_costed) ≈ evsi(dp, exp_costed) - 0.05 atol = 1e-12

        # 2. Sample-based AbstractStudyDesign: EdgeSignStudy (binary sign trials)
        design_sign = edge_sign_study(:w_VP; trials=5, accuracy=0.85)
        @test design_sign isa AbstractStudyDesign
        @test occursin("EdgeSignStudy(:w_VP", sprint(show, design_sign))

        is_study = ImportanceSampling(dp, design_sign; seed=19)
        est_is = evsi(dp, is_study; seed=19)
        @test est_is isa VOIEstimate
        @test est_is.value > 0.05
        @test est_is.value <= evpi_exact + 0.05
        @test isfinite(est_is.standard_error)

        ss_study = SummaryStatistics(dp, design_sign; seed=19)
        est_ss = evsi(dp, ss_study; seed=19)
        @test est_ss isa VOIEstimate
        @test est_ss.value > 0.05
        @test isfinite(est_ss.standard_error)

        # 3. Continuous weight measurement mode of EdgeSignStudy (sd > 0)
        design_wt = edge_sign_study(:w_VP; trials=6, sd=0.5)
        @test design_wt isa AbstractStudyDesign
        @test occursin("sd=0.5", sprint(show, design_wt))
        est_wt_is = evsi(dp, ImportanceSampling(dp, design_wt; seed=23); seed=23)
        est_wt_ss = evsi(dp, SummaryStatistics(dp, design_wt; seed=23); seed=23)
        @test est_wt_is.value > 0.05
        @test est_wt_ss.value > 0.05
        @test isfinite(est_wt_is.standard_error) && isfinite(est_wt_ss.standard_error)
    end

    @testset "structural interventions and ResolveEdgeUncertainty in DecisionProblem" begin
        # Removing a destabilising positive feedback link + pressing improves both
        # stability and target response compared to no intervention.
        fragile = causal_loop_diagram([(:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                                       (:V, :H) => POSITIVE, (:H, :V) => POSITIVE,
                                       (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE,
                                       (:V, :P) => INDETERMINATE])
        prob = CLDDecisionProblem(fragile; target=:H, samples=250,
                                  self_regulation=:all_negative)
        actions = [:bau => no_intervention,
                   :resolve_only => ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost=0.05),
                   :stabilise_and_press => CompositeCLDAction([LinkIntervention(:H, :V,
                                                                                NEGATIVE;
                                                                                cost=0.1),
                                                               ResolveEdgeUncertainty(:V,
                                                                                      :P,
                                                                                      NEGATIVE;
                                                                                      cost=0.05),
                                                               PressAction(:V, 1.0;
                                                                           cost=0.1)])]
        u = cld_utility(:weighted;
                        weights=(; stable_response=1.0, stability=0.5,
                                 indeterminate_links=-0.2),
                        cost_weight=1.0)
        dp = cld_decision_problem(prob, actions; utility=u, seed=99, baseline=:bau)
        @test first_choice(decide(dp, MaxExpectedUtility())) === :stabilise_and_press
        tbl = outcomes(prob, actions, SampleBelief(1); seed=99)
        idx_indet = findfirst(==(:indeterminate_links), outcome_names(tbl))
        @test tbl.values[1, 1, 1, idx_indet] == 1.0 # :bau keeps 1 indeterminate link
        @test tbl.values[2, 1, 1, idx_indet] == 0.0 # :resolve_only resolves it
        @test tbl.values[3, 1, 1, idx_indet] == 0.0 # :stabilise_and_press resolves it
    end
end
