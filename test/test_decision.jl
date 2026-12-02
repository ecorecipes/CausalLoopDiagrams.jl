using EcologicalInterfaces: EcologicalInterfaces
using Random: Xoshiro
using ResilienceCore: ResilienceCore

@testset "qualitative decision actions and EcologicalInterfaces verbs" begin
    @testset "ADR 0009 and R5 Project.toml hygiene" begin
        proj = Base.parsed_toml(joinpath(@__DIR__, "..", "Project.toml"))
        @test haskey(proj["deps"], "EcologicalInterfaces")
        @test haskey(proj["sources"], "EcologicalInterfaces")
        @test !haskey(proj["deps"], "ACSets")
        @test !haskey(proj["deps"], "BayesianNetworks")
        @test !haskey(proj["deps"], "DecisionAnalysis")
        @test !haskey(proj["deps"], "Catlab")
        @test haskey(proj["weakdeps"], "BayesianNetworks")
        @test haskey(proj["weakdeps"], "DecisionAnalysis")
        @test haskey(proj["weakdeps"], "Catlab")
        @test proj["extensions"]["CausalLoopDiagramsBayesianNetworksExt"] ==
            "BayesianNetworks"
        @test proj["extensions"]["CausalLoopDiagramsDecisionAnalysisExt"] ==
            "DecisionAnalysis"
        # R5: weakdep-only packages (not in [extras]) must never appear in root [sources]
        @test !haskey(proj["sources"], "DecisionAnalysis")
        @test !haskey(proj["sources"], "Catlab")
        @test !haskey(proj["extras"], "DecisionAnalysis")
        @test !("DecisionAnalysis" in proj["targets"]["test"])

        # Extension is not loaded in core test suite; stubs throw ArgumentError
        @test Base.get_extension(
            CausalLoopDiagrams,
            :CausalLoopDiagramsDecisionAnalysisExt
        ) === nothing
        cld = causal_loop_diagram([(:V, :H) => POSITIVE, (:H, :V) => NEGATIVE])
        prob = CLDDecisionProblem(cld; target = :H, samples = 20)
        @test_throws ArgumentError cld_utility(:net_utility)
        @test_throws ArgumentError cld_decision_problem(prob, [:bau => no_intervention])
        @test_throws ArgumentError edge_sign_study(:sign_VP)
        @test_throws ArgumentError edge_sign_experiment([-1, 1])
    end

    @testset "zero export clashes across core ecosystem dependencies" begin
        cld_names = Set(names(CausalLoopDiagrams))
        for mod in (EcologicalInterfaces, ResilienceCore, FiniteKernels)
            shared = intersect(cld_names, Set(names(mod)))
            for s in shared
                @test getfield(CausalLoopDiagrams, s) === getfield(mod, s)
            end
        end
        @test Set(
            [
                :AbstractEcologicalAction, :NoIntervention, :no_intervention,
                :with_parameters, :apply_action, :simulate, :outcome,
            ]
        ) ⊆ cld_names
    end

    @testset "management action types, validation, equality, and show" begin
        p1 = PressAction(:V, 1.5; cost = 0.2)
        p2 = PressAction(:V, POSITIVE; magnitude = 1.5, cost = 0.2)
        p3 = PressAction([:V => 1.5]; cost = 0.2)
        p4 = PressAction((; V = 1.5); cost = 0.2)
        @test p1 isa AbstractEcologicalAction
        @test p1 == p2 == p3 == p4
        @test hash(p1) == hash(p2) == hash(p3) == hash(p4)
        @test PressAction(:P, NEGATIVE; magnitude = 2.0).presses == [:P => -2.0]
        @test PressAction(:P, NO_EFFECT; magnitude = 2.0).presses == [:P => 0.0]
        @test occursin("PressAction", sprint(show, p1))
        @test occursin("cost = 0.2", sprint(show, p1))
        pmulti = PressAction([:V => 1.0, :P => -0.5])
        @test occursin(":V => 1.0", sprint(show, pmulti))

        @test_throws ArgumentError PressAction(Pair{Symbol, Float64}[])
        @test_throws ArgumentError PressAction([:V => 1.0, :V => 2.0])
        @test_throws ArgumentError PressAction(:V, Inf)
        @test_throws ArgumentError PressAction(:V, 1.0; cost = -0.1)
        @test_throws ArgumentError PressAction(:V, INDETERMINATE)
        @test_throws ArgumentError PressAction(:V, NONNEGATIVE)

        l_add = LinkIntervention(:V, :P, :add; polarity = NEGATIVE, delay = true, cost = 0.1)
        l_rem = LinkIntervention(:V, :P, :remove; cost = 0.2)
        l_set = LinkIntervention(:V, :P, POSITIVE; cost = 0.05)
        l_set2 = LinkIntervention(:V, :P, :set_polarity; polarity = POSITIVE, cost = 0.05)
        l_rev = LinkIntervention(:V, :P, :reverse)
        @test l_add isa AbstractEcologicalAction
        @test l_set == l_set2
        @test hash(l_set) == hash(l_set2)
        @test occursin(":remove", sprint(show, l_rem))
        @test occursin(":set_polarity", sprint(show, l_set))

        @test_throws ArgumentError LinkIntervention(:V, :P, :mutate)
        @test_throws ArgumentError LinkIntervention(:V, :P, :add)
        @test_throws ArgumentError LinkIntervention(:V, :P, :remove; polarity = POSITIVE)
        @test_throws ArgumentError LinkIntervention(:V, :P, :reverse; polarity = NEGATIVE)
        @test_throws ArgumentError LinkIntervention(:V, :P, :remove; cost = -1.0)

        r1 = ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost = 0.05)
        r2 = ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost = 0.05)
        @test r1 isa AbstractEcologicalAction
        @test r1 == r2 && hash(r1) == hash(r2)
        @test occursin("ResolveEdgeUncertainty", sprint(show, r1))
        @test_throws ArgumentError ResolveEdgeUncertainty(:V, :P, INDETERMINATE)
        @test_throws ArgumentError ResolveEdgeUncertainty(:V, :P, NONPOSITIVE)
        @test_throws ArgumentError ResolveEdgeUncertainty(:V, :P, POSITIVE; cost = -0.2)

        comp = CompositeCLDAction([l_rem, p1]; cost = 0.05)
        comp_tup = CompositeCLDAction((l_rem, p1); cost = 0.05)
        @test comp isa AbstractEcologicalAction
        @test comp == comp_tup && hash(comp) == hash(comp_tup)
        @test occursin("CompositeCLDAction(2 actions", sprint(show, comp))
        @test_throws ArgumentError CompositeCLDAction([p1]; cost = -0.5)
    end

    @testset "CLDDecisionProblem, press analysis, and QPress agreement" begin
        # Dambacher & Ramos-Jiliberto (2007) snowshoe hare model A + uncertain V -> P link
        modelA = causal_loop_diagram(
            [
                (:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                (:V, :H) => POSITIVE, (:H, :V) => NEGATIVE,
                (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE,
            ]
        )
        probA = CLDDecisionProblem(
            modelA; target = :H, samples = 400,
            self_regulation = :as_drawn
        )
        @test probA isa CLDDecisionProblem
        @test isempty(indeterminate_edges(modelA))
        @test occursin("CLDDecisionProblem", sprint(show, probA))
        @test occursin("targets:", sprint(show, MIME"text/plain"(), probA))

        # Baseline no_intervention returns unchanged problem and zero press shift
        @test apply_action(probA, no_intervention) === probA
        @test apply_action(probA, nothing) === probA
        sim0 = simulate(probA; rng = Xoshiro(10))
        @test sim0 isa CLDSimulation
        @test occursin("CLDSimulation", sprint(show, sim0))
        @test occursin("net_response_sign:", sprint(show, MIME"text/plain"(), sim0))
        o0 = outcome(probA, sim0)
        @test o0 == outcome(sim0)
        @test all(v -> v isa Float64 && isfinite(v), values(o0))
        @test o0.stability == 1.0
        @test o0.net_response_sign == 0.0
        @test o0.indeterminate_links == 0.0
        @test o0.action_cost == 0.0

        # Positive press on :V increases :H in 100% of stable draws in model A
        p_veg = apply_action(probA, PressAction(:V, 1.0; cost = 0.15))
        @test isempty(probA.press) # original problem not mutated
        sim_veg = simulate(p_veg; rng = Xoshiro(10))
        o_veg = outcome(p_veg, sim_veg)
        @test o_veg.stability == 1.0
        @test o_veg.positive_probability == 1.0
        @test o_veg.negative_probability == 0.0
        @test o_veg.net_response_sign == 1.0
        @test o_veg.determinacy == 1.0
        @test o_veg.mean_response > 0.0
        @test o_veg.median_response > 0.0
        @test o_veg.action_cost == 0.15
        @test o_veg.net_utility ≈ 0.85

        # Common random numbers: opposite press on :V gives exact negation of response
        p_veg_neg = apply_action(probA, PressAction(:V, -1.0; cost = 0.15))
        o_veg_neg = outcome(p_veg_neg, simulate(p_veg_neg; rng = Xoshiro(10)))
        @test o_veg_neg.stability == o_veg.stability
        @test o_veg_neg.net_response_sign == -o_veg.net_response_sign
        @test o_veg_neg.mean_response ≈ -o_veg.mean_response
        @test o_veg_neg.median_response ≈ -o_veg.median_response

        # Adding (:V, :P) => POSITIVE yields Dambacher model B where ~30-50% lose hares
        p_modB = apply_action(p_veg, LinkIntervention(:V, :P, :add; polarity = POSITIVE))
        o_modB = outcome(p_modB, simulate(p_modB; rng = Xoshiro(11)))
        @test 0.5 < o_modB.positive_probability < 0.75
        @test 0.25 < o_modB.negative_probability < 0.5

        # Negative press on :P ALWAYS increases :H even in model B
        p_pred_supp = apply_action(
            apply_action(
                probA,
                LinkIntervention(
                    :V, :P, :add;
                    polarity = POSITIVE
                )
            ),
            PressAction(:P, -1.0; cost = 0.3)
        )
        o_pred_supp = outcome(p_pred_supp, simulate(p_pred_supp; rng = Xoshiro(11)))
        @test o_pred_supp.positive_probability == 1.0
        @test o_pred_supp.net_response_sign == 1.0
        @test 0.7 < o_pred_supp.stability < 1.0
        @test o_pred_supp.net_utility ≈ o_pred_supp.stability - 0.3
    end

    @testset "LinkIntervention, ResolveEdgeUncertainty, CompositeCLDAction, with_parameters" begin
        uncertain = causal_loop_diagram(
            [
                (:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                (:V, :H) => POSITIVE, (:H, :V) => NEGATIVE,
                (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE,
                (:V, :P) => INDETERMINATE,
            ]
        )
        @test indeterminate_edges(uncertain) == [(:V, :P)]

        prob = CLDDecisionProblem(
            uncertain; targets = [:H => 1.0], samples = 300,
            self_regulation = :as_drawn,
            edge_sign_params = Dict(:sign_VP => (:V, :P)),
            edge_weight_params = Dict(:w_VP => (:V, :P)),
            edge_params = Dict(:dyn_VP => (:V, :P))
        )
        o_unc = outcome(prob, simulate(prob; rng = Xoshiro(1)))
        @test o_unc.indeterminate_links == 1.0

        # ResolveEdgeUncertainty clears the indeterminate edge cleanly without mutation
        prob_res = apply_action(prob, ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost = 0.05))
        @test link_polarity(prob.diagram, :V, :P) == INDETERMINATE
        @test link_polarity(prob_res.diagram, :V, :P) == NEGATIVE
        @test factor_names(prob_res.diagram) == factor_names(prob.diagram)
        @test outcome(prob_res, simulate(prob_res; rng = Xoshiro(1))).indeterminate_links ==
            0.0

        # LinkIntervention :remove, :set_polarity, :reverse
        prob_rem = apply_action(prob, LinkIntervention(:V, :P, :remove; cost = 0.1))
        @test !has_link(prob_rem.diagram, :V, :P)
        @test factor_names(prob_rem.diagram) == factor_names(prob.diagram)

        prob_pos = apply_action(prob_rem, LinkIntervention(:V, :P, POSITIVE))
        @test link_polarity(prob_pos.diagram, :V, :P) == POSITIVE
        prob_rev = apply_action(prob_pos, LinkIntervention(:V, :P, :reverse))
        @test link_polarity(prob_rev.diagram, :V, :P) == NEGATIVE
        @test_throws ArgumentError apply_action(
            prob_rem,
            LinkIntervention(:V, :P, :reverse)
        )

        # CompositeCLDAction applies in sequence and sums costs
        combo = CompositeCLDAction(
            [
                ResolveEdgeUncertainty(:V, :P, NEGATIVE; cost = 0.1),
                PressAction(:V, 1.0; cost = 0.2),
            ]; cost = 0.05
        )
        prob_combo = apply_action(prob, combo)
        o_combo = outcome(prob_combo, simulate(prob_combo; rng = Xoshiro(2)))
        @test o_combo.indeterminate_links == 0.0
        @test o_combo.positive_probability == 1.0
        @test o_combo.action_cost ≈ 0.35
        @test o_combo.net_utility ≈ o_combo.stability - 0.35

        # with_parameters: sign, weight, general, auto key, dict, scale, nothing, empty
        @test with_parameters(prob, nothing) === prob
        @test with_parameters(prob, (;)) === prob

        p_sgn = with_parameters(prob, (; sign_VP = -1))
        @test link_polarity(p_sgn.diagram, :V, :P) == NEGATIVE
        @test !haskey(p_sgn.edge_weights, (:V, :P))

        p_w = with_parameters(prob, (; w_VP = 0.85))
        @test link_polarity(p_w.diagram, :V, :P) == POSITIVE
        @test p_w.edge_weights[(:V, :P)] == 0.85

        p_auto = with_parameters(prob, (; V_to_P = NEGATIVE, self_regulation_scale = 1.5))
        @test link_polarity(p_auto.diagram, :V, :P) == NEGATIVE
        @test p_auto.self_regulation_scale == 1.5

        p_auto_w = with_parameters(prob, (; V__P = -0.6))
        @test link_polarity(p_auto_w.diagram, :V, :P) == NEGATIVE
        @test p_auto_w.edge_weights[(:V, :P)] == -0.6

        p_dicts = with_parameters(
            prob,
            (;
                edge_signs = Dict((:V, :P) => :positive),
                self_regulation = :all_negative, samples = 50,
            )
        )
        @test link_polarity(p_dicts.diagram, :V, :P) == POSITIVE
        @test p_dicts.self_regulation === :all_negative
        @test p_dicts.samples == 50

        @test_throws ArgumentError with_parameters(prob, (; bogus_param = 1.0))
        @test_throws UnknownFactorError apply_action(prob, PressAction(:Missing, 1.0))
        @test_throws UnknownFactorError apply_action(
            prob,
            LinkIntervention(
                :Missing, :P,
                :remove
            )
        )
        @test_throws UnknownFactorError CLDDecisionProblem(uncertain; target = :Missing)
    end

    @testset "always-finite outcomes when zero draws are stable" begin
        # Positive self-links everywhere with self_regulation=:as_drawn => 0 stable draws
        unstable = causal_loop_diagram(
            [
                (:A, :A) => POSITIVE, (:B, :B) => POSITIVE,
                (:A, :B) => POSITIVE,
            ]
        )
        prob_u = CLDDecisionProblem(
            unstable; target = :B, press = [:A => 1.0], samples = 50,
            self_regulation = :as_drawn
        )
        o_u = outcome(prob_u, simulate(prob_u; rng = Xoshiro(3)))
        @test o_u.stability == 0.0
        @test o_u.stable_response == 0.0
        @test all(v -> v isa Float64 && isfinite(v), values(o_u))
    end
end
