using Random: Xoshiro

@testset "ranked causal loop diagrams and order-polytope sampling" begin
    @testset "RankedLinkSpec and ranked_link construction & sign-rank coherence" begin
        pos = ranked_link(:Water => :Vegetation, 3)
        @test pos isa RankedLinkSpec
        @test pos.src === :Water
        @test pos.dst === :Vegetation
        @test pos.polarity === POSITIVE
        @test pos.rank === 3
        @test !pos.delayed
        @test pos.scope === :target

        neg = ranked_link(:Grazing, :Vegetation, -2; delayed = true, scope = :global)
        @test neg.src === :Grazing
        @test neg.dst === :Vegetation
        @test neg.polarity === NEGATIVE
        @test neg.rank === -2
        @test neg.delayed
        @test neg.scope === :global

        zero_link = ranked_link(:Rock => :Vegetation, 0)
        @test zero_link.polarity === NO_EFFECT
        @test zero_link.rank === 0

        # Unknown / unranked edges default to INDETERMINATE and NEVER silently become NO_EFFECT.
        unk = ranked_link(:Fire => :Vegetation, nothing)
        @test unk.polarity === INDETERMINATE
        @test unk.rank === nothing
        @test unk.polarity !== NO_EFFECT

        unk_two = ranked_link(:Fire, :Soil, nothing; delayed = true)
        @test unk_two.polarity === INDETERMINATE
        @test unk_two.rank === nothing
        @test unk_two.delayed

        # Explicit polarity allowed for unranked links.
        signed_unranked = ranked_link(:Rain => :Water, nothing; polarity = POSITIVE)
        @test signed_unranked.polarity === POSITIVE
        @test signed_unranked.rank === nothing

        weak_unranked = ranked_link(:Mulch => :Soil, nothing; polarity = NONNEGATIVE)
        @test weak_unranked.polarity === NONNEGATIVE
        @test weak_unranked.rank === nothing

        # Consistent explicit polarity with integer rank passes.
        @test ranked_link(:A => :B, 2; polarity = POSITIVE).rank === 2
        @test ranked_link(:A => :B, -1; polarity = NEGATIVE).rank === -1
        @test ranked_link(:A => :B, 0; polarity = NO_EFFECT).rank === 0

        # Strict sign-rank coherence rejections.
        for bad_pol in (NEGATIVE, NO_EFFECT, INDETERMINATE, NONNEGATIVE, NONPOSITIVE)
            @test_throws ArgumentError ranked_link(:A => :B, 2; polarity = bad_pol)
            @test_throws ArgumentError RankedLinkSpec(:A, :B, bad_pol, 2)
        end
        for bad_pol in (POSITIVE, NO_EFFECT, INDETERMINATE, NONNEGATIVE, NONPOSITIVE)
            @test_throws ArgumentError ranked_link(:A => :B, -2; polarity = bad_pol)
            @test_throws ArgumentError RankedLinkSpec(:A, :B, bad_pol, -2)
        end
        for bad_pol in (POSITIVE, NEGATIVE, INDETERMINATE, NONNEGATIVE, NONPOSITIVE)
            @test_throws ArgumentError ranked_link(:A => :B, 0; polarity = bad_pol)
            @test_throws ArgumentError RankedLinkSpec(:A, :B, bad_pol, 0)
        end
        @test_throws ArgumentError ranked_link(:A => :B, 1; scope = :local)
        @test_throws ArgumentError ranked_link(:A => :B, nothing; scope = :invalid)

        # delayed(::RankedLinkSpec) and LinkSpec(::RankedLinkSpec) conversion.
        dpos = delayed(pos)
        @test dpos isa RankedLinkSpec
        @test dpos.delayed
        @test dpos.rank === 3
        @test dpos.polarity === POSITIVE
        @test LinkSpec(dpos) == LinkSpec(:Water, :Vegetation, POSITIVE, true)

        # Compact printing.
        @test occursin("+3", sprint(show, pos))
        @test occursin("-2", sprint(show, neg))
        @test occursin("delayed = true", sprint(show, neg))
        @test occursin(":global", sprint(show, neg))
        @test occursin("unranked", sprint(show, unk))
    end

    @testset "RankedCausalLoopDiagram builders and validation" begin
        links = [
            ranked_link(:Water => :Vegetation, 3),
            ranked_link(:Soil => :Vegetation, 2),
            ranked_link(:Grazing => :Vegetation, -2),
            ranked_link(:Shade => :Vegetation, -1),
            ranked_link(:Vegetation => :Soil, 2),
            ranked_link(:Soil => :Water, 1; delayed = true),
            ranked_link(:Fire => :Vegetation, nothing),
            ranked_link(:Rock => :Vegetation, 0),
        ]
        rcld = ranked_causal_loop_diagram(links)
        @test rcld isa RankedCausalLoopDiagram
        @test rcld isa AbstractCausalLoopDiagram
        @test rcld.max_rank == 3
        @test rcld.scope === :target
        @test nfactors(rcld) == 7
        @test nlinks(rcld) == 8

        # Leading factors order and isolated factor.
        ordered = ranked_causal_loop_diagram(
            [ranked_link(:B => :A, 2)];
            factors = [:A, :B, :Isolated],
            max_rank = 2
        )
        @test factor_names(ordered) == [:A, :B, :Isolated]
        @test ordered.max_rank == 2
        @test link_rank(ordered, :B, :A) === 2
        @test link_rank(ordered, :A, :Isolated) === nothing

        # Auto-inferred max_rank expands past 3 when needed.
        wide = ranked_causal_loop_diagram([ranked_link(:A => :B, -5)])
        @test wide.max_rank == 5
        @test_throws ArgumentError ranked_causal_loop_diagram(
            [ranked_link(:A => :B, 4)]; max_rank = 3
        )
        @test_throws ArgumentError ranked_causal_loop_diagram(
            [ranked_link(:A => :B, 1)]; max_rank = 0
        )

        # Scope inference from RankedLinkSpecs and explicit override.
        g_auto = ranked_causal_loop_diagram(
            [
                ranked_link(:A => :B, 1; scope = :global),
                ranked_link(:C => :D, 3; scope = :global),
            ]
        )
        @test g_auto.scope === :global
        g_override = ranked_causal_loop_diagram(
            [ranked_link(:A => :B, 1; scope = :global)];
            scope = :target
        )
        @test g_override.scope === :target
        @test_throws ArgumentError ranked_causal_loop_diagram(
            [ranked_link(:A => :B, 1)]; scope = :bad
        )

        # Building from existing CausalLoopDiagram + vector of ranks.
        base = causal_loop_diagram(
            [
                (:A, :B) => POSITIVE,
                (:B, :C) => NEGATIVE,
                (:C, :A) => INDETERMINATE,
                (:A, :C) => NO_EFFECT,
            ]
        )
        from_vec = ranked_causal_loop_diagram(base, [3, -1, nothing, 0])
        @test from_vec.ranks == Union{Nothing, Int}[3, -1, nothing, 0]
        @test link_rank(from_vec, :A, :B) === 3
        @test link_rank(from_vec, :B, :C) === -1
        @test link_rank(from_vec, :C, :A) === nothing
        @test link_rank(from_vec, :A, :C) === 0
        # Mutating original `base` must not affect `from_vec`.
        add_factor!(base, :Detached)
        @test !has_factor(from_vec, :Detached)

        # Vector validation errors.
        @test_throws ArgumentError ranked_causal_loop_diagram(base, [1, 2])
        @test_throws ArgumentError ranked_causal_loop_diagram(base, [-3, -1, nothing, 0])
        @test_throws ArgumentError ranked_causal_loop_diagram(base, [3, -1, 1, 0])
        @test_throws ArgumentError ranked_causal_loop_diagram(base, [3, -1, nothing, 1])

        # Building from existing CausalLoopDiagram + Dict (Tuple and Pair keys).
        base2 = causal_loop_diagram(
            [
                (:A, :B) => POSITIVE,
                (:B, :C) => NEGATIVE,
                (:C, :A) => INDETERMINATE,
            ]
        )
        from_tuple_dict = ranked_causal_loop_diagram(
            base2, Dict((:A, :B) => 2, (:B, :C) => -3); scope = :global
        )
        @test from_tuple_dict.scope === :global
        @test link_rank(from_tuple_dict, :A, :B) === 2
        @test link_rank(from_tuple_dict, :B, :C) === -3
        @test link_rank(from_tuple_dict, :C, :A) === nothing

        from_pair_dict = ranked_causal_loop_diagram(
            base2, Dict((:A => :B) => 2, (:B => :C) => -3); scope = :global
        )
        @test from_pair_dict == from_tuple_dict
        @test hash(from_pair_dict) == hash(from_tuple_dict)

        # Dict validation errors.
        @test_throws UnknownFactorError ranked_causal_loop_diagram(
            base2, Dict((:Ghost, :B) => 1)
        )
        @test_throws ArgumentError ranked_causal_loop_diagram(
            base2, Dict((:A, :C) => 1)
        )
        @test_throws ArgumentError ranked_causal_loop_diagram(
            base2, Dict((:A, :B) => -2)
        )
        @test_throws ArgumentError ranked_causal_loop_diagram(
            base2, Dict(:A => 1)
        )

        # Unranked wrapper constructor.
        unranked_wrap = ranked_causal_loop_diagram(base2)
        @test all(isnothing, unranked_wrap.ranks)
        @test unranked_wrap.max_rank == 3

        # Equality, hashing, copying, and printing.
        cloned = copy(rcld)
        @test cloned == rcld
        @test hash(cloned) == hash(rcld)
        compact = sprint(show, rcld)
        @test occursin("RankedCausalLoopDiagram(7 factors, 8 links", compact)
        @test occursin("scope = :target", compact)
        pretty = sprint(show, MIME"text/plain"(), rcld)
        @test occursin("Water -(+3)-> Vegetation", pretty)
        @test occursin("Grazing -(-2)-> Vegetation", pretty)
        @test occursin("Fire -(?, unranked)-> Vegetation", pretty)
        @test occursin("Rock -(0)-> Vegetation", pretty)
        @test occursin("(delayed)", pretty)
    end

    @testset "AbstractCausalLoopDiagram interface forwarding" begin
        rcld = ranked_causal_loop_diagram(
            [
                ranked_link(:V => :S, 2),
                ranked_link(:S => :W, 3),
                ranked_link(:W => :V, 2; delayed = true),
                ranked_link(:G => :V, -1),
                ranked_link(:V => :G, 1; delayed = true),
            ]
        )
        raw = rcld.diagram

        @test nfactors(rcld) == nfactors(raw) == 4
        @test nlinks(rcld) == nlinks(raw) == 5
        @test factor_names(rcld) == factor_names(raw) == [:V, :S, :W, :G]
        @test factor_name(rcld, 1) === :V
        @test has_factor(rcld, :S)
        @test !has_factor(rcld, :Missing)
        @test factor_id(rcld, :W) == 3
        @test_throws UnknownFactorError factor_id(rcld, :Missing)
        @test link_table(rcld) == link_table(raw)
        @test has_link(rcld, :V, :S)
        @test !has_link(rcld, :S, :V)
        @test link_polarity(rcld, :G, :V) === NEGATIVE
        @test link_delay(rcld, :W, :V)
        @test !link_delay(rcld, :V, :S)
        @test polarity_matrix(rcld) == polarity_matrix(raw)
        @test delay_matrix(rcld) == delay_matrix(raw)

        # Loops and motifs.
        @test loops(rcld) == loops(raw)
        @test length(loops(rcld)) == 2
        @test delayed_loops(rcld) == delayed_loops(raw)
        @test length(delayed_loops(rcld)) == 2
        @test isempty(instantaneous_loops(rcld))
        @test loop_polarity(rcld, [:V, :S, :W]) === POSITIVE
        @test loop_polarity(rcld, [:V, :G]) === NEGATIVE
        @test loop_summary(rcld) == loop_summary(raw)
        @test has_motif(motif(:predator_prey), rcld)

        # Morphisms: coarsen, collapse_lags, compare_diagrams, subdiagram.
        coarsened = coarsen(rcld, Dict(:S => :SW, :W => :SW))
        @test coarsened == coarsen(raw, Dict(:S => :SW, :W => :SW))
        lagged = ranked_causal_loop_diagram(
            [
                ranked_link(Symbol("V[t-1]") => :V, 2),
                ranked_link(:V => :G, 1),
            ]
        )
        collapsed = collapse_lags(lagged)
        @test link_delay(collapsed, :V, :V)
        @test isempty(compare_diagrams(rcld, raw).disagree)

        sub = subdiagram(rcld, [:V, :G])
        @test sub isa RankedCausalLoopDiagram
        @test factor_names(sub) == [:V, :G]
        @test nlinks(sub) == 2
        @test link_rank(sub, :G, :V) === -1
        @test link_rank(sub, :V, :G) === 1
        @test sub.max_rank == rcld.max_rank
        @test sub.scope === rcld.scope
        @test_throws UnknownFactorError subdiagram(rcld, [:V, :Unknown])

        # Open diagrams and DOT export.
        ocld = open_cld(rcld; inputs = [:G], outputs = [:V])
        @test betti1(rcld) == betti1(raw)
        @test nfactors(apex(ocld)) == 4
        dot = to_dot(rcld)
        @test occursin("digraph", dot)
        @test occursin("+3", dot)
        @test occursin("-1", dot)
        @test count("dashed", dot) == 2

        # Qualitative stability & decision problems.
        sp = SignPattern(rcld)
        sp_raw = SignPattern(raw)
        @test sp.S == sp_raw.S
        @test sp.labels == sp_raw.labels
        @test sp.unknown == sp_raw.unknown
        q1 = quasi_sign_stability(Xoshiro(7), rcld; samples = 200)
        q2 = quasi_sign_stability(Xoshiro(7), raw; samples = 200)
        @test q1 == q2
        p1 = press_sign_determinacy(Xoshiro(7), rcld; samples = 200)
        p2 = press_sign_determinacy(Xoshiro(7), raw; samples = 200)
        @test p1.sign == p2.sign
        @test p1.determinacy == p2.determinacy
        prob = CLDDecisionProblem(rcld; target = :V, samples = 50)
        @test nfactors(prob.diagram) == 4
    end

    @testset "link_rank, rank_matrix orientation ([src, dst]), and parallel links" begin
        rcld = ranked_causal_loop_diagram(
            [
                ranked_link(:A => :B, 3),
                ranked_link(:B => :C, -1),
                ranked_link(:C => :A, 0),
                ranked_link(:A => :C, nothing),
            ];
            factors = [:A, :B, :C]
        )
        P = polarity_matrix(rcld)
        R = rank_matrix(rcld)
        @test size(R) == (3, 3)
        @test eltype(R) === Union{Nothing, Int}
        # Exact [src, dst] convention matching polarity_matrix:
        @test R[1, 2] === 3 && P[1, 2] === POSITIVE
        @test R[2, 1] === nothing && P[2, 1] === NO_EFFECT
        @test R[2, 3] === -1 && P[2, 3] === NEGATIVE
        @test R[3, 1] === 0 && P[3, 1] === NO_EFFECT
        @test R[1, 3] === nothing && P[1, 3] === INDETERMINATE

        # Index-based overloads.
        @test link_rank(rcld, 1) === 3
        @test link_rank(rcld, 2) === -1
        @test link_rank(rcld, 3) === 0
        @test link_rank(rcld, 4) === nothing
        @test link_rank(rcld, 1, 2) === 3
        @test link_rank(rcld, 2, 1) === nothing
        @test_throws BoundsError link_rank(rcld, 0)
        @test_throws BoundsError link_rank(rcld, 5)
        @test_throws BoundsError link_rank(rcld, 1, 4)
        @test_throws UnknownFactorError link_rank(rcld, :A, :Missing)

        # Parallel links: individual indices keep their ranks; pair-level rank is non-additive.
        par = ranked_causal_loop_diagram(
            [
                ranked_link(:A => :B, 1),
                ranked_link(:A => :B, 2),
                ranked_link(:B => :C, 0),
                ranked_link(:B => :C, -3),
            ]
        )
        @test link_rank(par, 1) === 1
        @test link_rank(par, 2) === 2
        @test link_rank(par, :A, :B) === nothing
        @test link_polarity(par, :A, :B) === POSITIVE
        # One zero link + one live link preserves the single live link's rank.
        @test link_rank(par, :B, :C) === -3
    end

    @testset "OrderPolytopeConstraint and :target vs :global constraints" begin
        # Constructor validation.
        c = OrderPolytopeConstraint((:A, :Y), (:B, :Y), -1, 3, :target)
        @test c.weaker_edge == (:A, :Y)
        @test c.stronger_edge == (:B, :Y)
        @test c.weaker_rank == -1
        @test c.stronger_rank == 3
        @test c.scope === :target
        @test occursin("-1", sprint(show, c))
        @test occursin("+3", sprint(show, c))

        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Y), 0, 2, :target)
        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Y), 2, 2, :target)
        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Y), -2, 2, :target)
        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Y), 3, 1, :target)
        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Z), 1, 3, :target)
        @test_throws ArgumentError OrderPolytopeConstraint((:A, :Y), (:B, :Y), 1, 3, :bad)

        # Multi-target network with ties, zeros, unranked indeterminate, and self-link.
        rcld = ranked_causal_loop_diagram(
            [
                ranked_link(:A => :Y, 1),
                ranked_link(:B => :Y, -2),
                ranked_link(:C => :Y, 2),
                ranked_link(:D => :Y, 3),
                ranked_link(:E => :Y, 0),
                ranked_link(:F => :Y, nothing),
                ranked_link(:A => :Z, 1),
                ranked_link(:Z => :Z, -3),
            ]
        )

        # :target scope:
        #   target :Y has ranks {1}, {-2, +2}, {3} -> 1*2 + 1*1 + 2*1 = 5 constraints
        #   target :Z has ranks {1}, {-3}          -> 1 constraint
        #   total = 6 constraints; NO constraint between (:B, :Y) and (:C, :Y)!
        cs_target = order_polytope_constraints(rcld)
        @test length(cs_target) == 6
        @test all(x -> x.scope === :target, cs_target)
        @test all(x -> x.weaker_edge[2] === x.stronger_edge[2], cs_target)
        @test all(x -> 0 < abs(x.weaker_rank) < abs(x.stronger_rank), cs_target)
        # Tied ranks (-2 and +2) never constrain each other.
        @test !any(
            x -> (x.weaker_edge == (:B, :Y) && x.stronger_edge == (:C, :Y)) ||
                (x.weaker_edge == (:C, :Y) && x.stronger_edge == (:B, :Y)),
            cs_target
        )
        # Zero and unranked edges never appear.
        @test !any(x -> x.weaker_edge == (:E, :Y) || x.stronger_edge == (:E, :Y), cs_target)
        @test !any(x -> x.weaker_edge == (:F, :Y) || x.stronger_edge == (:F, :Y), cs_target)
        # Self-link (:Z, :Z) with rank -3 constrains (:A, :Z) with rank +1.
        @test any(x -> x.weaker_edge == (:A, :Z) && x.stronger_edge == (:Z, :Z), cs_target)

        # :global scope:
        #   active tiers across :Y and :Z: |r|=1 (2 edges), |r|=2 (2 edges), |r|=3 (2 edges)
        #   total = 2*2 + 2*2 + 2*2 = 12 constraints.
        cs_global = order_polytope_constraints(rcld; scope = :global)
        @test length(cs_global) == 12
        @test all(x -> x.scope === :global, cs_global)
        @test any(x -> x.weaker_edge == (:A, :Y) && x.stronger_edge == (:Z, :Z), cs_global)
        @test any(x -> x.weaker_edge == (:A, :Z) && x.stronger_edge == (:D, :Y), cs_global)
    end

    @testset "sample_rank_magnitudes & verify_rank_order" begin
        rcld = ranked_causal_loop_diagram(
            [
                ranked_link(:A => :Y, 1),
                ranked_link(:B => :Y, -2),
                ranked_link(:C => :Y, 2),
                ranked_link(:D => :Y, 3),
                ranked_link(:E => :Y, 0),
                ranked_link(:F => :Y, nothing), # INDETERMINATE
                ranked_link(:G => :Y, nothing; polarity = POSITIVE), # unranked signed
                ranked_link(:H => :Y, nothing; polarity = NONNEGATIVE), # weak unranked
                ranked_link(:I => :Y, nothing; polarity = NONPOSITIVE), # weak unranked
                ranked_link(:A => :Z, 1),
                ranked_link(:Z => :Z, -3),
            ];
            factors = [:A, :B, :C, :D, :E, :F, :G, :H, :I, :Y, :Z]
        )

        # Seeded determinism under Xoshiro.
        Ws1 = sample_rank_magnitudes(rcld; n_samples = 300, rng = Xoshiro(2026))
        Ws2 = sample_rank_magnitudes(rcld; n_samples = 300, rng = Xoshiro(2026))
        @test length(Ws1) == 300
        @test Ws1 == Ws2

        # 100% order-polytope and sign satisfaction in :target scope.
        @test all(W -> verify_rank_order(rcld, W; scope = :target), Ws1)

        iA, iB, iC, iD, iE, iF, iG, iH, iI, iY, iZ =
            (factor_id(rcld, s) for s in (:A, :B, :C, :D, :E, :F, :G, :H, :I, :Y, :Z))

        # Exact zeros for NO_EFFECT and absent edges.
        @test all(W -> W[iE, iY] == 0.0, Ws1)
        @test all(W -> W[iY, iA] == 0.0, Ws1)

        # Definite signs and bounds on ranked & unranked signed edges.
        @test all(W -> 0.1 <= W[iA, iY] <= 2.0, Ws1)
        @test all(W -> -2.0 <= W[iB, iY] <= -0.1, Ws1)
        @test all(W -> 0.1 <= W[iC, iY] <= 2.0, Ws1)
        @test all(W -> 0.1 <= W[iD, iY] <= 2.0, Ws1)
        @test all(W -> 0.1 <= W[iG, iY] <= 2.0, Ws1)
        @test all(W -> 0.0 <= W[iH, iY] <= 2.0, Ws1)
        @test all(W -> -2.0 <= W[iI, iY] <= 0.0, Ws1)
        @test all(W -> -2.0 <= W[iZ, iZ] <= -0.1, Ws1)

        # Tied ranks (:B => :Y, -2) and (:C => :Y, +2) vary freely and are NOT forced equal!
        n_B_lt_C = count(W -> abs(W[iB, iY]) < abs(W[iC, iY]), Ws1)
        n_B_gt_C = count(W -> abs(W[iB, iY]) > abs(W[iC, iY]), Ws1)
        n_B_eq_C = count(W -> abs(W[iB, iY]) == abs(W[iC, iY]), Ws1)
        @test n_B_eq_C == 0
        @test n_B_lt_C > 90
        @test n_B_gt_C > 90

        # INDETERMINATE edge (:F => :Y) samples across both negative and positive values!
        indet_vals = [W[iF, iY] for W in Ws1]
        @test all(v -> -2.0 <= v <= 2.0, indet_vals)
        @test count(>(0.0), indet_vals) > 90
        @test count(<(0.0), indet_vals) > 90

        # In :target scope, cross-target rank-1 (:A => :Y) CAN exceed cross-target rank-3 (:Z => :Z).
        @test any(W -> abs(W[iA, iY]) > abs(W[iZ, iZ]), Ws1)

        # In :global scope, cross-target inequalities MUST hold in 100% of samples!
        Ws_global = sample_rank_magnitudes(
            rcld; n_samples = 300, scope = :global, bounds = (0.2, 5.0),
            indeterminate_bounds = (-1.5, 1.5), rng = Xoshiro(99)
        )
        @test all(W -> verify_rank_order(rcld, W; scope = :global), Ws_global)
        @test all(W -> verify_rank_order(rcld, W; scope = :target), Ws_global)
        @test all(W -> 0.2 <= abs(W[iA, iY]) < abs(W[iZ, iZ]) <= 5.0, Ws_global)
        @test all(W -> -1.5 <= W[iF, iY] <= 1.5, Ws_global)

        # verify_rank_order failure modes.
        W_good = copy(Ws_global[1])
        @test verify_rank_order(rcld, W_good; scope = :global)

        # Wrong sign on POSITIVE link.
        W_bad = copy(W_good)
        W_bad[iA, iY] = -W_bad[iA, iY]
        @test !verify_rank_order(rcld, W_bad; scope = :target)

        # Zero on POSITIVE link.
        W_bad = copy(W_good)
        W_bad[iA, iY] = 0.0
        @test !verify_rank_order(rcld, W_bad; scope = :target)

        # Nonzero on NO_EFFECT link.
        W_bad = copy(W_good)
        W_bad[iE, iY] = 1.0e-4
        @test !verify_rank_order(rcld, W_bad; scope = :target)
        @test verify_rank_order(rcld, W_bad; scope = :target, atol = 1.0e-3)

        # Nonzero on absent link.
        W_bad = copy(W_good)
        W_bad[iY, iA] = 0.5
        @test !verify_rank_order(rcld, W_bad; scope = :target)

        # Violated strict order (equal magnitudes for rank 1 vs rank 2).
        W_bad = copy(W_good)
        W_bad[iA, iY] = abs(W_bad[iB, iY])
        @test !verify_rank_order(rcld, W_bad; scope = :target)
        @test !verify_rank_order(rcld, W_bad; scope = :target, atol = 1.0e-6)

        # Reversed order (|rank 1| > |rank 3|).
        W_bad = copy(W_good)
        W_bad[iA, iY] = abs(W_bad[iD, iY]) + 0.5
        @test !verify_rank_order(rcld, W_bad; scope = :target)

        # Non-finite entry.
        W_bad = copy(W_good)
        W_bad[iF, iY] = NaN
        @test !verify_rank_order(rcld, W_bad; scope = :target)

        # DimensionMismatch & ArgumentError.
        @test_throws DimensionMismatch verify_rank_order(rcld, zeros(2, 2))
        @test_throws ArgumentError verify_rank_order(rcld, W_good; scope = :invalid)
        @test_throws ArgumentError verify_rank_order(rcld, W_good; atol = -0.1)

        # Sampler validation errors.
        @test_throws ArgumentError sample_rank_magnitudes(rcld; n_samples = 0)
        @test_throws ArgumentError sample_rank_magnitudes(rcld; bounds = (0.0, 1.0))
        @test_throws ArgumentError sample_rank_magnitudes(rcld; bounds = (-1.0, 1.0))
        @test_throws ArgumentError sample_rank_magnitudes(rcld; bounds = (2.0, 1.0))
        @test_throws ArgumentError sample_rank_magnitudes(rcld; bounds = (NaN, 1.0))
        @test_throws ArgumentError sample_rank_magnitudes(
            rcld; indeterminate_bounds = (1.0, 1.0)
        )
        @test_throws ArgumentError sample_rank_magnitudes(rcld; scope = :invalid)
        @test_throws ArgumentError sample_rank_magnitudes(
            rcld; bounds = (1.0, nextfloat(1.0)), rng = Xoshiro(1)
        )

        # Empty diagram and all-zero diagram edge cases.
        empty_rcld = ranked_causal_loop_diagram(RankedLinkSpec[])
        @test isempty(order_polytope_constraints(empty_rcld))
        Ws_empty = sample_rank_magnitudes(empty_rcld; n_samples = 3, rng = Xoshiro(1))
        @test length(Ws_empty) == 3
        @test all(W -> size(W) == (0, 0) && verify_rank_order(empty_rcld, W), Ws_empty)

        zero_only = ranked_causal_loop_diagram([ranked_link(:A => :B, 0)])
        Ws_zero = sample_rank_magnitudes(zero_only; n_samples = 5, rng = Xoshiro(1))
        @test all(W -> W == zeros(2, 2) && verify_rank_order(zero_only, W), Ws_zero)
    end

    @testset "zero Core.Box in ranked implementation" begin
        ranked_fns = (
            ranked_link,
            ranked_causal_loop_diagram,
            link_rank,
            rank_matrix,
            order_polytope_constraints,
            sample_rank_magnitudes,
            verify_rank_order,
            CausalLoopDiagrams._build_tier_group,
            CausalLoopDiagrams._tiers_strictly_separated,
            CausalLoopDiagrams._sample_group_into!,
            CausalLoopDiagrams._infer_max_rank,
            CausalLoopDiagrams._infer_scope_from_links,
        )
        box_hits = String[]
        for fn in ranked_fns
            for m in methods(fn)
                m.module === CausalLoopDiagrams || continue
                ci = Base.uncompressed_ir(m)
                for stmt in ci.code
                    if occursin("Core.Box", string(stmt))
                        push!(box_hits, "$(fn): $(m)")
                        break
                    end
                end
            end
        end
        @test isempty(box_hits)
    end
end
