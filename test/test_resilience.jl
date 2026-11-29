using Random: Xoshiro
using ResilienceCore: ResilienceCore

@testset "qualitative stability through ResilienceCore" begin
    # Snowshoe hare model A of Dambacher & Ramos-Jiliberto (2007), as in QPress:
    # vegetation and predator self-limited, hare eats vegetation, predator eats hare.
    modelA = causal_loop_diagram([(:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                                  (:V, :H) => POSITIVE, (:H, :V) => NEGATIVE,
                                  (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE])
    fnames = factor_names(modelA)
    idx = Dict(n => i for (i, n) in enumerate(fnames))

    @testset "orientation" begin
        s = SignPattern(modelA; self_regulation=:as_drawn)
        @test s isa ResilienceCore.SignPattern
        @test s.labels == string.(fnames)
        # a link A -> B is the effect of A on B, entry [B, A]
        @test s.S[idx[:H], idx[:V]] == 1
        @test s.S[idx[:V], idx[:H]] == -1
        @test s.S[idx[:P], idx[:H]] == 1
        @test s.S[idx[:H], idx[:P]] == -1
        @test s.S[idx[:V], idx[:P]] == 0
        @test s.S == permutedims(Int8[p == POSITIVE ? 1 : p == NEGATIVE ? -1 : 0
                                      for p in polarity_matrix(modelA)])
        @test s.S[idx[:H], idx[:H]] == 0
    end

    @testset "self-regulation" begin
        @test SignPattern(modelA).S[idx[:H], idx[:H]] == -1               # added
        @test SignPattern(modelA; self_regulation=:as_drawn).S[idx[:H], idx[:H]] == 0
        grow = causal_loop_diagram([(:X, :X) => POSITIVE, (:X, :Y) => POSITIVE])
        @test SignPattern(grow).S[1, 1] == 1                                # a drawn self-link is kept
        @test SignPattern(grow).S[2, 2] == -1
        # An explicitly drawn NO_EFFECT self-link is kept (0), not overwritten with -1.
        explicit_zero = causal_loop_diagram([(:X, :X) => NO_EFFECT, (:X, :Y) => POSITIVE])
        sp_zero = SignPattern(explicit_zero; self_regulation=:all_negative)
        @test sp_zero.S[1, 1] == 0
        @test !sp_zero.unknown[1, 1]
        @test sp_zero.S[2, 2] == -1
        @test_throws ArgumentError SignPattern(modelA; self_regulation=:none)
    end

    @testset "indeterminate links have unknown sign" begin
        d = causal_loop_diagram([(:A, :B) => INDETERMINATE, (:B, :A) => NEGATIVE])
        s = SignPattern(d)
        i, j = factor_id(d, :B), factor_id(d, :A)
        @test s.unknown[i, j] && s.S[i, j] == 0
        @test count(s.unknown) == 1
        # parallel links of opposite sign sum to INDETERMINATE in the rig
        both = causal_loop_diagram([(:A, :B) => POSITIVE, (:A, :B) => NEGATIVE])
        @test SignPattern(both).unknown[factor_id(both, :B), factor_id(both, :A)]
        # a negative draw of the unknown link makes the 2-loop positive, which can destabilise
        q = quasi_sign_stability(Xoshiro(2), d; samples=4000, self_regulation=:all_negative)
        @test 0.6 < q.fraction < 0.9
    end

    @testset "press analysis reproduces QPress on the snowshoe hare models" begin
        # model A: a press on the vegetation always increases the hare
        pA = press_sign_determinacy(Xoshiro(1), modelA; samples=2000,
                                    self_regulation=:as_drawn)
        @test pA.labels == string.(fnames)
        @test pA.stable == 1
        @test pA.sign[idx[:H], idx[:V]] == 1 && pA.determinacy[idx[:H], idx[:V]] == 1
        @test quasi_sign_stability(Xoshiro(1), modelA; samples=2000,
                                   self_regulation=:as_drawn).fraction == 1
        # model B adds V -> P (+): about 40% of stable systems lose hares (QPress vignette)
        modelB = causal_loop_diagram([(:V, :V) => NEGATIVE, (:P, :P) => NEGATIVE,
                                      (:V, :H) => POSITIVE, (:H, :V) => NEGATIVE,
                                      (:H, :P) => POSITIVE, (:P, :H) => NEGATIVE,
                                      (:V, :P) => POSITIVE])
        pB = press_sign_determinacy(Xoshiro(1), modelB; samples=4000,
                                    self_regulation=:as_drawn)
        jdx = Dict(n => i for (i, n) in enumerate(factor_names(modelB)))
        down = 1 - pB.determinacy[jdx[:H], jdx[:V]]
        @test pB.sign[jdx[:H], jdx[:V]] == 1
        @test 0.3 < down < 0.5
    end

    @testset "defaults and the no-rng methods" begin
        @test quasi_sign_stability(modelA; samples=200) isa NamedTuple
        @test press_sign_determinacy(modelA; samples=200).sign isa Matrix{Int8}
    end

    @testset "no name clashes with ResilienceCore" begin
        shared = intersect(names(CausalLoopDiagrams), names(ResilienceCore))
        @test all(n -> getfield(CausalLoopDiagrams, n) === getfield(ResilienceCore, n),
                  shared)
        @test Set(shared) ⊇
              Set([:SignPattern, :quasi_sign_stability, :press_sign_determinacy])
    end

    @testset "provenance ledger and coarsening naturality" begin
        ledger = ResilienceCore.derivation_ledger(modelA; model_name=:hare_lynx)
        @test ledger.model_name == :hare_lynx
        @test length(ledger.events) == 1
        @test ledger.events[1].kind == :causal_loop_diagram
        @test occursin("hare_lynx", ResilienceCore.ledger_markdown(ledger))

        # Universal naturality harness: coarsen commutes with rig matrix pushforward Q P Qᵀ
        fmap = Dict(:V => :Prey, :H => :Prey, :P => :Pred)
        function pushforward_matrix(P, src_names, fmap)
            dst_names = unique([fmap[s] for s in src_names])
            k = length(dst_names)
            idx = Dict(n => i for (i, n) in enumerate(dst_names))
            Q = fill(NO_EFFECT, k, k)
            for i in eachindex(src_names), j in eachindex(src_names)
                Q[idx[fmap[src_names[i]]], idx[fmap[src_names[j]]]] += P[i, j]
            end
            return Q
        end
        rep = ResilienceCore.check_naturality("cld_coarsen_pushforward",
                                              d -> coarsen(d, fmap),
                                              P -> pushforward_matrix(P,
                                                                      factor_names(modelA),
                                                                      fmap),
                                              polarity_matrix, modelA;
                                              metric=(A, B) -> A == B ? 0.0 : Inf,
                                              tolerance=0.0)
        @test rep.passed
        @test rep.max_defect == 0.0
    end
end
