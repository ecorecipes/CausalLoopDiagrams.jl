# Bridge 1: 6-element weak/strict sign poset (NONNEGATIVE, NONPOSITIVE, partial order,
# join-semilattice, rig laws, lax functoriality, loops, motifs, and ResilienceCore bridge).

using Random: Xoshiro
using ResilienceCore: ResilienceCore

@testset "6-element sign poset" begin
    S = collect(sign_polarities())

    @testset "six distinct elements, backward-compatible 4-polarity core" begin
        @test length(S) == 6
        @test allunique(S)
        @test Set(S) == Set(
            [
                NO_EFFECT, POSITIVE, NEGATIVE, NONNEGATIVE, NONPOSITIVE,
                INDETERMINATE,
            ]
        )
        # Core 4 polarities keep their exact original codes and polarities() tuple.
        @test polarities() === (NO_EFFECT, POSITIVE, NEGATIVE, INDETERMINATE)
        @test NO_EFFECT.code == 0x00
        @test POSITIVE.code == 0x01
        @test NEGATIVE.code == 0x02
        @test INDETERMINATE.code == 0x03
        @test NONNEGATIVE.code == 0x04
        @test NONPOSITIVE.code == 0x05
        @test polarity_symbol(NONNEGATIVE) == "0+"
        @test polarity_symbol(NONPOSITIVE) == "0-"
        @test polarity_name(NONNEGATIVE) === :nonnegative
        @test polarity_name(NONPOSITIVE) === :nonpositive
        @test string(NONNEGATIVE) == "0+"
        @test string(NONPOSITIVE) == "0-"
        @test_throws ArgumentError Polarity(-1)
        @test_throws ArgumentError Polarity(6)
    end

    @testset "strict, weak, definite, and weaken predicates" begin
        @test is_strict_sign(POSITIVE)
        @test is_strict_sign(NEGATIVE)
        @test !is_strict_sign(NO_EFFECT)
        @test !is_strict_sign(NONNEGATIVE)
        @test !is_strict_sign(NONPOSITIVE)
        @test !is_strict_sign(INDETERMINATE)

        @test is_weak_sign(NONNEGATIVE)
        @test is_weak_sign(NONPOSITIVE)
        @test !is_weak_sign(NO_EFFECT)
        @test !is_weak_sign(POSITIVE)
        @test !is_weak_sign(NEGATIVE)
        @test !is_weak_sign(INDETERMINATE)

        @test is_definite_sign(NO_EFFECT)
        @test is_definite_sign(POSITIVE)
        @test is_definite_sign(NEGATIVE)
        @test !is_definite_sign(NONNEGATIVE)
        @test !is_definite_sign(NONPOSITIVE)
        @test !is_definite_sign(INDETERMINATE)

        @test weaken_sign(NO_EFFECT) === NO_EFFECT
        @test weaken_sign(POSITIVE) === NONNEGATIVE
        @test weaken_sign(NEGATIVE) === NONPOSITIVE
        @test weaken_sign(NONNEGATIVE) === NONNEGATIVE
        @test weaken_sign(NONPOSITIVE) === NONPOSITIVE
        @test weaken_sign(INDETERMINATE) === INDETERMINATE
        for a in S
            @test sign_leq(a, weaken_sign(a))
            @test weaken_sign(weaken_sign(a)) === weaken_sign(a)
        end
    end

    @testset "partial order and join-semilattice laws on all 6^3 triples" begin
        for a in S
            @test sign_leq(a, a)
            @test sign_leq(a, INDETERMINATE)
            @test sign_join(a, a) === a
            @test sign_join(a, INDETERMINATE) === INDETERMINATE
            for b in S
                @test sign_leq(a, b) == issubset(a, b)
                if sign_leq(a, b) && sign_leq(b, a)
                    @test a === b
                end
                @test sign_join(a, b) === sign_join(b, a)
                @test sign_leq(a, sign_join(a, b))
                @test sign_leq(b, sign_join(a, b))
                for c in S
                    if sign_leq(a, b) && sign_leq(b, c)
                        @test sign_leq(a, c)
                    end
                    if sign_leq(a, c) && sign_leq(b, c)
                        @test sign_leq(sign_join(a, b), c)
                    end
                    @test sign_join(sign_join(a, b), c) === sign_join(a, sign_join(b, c))
                end
            end
        end

        # Specific Hasse diagram and join spot checks
        @test sign_leq(NO_EFFECT, NONNEGATIVE)
        @test sign_leq(POSITIVE, NONNEGATIVE)
        @test !sign_leq(NEGATIVE, NONNEGATIVE)
        @test sign_leq(NO_EFFECT, NONPOSITIVE)
        @test sign_leq(NEGATIVE, NONPOSITIVE)
        @test !sign_leq(POSITIVE, NONPOSITIVE)
        @test !sign_leq(NONNEGATIVE, NONPOSITIVE)
        @test !sign_leq(NONPOSITIVE, NONNEGATIVE)

        @test sign_join(NO_EFFECT, POSITIVE) === NONNEGATIVE
        @test sign_join(NO_EFFECT, NEGATIVE) === NONPOSITIVE
        @test sign_join(NONNEGATIVE, NEGATIVE) === INDETERMINATE
        @test sign_join(POSITIVE, NEGATIVE) === INDETERMINATE
        @test sign_join(NONNEGATIVE, NONPOSITIVE) === INDETERMINATE
        @test sign_join(NO_EFFECT, POSITIVE, NONNEGATIVE) === NONNEGATIVE
    end

    @testset "commutative idempotent rig laws and monotonicity on all 6^3 triples" begin
        for a in S
            @test sign_mul(a, one(Polarity)) === a
            @test sign_add(a, zero(Polarity)) === a
            @test sign_mul(a, zero(Polarity)) === NO_EFFECT
            @test sign_add(a, a) === a
            @test -(-a) === a
            for b in S
                @test sign_mul(a, b) === a * b
                @test sign_add(a, b) === a + b
                @test sign_mul(a, b) === sign_mul(b, a)
                @test sign_add(a, b) === sign_add(b, a)
                for c in S
                    @test sign_mul(sign_mul(a, b), c) === sign_mul(a, sign_mul(b, c))
                    @test sign_add(sign_add(a, b), c) === sign_add(a, sign_add(b, c))
                    @test sign_mul(a, sign_add(b, c)) ===
                        sign_add(sign_mul(a, b), sign_mul(a, c))
                    @test sign_mul(a, sign_join(b, c)) ===
                        sign_join(sign_mul(a, b), sign_mul(a, c))
                end
            end
        end
        # Monotonicity of mul and add across all 6^4 quadruples
        for a in S, a2 in S, b in S, b2 in S
            if sign_leq(a, a2) && sign_leq(b, b2)
                @test sign_leq(sign_mul(a, b), sign_mul(a2, b2))
                @test sign_leq(sign_add(a, b), sign_add(a2, b2))
            end
        end

        # Specific weak-sign arithmetic spot checks
        @test sign_mul(NONNEGATIVE, NEGATIVE) === NONPOSITIVE
        @test sign_mul(NONPOSITIVE, NONPOSITIVE) === NONNEGATIVE
        @test sign_mul(NONNEGATIVE, POSITIVE) === NONNEGATIVE
        @test sign_mul(NONNEGATIVE, NONNEGATIVE) === NONNEGATIVE
        @test sign_mul(NONNEGATIVE, NONPOSITIVE) === NONPOSITIVE
        @test -NONNEGATIVE === NONPOSITIVE
        @test -NONPOSITIVE === NONNEGATIVE

        @test sign_add(NONNEGATIVE, POSITIVE) === POSITIVE
        @test sign_add(NONNEGATIVE, NONNEGATIVE) === NONNEGATIVE
        @test sign_add(NONNEGATIVE, NEGATIVE) === INDETERMINATE
        @test sign_add(NONPOSITIVE, NEGATIVE) === NEGATIVE
        @test sign_add(NONPOSITIVE, NONPOSITIVE) === NONPOSITIVE
        @test sign_add(NONPOSITIVE, POSITIVE) === INDETERMINATE
        @test sign_add(NONNEGATIVE, NONPOSITIVE) === INDETERMINATE
    end

    @testset "path and loop polarity, lax functoriality on 3-state kernels" begin
        @test path_polarity(Polarity[]) === POSITIVE
        @test path_polarity([NONNEGATIVE, NEGATIVE, NONPOSITIVE]) === NONNEGATIVE
        @test path_polarity([NONNEGATIVE, POSITIVE, NEGATIVE]) === NONPOSITIVE

        cld = causal_loop_diagram(
            [
                (:A, :B) => NONNEGATIVE,
                (:B, :C) => NEGATIVE,
                delayed((:C, :A) => POSITIVE),
            ]
        )
        @test path_polarity(cld, Symbol[]) === POSITIVE
        @test path_polarity(cld, [:A]) === POSITIVE
        @test path_polarity(cld, [:A, :B, :C]) === NONPOSITIVE
        @test_throws UnknownFactorError path_polarity(cld, [:A, :Missing])
        @test_throws ArgumentError path_polarity(cld, [:A, :C])

        loop = only(loops(cld))
        @test polarity(loop) === NONPOSITIVE
        @test loop_polarity(cld, [:A, :B, :C]) === NONPOSITIVE
        @test loop_polarity(cld, [:B, :C, :A]) === NONPOSITIVE
        @test !reinforcing(loop)
        @test !balancing(loop)
        @test occursin("weakly balancing", sprint(show, loop))
        summary = loop_summary(cld)
        @test summary.loops == 1
        @test summary.weak_balancing == 1
        @test summary.weak_reinforcing == 0
        @test summary.reinforcing == 0
        @test summary.balancing == 0
        @test summary.undetermined == 0
        @test summary.inactive == 0

        # Weakly reinforcing loop + Graphviz rendering + motif matching with NONNEGATIVE
        cld_weak_pos = causal_loop_diagram(
            [
                (:X, :Y) => NONNEGATIVE,
                (:Y, :X) => NONNEGATIVE,
            ]
        )
        lp = only(loops(cld_weak_pos))
        @test polarity(lp) === NONNEGATIVE
        @test occursin("weakly reinforcing", sprint(show, lp))
        @test loop_summary(cld_weak_pos).weak_reinforcing == 1

        dot = to_dot(cld)
        @test occursin("mediumseagreen", dot)
        @test occursin("0+", dot)

        # Motif matching along the 6-element subset order:
        # a NONNEGATIVE motif link matches NO_EFFECT, POSITIVE, and NONNEGATIVE,
        # but not NEGATIVE, NONPOSITIVE, or INDETERMINATE.
        m_nonneg = causal_loop_diagram([(:U, :V) => NONNEGATIVE])
        @test has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => NO_EFFECT]))
        @test has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => POSITIVE]))
        @test has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => NONNEGATIVE]))
        @test !has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => NEGATIVE]))
        @test !has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => NONPOSITIVE]))
        @test !has_motif(m_nonneg, causal_loop_diagram([(:A, :B) => INDETERMINATE]))

        # Lax functoriality witness on 3-state kernels:
        # two strictly POSITIVE kernels compose to NO_EFFECT, which is strictly below
        # weaken_sign(POSITIVE) * weaken_sign(POSITIVE) == NONNEGATIVE.
        X = FiniteAxis(:X, [:x1, :x2, :x3])
        Y = FiniteAxis(:Y, [:y1, :y2, :y3])
        Z = FiniteAxis(:Z, [:z1, :z2])
        k_xy = cpt(X, Y, [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 1.0 0.0])
        k_yz = cpt(Y, Z, [1.0 0.0; 1.0 0.0; 0.0 1.0])
        p_comp = polarity(compose_kernel(k_xy, k_yz), :X)
        w_prod = weaken_sign(polarity(k_xy, :X)) * weaken_sign(polarity(k_yz, :Y))
        @test p_comp === NO_EFFECT
        @test w_prod === NONNEGATIVE
        @test sign_leq(p_comp, w_prod)
        @test p_comp !== w_prod
    end

    @testset "ResilienceCore.SignPattern handles NONNEGATIVE and NONPOSITIVE" begin
        d = causal_loop_diagram(
            [
                (:A, :B) => NONNEGATIVE, (:B, :C) => NONPOSITIVE,
                (:C, :A) => POSITIVE,
            ]
        )
        sp = SignPattern(d)
        @test sp.unknown[factor_id(d, :B), factor_id(d, :A)]
        @test sp.unknown[factor_id(d, :C), factor_id(d, :B)]
        @test !sp.unknown[factor_id(d, :A), factor_id(d, :C)]
        @test sp.S[factor_id(d, :A), factor_id(d, :C)] == 1
        @test count(sp.unknown) == 2
        q = quasi_sign_stability(Xoshiro(7), d; samples = 500)
        @test 0.0 <= q.fraction <= 1.0
    end
end
