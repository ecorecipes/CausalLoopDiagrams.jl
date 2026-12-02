# CausalLoopDiagramsCatlabExt: SchCausalLoop, to_acset / from_acset round-trips,
# genuine Catlab ACSet pushout, coproduct, and emergent feedback homology agreement.

@testset "CausalLoopDiagramsCatlabExt: ACSet bridge, pushout, coproduct, and homology" begin
    ext = Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt)
    @test ext !== nothing

    @testset "causal_loop_schema, to_acset, and from_acset round-trip" begin
        sch = causal_loop_schema()
        @test sch === ext.SchCausalLoop
        @test :Factor in sch.obs
        @test :Link in sch.obs

        # Preserves factor order, parallel links, self-links, polarities, and delays
        cld = causal_loop_diagram(
            [
                (:A, :B) => POSITIVE,
                delayed((:A, :B) => NEGATIVE),
                (:B, :B) => NONNEGATIVE,
                delayed((:B, :A) => INDETERMINATE),
            ];
            factors = [:Isolated, :A, :B]
        )
        ac = to_acset(cld)
        @test ac isa ext.CausalLoopACSet
        @test nfactors(ac) == nfactors(cld) == 3
        @test nlinks(ac) == nlinks(cld) == 4
        @test factor_names(ac) == factor_names(cld) == [:Isolated, :A, :B]
        @test link_table(ac) == link_table(cld)
        roundtrip = from_acset(ac)
        @test roundtrip isa CausalLoopDiagram
        @test roundtrip == cld
    end

    @testset "Catlab pushout, coproduct, and homology agreement" begin
        # Sequential composition via Catlab pushout + Catlab.compose
        a = open_cld(
            causal_loop_diagram([(:X, :Y) => POSITIVE]); inputs = [:X],
            outputs = [:Y]
        )
        b = open_cld(
            causal_loop_diagram([(:Y, :Z) => NEGATIVE]); inputs = [:Y],
            outputs = [:Z]
        )
        comp_cat, cocone = compose_open_catlab(a, b)
        comp_core = compose_open(a, b)
        @test Catlab.apex(comp_cat) == apex(comp_core)
        @test input_variables(comp_cat) == input_variables(comp_core) == [:X]
        @test outputs(comp_cat) == outputs(comp_core) == [:Z]
        @test Catlab.compose(a, b) == comp_cat

        # Verify naturality and pushout commutativity on the Catlab cocone
        @test Catlab.CategoricalAlgebra.is_natural(cocone.span_left)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.span_right)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.right_leg)
        cat = Catlab.CategoricalAlgebra.infer_acset_cat(cocone.interface)
        lhs = Catlab.CategoricalAlgebra.force(
            Catlab.CategoricalAlgebra.compose[cat](
                cocone.span_left,
                cocone.left_leg
            )
        )
        rhs = Catlab.CategoricalAlgebra.force(
            Catlab.CategoricalAlgebra.compose[cat](
                cocone.span_right,
                cocone.right_leg
            )
        )
        @test lhs == rhs
        @test collect(lhs[:Factor]) == collect(rhs[:Factor])

        # Feedback coupling via Catlab pushout (`glue_open_catlab`) and homology agreement
        subA = open_cld(
            causal_loop_diagram([(:Prey, :Predator) => POSITIVE]);
            inputs = [:Prey], outputs = [:Predator]
        )
        subB = open_cld(
            causal_loop_diagram([delayed((:Predator, :Prey) => NEGATIVE)]);
            inputs = [:Predator], outputs = [:Prey]
        )
        fb_cat, fb_cocone = glue_open_catlab(subA, subB; along = [:Prey, :Predator])
        fb_core = compose_open(subA, subB; shared = [:Prey, :Predator])
        @test nfactors(apex(fb_cat)) == nfactors(apex(fb_core)) == 2
        @test nlinks(apex(fb_cat)) == nlinks(apex(fb_core)) == 2
        @test nfactors(fb_cocone.interface) == 2
        @test nlinks(fb_cocone.interface) == 0
        rep_cat = emergent_feedback_homology(fb_cat, subA, subB)
        rep_core = emergent_feedback_homology(fb_core, subA, subB)
        @test rep_cat.emergent_betti1 == rep_core.emergent_betti1 == 1
        @test rep_cat.betti1_composite == rep_core.betti1_composite == 1
        @test length(rep_cat.balancing_emergent) == 1
        @test only(rep_cat.emergent_loops).factors == only(rep_core.emergent_loops).factors

        # Renaming glue via Catlab pushout
        c = open_cld(
            causal_loop_diagram([(:W, :Z) => POSITIVE]); inputs = [:W],
            outputs = [:Z]
        )
        ren_cat, ren_cocone = glue_open_catlab(a, c; along = [:Y => :W])
        ren_core = glue_open(a, c; along = [:Y => :W])
        @test factor_names(apex(ren_cat)) == factor_names(apex(ren_core))
        @test polarity_matrix(apex(ren_cat)) == polarity_matrix(apex(ren_core))
        @test Catlab.CategoricalAlgebra.is_natural(ren_cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(ren_cocone.right_leg)

        # Coproduct via Catlab.otimes and otimes_open_catlab
        p1 = open_cld(
            causal_loop_diagram([(:A, :B) => POSITIVE]); inputs = [:A],
            outputs = [:B]
        )
        p2 = open_cld(
            causal_loop_diagram([(:C, :D) => NEGATIVE]); inputs = [:C],
            outputs = [:D]
        )
        t_cat, t_cocone = otimes_open_catlab(p1, p2)
        t_core = otimes_open(p1, p2)
        @test Catlab.otimes(p1, p2) == t_cat
        @test factor_names(apex(t_cat)) == factor_names(apex(t_core))
        @test polarity_matrix(apex(t_cat)) == polarity_matrix(apex(t_core))
        @test input_variables(t_cat) == [:A, :C]
        @test outputs(t_cat) == [:B, :D]
        @test Catlab.CategoricalAlgebra.is_natural(t_cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(t_cocone.right_leg)
    end
end
