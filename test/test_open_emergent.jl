# Bridge 6: OpenCausalLoopDiagram, refine_variable, Baez–Chaudhuri emergent feedback
# homology, ResilienceCore provenance, and ADR 0009 compliant Catlab weak extension.

using ResilienceCore: ResilienceCore

@testset "open diagrams, refinement, and emergent feedback homology" begin
    @testset "ADR 0009 compliance: Catlab is a weakdep, never in [deps]" begin
        proj = Base.parsed_toml(joinpath(@__DIR__, "..", "Project.toml"))
        @test !haskey(proj["deps"], "Catlab")
        @test haskey(proj["weakdeps"], "Catlab")
        @test proj["extensions"]["CausalLoopDiagramsCatlabExt"] == "Catlab"
        # Before `import Catlab` is executed below, the extension is not loaded.
        @test Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt) ===
              nothing
        d = open_cld(causal_loop_diagram([(:A, :B) => POSITIVE]); inputs=[:A],
                     outputs=[:B])
        d2 = open_cld(causal_loop_diagram([(:B, :C) => NEGATIVE]); inputs=[:B],
                      outputs=[:C])
        @test_throws ArgumentError compose_open_catlab(d, d2)
        @test_throws ArgumentError glue_open_catlab(d, d2; along=[:B])
        @test_throws ArgumentError otimes_open_catlab(d, d2)
    end

    @testset "OpenCausalLoopDiagram construction, validation, and accessors" begin
        cld = causal_loop_diagram([(:X, :M) => POSITIVE, (:M, :Y) => NEGATIVE])
        o = open_cld(cld; inputs=[:X], outputs=[:Y])
        @test o isa OpenCausalLoopDiagram
        @test apex(o) === cld
        @test inputs(o) == [:X]
        @test outputs(o) == [:Y]
        @test interface_variables(o) == [:X, :Y]
        @test o == open_cld(cld, [:X], [:Y])
        @test occursin("OpenCausalLoopDiagram", sprint(show, o))
        @test occursin("inputs:", sprint(show, MIME"text/plain"(), o))
        # Repeated outputs are allowed (implicit fan-out), duplicate inputs are rejected.
        fanout = open_cld(cld; inputs=[:X], outputs=[:Y, :Y])
        @test outputs(fanout) == [:Y, :Y]
        @test interface_variables(fanout) == [:X, :Y]
        @test_throws UnknownFactorError open_cld(cld; inputs=[:Missing])
        @test_throws UnknownFactorError open_cld(cld; outputs=[:Missing])
        @test_throws ArgumentError open_cld(cld; inputs=[:X, :X])
    end

    @testset "Catlab-free open composition, gluing, and tensor" begin
        a = open_cld(causal_loop_diagram([(:X, :Y) => POSITIVE]); inputs=[:X],
                     outputs=[:Y])
        b = open_cld(causal_loop_diagram([(:Y, :Z) => NEGATIVE]); inputs=[:Y],
                     outputs=[:Z])
        ab = compose_open(a, b)
        @test inputs(ab) == [:X]
        @test outputs(ab) == [:Z]
        @test factor_names(apex(ab)) == [:X, :Y, :Z]
        @test nlinks(apex(ab)) == 2
        @test path_polarity(apex(ab), [:X, :Y, :Z]) === NEGATIVE

        # Mismatched sequential interface throws ArgumentError
        c = open_cld(causal_loop_diagram([(:W, :Z) => POSITIVE]); inputs=[:W],
                     outputs=[:Z])
        @test_throws ArgumentError compose_open(a, c)

        # Renaming glue (`:Y => :W`) aligns differing port names
        ac = glue_open(a, c; along=[:Y => :W])
        @test inputs(ac) == [:X]
        @test outputs(ac) == [:Z]
        @test factor_names(apex(ac)) == [:X, :Y, :Z]
        @test link_polarity(apex(ac), :Y, :Z) === POSITIVE

        # Mutual feedback closure along `[:X, :Y]`
        fb_b = open_cld(causal_loop_diagram([delayed((:Y, :X) => NEGATIVE)]); inputs=[:Y],
                        outputs=[:X])
        closed = compose_open(a, fb_b; shared=[:X, :Y])
        @test isempty(inputs(closed))
        @test isempty(outputs(closed))
        @test nfactors(apex(closed)) == 2
        @test nlinks(apex(closed)) == 2
        @test balancing(only(loops(apex(closed))))

        # Shared common input gluing
        u1 = open_cld(causal_loop_diagram([(:U, :P) => POSITIVE]); inputs=[:U],
                      outputs=[:P])
        u2 = open_cld(causal_loop_diagram([(:U, :Q) => NEGATIVE]); inputs=[:U],
                      outputs=[:Q])
        fork = glue_open(u1, u2; along=[:U])
        @test inputs(fork) == [:U]
        @test outputs(fork) == [:P, :Q]
        @test nfactors(apex(fork)) == 3
        @test nlinks(apex(fork)) == 2

        # Disjoint tensor product
        p1 = open_cld(causal_loop_diagram([(:A, :B) => POSITIVE]); inputs=[:A],
                      outputs=[:B])
        p2 = open_cld(causal_loop_diagram([(:C, :D) => NEGATIVE]); inputs=[:C],
                      outputs=[:D])
        t = otimes_open(p1, p2)
        @test inputs(t) == [:A, :C]
        @test outputs(t) == [:B, :D]
        @test nfactors(apex(t)) == 4
        @test nlinks(apex(t)) == 2
        # Overlapping names rejected by otimes_open
        @test_throws ArgumentError otimes_open(a, b)
        # Unglued name clash rejected by compose_open
        clash = open_cld(causal_loop_diagram([(:Y, :X) => POSITIVE]); inputs=[:Y],
                         outputs=[:X])
        @test_throws ArgumentError compose_open(a, clash; shared=[:Y])
    end

    @testset "refine_variable: refining morphism aligned with CBN.substitute" begin
        coarse = causal_loop_diagram([(:Rain, :Soil) => POSITIVE,
                                      delayed((:Soil, :Crop) => POSITIVE),
                                      (:Crop, :Yield) => POSITIVE])
        sub = open_cld(causal_loop_diagram([(:Moisture, :Nutrients) => POSITIVE,
                                            (:Nutrients, :RootUptake) => POSITIVE]);
                       inputs=[:Moisture], outputs=[:RootUptake])
        refined = refine_variable(coarse, :Soil, sub)
        @test refined == refine_variable(coarse, :Soil => sub)
        @test !has_factor(refined, :Soil)
        @test factor_names(refined) ==
              [:Rain, :Moisture, :Nutrients, :RootUptake, :Crop, :Yield]
        @test link_polarity(refined, :Rain, :Moisture) === POSITIVE
        @test !link_delay(refined, :Rain, :Moisture)
        @test link_polarity(refined, :RootUptake, :Crop) === POSITIVE
        @test link_delay(refined, :RootUptake, :Crop)
        @test path_polarity(refined,
                            [:Rain, :Moisture, :Nutrients, :RootUptake, :Crop,
                             :Yield]) === POSITIVE

        # Multi-port refinement with explicit in_map / out_map
        host = causal_loop_diagram([(:U1, :Mid) => POSITIVE, (:U2, :Mid) => NEGATIVE,
                                    (:Mid, :Y1) => POSITIVE, (:Mid, :Y2) => NEGATIVE])
        sub2 = open_cld(causal_loop_diagram([(:I1, :O1) => POSITIVE,
                                             (:I2, :O2) => POSITIVE]);
                        inputs=[:I1, :I2], outputs=[:O1, :O2])
        ref2 = refine_variable(host, :Mid, sub2;
                               in_map=Dict(:U1 => :I1, :U2 => :I2),
                               out_map=Dict(:Y1 => :O1, :Y2 => :O2))
        @test has_link(ref2, :U1, :I1) && !has_link(ref2, :U1, :I2)
        @test has_link(ref2, :U2, :I2) && !has_link(ref2, :U2, :I1)
        @test has_link(ref2, :O1, :Y1) && !has_link(ref2, :O2, :Y1)
        @test has_link(ref2, :O2, :Y2) && !has_link(ref2, :O1, :Y2)

        # Self-link refinement turns self-loop into multi-factor feedback loop
        self_bal = causal_loop_diagram([delayed((:Pop, :Pop) => NEGATIVE)])
        stages = open_cld(causal_loop_diagram([(:Juvenile, :Adult) => POSITIVE]);
                          inputs=[:Juvenile], outputs=[:Adult])
        ref_loop = refine_variable(self_bal, :Pop, stages)
        lp = only(loops(ref_loop))
        @test lp.factors == [:Juvenile, :Adult]
        @test balancing(lp)
        @test is_delayed(lp)
        # Coarsening back recovers the balancing self-link polarity on :Pop
        back = coarsen(ref_loop, Dict(:Juvenile => :Pop, :Adult => :Pop))
        @test has_link(back, :Pop, :Pop)

        # Validation errors
        @test_throws UnknownFactorError refine_variable(coarse, :NoSuch, sub)
        empty_in = open_cld(causal_loop_diagram([(:S1, :S2) => POSITIVE]);
                            inputs=Symbol[], outputs=[:S2])
        @test_throws ArgumentError refine_variable(coarse, :Soil, empty_in)
        clashing = open_cld(causal_loop_diagram([(:Rain, :S2) => POSITIVE]);
                            inputs=[:Rain], outputs=[:S2])
        @test_throws ArgumentError refine_variable(coarse, :Soil, clashing)
        @test_throws ArgumentError refine_variable(host, :Mid, sub2;
                                                   in_map=Dict(:U1 => :O1))
    end

    @testset "Baez–Chaudhuri emergent feedback homology and Betti numbers" begin
        # First Betti number β₁ = |E| - |V| + c
        @test betti1(CausalLoopDiagram()) == 0
        @test betti1(causal_loop_diagram(LinkSpec[]; factors=[:A, :B, :C])) == 0
        @test betti1(causal_loop_diagram([(:A, :B) => POSITIVE, (:B, :C) => NEGATIVE])) == 0
        @test betti1(causal_loop_diagram([(:A, :A) => POSITIVE])) == 1
        @test betti1(causal_loop_diagram([(:A, :B) => POSITIVE, (:B, :A) => NEGATIVE])) == 1
        @test betti1(causal_loop_diagram([(:A, :B) => POSITIVE, (:A, :B) => NEGATIVE])) == 1
        # Two disconnected cycles => β₁ = 2
        two_cyc = causal_loop_diagram([(:A, :B) => POSITIVE, (:B, :A) => NEGATIVE,
                                       (:P, :Q) => POSITIVE, (:Q, :P) => POSITIVE])
        @test betti1(two_cyc) == 2

        # Coupling two acyclic subsystems creates 1 emergent balancing loop (Δβ₁ = 1)
        subA = open_cld(causal_loop_diagram([(:Prey, :Predator) => POSITIVE]);
                        inputs=[:Prey], outputs=[:Predator])
        subB = open_cld(causal_loop_diagram([delayed((:Predator, :Prey) => NEGATIVE)]);
                        inputs=[:Predator], outputs=[:Prey])
        coupled = compose_open(subA, subB; shared=[:Prey, :Predator])
        rep = emergent_feedback_homology(coupled, subA, subB)
        @test rep isa EmergentFeedbackReport
        @test rep.betti1_composite == 1
        @test rep.betti1_components == [0, 0]
        @test rep.betti1_interface_overlap == 0
        @test rep.emergent_betti1 == 1
        @test length(rep.total_loops) == 1
        @test isempty(rep.component_loops)
        @test length(rep.emergent_loops) == 1
        @test isempty(rep.reinforcing_emergent)
        @test length(rep.balancing_emergent) == 1
        @test isempty(rep.ambiguous_emergent)
        @test emergent_loops(coupled, subA, subB) == rep.emergent_loops
        @test occursin("Δβ₁ = 1", sprint(show, MIME"text/plain"(), rep))
        @test occursin("emergent_betti1=1", sprint(show, rep))

        # Coupling two acyclic subsystems to form an emergent reinforcing loop
        rA = open_cld(causal_loop_diagram([(:Inoculum, :Disease) => POSITIVE]);
                      inputs=[:Inoculum], outputs=[:Disease])
        rB = open_cld(causal_loop_diagram([delayed((:Disease, :Inoculum) => POSITIVE)]);
                      inputs=[:Disease], outputs=[:Inoculum])
        rComp = compose_open(rA, rB; shared=[:Inoculum, :Disease])
        rRep = emergent_feedback_homology(rComp, rA, rB)
        @test rRep.emergent_betti1 == 1
        @test length(rRep.reinforcing_emergent) == 1
        @test isempty(rRep.balancing_emergent)

        # Emergent weak/ambiguous loop classified in ambiguous_emergent
        wA = open_cld(causal_loop_diagram([(:A, :B) => NONNEGATIVE]); inputs=[:A],
                      outputs=[:B])
        wB = open_cld(causal_loop_diagram([(:B, :A) => NEGATIVE]); inputs=[:B],
                      outputs=[:A])
        wComp = compose_open(wA, wB; shared=[:A, :B])
        wRep = emergent_feedback_homology(wComp, wA, wB)
        @test wRep.emergent_betti1 == 1
        @test length(wRep.ambiguous_emergent) == 1
        @test polarity(only(wRep.ambiguous_emergent)) === NONPOSITIVE

        # Sequential acyclic composition has Δβ₁ = 0 and no emergent loops
        sA = open_cld(causal_loop_diagram([(:X, :Y) => POSITIVE]); inputs=[:X],
                      outputs=[:Y])
        sB = open_cld(causal_loop_diagram([(:Y, :Z) => NEGATIVE]); inputs=[:Y],
                      outputs=[:Z])
        sComp = compose_open(sA, sB)
        sRep = emergent_feedback_homology(sComp, sA, sB)
        @test sRep.emergent_betti1 == 0
        @test isempty(sRep.emergent_loops)

        # Disjoint union preserves component loops with zero emergent feedback
        cyc = open_cld(causal_loop_diagram([(:X, :Y) => POSITIVE, (:Y, :X) => NEGATIVE]);
                       inputs=[:X], outputs=[:Y])
        dag = open_cld(causal_loop_diagram([(:P, :Q) => POSITIVE]); inputs=[:P],
                       outputs=[:Q])
        ten = otimes_open(cyc, dag)
        tRep = emergent_feedback_homology(ten, cyc, dag)
        @test tRep.betti1_composite == 1
        @test tRep.betti1_components == [1, 0]
        @test tRep.betti1_interface_overlap == 0
        @test tRep.emergent_betti1 == 0
        @test length(tRep.component_loops) == 1
        @test isempty(tRep.emergent_loops)

        # Overlapping subdiagrams sharing an internal cycle: Mayer–Vietoris overlap == 1
        full = causal_loop_diagram([(:X, :Y) => POSITIVE, (:Y, :X) => NEGATIVE,
                                    (:Y, :Z) => POSITIVE, (:Z, :X) => POSITIVE])
        part1 = causal_loop_diagram([(:X, :Y) => POSITIVE, (:Y, :X) => NEGATIVE,
                                     (:Y, :Z) => POSITIVE])
        part2 = causal_loop_diagram([(:X, :Y) => POSITIVE, (:Y, :X) => NEGATIVE,
                                     (:Z, :X) => POSITIVE])
        ovRep = emergent_feedback_homology(full, part1, part2)
        @test ovRep.betti1_composite == 2
        @test ovRep.betti1_components == [1, 1]
        @test ovRep.betti1_interface_overlap == 1
        @test ovRep.emergent_betti1 == 1
        @test length(ovRep.component_loops) == 1
        @test length(ovRep.emergent_loops) == 1
        @test only(ovRep.emergent_loops).factors == [:X, :Y, :Z]

        # Three-component emergent cycle
        c1 = causal_loop_diagram([(:A, :B) => POSITIVE])
        c2 = causal_loop_diagram([(:B, :C) => NEGATIVE])
        c3 = causal_loop_diagram([(:C, :A) => NEGATIVE])
        tri = causal_loop_diagram([(:A, :B) => POSITIVE, (:B, :C) => NEGATIVE,
                                   (:C, :A) => NEGATIVE])
        triRep = emergent_feedback_homology(tri, [c1, c2, c3])
        @test triRep.betti1_composite == 1
        @test triRep.betti1_components == [0, 0, 0]
        @test triRep.betti1_interface_overlap == 0
        @test triRep.emergent_betti1 == 1
        @test length(triRep.reinforcing_emergent) == 1
    end

    @testset "ResilienceCore provenance for OpenCausalLoopDiagram and EmergentFeedbackReport" begin
        subA = open_cld(causal_loop_diagram([(:Prey, :Pred) => POSITIVE]); inputs=[:Prey],
                        outputs=[:Pred])
        subB = open_cld(causal_loop_diagram([(:Pred, :Prey) => NEGATIVE]); inputs=[:Pred],
                        outputs=[:Prey])
        comp = compose_open(subA, subB; shared=[:Prey, :Pred])
        rep = emergent_feedback_homology(comp, subA, subB)

        ev_o = ResilienceCore.derivation_events(comp)
        @test length(ev_o) == 1
        @test ev_o[1].kind === :open_causal_loop_diagram
        @test ev_o[1].witness[:betti1] == 1
        led_o = ResilienceCore.derivation_ledger(comp; model_name=:predator_prey_open)
        @test led_o.model_name === :predator_prey_open
        @test occursin("predator_prey_open", ResilienceCore.ledger_markdown(led_o))

        ev_r = ResilienceCore.derivation_events(rep)
        @test length(ev_r) == 1
        @test ev_r[1].kind === :emergent_feedback_homology
        @test ev_r[1].witness[:emergent_betti1] == 1
        @test ev_r[1].witness[:balancing_emergent] == 1
        led_r = ResilienceCore.derivation_ledger(rep; model_name=:predator_prey_homology)
        @test led_r.model_name === :predator_prey_homology
        @test occursin("predator_prey_homology", ResilienceCore.ledger_markdown(led_r))
    end

    @testset "CausalLoopDiagramsCatlabExt: Catlab pushout, coproduct, and homology agreement" begin
        @eval import Catlab
        @test Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt) !==
              nothing

        # Sequential composition via Catlab pushout + Catlab.compose
        a = open_cld(causal_loop_diagram([(:X, :Y) => POSITIVE]); inputs=[:X],
                     outputs=[:Y])
        b = open_cld(causal_loop_diagram([(:Y, :Z) => NEGATIVE]); inputs=[:Y],
                     outputs=[:Z])
        comp_cat, cocone = compose_open_catlab(a, b)
        comp_core = compose_open(a, b)
        @test Catlab.apex(comp_cat) == apex(comp_core)
        @test inputs(comp_cat) == inputs(comp_core) == [:X]
        @test outputs(comp_cat) == outputs(comp_core) == [:Z]
        @test Catlab.compose(a, b) == comp_cat

        # Verify naturality and pushout commutativity on the Catlab cocone
        @test Catlab.CategoricalAlgebra.is_natural(cocone.span_left)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.span_right)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(cocone.right_leg)
        cat = Catlab.CategoricalAlgebra.infer_acset_cat(apex(a))
        lhs = Catlab.CategoricalAlgebra.force(Catlab.CategoricalAlgebra.compose[cat](cocone.span_left,
                                                                                     cocone.left_leg))
        rhs = Catlab.CategoricalAlgebra.force(Catlab.CategoricalAlgebra.compose[cat](cocone.span_right,
                                                                                     cocone.right_leg))
        @test lhs == rhs
        @test collect(lhs[:Factor]) == collect(rhs[:Factor])

        # Feedback coupling via Catlab pushout (`glue_open_catlab`) and homology agreement
        subA = open_cld(causal_loop_diagram([(:Prey, :Predator) => POSITIVE]);
                        inputs=[:Prey], outputs=[:Predator])
        subB = open_cld(causal_loop_diagram([delayed((:Predator, :Prey) => NEGATIVE)]);
                        inputs=[:Predator], outputs=[:Prey])
        fb_cat, fb_cocone = glue_open_catlab(subA, subB; along=[:Prey, :Predator])
        fb_core = compose_open(subA, subB; shared=[:Prey, :Predator])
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
        c = open_cld(causal_loop_diagram([(:W, :Z) => POSITIVE]); inputs=[:W],
                     outputs=[:Z])
        ren_cat, ren_cocone = glue_open_catlab(a, c; along=[:Y => :W])
        ren_core = glue_open(a, c; along=[:Y => :W])
        @test factor_names(apex(ren_cat)) == factor_names(apex(ren_core))
        @test polarity_matrix(apex(ren_cat)) == polarity_matrix(apex(ren_core))
        @test Catlab.CategoricalAlgebra.is_natural(ren_cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(ren_cocone.right_leg)

        # Coproduct via Catlab.otimes and otimes_open_catlab
        p1 = open_cld(causal_loop_diagram([(:A, :B) => POSITIVE]); inputs=[:A],
                      outputs=[:B])
        p2 = open_cld(causal_loop_diagram([(:C, :D) => NEGATIVE]); inputs=[:C],
                      outputs=[:D])
        t_cat, t_cocone = otimes_open_catlab(p1, p2)
        t_core = otimes_open(p1, p2)
        @test Catlab.otimes(p1, p2) == t_cat
        @test factor_names(apex(t_cat)) == factor_names(apex(t_core))
        @test polarity_matrix(apex(t_cat)) == polarity_matrix(apex(t_core))
        @test inputs(t_cat) == [:A, :C]
        @test outputs(t_cat) == [:B, :D]
        @test Catlab.CategoricalAlgebra.is_natural(t_cocone.left_leg)
        @test Catlab.CategoricalAlgebra.is_natural(t_cocone.right_leg)
    end
end
