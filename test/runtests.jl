using Test
using CausalLoopDiagrams
using FiniteKernels

@testset "CausalLoopDiagrams" begin
    # Phase 1: Pure-Julia core (must run BEFORE BayesianNetworks or Catlab are loaded!)
    @testset "ADR 0009 pure-Julia core (zero ACSets/Catlab/BayesianNetworks loaded)" begin
        loaded = Set(String(k.name) for k in keys(Base.loaded_modules))
        @test !("ACSets" in loaded)
        @test !("Catlab" in loaded)
        @test !("GATlab" in loaded)
        @test !("BayesianNetworks" in loaded)
        @test !("DecisionAnalysis" in loaded)
        @test Base.get_extension(
            CausalLoopDiagrams,
            :CausalLoopDiagramsBayesianNetworksExt
        ) === nothing
        @test Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt) ===
            nothing
        @test Base.get_extension(
            CausalLoopDiagrams,
            :CausalLoopDiagramsDecisionAnalysisExt
        ) === nothing
    end

    include("test_polarity.jl")
    include("test_sign_poset6.jl")
    include("test_diagram.jl")
    include("test_loops.jl")
    include("test_morphisms.jl")
    include("test_motifs.jl")
    include("test_open_emergent.jl")
    include("test_graphics.jl")
    include("test_resilience.jl")
    include("test_decision.jl")
    include("test_ranked.jl")
    include("test_errors.jl")
    include("test_docstrings.jl")
    include("test_aqua.jl")
    include("test_jet.jl")

    # Phase 2: CausalLoopDiagramsBayesianNetworksExt (still zero Catlab loaded)
    @eval using BayesianNetworks
    @testset "CausalLoopDiagramsBayesianNetworksExt" begin
        @test Base.get_extension(
            CausalLoopDiagrams,
            :CausalLoopDiagramsBayesianNetworksExt
        ) !== nothing
        @test Base.get_extension(CausalLoopDiagrams, :CausalLoopDiagramsCatlabExt) ===
            nothing
        include("test_extraction.jl")
    end

    # Phase 3: CausalLoopDiagramsCatlabExt
    @eval import Catlab
    include("test_catlab_ext.jl")
end
