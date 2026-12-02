using JET
using CausalLoopDiagrams
using Test

@testset "JET static analysis" begin
    JET.test_package(CausalLoopDiagrams; target_modules = (CausalLoopDiagrams,), toplevel_logger = nothing)
end
