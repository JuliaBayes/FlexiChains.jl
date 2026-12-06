module FCSerialiseTests

using FlexiChains:
    FlexiChains, FlexiChain, FlexiSummary, VNChain, Parameter, Extra, summarystats
using JLD2: jldsave, load
using Serialization: serialize, deserialize
using Test

function test_isequal_and_same_keys(
    cs1::Union{FlexiChain,FlexiSummary},
    cs2::Union{FlexiChain,FlexiSummary},
)
    @test isequal(cs1, cs2)
    # Check that ordering of keys is the same, because isequal() on FlexiChain/FlexiSummary
    # doesn't check that (because OrderedDict equality doesn't check order).
    return @test collect(keys(cs1)) == collect(keys(cs2))
end

@testset verbose = true "serialise.jl" begin
    @info "Testing serialise.jl"

    d = Dict(Parameter(:a) => 1, Parameter(:b) => [2.0, 3.0], Extra(:lp) => -1.5)
    chain = FlexiChain{Symbol}(10, 2, fill(d, 10, 2))

    @testset "Serialization.jl" begin
        @testset "FlexiChain" begin
            fname = Base.Filesystem.tempname()
            serialize(fname, chain)
            chain2 = deserialize(fname)
            test_isequal_and_same_keys(chain, chain2)
        end

        @testset "FlexiSummary" begin
            fs = summarystats(chain)
            fname = Base.Filesystem.tempname()
            serialize(fname, fs)
            fs2 = deserialize(fname)
            test_isequal_and_same_keys(fs, fs2)
        end
    end

    # https://github.com/JuliaIO/JLD2.jl/issues/751
    jld2_broken = VERSION >= v"1.14-"

    @testset "JLD2.jl" begin
        @testset "FlexiChain" begin
            fname = Base.Filesystem.tempname() * ".jld2"
            jldsave(fname; chain)
            if jld2_broken
                @test_broken load(fname, "chain") isa FlexiChain
            else
                chain2 = load(fname, "chain")
                test_isequal_and_same_keys(chain, chain2)
            end
        end

        @testset "FlexiSummary" begin
            fs = summarystats(chain)
            fname = Base.Filesystem.tempname() * ".jld2"
            jldsave(fname; fs)
            if jld2_broken
                @test_broken load(fname, "fs") isa FlexiSummary
            else
                fs2 = load(fname, "fs")
                test_isequal_and_same_keys(fs, fs2)
            end
        end
    end
end

end
