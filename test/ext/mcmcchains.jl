module FlexiChainsMCMCChainsExtTests

using Distributions: LKJCholesky
using FlexiChains: FlexiChains, FlexiChain, VarName, @vn, Parameter, Extra, ParameterOrExtra
using MCMCChains: MCMCChains
using Random: Xoshiro
using Test

"""
Build a `FlexiChain{VarName}` with a scalar `x`, a vector `y`, and a Cholesky-valued `z`,
plus some extras.
"""
function _make_vn_chain(rng, n_iters, n_chains)
    dist = LKJCholesky(3, 2.0)
    data = Dict{ParameterOrExtra{<:VarName},Matrix}(
        Parameter(@vn(x)) => randn(rng, n_iters, n_chains),
        Parameter(@vn(y)) => [randn(rng, 3) for _ in 1:n_iters, _ in 1:n_chains],
        Parameter(@vn(z)) => [rand(rng, dist) for _ in 1:n_iters, _ in 1:n_chains],
        Extra(:logjoint) => randn(rng, n_iters, n_chains),
    )
    return FlexiChain{VarName}(n_iters, n_chains, data)
end

"""
Build an `MCMCChains.Chains` with two parameters (`m`, `s`) and two internals (`lp`,
`logprior`), with start/stop times and sampler state stored in `info`, mimicking what Turing
produces.
"""
function _make_mcmcchains(rng, n_iters, n_chains; discard_initial=0, thinning=1)
    param_names = [:m, :s]
    internal_names = [:lp, :logprior]
    nms = vcat(param_names, internal_names)
    vals = randn(rng, n_iters, length(nms), n_chains)
    start_time = rand(rng, n_chains)
    stop_time = start_time .+ rand(rng, n_chains)
    info = (
        start_time=start_time,
        stop_time=stop_time,
        samplerstate=_make_sampler_state(n_chains),
    )
    return MCMCChains.Chains(
        vals,
        nms,
        (parameters=param_names, internals=internal_names);
        info=info,
        start=discard_initial + 1,
        thin=thinning,
    )
end

_make_sampler_state(n_chains) = [(; x="state_$i") for i in 1:n_chains]

@testset "FlexiChainsMCMCChainsExt" begin
    @testset "FlexiChain{VarName} -> MCMCChains" begin
        flexic = _make_vn_chain(Xoshiro(468), 20, 1)
        new_mcmcc = MCMCChains.Chains(flexic)

        @testset "iteration indices" begin
            @test FlexiChains.iter_indices(flexic) == range(new_mcmcc)
        end

        @testset "sampling time is preserved" begin
            flexic_with_time =
                FlexiChain{VarName}(20, 1, flexic._data; sampling_time=[3.14])
            mc = MCMCChains.Chains(flexic_with_time)
            @test hasproperty(mc.info, :start_time)
            @test hasproperty(mc.info, :stop_time)
            durations = mc.info.stop_time .- mc.info.start_time
            @test durations ≈ FlexiChains.sampling_time(flexic_with_time)
        end

        @testset "sampler state is preserved" begin
            flexic_with_state =
                FlexiChain{VarName}(20, 1, flexic._data; last_sampler_state=["some_state"])
            mc = MCMCChains.Chains(flexic_with_state)
            @test hasproperty(mc.info, :samplerstate)
            @test mc.info.samplerstate == FlexiChains.last_sampler_state(flexic_with_state)
        end
    end

    @testset "FlexiChain{Symbol} -> MCMCChains" begin
        # Mostly to test that it works; the VarName test above is responsible for checking
        # all the other fields.
        niters, nchains, nparams = 10, 3, 5
        rand_array() = rand(nparams)
        dict_of_arrays = Dict{ParameterOrExtra{Symbol},Matrix}(
            Parameter(:params) => [rand_array() for _ in 1:niters, _ in 1:nchains],
            Extra(:lp) => rand(niters, nchains),
        )
        chn = FlexiChain{Symbol}(niters, nchains, dict_of_arrays)
        @test size(chn[:params, stack=true]) == (niters, nchains, nparams)

        mc = MCMCChains.Chains(chn)
        mc_params = MCMCChains.get_sections(mc, :parameters)
        @test :lp in keys(mc)
        for i in 1:nparams
            @test Symbol("params[$i]") in keys(mc_params)
        end
        # MCMCChains is niters x nparams x nchains
        @test permutedims(mc_params.value.data, (1, 3, 2)) == chn[:params, stack=true]
        @test mc[:lp] == chn[:lp]
    end

    @testset "MCMCChains -> FlexiChain (from_mcmcchains)" begin
        @testset "single chain (no key_spec)" begin
            chn = _make_mcmcchains(Xoshiro(123), 100, 1)
            fc = FlexiChains.from_mcmcchains(chn)

            @test fc isa FlexiChain{Symbol}
            @test size(fc) == (size(chn, 1), size(chn, 3))

            # Key names & grouping (order matters)
            @test collect(FlexiChains.parameters(fc)) == collect(names(chn, :parameters))
            @test collect(FlexiChains.extras(fc)) ==
                  [Extra(n) for n in names(chn, :internals)]
            # Data
            for name in names(chn)
                k = name in names(chn, :parameters) ? Parameter(name) : Extra(name)
                @test fc[k] == chn[:, name, :].data
            end
            # Iteration indices
            @test collect(FlexiChains.iter_indices(fc)) == collect(range(chn))
            # Sampling time
            expected_time = chn.info.stop_time .- chn.info.start_time
            @test collect(FlexiChains.sampling_time(fc)) ≈ expected_time
            # Sampler state
            @test collect(FlexiChains.last_sampler_state(fc)) == _make_sampler_state(1)
        end

        @testset "multiple chains (no key_spec)" begin
            ni, nc = 100, 3
            chn = _make_mcmcchains(Xoshiro(456), ni, nc)
            fc = FlexiChains.from_mcmcchains(chn)
            @test size(fc) == (ni, nc)
            for name in names(chn, :parameters)
                @test fc[Parameter(name)] == chn[:, name, :].data
            end
            expected_time = chn.info.stop_time .- chn.info.start_time
            @test collect(FlexiChains.sampling_time(fc)) ≈ expected_time
            # Sampler state
            @test collect(FlexiChains.last_sampler_state(fc)) == _make_sampler_state(nc)
        end

        @testset "iteration indices with discard and thinning" begin
            chn = _make_mcmcchains(Xoshiro(111), 50, 1; discard_initial=100, thinning=3)
            fc = FlexiChains.from_mcmcchains(chn)
            ii = collect(FlexiChains.iter_indices(fc))
            @test collect(ii) == collect(range(chn)) == 101:3:250
        end

        @testset "with custom key_spec" begin
            chn = _make_mcmcchains(Xoshiro(321), 100, 1)
            nparams = length(names(chn))
            ks = tuple((Parameter(Symbol("p$i")) for i in 1:nparams)...)
            fc = FlexiChains.from_mcmcchains(chn, ks)
            @test fc isa FlexiChain{Symbol}
            @test size(fc) == (size(chn, 1), size(chn, 3))
            @test collect(FlexiChains.parameters(fc)) == [Symbol("p$i") for i in 1:nparams]
        end

        @testset "with upconversion to VarName" begin
            chn = _make_mcmcchains(Xoshiro(321), 100, 1)
            nparams = length(names(chn))
            ks = (Parameter(@vn(x)), Parameter(@vn(y)) => (nparams - 2,), Parameter(@vn(z)))
            fc = FlexiChains.from_mcmcchains(chn, ks)
            @test fc isa FlexiChain{VarName}
            @test size(fc) == (size(chn, 1), size(chn, 3))
            @test collect(FlexiChains.parameters(fc)) == [@vn(x), @vn(y), @vn(z)]
            @test eltype(fc[@vn(x)]) == Float64
            @test eltype(fc[@vn(y)]) == Vector{Float64}
            @test eltype(fc[@vn(z)]) == Float64
            # This used to error prior to v0.6.31 because `fc` would be a
            # `FlexiChain{VarName{sym,Iden} where sym}`.
            @test FlexiChains._split_varnames(fc) isa Any
        end
    end
end

end # module FlexiChainsMCMCChainsExtTests
