# [Pigeons.jl](@id integrations-pigeons)

[Documentation for Pigeons.jl ↗](https://pigeons.run)

Pigeons.jl is a package that provides algorithms such as parallel tempering for challenging posterior distributions.
FlexiChains provides a function, [`FlexiChains.from_pigeons`](@ref), to convert a `Pigeons.PT` object into a `FlexiChain`.

Here is an example lifted from the [Pigeons docs](https://pigeons.run/stable/input-julia), where a custom log-density function is used.

!!! note "Looking for Turing.jl models?"

    If you used a Turing / DynamicPPL model and want to load a Pigeons result into a FlexiChain, [please use FlexiChains v0.6](https://juliabayes.org/FlexiChains.jl/v0.6/pigeons).

```@example pigeons
using Random, FlexiChains, Pigeons, Distributions

struct MyLogPotential
    n_trials::Int
    n_successes::Int
end
function (log_potential::MyLogPotential)(x)
    p1, p2 = x
    ((0 < p1 < 1) && (0 < p2 < 1)) || return -Inf
    logpdf(Binomial(log_potential.n_trials, p1 * p2), log_potential.n_successes)
end
Pigeons.initialization(::MyLogPotential, ::Random.AbstractRNG, ::Int) = [0.5, 0.5]
pt = pigeons(;
    target=MyLogPotential(100, 50),
    reference=MyLogPotential(0, 0),
    record=[traces],
)
```

By default, `from_pigeons` will return a `VNChain` with a single vector-valued parameter, `@vn(param)`:

```@example pigeons
chn = FlexiChains.from_pigeons(pt)
```

## Docstrings

```@docs
FlexiChains.from_pigeons
```
