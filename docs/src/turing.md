# [Turing.jl](@id integrations-turing)

[Documentation for Turing.jl ↗](https://turinglang.org/docs)

## For users

**Turing is currently compatible with FlexiChains v0.6.
Please see [the documentation for that version](https://juliabayes.org/FlexiChains.jl/v0.6/).**

Up until version 0.6, FlexiChains has used the `VarName` and `VarNamedTuple` types defined in AbstractPPL.jl and DynamicPPL.jl respectively.
Note that if you stick to v0.6 of FlexiChains, everything will still work perfectly fine, and you can more or less stop reading here.
Indeed this should still be enforced by the compat bounds on Turing!

### What changed?

FlexiChains v0.7 now uses its own types, which is functionally the same as Turing's, but is not the same type.
In order to maintain some level of compatibility, FlexiChains v0.7 still defines the same functionality on the old VarName types, but there is no guarantee that this will continue to exist in a future breaking release of FlexiChains.
The reason for these compatibility shims is mostly to ensure that there will be a version of FlexiChains that is compatible with both the old and new types (otherwise, it will be impossible to e.g. use Turing together with another package that requires the new types).
However, for most users you should really just use v0.6 and not worry about all of this.

FlexiChains v0.8 drops this compatibility shim entirely, and only supports the new types.
We consider it very unlikely that this is a problem for users, because it already did not work with FlexiChains v0.7 (unless you were using the fork mentioned below).
If this poses a genuine problem please let us know.

## For developers

There may be situations where you need to use Turing together with FlexiChains v0.7, for example if you want to use a package that requires the new types.

For instructions on how to do this please see [the v0.7 docs](https://juliabayes.org/FlexiChains.jl/v0.7/).
