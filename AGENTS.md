# Working on endport

Start with [CONTRIBUTING.md](CONTRIBUTING.md) for setup, test commands, and review expectations. Select a behaviour in the [porting map](dev/porting/porting-map.tsv) and read the corresponding [design](dev/design/r-api-proposal.md) and [decisions](dev/porting/decisions.md) before implementing it.

The reference is EcologicalNetworksDynamics.jl v0.3.2. Treat the checkout at `upstream/EcologicalNetworksDynamics.jl/` as read-only during R development. Use the [provenance instructions](upstream/PROVENANCE.md) to populate it. Keep ordinary tests usable from a clone with the submodule uninitialised.

A porting-map row is ready to mark verified when its R test demonstrates the behaviour, with expected values and tolerances recorded for numerical comparisons. Report which checks passed and which behaviours still have placeholder tests.
