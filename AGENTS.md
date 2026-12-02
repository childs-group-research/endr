# Working on endport

Start with [CONTRIBUTING.md](CONTRIBUTING.md) for setup, test commands, and review expectations. When asked to start implementation, use the [first food-web task](dev/porting/first-task.md). For a named feature, select the corresponding behaviour in the [porting map](dev/porting/porting-map.tsv). Read the relevant [API design](dev/design/r-api-proposal.md), [architecture](dev/design/implementation-architecture.md) and [decision record](dev/porting/decisions.md). Accepted R decisions take precedence where they differ from the Julia reference.

The reference is EcologicalNetworksDynamics.jl v0.3.2. Treat the checkout at `upstream/EcologicalNetworksDynamics.jl/` as read-only during R development. Use the [provenance instructions](upstream/PROVENANCE.md) to populate it. Keep ordinary tests usable from a clone with the submodule uninitialised.

A porting-map row is ready to mark verified when its R test demonstrates the behaviour, with expected values and tolerances recorded for numerical comparisons. Report which checks passed and which behaviours still have placeholder tests.
