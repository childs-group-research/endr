# Working on endport

Start with [CONTRIBUTING.md](CONTRIBUTING.md) for setup, test commands, and review expectations. **When asked to start or continue implementation, run `Rscript dev/porting/next-task.R` from the repository root.** It reads the current [porting map](dev/porting/porting-map.tsv) and prints the first eligible task, the outstanding acceptance criteria and where to test them. For a named feature, follow its prerequisites in the map and work within the user's requested scope. Read the linked design, the [architecture](dev/design/implementation-architecture.md) and the [decisions](dev/porting/decisions.md). Accepted R decisions take precedence where they differ from the Julia reference.

The reference is EcologicalNetworksDynamics.jl v0.3.2. Treat the checkout at `upstream/EcologicalNetworksDynamics.jl/` as read-only during R development. Use the [provenance instructions](upstream/PROVENANCE.md) to populate it. Keep ordinary tests usable from a clone with the submodule uninitialised.

Read the [coverage inventories](dev/porting/public-api-coverage.md) for every selected row. Each linked record specifies variants, differences or edge cases its test must cover. Run `Rscript dev/porting/check-coverage.R` after changing the map or inventories.

A porting-map row is ready to mark verified when its R test demonstrates the behaviour, with expected values and tolerances recorded for numerical comparisons. Update the row with its implementation, then run the same command again. Report which checks passed, which relevant tests still skip, and the next task or outstanding decision. Follow the [handoff rules](CONTRIBUTING.md#choosing-and-handing-off-work) when continuing across tasks.
