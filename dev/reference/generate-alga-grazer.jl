# Run from an isolated Julia environment with the pinned upstream checkout developed.
using EcologicalNetworksDynamics
using Pkg
Base.include(@__MODULE__, joinpath(@__DIR__, "check-reference-worktree.jl"))

const REPOSITORY = normpath(joinpath(@__DIR__, "..", ".."))
const UPSTREAM = joinpath(REPOSITORY, "upstream", "EcologicalNetworksDynamics.jl")
const REFERENCE_COMMIT = "9ee049a60d76cd62b7ebdaca43d29e2979253005"

function check_source()
    expected_source = joinpath(UPSTREAM, "src", "EcologicalNetworksDynamics.jl")
    @assert isfile(expected_source) "Initialise the upstream submodule first."
    @assert realpath(pathof(EcologicalNetworksDynamics)) == realpath(expected_source)
    @assert readchomp(`git -C $UPSTREAM rev-parse HEAD`) == REFERENCE_COMMIT
    check_reference_worktree(UPSTREAM)
    @assert pkgversion(EcologicalNetworksDynamics) == v"0.3.2"
end

function write_table(path, header, rows)
    open(path, "w") do io
        println(io, header)
        for row in rows
            println(io, join(row, ','))
        end
    end
end

function generate(destination)
    names = [:alga, :grazer]
    initial = [0.5, 0.1]
    model = default_model(
        Species(names), Foodweb([0 0; 1 0]), GrowthRate(1), CarryingCapacity(1),
        HillExponent(1), HalfSaturationDensity(0.5), Metabolism([0.0, 0.2]),
        MaximumConsumption(4), Efficiency(0.5), Mortality(0),
    )
    @assert has_component(model, LogisticGrowth) && has_component(model, BioenergeticResponse)
    @assert collect(model.species.names) == names
    @assert model.A == [0 0; 1 0]
    @assert model.h == 1 && model.producers.competition.matrix[1, 1] == 1

    run = simulate(model, initial, 80; saveat=0.25, reltol=1e-8, abstol=1e-10)
    @assert string(run.retcode) == "Success"
    @assert run.t == collect(0.0:0.25:80.0)
    @assert isempty(get_extinctions(run))
    @assert all(u -> length(u) == 2 && all(isfinite, u), run.u)
    initial_rate = similar(initial)
    run.prob.f(initial_rate, copy(initial), run.prob.p, first(run.t))
    @assert isapprox(initial_rate, [0.17, 0.02]; atol=1e-14, rtol=0)

    mkpath(destination)
    species_rows = ((names[i], initial[i], model.r[i], model.K[i], model.x[i],
                     model.y[i], model.d[i], model.half_saturation_density[i],
                     model.intraspecific_interference[i]) for i in eachindex(names))
    write_table(joinpath(destination, "species.csv"),
                "species,initial,growth_rate,carrying_capacity,metabolism,maximum_consumption,mortality,half_saturation_density,intraspecific_interference",
                species_rows)
    write_table(joinpath(destination, "feeding.csv"), "consumer,resource,preference,efficiency",
                [(names[2], names[1], model.w[2, 1], model.e[2, 1])])
    write_table(joinpath(destination, "initial-derivatives.csv"), "species,derivative",
                zip(names, initial_rate))
    write_table(joinpath(destination, "trajectory.csv"), "time,alga,grazer",
                ((t, u...) for (t, u) in zip(run.t, run.u)))

    println("Julia ", VERSION, " | EcologicalNetworksDynamics ", pkgversion(EcologicalNetworksDynamics),
            " | ", REFERENCE_COMMIT, " | solver type ", nameof(typeof(run.alg)))
    for dep in values(Pkg.dependencies())
        if dep.name in ("DifferentialEquations", "OrdinaryDiffEq", "OrdinaryDiffEqDefault", "SciMLBase")
            println(dep.name, " ", dep.version)
        end
    end
    println("Wrote ", length(run.t), " observations to ", abspath(destination))
end

check_source()
length(ARGS) == 1 || error("Pass one output directory for the fixture CSVs.")
generate(only(ARGS))
