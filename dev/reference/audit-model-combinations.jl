# Emit tab-separated expectations from the reference package on standard output.
using EcologicalNetworksDynamics
Base.include(@__MODULE__, joinpath(@__DIR__, "check-reference-worktree.jl"))
const END = EcologicalNetworksDynamics
const SOURCE = normpath(joinpath(@__DIR__, "../../upstream/EcologicalNetworksDynamics.jl"))
const REVISION = "9ee049a60d76cd62b7ebdaca43d29e2979253005"

const SPECIES = [:snail, :alga, :limpet, :kelp]
const WEB = [0 1 0 0; 0 0 0 0; 0 1 0 1; 0 0 0 0]
const INITIAL = [0.12, 0.54, 0.18, 0.7]
const N0 = [0.8, 1.2]
const LAYERS = [
    ("competition", Competition.Layer, :kelp, :alga),
    ("facilitation", Facilitation.Layer, :limpet, :alga),
    ("interference", Interference.Layer, :snail, :limpet),
    ("refuge", Refuge.Layer, :kelp, :alga),
]

function run_case(policy, growth, feeding, warm, mask)
    auto_growth = policy in ("infer", "infer-growth")
    auto_feeding = policy in ("infer", "infer-feeding")
    nutrient = growth == "nutrient"
    # When growth is inferred, nutrient nodes are the only signal for nutrient uptake.
    args = Any[Species(SPECIES), Foodweb(WEB)]
    warm && push!(args, Temperature(298.15))
    if policy in ("manual", "default")
        append!(args, [BodyMass(; Z = 10), MetabolicClass(:all_invertebrates)])
        if policy == "manual"
            push!(args, Metabolism(warm ? :Binzer2016 : :Miele2019), Mortality(0))
        end
    end
    if auto_growth
        nutrient && push!(args, Nutrients.Nodes(2))
    else
        push!(args, nutrient ? NutrientIntake(2) : LogisticGrowth())
    end
    if !auto_feeding
        feeding == "linear" && push!(args, Efficiency(:Miele2019))
        push!(args, feeding == "classic" ? ClassicResponse() :
                    feeding == "linear" ? LinearResponse() : BioenergeticResponse())
    end
    layers = String[]
    for (index, (name, constructor, actor, recipient)) in enumerate(LAYERS)
        if !iszero(mask & (1 << (index - 1)))
            push!(args, constructor(; A = [actor => recipient], I = 0.5))
            push!(layers, name)
        end
    end
    f = auto_feeding ? (warm || mask != 0 ? "classic" : "bioenergetic") : feeding
    thermal_conflict = !auto_feeding && policy != "manual" && warm && f != "classic"
    layer_conflict = mask != 0 && (nutrient || f != "classic")
    outcome = thermal_conflict ? "temperature-guard" : layer_conflict ? "layer-conflict" : "run"
    model = try
        (policy == "manual" ? Model : default_model)(args...)
    catch e
        outcome == "run" && rethrow()
        message = lowercase(sprint(showerror, e))
        expected_error = if outcome == "temperature-guard"
            occursin("temperature response is not designed", message)
        else
            occursin("conflict", message)
        end
        expected_error || error("Unexpected rejection for $policy $growth $feeding $warm $mask: $message")
        nothing
    end
    if model === nothing
        values = fill("-", 12)
        realised_growth = realised_feeding = "-"
    else
        outcome == "run" || error("Unexpectedly built $policy $growth $feeding $warm $mask")
        realised_growth = has_component(model, NutrientIntake) ? "nutrient" : "logistic"
        realised_feeding = has_component(model, ClassicResponse) ? "classic" :
            has_component(model, LinearResponse) ? "linear" : "bioenergetic"
        @assert realised_growth == growth && realised_feeding == f
        @assert collect(model.species.names) == SPECIES
        for (name, constructor, _, _) in LAYERS
            @assert has_component(model, constructor) == (name in layers)
        end
        sol = simulate(model, copy(INITIAL), 0.25; N0 = nutrient ? copy(N0) : nothing,
                       saveat = 0.25, reltol = 1e-9, abstol = 1e-11, show_degenerated = false)
        @assert string(sol.retcode) == "Success" && sol.t == [0.0, 0.25]
        @assert isempty(get_extinctions(sol))
        y = copy(first(sol.u))
        @assert y == (nutrient ? vcat(INITIAL, N0) : INITIAL)
        dy = similar(y)
        sol.prob.f(dy, y, sol.prob.p, 0.0)
        @assert all(isfinite, dy) && all(isfinite, last(sol.u))
        pad(v) = nutrient ? string.(v) : vcat(string.(v), ["-", "-"])
        values = vcat(pad(dy), pad(last(sol.u)))
    end
    layer_text = isempty(layers) ? "none" : join(layers, "+")
    row = [policy, auto_growth ? "auto" : growth, auto_feeding ? "auto" : feeding,
           auto_growth && nutrient ? "nodes" : "-", warm ? "298.15" : "-", layer_text,
           outcome, realised_growth, realised_feeding, values...]
    println(join(row, '\t'))
end

@assert realpath(pathof(END)) == realpath(joinpath(SOURCE, "src/EcologicalNetworksDynamics.jl"))
@assert pkgversion(END) == v"0.3.2"
@assert readchomp(`git -C $SOURCE rev-parse HEAD`) == REVISION
check_reference_worktree(SOURCE)
axes = ["snail", "alga", "limpet", "kelp", "nutrient_1", "nutrient_2"]
println(join(vcat(["construction", "growth_request", "feeding_request", "nutrient_signal",
                    "temperature_K", "layers", "outcome", "resolved_growth", "resolved_feeding"],
                  "d_" .* axes, "end_" .* axes), '\t'))
for policy in ("manual", "default", "infer", "infer-growth", "infer-feeding"), growth in ("logistic", "nutrient")
    for feeding in (policy in ("infer", "infer-feeding") ? ("auto",) : ("bioenergetic", "classic", "linear"))
        for warm in (false, true), mask in 0:15
            run_case(policy, growth, feeding, warm, mask)
        end
    end
end
