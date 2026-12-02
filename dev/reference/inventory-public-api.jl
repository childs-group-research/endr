# Print the exported bindings for an independent comparison with the first two
# columns of dev/porting/public-bindings.tsv. Use the pinned developer environment.
using EcologicalNetworksDynamics
Base.include(@__MODULE__, joinpath(@__DIR__, "check-reference-worktree.jl"))

const END = EcologicalNetworksDynamics
const SOURCE = normpath(joinpath(@__DIR__, "../../upstream/EcologicalNetworksDynamics.jl"))
const REVISION = "9ee049a60d76cd62b7ebdaca43d29e2979253005"

@assert realpath(pathof(END)) == realpath(joinpath(SOURCE, "src/EcologicalNetworksDynamics.jl"))
@assert pkgversion(END) == v"0.3.2"
@assert readchomp(`git -C $SOURCE rev-parse HEAD`) == REVISION
check_reference_worktree(SOURCE)

binding_kind(::Type) = "type"
binding_kind(::Function) = "function"
binding_kind(::Module) = "module"
binding_kind(value) = "value"

function collect_exports!(rows, mod, prefix)
    for symbol in names(mod; all = false, imported = false)
        Base.isexported(mod, symbol) || continue
        path = string(prefix, symbol)
        isdefined(mod, symbol) || error("Unbound public export: $path")
        value = getfield(mod, symbol)
        push!(rows, (path, binding_kind(value)))
        # Keep module self-bindings and short aliases as rows. Descend through
        # the defining module name once, so aliases do not multiply its members.
        if value isa Module && parentmodule(value) === mod && value !== mod && nameof(value) === symbol
            collect_exports!(rows, value, path * ".")
        end
    end
end

rows = Tuple{String,String}[]
collect_exports!(rows, END, "")
println("binding\tkind")
for (path, kind) in sort!(rows)
    println(path, '\t', kind)
end
