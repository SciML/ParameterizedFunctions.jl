### Utility Functions
function flip_mult!(ex)
    for (i, arg) in enumerate(ex.args)
        if isa(arg, Expr)
            if arg.args[1] == :(*) && length(arg.args) >= 3 &&
                    (
                    isa(arg.args[2], Number) ||
                        (isa(arg.args[2], Expr) && arg.args[2].args[1] == :-)
                )
                arg.args[3], arg.args[2] = arg.args[2], arg.args[3]
            else
                flip_mult!(arg)
            end
        end
    end
    return
end

function build_component_funcs(symex)
    funcs = Vector{Expr}(undef, 0) # Get all of the functions for symbolic computation
    for (i, arg) in enumerate(symex.args)
        if i % 2 == 0
            ex = arg.args[2]
            if (ex isa Symbol) || (ex isa Number)
                push!(funcs, :($ex * 1))
            else # It's an expression, just push
                fix_ex = copy(ex)
                flip_mult!(fix_ex)
                push!(funcs, fix_ex)
            end
        end
    end
    return funcs
end

function symbolic_name_lookup(vars)
    names = Dict{Symbol, eltype(vars)}()
    for var in vars
        get!(names, tosymbol(var), var)
    end
    return names
end

function resolve_symbolic_name(name, names, curmod)
    return get(names, name) do
        getproperty(curmod, name)
    end
end

function modelingtoolkitize_expr(ex::Union{Expr, Symbol}, vars, curmod)
    return modelingtoolkitize_expr(ex, symbolic_name_lookup(vars), curmod)
end

function modelingtoolkitize_expr(ex::Expr, names::Dict{Symbol}, curmod)
    ex.head === :if && (ex = Expr(:call, ifelse, ex.args...))
    ex.head === :call ||
        throw(ArgumentError("internal representation does not support non-call Expr"))
    op = resolve_symbolic_name(ex.args[1], names, curmod)
    return op((modelingtoolkitize_expr(x, names, curmod) for x in ex.args[2:end])...)
end

function modelingtoolkitize_expr(ex::BasicSymbolic, vars, curmod)
    return ex
end

function modelingtoolkitize_expr(ex::Symbol, names::Dict{Symbol}, curmod)
    return resolve_symbolic_name(ex, names, curmod)
end

function modelingtoolkitize_expr(ex::Number, vars, curmod)
    return ex
end
