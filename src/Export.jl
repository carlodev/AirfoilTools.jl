#Export.jl

# Re-export what the submodules export (deprecated names included); import their public names, public here too
for mod in (AirfoilCore, AirfoilCST, AirfoilRBF, AirfoilHH)
    for name in names(mod; all = true)
        if Base.isexported(mod, name)
            @eval export $name
        elseif Base.ispublic(mod, name)
            @eval $(Expr(:using, Expr(:(:), Expr(:., :., nameof(mod)), Expr(:., name))))
            @eval $(Expr(:public, name))
        end
    end
end

# Bring submodules into scope
using .AirfoilCore
using .AirfoilCST
using .AirfoilRBF
using .AirfoilHH
