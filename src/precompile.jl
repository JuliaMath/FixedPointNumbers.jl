using Random

let
if ccall(:jl_generating_output, Cint, ()) == 1
    normedtypes = (N0f8,)                          # N0f8 is most common and accelerates others, too
    realtypes = (Float16, Float32, Float64, Int)   # types for mixed Normed/Real operations
    for T in normedtypes
        for f in (:+, :-, :abs, :eps) # unary operations
            F = typeof(getproperty(Base, f))
            precompile(Tuple{F,T})
        end
        precompile(Tuple{typeof(rand),Type{T}})
        precompile(Tuple{typeof(rand),Type{T},Tuple{Int}})
        precompile(Tuple{typeof(rand),Type{T},Tuple{Int,Int}})
        for f in (:trunc, :floor, :ceil, :round) # rounding operations
            F = typeof(getproperty(Base, f))
            precompile(Tuple{F,T})
            precompile(Tuple{F,Type{Int},T})
        end
        for f in (:+, :-, :*, :/, :<, :<=, :(==)) # binary operations
            F = typeof(getproperty(Base, f))
            precompile(Tuple{F,T,T})
            for S in realtypes
                precompile(Tuple{F,T,S})
                precompile(Tuple{F,S,T})
            end
        end
        # conversions
        for S in realtypes
            precompile(Tuple{Type{T},S})
            precompile(Tuple{Type{S},T})
            precompile(Tuple{typeof(convert),Type{T},S})
            precompile(Tuple{typeof(convert),Type{S},T})
        end
        # display in the terminal, into pipes and into buffers (e.g. `repr`)
        for IOT in (IOContext{Base.TTY}, IOContext{Base.PipeEndpoint}, IOContext{IOBuffer}, IOBuffer)
            precompile(Tuple{typeof(show),IOT,T})
            precompile(Tuple{typeof(print),IOT,T})
            precompile(Tuple{typeof(show),IOT,MIME"text/plain",T})
            precompile(Tuple{typeof(show),IOT,MIME"text/plain",Vector{T}})
        end
    end
end
end # let
