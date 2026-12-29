# A sparse matrix whose products with vectors are shared between threads. Each part
# is a range of columns holding about the same number of entries.
struct Threaded{T,M<:SparseMatrixCSC{T}} <: AbstractMatrix{T}
    matrix::M
    parts::Vector{UnitRange{Int}}
    buffers::Vector{Vector{T}}    # one per part, for the product with the matrix
end

function Threaded(A::SparseMatrixCSC{T}, count = Threads.nthreads()) where {T}
    starts = first.(nzrange.(Ref(A), axes(A, 2)))
    edges = [searchsortedfirst(starts, 1 + div(nnz(A) * k, count)) for k in 1:count-1]
    bounds = [1; clamp.(edges, 1, size(A, 2) + 1); size(A, 2) + 1]
    parts = [bounds[k]:bounds[k+1]-1 for k in 1:count]
    return Threaded(A, parts, [Vector{T}(undef, size(A, 1)) for _ in parts])
end

Base.size(P::Threaded) = size(P.matrix)
Base.getindex(P::Threaded, i::Int, j::Int) = P.matrix[i, j]

function fits(y, A, x)
    Base.require_one_based_indexing(y, x)
    (length(y), length(x)) == size(A) || throw(DimensionMismatch(
        "cannot put the product of a $(size(A)) matrix and a vector of length $(length(x)) " *
        "into one of length $(length(y))"))
end

function LinearAlgebra.mul!(y::AbstractVector, P::Threaded, x::AbstractVector)
    fits(y, P, x)
    rows, entries = rowvals(P.matrix), nonzeros(P.matrix)
    Threads.@threads for k in eachindex(P.parts)
        buffer = fill!(P.buffers[k], zero(eltype(P)))
        for j in P.parts[k]
            scale = x[j]
            @inbounds for n in nzrange(P.matrix, j)
                buffer[rows[n]] += entries[n] * scale
            end
        end
    end
    copyto!(y, P.buffers[1])
    foreach(buffer -> y .+= buffer, @view P.buffers[2:end])
    return y
end

function LinearAlgebra.mul!(y::AbstractVector, P::Adjoint{<:Real,<:Threaded}, x::AbstractVector)
    fits(y, P, x)
    A = parent(P).matrix
    rows, entries = rowvals(A), nonzeros(A)
    Threads.@threads for part in parent(P).parts
        for j in part
            total = zero(promote_type(eltype(A), eltype(x)))
            @inbounds @simd for n in nzrange(A, j)
                total += entries[n] * x[rows[n]]
            end
            y[j] = total
        end
    end
    return y
end
