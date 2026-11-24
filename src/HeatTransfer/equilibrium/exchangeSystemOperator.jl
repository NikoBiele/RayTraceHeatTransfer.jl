"""
    incident_power!(g, F, x)

Overwrite `g` with `transpose(F) * x` for a sparse exchange-factor matrix `F`.

`g[i]` is the sum over senders `k` of `F[k, i] * x[k]`, the power incident on element
`i` when `x` holds the power leaving every element. The sum runs over column `i` of
`F`, which is how a `SparseMatrixCSC` stores it, so the transpose is never formed.
Each column is read by one task and writes one entry of `g`, so the columns are
processed in parallel.
"""
function incident_power!(g::AbstractVector, F::SparseMatrixCSC, x::AbstractVector)
    rows = rowvals(F)
    vals = nonzeros(F)
    @threads for i in 1:size(F, 2)
        acc = zero(eltype(g))
        @inbounds for idx in nzrange(F, i)
            acc += vals[idx] * x[rows[idx]]
        end
        @inbounds g[i] = acc
    end
    return g
end

"""
    ExchangeSystemOp(F, coeff)

Matrix-free form of the system matrix `M = I - Diagonal(coeff) * transpose(F)` of the
equilibrium solve, for a sparse exchange-factor matrix `F`.

`M * x = x - coeff .* (transpose(F) * x)`, with the product computed in parallel by
[`incident_power!`](@ref). Neither `transpose(F)` nor `M` is formed, so the solve needs
no sparse matrix beyond `F` itself.
"""
struct ExchangeSystemOp{T, Ti<:Integer}
    F::SparseMatrixCSC{T, Ti}
    coeff::Vector{T}
    tmp::Vector{T}
end

function ExchangeSystemOp(F::SparseMatrixCSC{T, Ti}, coeff::Vector{T}) where {T, Ti<:Integer}
    n = size(F, 1)
    size(F, 2) == n || error("the exchange-factor matrix must be square, got $(size(F))")
    length(coeff) == n || error("got $(length(coeff)) coefficients for $n elements")
    return ExchangeSystemOp{T, Ti}(F, coeff, Vector{T}(undef, n))
end

Base.size(A::ExchangeSystemOp) = size(A.F)
Base.size(A::ExchangeSystemOp, d::Integer) = size(A.F, d)
Base.eltype(::ExchangeSystemOp{T}) where {T} = T

function LinearAlgebra.mul!(y::AbstractVector, A::ExchangeSystemOp, x::AbstractVector)
    incident_power!(y, A.F, x)
    @inbounds @. y = x - A.coeff * y
    return y
end

function LinearAlgebra.mul!(y::AbstractVector, A::ExchangeSystemOp, x::AbstractVector,
                            alpha::Number, beta::Number)
    incident_power!(A.tmp, A.F, x)
    @inbounds @. y = alpha * (x - A.coeff * A.tmp) + beta * y
    return y
end