import Polynomials: AbstractUnivariatePolynomial, AbstractBasis, MutableDensePolynomial, domain, mapdomain
struct GramBasis{α, norm2} <: AbstractBasis end

Polynomials.basis_symbol(::Type{<:AbstractUnivariatePolynomial{<: GramBasis, T, X}}) where {T, X} =
           "G"

function GramBasisType(x::Vector{T}, degree::Int) where {T <: AbstractFloat}
    m = mean(x)
    tx = x .- m
    X = mapreduce(hcat, 0:degree) do d 
        tx .^ d 
    end
    mqr = qr(X)
    tm = mqr.Q * Diagonal(mqr.R)
    tm2 = tm .^ 2
    norm2 = map(sum, eachcol(tm2))
    α = map(eachcol(tm2)) do c 
        sum(tx .* c)
    end
    α ./= norm2 
    α .+= m
    GramBasis{(α[begin:degree]..., ), (norm2..., )}
end

function eval_Gram(p::P, x::S) where {α, norm2, T, G <: GramBasis{α, norm2}, P <: AbstractUnivariatePolynomial{G, T}, S}
    d = degree(p)
    R = typeof((one(T) * one(S)) / 1)
    t = zeros(R, d + 1)
    t[begin] = 1
    t[begin + 1] = x - first(α)
    for i in 2:d
        t[i + 1] = (x - α[i]) * t[i] - (norm2[i] / norm2[i - 1]) * t[i - 1]
    end
    t ./ sqrt.(norm2)
end

Polynomials.evalpoly(x, p::P) where {α, norm2, G <: GramBasis{α, norm2}, P <: AbstractUnivariatePolynomial{G}} = sum(collect(p) .* eval_Gram(p, x))

Polynomials.domain(p::Type{P}) where {G <: GramBasis, P <: AbstractUnivariatePolynomial{G}} = Polynomials.domain(Polynomial())
Polynomials.mapdomain(p::Type{P}, x::AbstractArray) where {G <: GramBasis, P <: AbstractUnivariatePolynomial{G}} = x
function Polynomials.vander(p::Type{P}, x::AbstractVector{T}, degree::Integer) where {T <: Number, G <: GramBasis, P <: AbstractUnivariatePolynomial{G}}
    p = P(ones(degree + 1))
    transpose(mapreduce(hcat, x) do i 
        eval_Gram(p, i)
    end)
end