"""
    FourierBasis{T}(N; nfp = 1, parity = :both)
    FourierBasis(N; nfp = 1, parity = :both)

The functions ``\\cos(n\\,n_\\mathrm{fp}\\zeta)`` and ``\\sin(n\\,n_\\mathrm{fp}\\zeta)`` of one angle with
``0 \\le n \\le N``, where `nfp` is the number ``n_\\mathrm{fp}`` of field periods. The coefficients
have the type `T`, which is `Float64` in the second form.

`parity = :cosine` keeps the cosines, `parity = :sine` the sines. The cosines come first, each group
in the order of ``n``. The sine of zero is left out. [`modes`](@ref) lists the functions.

The points of `tabulate` are a tuple with one vector of angles, and the coefficients are a vector.

Throws an `ArgumentError` if `N` is negative, if `nfp` is not positive, if `T` is not a concrete
floating-point type, if the parity has another value, or if the basis holds no function.

[`DoubleFourierBasis`](@ref) is the basis for two angles. The type `FourierBasis{T, D}` serves both,
with the number `D` of angles.

```jldoctest
julia> modes(FourierBasis(1; nfp = 5))
3-element Vector{@NamedTuple{k::Tuple{Int64}, sine::Bool}}:
 (k = (0,), sine = 0)
 (k = (5,), sine = 0)
 (k = (5,), sine = 1)
```
"""
struct FourierBasis{T, D} <: AbstractFieldBasis{T, D}
    k::Vector{NTuple{D, Int}}      # the phase of a function is k ⋅ x
    sine::BitVector

    function FourierBasis{T, D}(phases::Vector{NTuple{D, Int}}, parity) where {T, D}
        isconcretetype(T) && T <: AbstractFloat || throw(ArgumentError(
            "the element type $T is not a concrete floating-point type"))
        parity isa Symbol && parity in (:both, :cosine, :sine) || throw(ArgumentError(
            "the parity is :both, :cosine or :sine, not $(repr(parity))"))
        cosines = parity === :sine ? empty(phases) : phases
        sines = parity === :cosine ? empty(phases) : filter(k -> any(!iszero, k), phases)
        k = [cosines; sines]
        isempty(k) && throw(ArgumentError("the basis holds no function"))
        return new{T, D}(k, eachindex(k) .> length(cosines))
    end
end

"""
    DoubleFourierBasis{T}(M, N; nfp = 1, parity = :both, truncation = :rectangular)
    DoubleFourierBasis(M, N; nfp = 1, parity = :both, truncation = :rectangular)

The functions ``\\cos(m\\theta - n\\,n_\\mathrm{fp}\\zeta)`` and ``\\sin(m\\theta - n\\,n_\\mathrm{fp}\\zeta)``
of two angles with ``0 \\le m \\le M`` and ``-N \\le n \\le N``, and with ``n \\ge 0`` for ``m = 0``.
`nfp` is the number ``n_\\mathrm{fp}`` of field periods. The coefficients have the type `T`, which is
`Float64` in the second form.

`parity = :cosine` keeps the cosines, `parity = :sine` the sines. `truncation = :elliptic` keeps the
pairs with ``(mN)^2 + (nM)^2 \\le (MN)^2``. That is ``(m/M)^2 + (n/N)^2 \\le 1`` for positive ``M`` and
``N``, and every pair if one of them is 0. The cosines come first, each group in the order of ``m`` and
then ``n``. The sine of zero is left out. [`modes`](@ref) lists the functions.

The points of `tabulate` are a tuple of two vectors, the angles ``\\theta`` and ``\\zeta``. The
coefficients are a vector. `DoubleFourierBasis{T}` is the type `FourierBasis{T, 2}`.

Throws an `ArgumentError` if `M` or `N` is negative, if `nfp` is not positive, if `T` is not a
concrete floating-point type, if the parity or the truncation has another value, or if the basis
holds no function.

```jldoctest
julia> modes(DoubleFourierBasis(1, 1; nfp = 5, parity = :cosine))
5-element Vector{@NamedTuple{k::Tuple{Int64, Int64}, sine::Bool}}:
 (k = (0, 0), sine = 0)
 (k = (0, -5), sine = 0)
 (k = (1, 5), sine = 0)
 (k = (1, 0), sine = 0)
 (k = (1, -5), sine = 0)
```
"""
const DoubleFourierBasis{T} = FourierBasis{T, 2}

function FourierBasis{T}(N::Integer; nfp::Integer = 1, parity = :both) where {T}
    check_mode_numbers(nfp, N)
    return FourierBasis{T, 1}([(wave_number(n, nfp),) for n in 0:Int(N)], parity)
end

function FourierBasis{T, 2}(M::Integer, N::Integer; nfp::Integer = 1, parity = :both,
        truncation = :rectangular) where {T}
    check_mode_numbers(nfp, M, N)
    truncation isa Symbol && truncation in (:rectangular, :elliptic) || throw(ArgumentError(
        "the truncation is :rectangular or :elliptic, not $(repr(truncation))"))
    m_max, n_max = Int(M), Int(N)
    function inside(m, n)
        truncation === :rectangular || (m * n_max)^2 + (n * m_max)^2 ≤ (m_max * n_max)^2
    end
    phases = [(m, -wave_number(n, nfp))
              for m in 0:m_max for n in (m == 0 ? 0 : -n_max):n_max if inside(m, n)]
    return FourierBasis{T, 2}(phases, parity)
end

FourierBasis(N::Integer; kwargs...) = FourierBasis{Float64}(N; kwargs...)
function DoubleFourierBasis(M::Integer, N::Integer; kwargs...)
    return DoubleFourierBasis{Float64}(M, N; kwargs...)
end

function check_mode_numbers(nfp, numbers...)
    nfp ≥ 1 || throw(ArgumentError("the number of field periods is $nfp, not positive"))
    all(≥(0), numbers) || throw(ArgumentError("a mode number is negative in $numbers"))
    return nothing
end

wave_number(n, nfp) = checked_mul(n, Int(nfp))

ndofs(b::FourierBasis) = length(b.k)
nbasis(b::FourierBasis) = ndofs(b)

"""
    modes(basis)

The Fourier functions of `basis` in the order of the coefficients, as a vector of named tuples
`(; k, sine)`. The function is the sine of the phase ``k \\cdot x`` if `sine` is true, and its cosine
otherwise. For one angle `k` is `(n * nfp,)`, and for two angles `(m, -n * nfp)`.

For a [`SplineFourierBasis`](@ref) these are the functions of the two angles, one per column of the
matrix of coefficients.

```jldoctest
julia> last(modes(DoubleFourierBasis(2, 1; nfp = 3)))
(k = (2, -3), sine = true)
```
"""
modes(b::FourierBasis) = [(; k, sine) for (k, sine) in zip(b.k, b.sine)]

# A function of the basis is f(k ⋅ x), where f is the sine or the cosine.
struct FourierTable{T, D} <: AbstractBasisTable{T, D}
    basis::FourierBasis{T, D}
    size::NTuple{D, Int}
    F::Matrix{T}         # f(k ⋅ x), one row per function and one column per point
    F′::Matrix{T}        # f′(k ⋅ x)
end

function tabulate(b::FourierBasis{T, D}, points::NTuple{D, AbstractVector}) where {T, D}
    angles = map(x -> convert(Vector{T}, x), points)
    for x in angles, t in x

        isinf(t) && throw(DomainError(t, "an angle is infinite"))
    end
    grid = vec(collect(Iterators.product(angles...)))
    phase = T[sum(k .* x) for k in b.k, x in grid]
    F = ifelse.(b.sine, sin.(phase), cos.(phase))
    F′ = ifelse.(b.sine, cos.(phase), .-sin.(phase))
    return FourierTable{T, D}(b, map(length, angles), F, F′)
end

Base.size(t::FourierTable) = t.size
ndofs(t::FourierTable) = ndofs(t.basis)

# The derivative of the orders `op` of f(k ⋅ x) is a number times f or f′, because f″ = -f. The powers
# are numbers of the type T: a power of an `Int` can overflow.
function angular_factors(t::FourierTable{T}, op) where {T}
    q = sum(op)
    sign = iseven(q ÷ 2) ? one(T) : -one(T)
    return Diagonal(T[sign * prod(T.(k) .^ op) for k in t.basis.k]), iseven(q) ? t.F : t.F′
end

# The coefficients are a vector, or an array of the shape `nbasis(basis)`.
function check_coefficients(c, basis)
    size(c) == (ndofs(basis),) || size(c) == Tuple(nbasis(basis)) ||
        throw(DimensionMismatch("the coefficients have the size $(size(c)), and the basis " *
                                "has $(ndofs(basis)) functions"))
    return nothing
end

function check_arrays(t::AbstractBasisTable{T, D}, c, u, ops) where {T, D}
    check_coefficients(c, t.basis)
    length(u) == length(ops) || throw(DimensionMismatch(
        "there are $(length(u)) arrays of values for $(length(ops)) operators"))
    for v in u
        size(v) == size(t) || throw(DimensionMismatch(
            "an array of values has the size $(size(v)), and the table has $(size(t))"))
    end
    for op in ops
        op isa NTuple{D, Integer} && all(≥(0), op) || throw(ArgumentError(
            "the operator $op is not a tuple of $D derivative orders"))
    end
    return nothing
end

function eval_and_derivs!(u, t::FourierTable, c, ops)
    check_arrays(t, c, u, ops)
    for (v, op) in zip(u, ops)
        S, F = angular_factors(t, op)
        mul!(vec(v), transpose(F), S * c)
    end
    return u
end

function assemble_dual!(c̄, t::FourierTable, u, ops)
    check_arrays(t, c̄, u, ops)
    for (v, op) in zip(u, ops)
        S, F = angular_factors(t, op)
        c̄ .+= S * (F * vec(v))
    end
    return c̄
end
