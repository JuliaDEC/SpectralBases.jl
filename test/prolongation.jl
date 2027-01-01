using ForwardDiff: ForwardDiff
using FunctionSpacesBase
using FunctionSpacesBase: coordinates, extend, nunknowns
using LinearAlgebra
using SpectralBases
using Test

include("helpers/reference.jl")

@testset "nested bases, $T, degree $p" for T in (Float32, Float64, BigFloat),
    p in (0, 1, 3, 5)

    coarse = SplineFourierBasis(T[0, 1 // 4, 1], p, DoubleFourierBasis{T}(2, 1; nfp = 4))
    points = (
        T[0, 1 // 10, 1 // 4, 1 // 3, 8 // 10, 1], T[0, 1 // 3, 2, 5], T[-1, 1 // 7, 3])
    c = coefficients_of(T, ndofs(coarse))
    given = copy(c)
    regular, = regular_space(coarse)
    r = extend(regular, coefficients_of(T, nunknowns(regular)))
    for (breaks, angular) in (
        (T[0, 1 // 8, 1 // 4, 1 // 2, 7 // 8, 1], DoubleFourierBasis{T}(4, 3; nfp = 4)),
        (T[0, 1 // 4, 1], DoubleFourierBasis{T}(3, 2; nfp = 2)),
        (T[0, 1 // 100, 1 // 4, 1], DoubleFourierBasis{T}(2, 4)))
        fine = SplineFourierBasis(breaks, p, angular)
        f = fill(T(NaN), ndofs(fine))
        @test prolong!(f, fine, c, coarse) === f
        u, v = (value_of(tabulate(b, points), x, (0, 0, 0))
        for (b, x) in ((fine, f), (coarse, c)))
        @test norm(u - v) ≤ 1000 * eps(T) * norm(c)
        @test c == given
        # A matrix of coefficients is a vector in another shape.
        F = prolong!(zeros(T, nbasis(fine)), fine, reshape(c, nbasis(coarse)), coarse)
        @test vec(F) == f
        # A regular function stays regular.
        prolong!(f, fine, r, coarse)
        space, = regular_space(fine)
        @test norm(f - extend(space, coordinates(space, f))) ≤ 10_000 * eps(T) * norm(f)
    end
end

@testset "Fourier bases and parities" begin
    θ, ζ = [0, 1 / 3, 2, 5], [-1, 1 / 7, 3]
    for (cosine, both, points, op) in (
        (FourierBasis(2; parity = :cosine), FourierBasis(4), (θ,), (0,)),
        (DoubleFourierBasis(2, 1; parity = :cosine),
        DoubleFourierBasis(3, 2), (θ, ζ), (0, 0)))
        c = coefficients_of(Float64, ndofs(cosine))
        f = prolong!(fill(NaN, ndofs(both)), both, c, cosine)
        @test isapprox(value_of(tabulate(both, points), f, op),
            value_of(tabulate(cosine, points), c, op); rtol = 1e-13)
        @test all(iszero, f[[!(k in modes(cosine)) for k in modes(both)]])
    end
    # A basis is nested in itself, also where the two vectors are one.
    b = FourierBasis(2)
    c = [1.0, 2, 3, 4, 5]
    @test prolong!(c, b, c, b) == [1, 2, 3, 4, 5]
end

@testset "two number types" begin
    coarse = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis{Float32}(1, 1))
    fine = SplineFourierBasis([0, 0.25, 0.5, 1], 3, DoubleFourierBasis{Float64}(2, 1))
    points = ([0, 0.3, 0.9], [0.5], [0.25])
    c = coefficients_of(Float32, ndofs(coarse))
    f = prolong!(zeros(ndofs(fine)), fine, c, coarse)
    @test isapprox(value_of(tabulate(fine, points), f, (0, 0, 0)),
        value_of(tabulate(coarse, points), c, (0, 0, 0)); rtol = 100 * eps(Float32))
    # The result has the accuracy of the fine type: the coarse basis is exact in `Float64` too.
    exact = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis{Float64}(1, 1))
    @test isapprox(f, prolong!(zero(f), fine, c, exact); rtol = 1e-13)
end

@testset "dual numbers as coefficients" begin
    coarse = SplineFourierBasis([0, 0.5, 1], 2, DoubleFourierBasis(1, 1))
    fine = SplineFourierBasis([0, 0.25, 0.5, 1], 2, DoubleFourierBasis(1, 1))
    c = coefficients_of(Float64, ndofs(coarse))
    x = ForwardDiff.Dual{Nothing}.(c, reverse(c))
    f = prolong!(zeros(eltype(x), ndofs(fine)), fine, x, coarse)
    @test isapprox(ForwardDiff.partials.(f, 1),
        prolong!(zeros(ndofs(fine)), fine, reverse(c), coarse); rtol = 1e-13)
end

@testset "a break of minus zero on a long mesh" begin
    A, x = DoubleFourierBasis(0, 0), range(0, 1, 129)
    coarse, fine = SplineFourierBasis([-0.0, 0.5, 1], 1, A), SplineFourierBasis(x, 1, A)
    @test prolong!(zeros(129), fine, [1.0, 2.0, 3.0], coarse) ≈ 1 .+ 2x
end

@testset "pairs that are not nested" begin
    A = DoubleFourierBasis(2, 1)
    coarse = SplineFourierBasis([0, 0.5, 1], 3, A)
    c = coefficients_of(Float64, ndofs(coarse))
    breaks = r"^ArgumentError: prolong!: the breaks"
    degree = r"^ArgumentError: prolong!: the degrees"
    lacks = r"^ArgumentError: prolong!: the fine basis lacks"
    for (fine, message) in (
        (SplineFourierBasis([0, 0.25, 0.75, 1], 3, A), breaks),
        (SplineFourierBasis([0, 0.5, 2], 3, A), breaks),
        (SplineFourierBasis([0, 0.5, 1, 2], 3, A), breaks),
        (SplineFourierBasis([0, nextfloat(0.5), 1], 3, A), breaks),
        (SplineFourierBasis([0, 0.5, 1], 4, A), degree),
        (SplineFourierBasis([0, 0.5, 1], 2, A), degree),
        (SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1)), lacks),
        (SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 1; nfp = 2)), lacks),
        (SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(2, 1; parity = :sine)),
        lacks))
        f = fill(2.0, ndofs(fine))
        @test_throws message prolong!(f, fine, c, coarse)
        @test all(==(2), f)
    end
    f = fill(2.0, 5)
    @test_throws lacks prolong!(f, FourierBasis(2), ones(7), FourierBasis(3))
    @test_throws lacks prolong!(f, FourierBasis(2), ones(3), FourierBasis(1; nfp = 3))
    # Two kinds of basis.
    other = r"^ArgumentError: prolong!: no prolongation from"
    @test_throws other prolong!(f, FourierBasis(2), c, coarse)
    @test_throws other prolong!(f, FourierBasis(2), ones(15), A)
    @test_throws other prolong!(f, A, ones(5), FourierBasis(2))
    @test all(==(2), f)
end

# A vector with the indices 0:(n - 1).
struct FromZero{T} <: AbstractVector{T}
    entries::Vector{T}
end
Base.size(v::FromZero) = size(v.entries)
Base.axes(v::FromZero) = (Base.IdentityUnitRange(0:(length(v.entries) - 1)),)
Base.getindex(v::FromZero, i::Int) = v.entries[i + 1]
Base.setindex!(v::FromZero, x, i::Int) = (v.entries[i + 1] = x)

@testset "vectors with indices from 0" begin
    spline = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1))
    for basis in (FourierBasis(3), spline)
        n = ndofs(basis)
        f = fill(2.0, n)
        offset = r"^ArgumentError: offset arrays are not supported"
        @test_throws offset prolong!(FromZero(f), basis, ones(n), basis)
        @test_throws offset prolong!(f, basis, FromZero(ones(n)), basis)
        @test all(==(2), f)
    end
end

@testset "vectors of a wrong length" begin
    spline = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1))
    for basis in (FourierBasis(3), spline), wrong in (-1, 1)

        n = ndofs(basis)
        f = fill(2.0, n + wrong)
        @test_throws r"^DimensionMismatch: the coefficients" prolong!(f, basis, ones(n), basis)
        @test all(==(2), f)
        f = fill(2.0, n)
        @test_throws r"^DimensionMismatch: the coefficients" prolong!(
            f, basis, ones(n + wrong), basis)
        @test all(==(2), f)
    end
end
