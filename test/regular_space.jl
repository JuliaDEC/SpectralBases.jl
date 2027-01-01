using ForwardDiff: ForwardDiff
using FunctionSpacesBase
using FunctionSpacesBase: coordinates, embed, extend, nunknowns
using LinearAlgebra
using SpectralBases
using SpectralBases: radial_matrix
using Test

include("helpers/allocations.jl")
include("helpers/reference.jl")

# The orders of the derivatives that vanish at the axis, up to the degree p.
conditions_of(m, p) = [d for d in 0:p if d < m || isodd(d - m)]

@testset "conditions, $T, degree $p, $n cells" for T in (Float32, Float64, BigFloat),
    p in (2, 3, 5), n in (1, 2, 4)
    breaks = T[(k // n)^2 for k in 0:n]
    b = SplineFourierBasis(breaks, p, DoubleFourierBasis{T}(7, 1; nfp = 2))
    nb, nm = nbasis(b)
    m = [mode.k[1] for mode in modes(b)]
    # On one cell, a mode with m > p is zero, and so is its boundary value.
    fixed = T[n == 1 && m[k] > p ? 0 : 1 + k // 4 for k in 1:nm]
    D = reduce(vcat, [spline_values(breaks, p, T[0], d) for d in 0:p])
    for boundary in (nothing, fixed)
        space, blocks = isnothing(boundary) ? regular_space(b) : regular_space(b, boundary)
        nfixed = isnothing(boundary) ? 0 : 1
        @test space isa AffineSpace{T}
        @test blocks isa Vector{UnitRange{Int}}
        @test length.(blocks) ==
              [max(nb - length(conditions_of(j, p)) - nfixed, 0) for j in m]
        @test reduce(vcat, blocks) == 1:nunknowns(space)

        y = coefficients_of(T, nunknowns(space))
        C = reshape(extend(space, y), nb, nm)
        E = reshape(embed(space, y), nb, nm)
        for k in 1:nm, X in (C, E), d in conditions_of(m[k], p)
            row = D[d + 1, :]
            @test abs(dot(row, X[:, k])) ≤
                  1000 * eps(T) * norm(row, Inf) * (1 + norm(X[:, k]))
        end
        if !isnothing(boundary)
            @test norm(C[nb, :] - boundary) ≤ 200 * eps(T) * norm(C)
            @test norm(E[nb, :]) ≤ 200 * eps(T) * norm(E)
        end
        # Each block changes the coefficients of its own mode.
        for (k, block) in enumerate(blocks), i in block

            e = reshape(embed(space, T.(1:nunknowns(space) .== i)), nb, nm)
            @test all(iszero, e[:, 1:nm .!= k])
        end
    end
end

# The last mesh needs more than twice the bits of `Float32`.
const GRADED = ([0, 1 // 1000, 1], [0, 1 // 10_000, 1 // 4, 1],
    [0; [1 // 10^k for k in 7:-1:0]], [0, 1 // big(10)^30, 1 // 10^15, 1 // 10, 1])

@testset "graded meshes, $T, degree $p, $(length(mesh) - 1) cells" for T in (
        Float32, Float64, BigFloat),
    p in (3, 5, 7),
    mesh in GRADED
    breaks = T.(mesh)
    b = SplineFourierBasis(breaks, p, DoubleFourierBasis{T}(p, 0; parity = :cosine))
    nb, nm = nbasis(b)
    space, blocks = regular_space(b)
    # Column d + 1: the first p + 1 coefficients of ρ^d, from its values in the first cell.
    powers = setprecision(BigFloat, 1024) do
        x = breaks[2] * big.(0:p) / p
        P = spline_values(breaks, p, x, 0)[:, 1:(p + 1)] \ (x / breaks[2]) .^ (0:p)'
        P ./ maximum(abs, P; dims = 1)
    end
    for (k, block) in enumerate(blocks)
        m = k - 1
        E = stack(reshape(embed(space, T.(1:nunknowns(space) .== i)), nb, nm)[:, k]
        for i in block)
        lost, added = setprecision(BigFloat, 1024) do
            A, F = powers[:, (m + 1):2:end], big.(E[1:(p + 1), :])
            Q = qr(A).Q * Matrix{BigFloat}(I, size(A)...)
            maximum(norm(a - F * (F' * a)) / norm(a) for a in eachcol(A)),
            maximum(norm(f - Q * (Q' * f)) for f in eachcol(F))
        end
        @test lost ≤ 100 * eps(T)
        @test added ≤ 100 * eps(T)
        # Each spline that vanishes in the first cell has an unknown of its own.
        outer = nb - p - 1
        @test E[(p + 2):nb, :] == [zeros(outer, length(block) - outer) I]
    end
end

@testset "the radial scale, $T, degree $p" for T in (Float32, Float64), p in (3, 5)
    # The regular functions of ρ/s have the same coefficients. h⁻⁵ overflows in `Float32`.
    embedding(s) = regular_space(SplineFourierBasis(
        T[0, s / 8, s], p, DoubleFourierBasis{T}(p, 0; parity = :cosine)))[1]
    unit = embedding(1.0)
    y = coefficients_of(T, nunknowns(unit))
    for s in (1e-8, 1e8)
        @test norm(embed(embedding(s), y) - embed(unit, y)) ≤ 100 * eps(T) * norm(y)
    end
end

@testset "the boundary fixes the last coefficient, $n cells" for n in (1, 2, 3)
    b = SplineFourierBasis(range(0, 1, n + 1), 3, DoubleFourierBasis(3, 0; parity = :cosine))
    boundary = [2.0, -3.0, 0.1, 0.7]
    space, = regular_space(b, boundary)
    y = coefficients_of(Float64, nunknowns(space))
    @test reshape(extend(space, y), nbasis(b))[end, :] == boundary
    @test all(iszero, reshape(embed(space, y), nbasis(b))[end, :])
end

@testset "the precision of a `BigFloat` space, $bits bits" for bits in (100, 256, 400)
    setprecision(BigFloat, bits) do
        b = SplineFourierBasis(big.([0, 1]), 3, DoubleFourierBasis{BigFloat}(2, 0))
        space, = regular_space(b, big.([1, 2, 3, 4, 5]) / 3)
        @test all(x -> precision(x) == bits, space.E)
        @test all(x -> precision(x) == bits, space.c₀)
    end
end

@testset "many cells" begin
    # No dense matrix of splines by unknowns: it would take 8nb² bytes.
    b = SplineFourierBasis(range(0, 1, 2001), 3, DoubleFourierBasis(0, 0))
    nb = first(nbasis(b))
    @test min_allocated(zeros, nb, nb) ≥ 8nb^2
    @test min_allocated(regular_space, b) < nb^2
    @test min_allocated(regular_space, b, [1.0]) < nb^2
end

@testset "degrees 0 and 1" begin
    # Degree 0: the value of m > 0 vanishes. Degree 1: also the slope of an even m.
    for (p, sizes) in ((0, [2, 1, 1]), (1, [2, 2, 1]))
        b = SplineFourierBasis([0, 0.5, 1], p, DoubleFourierBasis(2, 0; parity = :cosine))
        _, blocks = regular_space(b)
        @test length.(blocks) == sizes
    end
    # One constant, and its value is fixed: no unknown is left.
    b = SplineFourierBasis([0, 1], 0, DoubleFourierBasis(0, 0))
    space, blocks = regular_space(b, [2.0])
    @test blocks == [1:0]
    @test extend(space, Float64[]) == [2.0]
end

@testset "a regular and an irregular function" begin
    # ρ² and ρ² cos 2θ are polynomials in ρ cos θ and ρ sin θ, and ρ² cos θ is not.
    b = SplineFourierBasis([0, 0.3, 1], 3, DoubleFourierBasis(2, 0; parity = :cosine))
    space, = regular_space(b)
    distance(c) = norm(c - extend(space, coordinates(space, c)))
    x = range(0, 1, 9)
    ρ² = radial_matrix(tabulate(b, (x, [0.0], [0.0])), 0) \ x .^ 2
    zero_mode = zeros(5)
    @test distance([ρ²; zero_mode; zero_mode]) ≤ 1e-13
    @test distance([zero_mode; ρ²; zero_mode]) > 1e-2
    @test distance([zero_mode; zero_mode; ρ²]) ≤ 1e-13
end

@testset "the shift of the boundary" begin
    # A smooth function with boundary values of its own is a point of the affine space.
    b = SplineFourierBasis([0, 0.3, 1], 3, DoubleFourierBasis(2, 0; parity = :cosine))
    space, = regular_space(b, [2.0, -3.0, 0.5])
    x = range(0, 1, 9)
    B = radial_matrix(tabulate(b, (x, [0.0], [0.0])), 0)
    c = vec(B \ [2 * x .^ 2 -3 * x .^ 3 x .^ 2 / 2])
    @test norm(c - extend(space, coordinates(space, c))) ≤ 1e-13 * norm(c)
end

@testset "a boundary that contradicts the axis" begin
    b = SplineFourierBasis([0, 1], 2, DoubleFourierBasis(3, 0; parity = :cosine))
    @test_throws r"^ArgumentError: .*the mode m = 3" regular_space(b, [1, 1, 1, 1e-3])
    space, blocks = regular_space(b, [1, 1, 1, 0])
    @test isempty(blocks[4])
    @test iszero(extend(space, ones(nunknowns(space)))[10:12])
    # Two cells have a function of the same mode with any boundary value.
    two = SplineFourierBasis([0, 0.5, 1], 2, DoubleFourierBasis(3, 0; parity = :cosine))
    space, = regular_space(two, [1, 1, 1, 1e-3])
    @test extend(space, ones(nunknowns(space)))[end] ≈ 1e-3
end

@testset "invalid boundaries" begin
    b = SplineFourierBasis([0, 1], 2, DoubleFourierBasis(3, 0; parity = :cosine))
    for n in (0, 3, 5)
        @test_throws r"^DimensionMismatch: the boundary has" regular_space(b, zeros(n))
    end
    for bad in (NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: a boundary value is not finite" regular_space(
            b, [1, bad, 1, 0])
    end
    # A number that is finite in `Float64` and not in the type of the basis.
    small = SplineFourierBasis([0, 1], 2, DoubleFourierBasis{Float32}(0, 0))
    @test_throws r"^ArgumentError: a boundary value is not finite" regular_space(small, [1e300])
end
