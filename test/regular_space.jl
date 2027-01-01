using ForwardDiff: ForwardDiff
using FunctionSpacesBase
using FunctionSpacesBase: coordinates, embed, extend, nunknowns
using LinearAlgebra
using SpectralBases
using SpectralBases: radial_matrix
using Test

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

@testset "degrees 0 and 1" begin
    # Degree 0: the value of m > 0 vanishes. Degree 1: also the slope of an even m.
    for (p, sizes) in ((0, [2, 1, 1]), (1, [2, 2, 1]))
        b = SplineFourierBasis([0, 0.5, 1], p, DoubleFourierBasis(2, 0; parity = :cosine))
        _, blocks = regular_space(b)
        @test length.(blocks) == sizes
    end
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
