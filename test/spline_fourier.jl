using ForwardDiff: ForwardDiff
using FunctionSpacesBase
using FunctionSpacesBase: interface_violations
using LinearAlgebra
using SpectralBases
using SpectralBases: radial_matrix
using Test

include("helpers/reference.jl")

const OPERATORS = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0),
    (1, 0, 1), (0, 1, 1), (0, 2, 0), (0, 0, 2), (3, 0, 0))

@testset "values, $T, degree $p" for T in (Float32, Float64, BigFloat), p in (0, 1, 2, 3, 5)

    breaks = T[0, 1 // 8, 1 // 2, 1]
    angular = DoubleFourierBasis{T}(2, 1; nfp = 3)
    b = SplineFourierBasis(breaks, p, angular)
    @test b isa AbstractFieldBasis{T, 3}
    @test nbasis(b) == (3 + p, 15)
    @test ndofs(b) == (3 + p) * 15
    @test modes(b) == modes(angular)

    ρ = T[0, 1 // 16, 1 // 8, 1 // 3, 9 // 10, 1]
    θ, ζ = T[0, 1 // 3, 2, 5], T[-1, 1 // 7, 3]
    table, c = tabulate(b, (ρ, θ, ζ)), coefficients_of(T, ndofs(b))
    @test (size(table), ndofs(table), eltype(table)) == ((6, 4, 3), ndofs(b), T)
    C = reshape(c, nbasis(b))
    ops = filter(op -> op[1] ≤ p, OPERATORS)
    for (v, op) in zip(values_of(table, c, ops), ops)
        d, q, r = op
        B = spline_values(breaks, p, ρ, d)
        @test norm(radial_matrix(table, d) - B) ≤ 1000 * eps(T) * norm(B)
        A = [mode_value(k, (s, t), (q, r)) for k in modes(b), s in θ, t in ζ]
        f = reshape(B * C * reshape(A, 15, 12), 6, 4, 3)
        @test eltype(v) === T
        @test norm(v - f) ≤ 1000 * eps(T) * 2^q * 3^r * norm(B) * norm(c)
    end
    @test isempty(interface_violations(table, ops))
    # The coefficients can be a matrix with one row per spline and one column per mode.
    @test values_of(table, C, ops) == values_of(table, c, ops)
    w = (reshape(coefficients_of(T, 72), 6, 4, 3),)
    @test assemble_dual!(zero(C), table, w, ((0, 1, 0),)) ==
          reshape(assemble_dual!(zero(c), table, w, ((0, 1, 0),)), nbasis(b))
end

@testset "the dual adds" begin
    b = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1))
    table = tabulate(b, ([0.2, 0.7], [0.1], [0.3, 0.4]))
    w, op = (reshape([1.0, 2, 3, 4], 2, 1, 2),), ((0, 0, 0),)
    c̄ = assemble_dual!(zeros(45), table, w, op)
    @test norm(c̄) > 0.1
    @test assemble_dual!(fill(7.0, 45), table, w, op) ≈ 7 .+ c̄
    # Two terms are the sum of each alone.
    dρ = ((1, 0, 0),)
    @test assemble_dual!(zeros(45), table, (w..., w...), (op..., dρ...)) ≈
          c̄ + assemble_dual!(zeros(45), table, w, dρ)
end

@testset "dual numbers as coefficients" begin
    b = SplineFourierBasis([0, 0.5, 1], 3, DoubleFourierBasis(1, 1))
    table = tabulate(b, ([0.2, 0.7], [0.0, 1.0, 5.0], [-1.0, 3.0]))
    c, v = coefficients_of(Float64, 45), coefficients_of(Float64, 46)[2:end]
    x = ForwardDiff.Dual{Nothing}.(c, v)
    ops = OPERATORS[1:4]
    for (a, e) in zip(values_of(table, x, ops), values_of(table, v, ops))
        @test isapprox(ForwardDiff.partials.(a, 1), e; rtol = 1e-13)
    end
end

@testset "invalid breaks and degrees" begin
    A = DoubleFourierBasis(1, 1)
    for breaks in (Float64[], [0.0], [0, 0.5, 0.5, 1], [0, 1, 0.5], [0, NaN, 1], [
        0, 1, Inf])
        @test_throws r"^ArgumentError: .*breakpoints" SplineFourierBasis(breaks, 3, A)
    end
    for breaks in ([0.1, 1], [-1, 1])
        @test_throws r"^ArgumentError: the first break" SplineFourierBasis(breaks, 3, A)
    end
    @test_throws r"^ArgumentError: the degree" SplineFourierBasis([0, 1], -1, A)
end

@testset "the number type is that of the angular basis" begin
    b = SplineFourierBasis(0:2, 3, DoubleFourierBasis{Float32}(1, 1))
    @test b isa SplineFourierBasis{Float32}
    @test eltype(radial_matrix(tabulate(b, ([0.5], [0.0], [0.0])), 0)) === Float32
end

@testset "a caller that changes its breaks" begin
    breaks = [0, 0.5, 1]
    b = SplineFourierBasis(breaks, 3, DoubleFourierBasis(1, 1))
    points, c = ([0.1, 0.6], [0.0], [0.0]), coefficients_of(Float64, 45)
    before = value_of(tabulate(b, points), c, (0, 0, 0))
    breaks[2] = 0.9
    @test value_of(tabulate(b, points), c, (0, 0, 0)) == before
end

@testset "points at the edges" begin
    b = SplineFourierBasis([0, 0.5, 2], 2, DoubleFourierBasis(1, 1))
    for ρ in (-0.1, nextfloat(2.0), NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: a radial point" tabulate(b, ([0.5, ρ], [0.0], [0.0]))
    end
    infinite = r"^DomainError with -?Inf:\nan angle is infinite"
    @test_throws infinite tabulate(b, ([0.5], [Inf], [0.0]))
    @test_throws infinite tabulate(b, ([0.5], [0.0], [-Inf]))
    u = value_of(tabulate(b, ([0, 2], [0.0, NaN], 0:2)), ones(36), (0, 0, 0))
    @test size(u) == (2, 2, 3)
    @test all(isnan, u[:, 2, :]) && !any(isnan, u[:, 1, :])
    # No points in one of the variables.
    for (points, shape) in ((Float64[], [0.0], [0.0]) => (0, 1, 1),
        ([0.5], Float64[], [0.0]) => (1, 0, 1))
        table = tabulate(b, points)
        @test size(value_of(table, ones(36), (0, 0, 0))) == shape
        @test assemble_dual!(ones(36), table, (zeros(shape),), ((0, 0, 0),)) == ones(36)
    end
end

@testset "arrays and operators that do not fit" begin
    b = SplineFourierBasis([0, 0.5, 1], 2, DoubleFourierBasis(1, 1))
    table = tabulate(b, ([0, 1], [0.0, 1.0], 0:2))
    c, u = ones(36), ones(2, 2, 3)
    op = (0, 0, 0)
    for f! in (eval_and_derivs!, (u, t, c, ops) -> assemble_dual!(c, t, u, ops))
        for wrong in (ones(35), ones(9, 4))
            @test_throws r"^DimensionMismatch: the coefficients" f!(
                (u,), table, wrong, (op,))
        end
        for v in (ones(2, 6), ones(3, 2, 2))
            @test_throws r"^DimensionMismatch: an array of values" f!(
                (u, v), table, c, (op, op))
        end
        @test_throws r"^DimensionMismatch: there are" f!((), table, c, (op,))
        @test_throws r"^ArgumentError: the radial order 3" f!(
            (u, u), table, c, (op, (3, 0, 0)))
        for bad in ((0, 0), (0, 0, -1), (-1, 0, 0))
            @test_throws r"^ArgumentError: the operator" f!((u, u), table, c, (op, bad))
        end
    end
    @test all(==(1), c) && all(==(1), u)
    for d in (-1, 3)
        @test_throws r"^ArgumentError: the radial order" radial_matrix(table, d)
    end
end
