using ForwardDiff: ForwardDiff
using FunctionSpacesBase
using FunctionSpacesBase: interface_violations
using LinearAlgebra
using SpectralBases
using Test

include("helpers/reference.jl")

const TYPES = (Float32, Float64, BigFloat)
const PARITIES = (:both, :cosine, :sine)

# The cosines and the sines of the phases in the order of the list, without the sine of zero.
function expected_modes(phases, parity)
    cosines = [(; k, sine = false) for k in phases]
    sines = [(; k, sine = true) for k in phases if any(!=(0), k)]
    return parity === :both ? [cosines; sines] : parity === :cosine ? cosines : sines
end

@testset "one angle, $T, $parity" for T in TYPES, parity in PARITIES

    b = FourierBasis{T}(3; nfp = 2, parity)
    @test modes(b) == expected_modes([(0,), (2,), (4,), (6,)], parity)
    @test ndofs(b) == nbasis(b) == length(modes(b))
    @test b isa AbstractFieldBasis{T, 1}

    x = T[0, 1 // 3, 2, -5]
    table, c = tabulate(b, (x,)), coefficients_of(T, ndofs(b))
    @test (size(table), ndofs(table), eltype(table)) == ((4,), ndofs(b), T)
    ops = ntuple(d -> (d - 1,), 6)
    for (v, op) in zip(values_of(table, c, ops), ops)
        f = [sum(a * mode_value(k, (t,), op) for (a, k) in zip(c, modes(b))) for t in x]
        @test eltype(v) === T
        @test norm(v - f) ≤ 100 * eps(T) * 6^op[1] * norm(c)
    end
    @test isempty(interface_violations(table, ops))
end

# The phases (m, -5n) for 0 ≤ m ≤ 3 and |n| ≤ 2, by hand.
const RECTANGLE = [(0, 0), (0, -5), (0, -10),
    (1, 10), (1, 5), (1, 0), (1, -5), (1, -10),
    (2, 10), (2, 5), (2, 0), (2, -5), (2, -10),
    (3, 10), (3, 5), (3, 0), (3, -5), (3, -10)]
const ELLIPSE = [
    (0, 0), (0, -5), (0, -10), (1, 5), (1, 0), (1, -5), (2, 5), (2, 0), (2, -5),
    (3, 0)]

@testset "two angles, $T, $parity, $truncation" for T in TYPES, parity in PARITIES,
    (truncation, phases) in ((:rectangular, RECTANGLE), (:elliptic, ELLIPSE))
    b = DoubleFourierBasis{T}(3, 2; nfp = 5, parity, truncation)
    @test modes(b) == expected_modes(phases, parity)
    @test b isa AbstractFieldBasis{T, 2}

    θ, ζ = T[0, 1 // 3, 2, 5], T[-1, 1 // 7, 3]
    table, c = tabulate(b, (θ, ζ)), coefficients_of(T, ndofs(b))
    @test size(table) == (4, 3)
    ops = ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2), (2, 1))
    for (v, op) in zip(values_of(table, c, ops), ops)
        f = [sum(a * mode_value(k, (s, t), op) for (a, k) in zip(c, modes(b)))
             for s in θ, t in ζ]
        @test norm(v - f) ≤ 1000 * eps(T) * 3^op[1] * 10^op[2] * norm(c)
    end
    @test isempty(interface_violations(table, ops))
end

@testset "defaults" begin
    @test FourierBasis(2) isa FourierBasis{Float64, 1}
    @test DoubleFourierBasis(2, 1) isa DoubleFourierBasis{Float64}
    @test modes(FourierBasis(2)) == modes(FourierBasis{Float32}(2; nfp = 1, parity = :both))
    @test modes(DoubleFourierBasis(2, 1)) ==
          modes(DoubleFourierBasis{Float32}(
        2, 1; nfp = 1, parity = :both, truncation = :rectangular))
    # The product of the two mode numbers is larger than the largest `Int8`.
    @test modes(DoubleFourierBasis(Int8(12), Int8(11); truncation = :elliptic)) ==
          modes(DoubleFourierBasis(12, 11; truncation = :elliptic))
end

@testset "dimensions" begin
    @test ndofs(DoubleFourierBasis(4, 3)) == 63
    @test ndofs(DoubleFourierBasis(4, 3; parity = :cosine)) == 32
    @test ndofs(DoubleFourierBasis(4, 0; truncation = :elliptic)) == 9
    @test ndofs(DoubleFourierBasis(0, 3; truncation = :elliptic)) == 7
    @test ndofs(DoubleFourierBasis(0, 0)) == 1
end

@testset "the mass matrix" begin
    b, n = DoubleFourierBasis(3, 2), 16
    x = [2π * i / n for i in 1:n]
    table = tabulate(b, (x, x))
    F = stack(vec(value_of(table, e, (0, 0))) for e in eachcol(Matrix(1.0I, 35, 35)))
    @test norm(F'F / n^2 - Diagonal([1; fill(0.5, 34)]), Inf) ≤ 1e-13
end

@testset "a derivative of a high order" begin
    # 40^13 is larger than the largest `Int`.
    b = FourierBasis(1; nfp = 40)
    u = value_of(tabulate(b, ([0.3],)), [0.0, 0.0, 1.0], (13,))
    @test u ≈ [mode_value((; k = (40,), sine = true), (0.3,), (13,))]
end

@testset "invalid bases" begin
    @test_throws r"^ArgumentError: a mode number is negative" FourierBasis(-1)
    @test_throws r"^ArgumentError: a mode number is negative" DoubleFourierBasis(-1, 2)
    @test_throws r"^ArgumentError: a mode number is negative" DoubleFourierBasis(1, -2)
    for nfp in (0, -1)
        @test_throws r"^ArgumentError: the number of field periods" FourierBasis(2; nfp)
        @test_throws r"^ArgumentError: the number of field periods" DoubleFourierBasis(
            1, 2; nfp)
    end
    for T in (Int, Real, AbstractFloat, ComplexF64)
        @test_throws r"^ArgumentError: the element type" FourierBasis{T}(2)
        @test_throws r"^ArgumentError: the element type" DoubleFourierBasis{T}(2, 1)
    end
    for parity in (:even, "both", missing, nothing)
        @test_throws r"^ArgumentError: the parity" FourierBasis(2; parity)
        @test_throws r"^ArgumentError: the parity" DoubleFourierBasis(2, 1; parity)
    end
    for truncation in (:round, "elliptic", missing, nothing)
        @test_throws r"^ArgumentError: the truncation" DoubleFourierBasis(1, 1; truncation)
    end
    @test_throws r"^ArgumentError: the basis holds no function" FourierBasis(
        0; parity = :sine)
    @test_throws r"^ArgumentError: the basis holds no function" DoubleFourierBasis(
        0, 0; parity = :sine)
    overflow = r"^OverflowError: .* overflowed for type"
    @test_throws overflow FourierBasis(4; nfp = typemax(Int) ÷ 2)
    @test_throws overflow DoubleFourierBasis(0, 4; nfp = typemax(Int) ÷ 2)
    # One number alone is larger than the largest `Int`.
    inexact = r"^InexactError: Int64\(1180591620717411303424\)"
    @test_throws inexact FourierBasis(2; nfp = big(2)^70)
    @test_throws inexact DoubleFourierBasis(big(2)^70, 1)
end

@testset "points at the edges" begin
    b = DoubleFourierBasis(1, 1)
    c = ones(ndofs(b))
    for basis in (b, DoubleFourierBasis(0, 0)), bad in (Inf, -Inf)

        infinite = r"^DomainError with -?Inf:\nan angle is infinite"
        @test_throws infinite tabulate(basis, ([0.0, bad], [0.0]))
        @test_throws infinite tabulate(basis, ([0.0], [bad]))
    end
    u = value_of(tabulate(b, ([0.0, NaN], 0:2)), c, (0, 0))
    @test all(isnan, u[2, :]) && !any(isnan, u[1, :])
    @test size(value_of(tabulate(b, (Float64[], [0.0, 1.0])), c, (1, 0))) == (0, 2)
end

@testset "arrays and operators that do not fit" begin
    table = tabulate(DoubleFourierBasis(1, 1), ([0.0, 1.0], [0.0, 1.0, 2.0]))
    c, u = ones(9), ones(2, 3)
    op = (0, 0)
    for f! in (eval_and_derivs!, (u, t, c, ops) -> assemble_dual!(c, t, u, ops))
        @test_throws r"^DimensionMismatch: the coefficients" f!((u,), table, ones(8), (op,))
        @test_throws r"^DimensionMismatch: the coefficients" f!(
            (u,), table, ones(9, 1), (op,))
        for v in (ones(3, 2), ones(6), ones(2, 4))
            @test_throws r"^DimensionMismatch: an array of values" f!((v,), table, c, (op,))
            @test_throws r"^DimensionMismatch: an array of values" f!(
                (u, v), table, c, (op, op))
        end
        @test_throws r"^DimensionMismatch: there are" f!((), table, c, (op,))
        @test_throws r"^DimensionMismatch: there are" f!((u, u), table, c, (op,))
        for bad in ((0,), (0, 0, 0), (-1, 0), (0, 1.0))
            @test_throws r"^ArgumentError: the operator" f!((u, u), table, c, (op, bad))
        end
    end
    # No refused call changes an array.
    @test all(==(1), c) && all(==(1), u)
end
