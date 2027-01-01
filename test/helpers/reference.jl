# Reference formulas, written from the definitions and evaluated in `BigFloat`, and the calls that the
# test files share.

# The derivative of order d of the sine or the cosine of x.
wave(sine, x, d) = sine ? sin(x + d * big(π) / 2) : cos(x + d * big(π) / 2)

# The derivative of the orders `op` of the sine or the cosine of k ⋅ x at the point x.
function mode_value((; k, sine), x, op)
    return prod(big.(k) .^ op) * wave(sine, sum(k .* big.(x)), sum(op))
end

# The i-th B-spline of the degree p on the knots t at x, by the recursion of its definition. The cell
# is that of x₀, so that the formula is one polynomial in x, and the last cell holds its right end.
function bspline(t, p, i, x, x₀)
    if p == 0
        right_end = x₀ == t[end] == t[i + 1]
        return t[i] < t[i + 1] && (t[i] ≤ x₀ < t[i + 1] || right_end) ? one(x) : zero(x)
    end
    left, right = t[i + p] - t[i], t[i + p + 1] - t[i + 1]
    rising = left > 0 ? (x - t[i]) / left * bspline(t, p - 1, i, x, x₀) : zero(x)
    falling = right > 0 ? (t[i + p + 1] - x) / right * bspline(t, p - 1, i + 1, x, x₀) :
              zero(x)
    return rising + falling
end

nth_derivative(f, d) = d == 0 ? f : x -> ForwardDiff.derivative(nth_derivative(f, d - 1), x)

# The derivatives of order d of the clamped B-splines at the points ρ: one row per point.
function spline_values(breaks, p, ρ, d)
    y = big.(breaks)
    t = [fill(y[1], p); y; fill(y[end], p)]
    return [nth_derivative(x -> bspline(t, p, i, x, big(r)), d)(big(r))
            for r in ρ, i in 1:(length(y) + p - 1)]
end

# A vector of numbers of their own, between -1 and 1.
coefficients_of(T, n) = T[cospi(T(3k^2 + k) / 7) for k in 1:n]

# The values of the operators, written over arrays of `NaN`.
function values_of(table, c, ops)
    u = map(_ -> fill(convert(eltype(c), NaN), size(table)), ops)
    return eval_and_derivs!(u, table, c, ops)
end
value_of(table, c, op) = only(values_of(table, c, (op,)))
