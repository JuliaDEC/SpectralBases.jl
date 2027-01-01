# Conventions

**Phase.** The phase of two angles is ``m\theta - n\,n_\mathrm{fp}\zeta``, with the minus sign. The
phase of one angle is ``+n\,n_\mathrm{fp}\zeta``.

**Mode numbers.** ``N`` and ``n`` count per field period, and `nfp` is the number of field periods. The
entry `k` of [`modes`](@ref) holds the full numbers, ``(m, -n\,n_\mathrm{fp})``, so a program that reads
`k` needs no `nfp`. The derivative in an angle multiplies with the entry of `k`, sign included.

**Angles.** All angles are in radians. ``\theta`` has the period ``2\pi``, and ``\zeta`` is the angle of
the full torus with the period ``2\pi``. A field period has the length ``2\pi/n_\mathrm{fp}``. No point
is reduced to one period.

**Radius.** ``\rho = 0`` is the axis. The last break is the boundary. It is 1 in many applications, and
any positive number here.

**Factors of ``2\pi``.** The functions are not normalised: the mean of the square over the angles is 1 for
the constant and ``\frac12`` for every other function. The package has no integral, so no factor ``2\pi`` is
hidden in a table.

**Storage.** The first index runs first, as in Julia. The coefficients of a spline–Fourier basis have the
splines as rows and the modes as columns. An array of values has one dimension per variable, in the order
``\rho``, ``\theta``, ``\zeta``.

**Order of the functions.** The cosines come first, and then the sines, each in the order of ``m`` and then
``n``. The splines have the order of their supports, from the axis to the boundary.

**Operators.** An operator is a tuple of derivative orders, one per variable: `(0, 1, 0)` is
``\partial/\partial\theta`` of a function of ``\rho``, ``\theta`` and ``\zeta``.

**Number types.** The type of a basis is the one of its breaks, points and tables. `Float32`, `Float64` and
`BigFloat` are tested. Points of another type are converted.

**Units.** The package has none.
