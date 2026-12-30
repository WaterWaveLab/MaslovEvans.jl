# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    SparseCompoundPlan

Use this alias for the sparse additive compound of
[Chardard et al. (2011)](@cite:Chardard2011a), equation (3.11).
Construct the table with `compound_plan`.

```jldoctest
julia> using MaslovEvans

julia> compound_plan(4, 2) isa SparseCompoundPlan
true
```
"""
const SparseCompoundPlan = ExteriorAlgebraPlan

"""
    wedge_basis(m::Int, k::Int)

List the increasing index sets in lexical order for `0 ⩽ k ⩽ m` as in
[Chardard (2009)](@cite:Chardard2009a), Section 2.1.
The empty set indexes scalars.

```jldoctest
julia> using MaslovEvans

julia> wedge_basis(3, 2) == [[1, 2], [1, 3], [2, 3]]
true
```
"""
function wedge_basis(m::Int, k::Int)
    0 <= k <= m || throw(ArgumentError("Require 0 ⩽ k ⩽ m."))
    basis = Vector{Vector{Int}}(undef, binomial(m, k))
    a = collect(1:k)
    for i in eachindex(basis)
        basis[i] = copy(a)
        j = k
        while j > 0 && a[j] == m - k + j
            j -= 1
        end
        j == 0 && break
        a[j] += 1
        for l in j+1:k
            a[l] = a[l-1] + 1
        end
    end
    return basis
end

"""
    compound_plan(m::Int, k::Int)

Prepare the diagonal sums and the `k(m−k)` signed replacements per column
of the additive compound. The entries follow equation (3.11) of
[Chardard et al. (2011)](@cite:Chardard2011a) and contain no scalar data.

```jldoctest
julia> using MaslovEvans

julia> p = compound_plan(6, 3); p.dim + length(p.offdiag_src)
200
```
"""
function compound_plan(m::Int, k::Int)
    basis = wedge_basis(m, k)
    dim = length(basis)
    index = Dict(a => i for (i, a) in enumerate(basis))
    nz = k * (m-k) * dim
    src, dst, row, col = ntuple(_ -> Vector{Int}(undef, nz), 4)
    signs = Vector{Int8}(undef, nz)
    p = 0
    for (j, a) in enumerate(basis), s in 1:k, i in 1:m
        i in a && continue
        b = copy(a)
        b[s] = i
        sort!(b)
        r = searchsortedfirst(b, i)
        p += 1
        src[p], dst[p], row[p], col[p] = j, index[b], i, a[s]
        signs[p] = isodd(r+s) ? -1 : 1
    end
    return ExteriorAlgebraPlan(m, k, dim, basis, basis, src, dst, row, col, signs)
end

function _check_compound(p::ExteriorAlgebraPlan, A, k)
    size(A) == (p.m, p.m) && p.k == k ||
        throw(DimensionMismatch("The matrix and exterior degree must match the plan."))
    Base.require_one_based_indexing(A)
end

@inline function _compound_diagonal(A, indices)
    d = zero(eltype(A))
    @inbounds for i in indices
        d += A[i,i]
    end
    return d
end

"""
    compound_matrix(A::AbstractMatrix, k::Int; plan = nothing)

Form the additive compound of a square matrix, the generator on exterior
powers from [Chardard et al. (2011)](@cite:Chardard2011a), Section 3.
An optional plan reuses the index table.

```jldoctest
julia> using MaslovEvans

julia> compound_matrix([1 2; 3 4], 2) == [5;;]
true
```
"""
function compound_matrix(A::AbstractMatrix, k::Int; plan = nothing)
    p = isnothing(plan) ? compound_plan(size(A, 1), k) : plan
    _check_compound(p, A, k)
    M = zeros(eltype(A), p.dim, p.dim)
    for j in 1:p.dim
        M[j,j] = _compound_diagonal(A, p.diag_indices[j])
    end
    for l in eachindex(p.offdiag_src)
        M[p.offdiag_dst[l], p.offdiag_src[l]] =
            p.offdiag_sign[l] * A[p.offdiag_row[l], p.offdiag_col[l]]
    end
    return M
end

"""
    compound_action!(out, plan::ExteriorAlgebraPlan, A, U)

Write the additive compound times `U` into a distinct output vector.
The sparse sums of [Chardard et al. (2011)](@cite:Chardard2011a),
equation (3.11), need no temporary array. Scalar arithmetic itself may
allocate at arbitrary precision.

```jldoctest
julia> using MaslovEvans

julia> compound_action!(zeros(1), compound_plan(2, 2), [1 2; 3 4], [2.0]) == [10.0]
true
```
"""
function compound_action!(out::AbstractVector, p::ExteriorAlgebraPlan, A::AbstractMatrix, U::AbstractVector)
    _check_compound(p, A, p.k)
    Base.require_one_based_indexing(out, U)
    length(out) == length(U) == p.dim || throw(DimensionMismatch("Wrong compound dimension."))
    (Base.mightalias(out, U) || Base.mightalias(out, A)) &&
        throw(ArgumentError("The compound output must not alias an input."))
    @inbounds for j in 1:p.dim
        out[j] = _compound_diagonal(A, p.diag_indices[j]) * U[j]
    end
    @inbounds for l in eachindex(p.offdiag_src)
        val = A[p.offdiag_row[l], p.offdiag_col[l]] * U[p.offdiag_src[l]]
        out[p.offdiag_dst[l]] += p.offdiag_sign[l] == 1 ? val : -val
    end
    return out
end

"""
    wedge_product(u::AbstractVector, v::AbstractVector)

Return the lexical coordinates of the alternating product of two vectors
as in [Chardard (2009)](@cite:Chardard2009a), Chapter 2.
The product is bilinear also for complex data.

```jldoctest
julia> using MaslovEvans

julia> wedge_product([1, 0, 0], [0, 0, 1]) == [0, 1, 0]
true
```
"""
function wedge_product(u::AbstractVector, v::AbstractVector)
    length(u) == length(v) || throw(DimensionMismatch("Vector lengths must agree."))
    Base.require_one_based_indexing(u, v)
    return [u[i]*v[j] - u[j]*v[i] for i in 1:length(u) for j in i+1:length(u)]
end

"""
    frame_to_wedge(W::AbstractMatrix)

Return the maximal row minors of a frame in lexical order.
These are the Plücker coordinates of [Chardard et al. (2011)](@cite:Chardard2011a),
Sections 3 and 4.

```jldoctest
julia> using MaslovEvans

julia> frame_to_wedge([1 0; 0 1; 1 1]) == [1, 1, -1]
true
```
"""
function frame_to_wedge(W::AbstractMatrix)
    size(W,2) <= size(W,1) || throw(DimensionMismatch("A frame must have at least as many rows as columns."))
    Base.require_one_based_indexing(W)
    return [generic_det(view(W, a, :)) for a in wedge_basis(size(W)...)]
end

"""
    wedge_pairing(S::AbstractVector, U::AbstractVector, m::Int, k::Int)

Compute the coefficient of `e₁ ∧ ⋯ ∧ eₘ` in `S ∧ U` for degrees `m−k` and
`k`. The order is the column order of the concatenated frames, including
its permutation sign. See [Chardard and Bridges (2015)](@cite:Chardard2015),
Section 5, for the relation to symplectic determinants.

```jldoctest
julia> using MaslovEvans

julia> wedge_pairing([0, 1], [1, 0], 2, 1)
-1
```
"""
function wedge_pairing(S::AbstractVector, U::AbstractVector, m::Int, k::Int)
    basis = wedge_basis(m, m-k)
    Base.require_one_based_indexing(S, U)
    length(basis) == length(S) == length(U) || throw(DimensionMismatch("Wrong exterior dimensions."))
    value = zero(promote_type(eltype(S), eltype(U)))
    # Complementation reverses the lexical order.
    for (i, a) in enumerate(basis)
        term = S[i] * U[end+1-i]
        value += isodd(sum(a) - (m-k)*(m-k+1)÷2) ? -term : term
    end
    return value
end

"""
    induced_reversor(R::AbstractMatrix, k::Int)

Form the multiplicative exterior power of a square map `R` using all
minors of order `k`. This lifts a reversor as in
[Chardard et al. (2011)](@cite:Chardard2011a), Section 3.1.

```jldoctest
julia> using MaslovEvans

julia> induced_reversor([0 1; 1 0], 2) == [-1;;]
true
```
"""
function induced_reversor(R::AbstractMatrix, k::Int)
    m = size(R, 1)
    size(R, 2) == m || throw(DimensionMismatch("Expected a square map."))
    Base.require_one_based_indexing(R)
    basis = wedge_basis(m, k)
    return [generic_det(view(R, a, b)) for a in basis, b in basis]
end

"""
    symplectic_two_form(n::Int, T = Float64)

Return `∑ⱼ eⱼ ∧ eₙ₊ⱼ` in lexical order. This invariant bivector is
annihilated by the second additive compound of a Hamiltonian generator,
as in [Chardard (2009)](@cite:Chardard2009a), Appendix D.

```jldoctest
julia> using MaslovEvans

julia> symplectic_two_form(2) == [0, 1, 0, 0, 1, 0]
true
```
"""
function symplectic_two_form(n::Int, ::Type{T} = Float64) where {T<:Number}
    return T[a[2] == n+a[1] for a in wedge_basis(2n, 2)]
end

# The quadrics are (ι_A U) ∧ U with |A| = n−1. Precompute the signed
# products once for an entire trajectory, including the linear ω ∧ U.
function _plucker_relations(n)
    n <= 2 && return nothing
    index = Dict(a => i for (i,a) in enumerate(wedge_basis(2n,n)))
    quad = Vector{NTuple{3,Int}}[]
    linear = Vector{Tuple{Int,Int}}[]
    larger = wedge_basis(2n,n+1)
    for a in wedge_basis(2n,n-1), b in larger
        terms = NTuple{3,Int}[]
        for (j, i) in enumerate(b)
            i in a && continue
            r = searchsortedfirst(a, i)
            lhs = index[insert!(copy(a), r, i)]
            rhs = index[deleteat!(copy(b), j)]
            push!(terms, (lhs, rhs, isodd(j+r) ? -1 : 1))
        end
        length(terms) > 2 && push!(quad, terms)
    end
    for b in wedge_basis(2n,n+2)
        terms = Tuple{Int,Int}[]
        for (j,i) in enumerate(b)
            i > n && break
            l = searchsortedfirst(b, i+n)
            l <= length(b) && b[l] == i+n || continue
            push!(terms, (index[deleteat!(copy(b), (j,l))], isodd(j+l) ? 1 : -1))
        end
        push!(linear, terms)
    end
    return (; quad, linear)
end

function _plucker_defect(U, n, relations)
    z = zero(real(eltype(U)))
    g = l = z
    if n == 2
        g = 2abs(U[1]*U[6] - U[2]*U[5] + U[3]*U[4])
        l = abs(U[2] + U[5])
    elseif n > 2
        for terms in relations.quad
            val = zero(eltype(U))
            for (i,j,s) in terms
                val += s * U[i] * U[j]
            end
            g = max(g, abs(val))
        end
        for terms in relations.linear
            val = zero(eltype(U))
            for (i,s) in terms
                val += s * U[i]
            end
            l = max(l, abs(val))
        end
    end
    return (; grassmann = g, lagrangian = l, total = max(g, l))
end

"""
    plucker_defect(U::AbstractVector, n::Int)

Measure the largest absolute Grassmann–Plücker and `ω ∧ U` residuals,
and their maximum `total`. The four-dimensional specialization uses
`U ∧ U` directly. These homogeneous tests assume a nonzero representative.
See [Chardard (2009)](@cite:Chardard2009a), Section 2.2.1.

```jldoctest
julia> using MaslovEvans

julia> plucker_defect([1, 0, 0, 0, 0, 0], 2).total
0
```
"""
function plucker_defect(U::AbstractVector, n::Int)
    _check_plucker(U, n)
    return _plucker_defect(U, n, _plucker_relations(n))
end

function _check_plucker(U, n)
    n >= 1 || throw(ArgumentError("Require n ⩾ 1."))
    Base.require_one_based_indexing(U)
    length(U) == binomial(2n,n) || throw(DimensionMismatch("Wrong number of Plücker coordinates."))
end

"""
    plucker_maslov_form(n::Int, T = Float64)

Return the coefficients `c` such that `sum(c .* Z) = det(X − iY)`
for the minors of `[X; Y]`. The contraction is bilinear. Each lower row
contributes `−i`, as in equations (4.4) and (4.5) of
[Chardard et al. (2011)](@cite:Chardard2011a). With this convention the
power in the general expansion in Section 4.2 is `(−i)^(n−r)`.

```jldoctest
julia> using MaslovEvans

julia> plucker_maslov_form(2) == [1, 0, -im, im, 0, -1]
true
```
"""
function plucker_maslov_form(n::Int, ::Type{T} = Float64) where {T<:Real}
    n >= 1 || throw(ArgumentError("Require n ⩾ 1."))
    return _maslov_coefficients(wedge_basis(2n,n), n, T)
end

function _maslov_coefficients(basis, n, T)
    c = zeros(Complex{T}, length(basis))
    for (i,a) in enumerate(basis)
        r = searchsortedlast(a,n)
        any(j -> a[j]+n in a, 1:r) && continue
        # Moving the selected top rows past the missing ones sorts
        # the row labels of the minor of [I  −iI].
        inversions = sum(view(a,1:r)) - r*(r+1)÷2
        z = Complex{T}(0,-1)^(n-r)
        c[i] = isodd(inversions) ? -z : z
    end
    return c
end

function _maslov_det(c, Z)
    value = zero(promote_type(eltype(c), eltype(Z)))
    for i in eachindex(c,Z)
        value += c[i] * Z[i]
    end
    return value
end

function _frame_blocks(W)
    n = size(W,2)
    size(W,1) == 2n && n > 0 || throw(DimensionMismatch("Expected a 2n × n frame."))
    Base.require_one_based_indexing(W)
    return view(W,1:n,:), view(W,n+1:2n,:)
end

function _unit_phase(g)
    isfinite(g) && !iszero(g) || throw(DomainError(g,"The Maslov determinant must be finite and nonzero."))
    return (g / abs(g))^2
end

"""
    maslov_angle_unit(Z::AbstractVector, n::Int)
    maslov_angle_unit(W::AbstractMatrix)

Evaluate the unit complex phase `G/conj(G)` from real Plücker coordinates
or a real Lagrangian frame. A zero determinant has no phase.
See [Chardard et al. (2011)](@cite:Chardard2011a), equations (2.6) and (4.5).

```jldoctest
julia> using MaslovEvans

julia> maslov_angle_unit([1.0; 1.0;;]) ≈ maslov_angle_unit([1.0, 1.0], 1) ≈ -im
true
```
"""
function maslov_angle_unit(Z::AbstractVector, n::Int)
    _check_plucker(Z,n)
    return _unit_phase(_maslov_det(plucker_maslov_form(n, _real_scalar_type(eltype(Z))), Z))
end
function maslov_angle_unit(W::AbstractMatrix)
    X, Y = _frame_blocks(W)
    return _unit_phase(generic_det(complex.(X) .- im .* Y))
end

"""
    souriau_matrix(W::AbstractMatrix)
    souriau_matrix(U_top::AbstractMatrix, U_bot::AbstractMatrix)
    souriau_matrix(W::AbstractMatrix, V_ref::AbstractMatrix)

Compute the symmetric unitary `(X−iY)(X+iY)⁻¹` from a real Lagrangian
frame or its two square blocks as in [Chardard et al. (2011)](@cite:Chardard2011a),
Section 10. Two tall frames request the relative matrix in the reference
basis of [Chardard (2009)](@cite:Chardard2009a), Section 1.1.2, with
the moving plane first here. The relative matrix preserves the reference
Gram metric and has eigenvalue one at an intersection.

```jldoctest
julia> using MaslovEvans

julia> W = [1.0; 1.0;;]; souriau_matrix(W, W) ≈ [1.0;;]
true
```
"""
function souriau_matrix(W::AbstractMatrix)
    return souriau_matrix(_frame_blocks(W)...)
end
function souriau_matrix(A::AbstractMatrix, B::AbstractMatrix)
    size(A) == size(B) || throw(DimensionMismatch("Both blocks or frames must have equal size."))
    if size(A,1) == size(A,2)
        return (complex.(A) .- im .* B) / (complex.(A) .+ im .* B)
    end
    X, Y = _frame_blocks(B)
    return (complex.(X) .- im .* Y) \ (souriau_matrix(A) * (complex.(X) .+ im .* Y))
end

"""
    souriau_polynomial_coeffs(Z::AbstractVector, n::Int)

Return coefficients in ascending powers of `μ` for
`det((X−iY) − μ(X+iY))`. Each top row supplies `1−μ` and each bottom
row supplies `−i(1+μ)`. This gives equation (10.16) of
[Chardard et al. (2011)](@cite:Chardard2011a) when `n = 3`.

```jldoctest
julia> using MaslovEvans

julia> souriau_polynomial_coeffs([1, 1], 1) == [1-im, -1-im]
true
```
"""
function souriau_polynomial_coeffs(Z::AbstractVector, n::Int)
    _check_plucker(Z, n)
    T = _real_scalar_type(eltype(Z))
    basis = wedge_basis(2n,n)
    c = _maslov_coefficients(basis,n,T)
    groups = zeros(Complex{T}, n+1)
    for (i,a) in enumerate(basis)
        groups[1+searchsortedlast(a,n)] += c[i]*Z[i]
    end
    p = zero(groups)
    for r in 0:n, j in 0:r, k in 0:n-r
        factor = T(binomial(r,j)) * T(binomial(n-r,k))
        p[1+j+k] += (isodd(j) ? -factor : factor) * groups[1+r]
    end
    return p
end

function _principal_angle(z)
    θ = angle(z)
    πT = oftype(θ,π)
    return θ <= -πT ? πT : θ
end

# A near-multiple polynomial root can lose nearly all of its digits.
# Recover a well-conditioned chart by setting a largest row minor to I.
function _plucker_frame(Z,n)
    basis = wedge_basis(2n,n)
    idx = Dict(a => j for (j,a) in enumerate(basis))
    pivot = argmax(abs.(Z))
    rows = basis[pivot]
    W = zeros(float(eltype(Z)),2n,n)
    for j in 1:n
        W[rows[j],j] = one(eltype(W))
        for i in 1:2n
            i in rows && continue
            b = sort!(vcat(rows[1:j-1],i,rows[j+1:end]))
            r = searchsortedfirst(b,i)
            val = Z[idx[b]] / Z[pivot]
            W[i,j] = isodd(r+j) ? -val : val
        end
    end
    return W
end

"""
    souriau_subangles(W::AbstractMatrix)
    souriau_subangles(Z::AbstractVector, n::Int)

Return the sorted principal arguments in `(−π, π]` of the Souriau
eigenvalues. The exterior version solves the polynomial of
[Chardard et al. (2011)](@cite:Chardard2011a), Section 10.1, and uses
a frame of minors to resolve clustered roots.

```jldoctest
julia> using MaslovEvans

julia> souriau_subangles([1.0, 1.0], 1) ≈ [-π/2]
true
```
"""
function souriau_subangles(W::AbstractMatrix)
    vals = generic_eigen(souriau_matrix(W); vectors = false).values
    return sort!(_principal_angle.(vals))
end
function souriau_subangles(Z::AbstractVector, n::Int)
    p = souriau_polynomial_coeffs(Z,n)
    T = real(eltype(p))
    iszero(p[end]) && throw(DomainError(p,"The Souriau polynomial lost its leading term."))
    n == 1 && return [_principal_angle(-p[1]/p[2])]
    roots = if n == 2
        d = sqrt(p[2]^2 - 4p[1]*p[3])
        [(-p[2]+d)/(2p[3]), (-p[2]-d)/(2p[3])]
    else
        M = zeros(eltype(p),n,n)
        for j in 1:n-1
            M[j+1,j] = one(T)
        end
        M[:,end] .= .-view(p,1:n) ./ p[end]
        generic_eigen(M; vectors = false).values
    end
    if any(z -> abs(abs(z)-1) > 64n*eps(T), roots) ||
       any(abs(roots[j]-roots[k]) < T(4)*eps(T)^(one(T)/n) for j in 2:n for k in 1:j-1)
        return souriau_subangles(_plucker_frame(Z,n))
    end
    return sort!(_principal_angle.(roots))
end
