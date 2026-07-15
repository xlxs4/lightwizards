struct ABCD{T} <: FieldMatrix{2,2,T}
    # oo: We define A,C,B,D because the fields of a FieldMatrix
    # are defined in column-major order by default, and this
    # avoids having to implement our own getindex.
    # See StaticArrays.FieldMatrix/StaticArrays.FieldVectors
    # docs for more.
    A::T
    C::T
    B::T
    D::T
end
StaticArrays.similar_type(::Type{<:ABCD}, ::Type{T}, s::Size{(2, 2)}) where {T} = ABCD{T}

transfer(d) = ABCD(1, 0, d, 1)
refract(n1, n2, c) = ABCD(1, -c* (n2 - n1) / n2, 0, n1 / n2)

struct Surface{T}
    curvature::T
    # oo: From Zemax DIAM.
    semi_diameter::T
    thickness::T
    n::T
end

function fold(rows, n_in)
    M = one(ABCD{T})
    n_prev = n_in
    for i in 1:length(rows)-1
        r = rows[i]
        M = transfer(r.thickness) * refract(n_prev, r.n, r.curvature) * M
        n_prev = r.n
    end
    r = rows[end]
    refract(n_prev, r.n, r.curvature) * M
end

function ThinLens(n_medium, n, R, aperture)
    n_medium, n, R, aperture = promote(n_medium, n, R, aperture)
    T = typeof(n)
    [
        Surface(T(1)/R, aperture/T(2), T(0), n),
        Surface(-T(1)/R, aperture/T(2), T(0), n_medium)
     ]
end

function Lens(n_medium, n, d, R1, R2, aperture)
    n_medium, n, d, R1, R2, aperture = promote(
        n_medium, n, d, R1, R2, aperture
    )
    T = typeof(n)
    [
        Surface(T(1)/R1, aperture/T(2), d, n),
        Surface(T(1)/R2, aperture/T(2), T(0), n_medium)
    ]
end

# oo: This is a special case of the aspherical sagitta
# https://en.wikipedia.org/wiki/Sagitta_(optics), where the lens
# is spherical (conic constant K = 0, no polynomial).
# See, e.g.,
# https://optika.readthedocs.io/en/stable/_autosummary/optika.sags.SphericalSag.html
# Start from the equation giving points along the circle (R, 0),
# mul by c, after you get the descriminant vertex mul by the
# conjugate.
# oo: sample over s in [-semi_d, semi_d] to render.
sag(c, s) = c*s^2 / (1 + sqrt(1 - (c*s)^2))

efl(M::ABCD, n_in) = -n_in / M.C
bfd(M::ABCD, n_in) = -n_in * M.A / M.C
ffd(M::ABCD, n_in) = -n_in * M.D / M.C

fpp(M::ABCD, n_in) = n_in * (M.D - 1) / M.C
bpp(M::ABCD, n_in) = n_in * (1 - M.A) / M.C

