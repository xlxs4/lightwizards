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
refract(n1, n2, R) = ABCD(1, -((n2 - n1) / (n2 * R)), 0, n1 / n2)

struct Surface{T}
    R::T
    aperture::T
end

struct Gap{T}
    d::T
    n::T
end

function fold(
    surfaces::Vector{Surface{T}},
    gaps::Vector{Gap{T}},
    n_medium::T
) where {T}
    n_prev = n_medium
    M = one(ABCD{T})
    for i in 1:length(surfaces)-1
        s = surfaces[i]
        g = gaps[i]
        n_after = g.n
        M = refract(n_prev, n_after, s.R) * M
        M = transfer(g.d) * M
        n_prev = g.n
    end
    s = surfaces[end]
    g = gaps[end]
    refract(g.n, n_medium, s.R) * M
end

struct Element{T}
    surfaces::Vector{Surface{T}}
    gaps::Vector{Gap{T}}
    M::ABCD{T}
    n_medium::T
    # TODO(oo): Maybe add an ID here to know if it's, e.g., ThinLens

    function Element(
        surfaces::Vector{Surface{T}},
        gaps::Vector{Gap{T}},
        n_medium::T
    ) where {T}
        @assert length(surfaces) >= 2 "The element must have at least two surfaces"
        @assert length(gaps) + 1 == length(surfaces) "The element must have one more surface than it has gaps"
        M = fold(surfaces, gaps, n_medium)
        new{T}(surfaces, gaps, M, n_medium)
    end
end

function combine(e1::Element{T}, e2::Element{T}, d) where {T}
    @assert e1.n_medium == e2.n_medium "Both elements must share the same medium"
    nsurfs1 = length(e1.surfaces)
    nsurfs2 = length(e2.surfaces)
    surfaces = Vector{Surface{T}}(undef, nsurfs1 + nsurfs2)
    for i in 1:nsurfs1
        surfaces[i] = e1.surfaces[i]
    end
    for i in 1:nsurfs2
        surfaces[i+nsurfs1] = e2.surfaces[i]
    end
    ngaps1 = length(e1.gaps)
    ngaps2 = length(e2.gaps)
    gaps = Vector{Gap{T}}(undef, ngaps1 + 1 + ngaps2)
    for i in 1:ngaps1
        gaps[i] = e1.gaps[i]
    end
    n_medium = e1.n_medium
    g = Gap{T}(d, n_medium)
    gaps[ngaps1+1] = g
    for i in 1:ngaps2
        gaps[i+ngaps1+1] = e2.gaps[i]
    end
    Element(
        surfaces,
        gaps,
        n_medium
    )
end

function ThinLens(n_medium, n, R, aperture)
    T = promote_type(
        typeof(n_medium),
        typeof(n),
        typeof(R),
        typeof(aperture)
    )
    Element(
        [Surface{T}(R, aperture), Surface{T}(-R, aperture)],
        [Gap{T}(0, n)],
        T(n_medium)
    )
end

function Lens(n_medium, n, d, R1, R2, aperture)
    T = promote_type(
        typeof(n_medium),
        typeof(n),
        typeof(d),
        typeof(R1),
        typeof(R2),
        typeof(aperture)
    )
    Element(
        [Surface{T}(R1, aperture), Surface{T}(R2, aperture)],
        [Gap{T}(d, n)],
        T(n_medium)
    )
end

# TODO(oo): clamp to -1, 1 to avoid DomainError
theta(s::Surface) = asin((s.aperture / 2) / s.R)

efl(el::Element) = -el.n_medium / el.M.C
bfd(el::Element) = -el.n_medium * el.M.A / el.M.C
ffd(el::Element) = -el.n_medium * el.M.D / el.M.C

fpp(el::Element) = el.n_medium * (el.M.D - 1) / el.M.C
bpp(el::Element) = el.n_medium * (1 - el.M.A) / el.M.C

