module LightWizards

# - [ ] better light lines plotting
# - [ ] rescale axis
# - [ ] annotations
# - [ ] more lens types
# - [ ] Zemax files
# - [ ] fetch from Thorlabs
# - [ ] mounts
# - [ ] Code V files

using GLMakie: Axis, Figure, SliderGrid, Point2f
using GLMakie: Observable
using GLMakie: lift, arc!, scatter!, vlines!, linesegments!
using StaticArrays: StaticArrays, FieldMatrix, Size

include("abcd.jl")
include("plot.jl")

function main()
    n_medium = 1 # Air
    # Thorlabs LBF41040-UV
    # https://www.thorlabs.com/1-inch-uv-fused-silica-best-form-spherical-lenses-ar-coating-245---400-nm
    n = 1.458
    d = 7
    R1 = 22.6
    R2 = -87.9
    aperture = 25.4

    llens1 = Lens(n_medium, n, d, R1, R2, aperture)
    llens2 = Lens(n_medium, n, d+10, R1, R2, aperture)
    lens = ThinLens(n_medium, n, R1, aperture)
    sys = combine(llens1, llens2, 10)
    sys = combine(sys, lens, 20)

    vertex_plane = 0
    fig = Figure()
    w = 20 + efl(llens1)
    ax = Axis(fig[1,1], limits=(-w, w, -15, 15))

    # draw!(ax, llens, vertex_plane)
    # new_draw!(ax, llens, vertex_plane)

    new_draw!(ax, sys, vertex_plane)

    # draw!(ax, lens, vertex_plane)
    # new_draw!(ax, lens, vertex_plane)

    # y1, theta1 = lens.M * [10, 0]
    # linesegments!(ax, [Point2f(-2 * lens.efl, 10), Point2f(vertex_plane, 10)]; color=:blue)
    # linesegments!(ax, [Point2f(vertex_plane, 10), Point2f(lens.efl, y1 + lens.efl * theta1)]; color=:blue)

    # y2, theta2 = lens.M * [0, 0]
    # linesegments!(ax, [Point2f(-2 * lens.efl, 0), Point2f(vertex_plane, 0)]; color=:blue)
    # linesegments!(ax, [Point2f(vertex_plane, 0), Point2f(lens.efl, y2 + lens.efl * theta2)]; color=:blue)

    # y3, theta3 = lens.M * [-10, 0]
    # linesegments!(ax, [Point2f(-2 * lens.efl, -10), Point2f(vertex_plane, -10)]; color=:blue)
    # linesegments!(ax, [Point2f(vertex_plane, -10), Point2f(lens.efl, y3 + lens.efl * theta3)]; color=:blue)

    fig
end

# abcd.jl
export ABCD, Element, Lens, ThinLens
export Surface, Gap
export transfer, refract
export fold, combine
export efl, bfd, ffd, fpp, bpp
export theta

# plot.jl
export draw!
export main

end # module LightWizards
