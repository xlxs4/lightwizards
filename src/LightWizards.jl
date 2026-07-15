module LightWizards

# - [ ] better light lines plotting
# - [ ] rescale axis
# - [ ] annotations
# - [ ] more lens types
# - [ ] Zemax files
# - [ ] fetch from Thorlabs
# - [ ] mounts
# - [ ] Code V files

using StaticArrays: StaticArrays, FieldMatrix, Size

include("abcd.jl")

function main()
    n_medium = 1 # Air
    # Thorlabs LBF41040-UV
    # https://www.thorlabs.com/1-inch-uv-fused-silica-best-form-spherical-lenses-ar-coating-245---400-nm
    n = 1.458
    d = 7
    R1 = 22.6
    R2 = -87.9
    aperture = 25.4

    lens = Lens(n_medium, n, d, R1, R2, aperture)
    M = fold(lens, n_medium)
    efl(M, n_medium)
end

# abcd.jl
export ABCD, Surface
export Lens, ThinLens
export transfer, refract
export fold
export efl, bfd, ffd, fpp, bpp

export main

end # module LightWizards
