function new_draw!(ax, el::Element, vertex_plane; color=:blue)
    zs = Vector{typeof(vertex_plane)}(undef, length(el.surfaces))
    z = vertex_plane
    for i in 1:length(el.surfaces)-1
        zs[i] = z
        z += el.gaps[i].d
    end
    zs[end] = z
    z_front, z_back = zs[1], zs[end]

    for i in 1:length(el.surfaces)
        s = el.surfaces[i]
        # Center of curvature.
        O = zs[i] + s.R
        arc!(ax, Point2f(O, 0), -s.R, -theta(s), theta(s); color)
    end

    # Draw rim lines connecting surfaces.
    for i in 1:length(el.gaps)
        g = el.gaps[i]
        # Don't draw rim lines in-between lenses.
        g.n == el.n_medium && continue

        s1, s2 = el.surfaces[i], el.surfaces[i+1]
        z1, z2 = zs[i], zs[i+1]
        # Sagitta-shifted edge, front surface.
        x1 = z1 + s1.R * (1 - cos(theta(s1))) # abs for the distance
        # Sagitta-shifted edge, back surface.
        x2 = z2 + s2.R * (1 - cos(theta(s2))) # abs for the distance
        w = s1.aperture / 2

        # Connect the two surfaces.
        linesegments!(ax, [Point2f(x1,  w), Point2f(x2,  w)]; color)
        linesegments!(ax, [Point2f(x1, -w), Point2f(x2, -w)]; color)
    end

    # Cardinals of the entire element.
    scatter!(ax, [Point2f(z_back  + bpp(el) + efl(el), 0)]; color)
    scatter!(ax, [Point2f(z_back  + bfd(el), 0)]; color)
    scatter!(ax, [Point2f(z_front - ffd(el), 0)]; color)

    vlines!(ax, z_front + fpp(el); linestyle=:dot, color)
    vlines!(ax, z_back  + bpp(el); linestyle=:dot, color)
end

function draw!(ax, el::Element, vertex_plane)
    if length(el.surfaces) == 2
        if el.gaps[1].d == 0
            # ThinLens
            s = el.surfaces[1]

            O_back = vertex_plane - s.R * cos(theta(s))
            O_front = O_back + 2 * s.R * cos(theta(s))

            arc!(ax, Point2f(O_front, 0), -s.R, -theta(s), theta(s); color=:black)
            arc!(ax, Point2f(O_back, 0), s.R, -theta(s), theta(s); color=:black)

            scatter!(ax, [Point2f(efl(el), 0)]; color=:black)
            scatter!(ax, [Point2f(bfd(el), 0)]; color=:black)
            scatter!(ax, [Point2f(-ffd(el), 0)]; color=:black)

            vlines!(ax, vertex_plane; linestyle=:dot, color=:black)
        else
            # Lens
            lens_end = vertex_plane + el.gaps[1].d

            O_front = vertex_plane + el.surfaces[1].R
            O_back = vertex_plane + el.surfaces[2].R + el.gaps[1].d

            # Draw the lens curves.
            arc!(ax, Point2f(O_front, 0), -abs(el.surfaces[1].R), -theta(el.surfaces[1]), theta(el.surfaces[1]); color=:blue)
            arc!(ax, Point2f(O_back, 0), abs(el.surfaces[2].R), -theta(el.surfaces[2]), theta(el.surfaces[2]); color=:blue)

            h1 = el.surfaces[1].R * (1 - cos(theta(el.surfaces[1])))
            h2 = -el.surfaces[2].R * (1 - cos(theta(el.surfaces[2])))
            w = el.surfaces[1].aperture / 2
            # Connect the two curves.
            linesegments!(ax, [Point2f(vertex_plane + h1, w), Point2f(vertex_plane + el.gaps[1].d - h2, w)]; color=:blue)
            linesegments!(ax, [Point2f(vertex_plane + h1, -w), Point2f(vertex_plane + el.gaps[1].d - h2, -w)]; color=:blue)

            # Draw effective focal length, back and front focal distance.
            scatter!(ax, [Point2f(lens_end + bpp(el) + efl(el), 0)]; color=:blue)
            scatter!(ax, [Point2f(lens_end + bfd(el), 0)]; color=:blue)
            scatter!(ax, [Point2f(vertex_plane - ffd(el), 0)]; color=:blue)

            # Draw front and back principal planes.
            vlines!(ax, vertex_plane + fpp(el); linestyle=:dot, color=:blue)
            vlines!(ax, lens_end + bpp(el); linestyle=:dot, color=:blue)
        end
    end
end

