# The figures of docs/src/hickshenne.md. Regenerate them with: julia --project=docs docs/hh_figures.jl
using AirfoilTools
using AirfoilTools: hicks_henne_bump

const ASSETS = joinpath(@__DIR__, "src", "assets")

# light and dark steps of the chart palette; the dark ones follow the reader's system setting
const STYLE = """<style>
  .surface { fill: #ffffff } .ink { fill: #191919 } .ink2 { fill: #666666 }
  .grid { stroke: #e7e7e7; stroke-width: 1 } .axis { stroke: #c2c2c2; stroke-width: 1 }
  .line { fill: none; stroke-width: 2; stroke-linejoin: round; stroke-linecap: round }
  .s1 { stroke: #257de0 } .s2 { stroke: #f47230 } .s3 { stroke: #00b894 } .ref { stroke: #c2c2c2 }
  .d1 { fill: #257de0 } .d2 { fill: #f47230 } .d3 { fill: #00b894 } .ring { stroke: #ffffff; stroke-width: 2 }
  text { font-family: system-ui, -apple-system, "Segoe UI", sans-serif; font-size: 11px }
  .title { font-size: 13px; font-weight: 600 }
  @media (prefers-color-scheme: dark) {
    .surface { fill: #191919 } .ink { fill: #efefef } .ink2 { fill: #9c9c9c }
    .grid { stroke: #303030 } .axis, .ref { stroke: #474747 }
    .s1 { stroke: #338ced } .s2 { stroke: #e76624 } .s3 { stroke: #00a888 }
    .d1 { fill: #338ced } .d2 { fill: #e76624 } .d3 { fill: #00a888 } .ring { stroke: #191919 }
  }
</style>"""

# a plot box: data ranges and pixel bounds
struct Box
    x0::Float64; x1::Float64; y0::Float64; y1::Float64
    left::Float64; right::Float64; top::Float64; bottom::Float64
end
px(b::Box, x) = round(b.left + (x - b.x0) / (b.x1 - b.x0) * (b.right - b.left), digits = 1)
py(b::Box, y) = round(b.bottom - (y - b.y0) / (b.y1 - b.y0) * (b.bottom - b.top), digits = 1)
line(b::Box, x, y, class) = """<path class="line $class" d="M$(join(("$(px(b, a)),$(py(b, c))" for (a, c) in zip(x, y)), " L"))"/>"""
text(x, y, s; class = "ink2", anchor = "start", extra = "") =
    """<text class="$class" x="$x" y="$y" text-anchor="$anchor" $extra>$s</text>"""
svg(w, h, body...) = """<svg xmlns="http://www.w3.org/2000/svg" width="$w" height="$h" viewBox="0 0 $w $h">
$STYLE<rect class="surface" width="$w" height="$h" rx="8"/>
$(join(body, "\n"))
</svg>
"""
function axes(b::Box; xticks, yticks, xlabel)
    grid = [""" <line class="grid" x1="$(b.left)" x2="$(b.right)" y1="$(py(b, y))" y2="$(py(b, y))"/>""" for y in yticks if y != 0]
    base = """<line class="axis" x1="$(b.left)" x2="$(b.right)" y1="$(py(b, 0))" y2="$(py(b, 0))"/>"""
    xt = [text(px(b, x), b.bottom + 16, x; anchor = "middle") for x in xticks]
    yt = [text(b.left - 8, py(b, y) + 4, y; anchor = "end") for y in yticks]
    xl = text((b.left + b.right) / 2, b.bottom + 32, xlabel; anchor = "middle")
    return join([grid; base; xt; yt; xl], "\n")
end
swatch(x, y, class, label) = """<line class="line $class" x1="$x" x2="$(x + 16)" y1="$(y - 4)" y2="$(y - 4)"/>""" *
                             text(x + 22, y, label)

x = range(0, 1, length = 401)

# 1. three peaks, t = 3
b = Box(0, 1, 0, 1, 44, 384, 56, 206)
peaks = [(0.2, "s1", "d1"), (0.5, "s2", "d2"), (0.8, "s3", "d3")]
write(joinpath(ASSETS, "hh_peaks.svg"), svg(400, 250,
    text(16, 24, "Hicks–Henne bumps b(x), t = 3, for three peak stations h"; class = "ink title"),
    axes(b; xticks = [0, 0.25, 0.5, 0.75, 1], yticks = [0, 0.5, 1], xlabel = "x (fraction of the chord)"),
    [line(b, x, hicks_henne_bump.(x, h, 3), s) for (h, s, _) in peaks]...,
    [""" <circle class="$d ring" cx="$(px(b, h))" cy="$(py(b, 1))" r="4"/>""" for (h, _, d) in peaks]...,
    [text(px(b, h), py(b, 1) - 10, "h = $h"; anchor = "middle") for (h, _, _) in peaks]...))

# 2. one peak, three widths
widths = [(2, "s1"), (3, "s2"), (5, "s3")]
write(joinpath(ASSETS, "hh_width.svg"), svg(400, 250,
    text(16, 24, "One bump b(x) at h = 0.3, for three width exponents t"; class = "ink title"),
    [swatch(16 + 64(k - 1), 44, s, "t = $t") for (k, (t, s)) in enumerate(widths)]...,
    axes(b; xticks = [0, 0.25, 0.5, 0.75, 1], yticks = [0, 0.5, 1], xlabel = "x (fraction of the chord)"),
    [line(b, x, hicks_henne_bump.(x, 0.3, t), s) for (t, s) in widths]...))

# 3. a NACA 0012 with two bumps
ap = AirfoilPoints(naca4("0012")...)
d = with_design_parameters(HicksHenneDesign(ap, [0.25, 0.5, 0.75]), [0, 0.02, 0, -0.015, 0, 0])
c = Box(0, 1, -0.11, 0.11, 20, 380, 66, 66 + 0.22 * 360)       # equal scales in x and y
contour(a) = ((x, y, _) = selig(a); (x, y))
write(joinpath(ASSETS, "hh_airfoil.svg"), svg(400, 154,
    text(16, 24, "NACA 0012 with two Hicks–Henne bumps (t = 3)"; class = "ink title"),
    swatch(16, 44, "ref", "baseline"), swatch(96, 44, "s1", "with the bumps"),
    line(c, contour(ap)..., "ref"),
    line(c, contour(d.ap)..., "s1"),
    text(px(c, 0.5), py(c, 0.092), "a = 0.02 at h = 0.5"; anchor = "middle"),
    text(px(c, 0.25), py(c, -0.104), "a = −0.015 at h = 0.25"; anchor = "middle")))
