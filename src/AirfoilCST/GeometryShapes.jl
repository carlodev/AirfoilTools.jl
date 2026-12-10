"""
    circle(x; diameter = 1.0)

Upper half of the circle through the origin with its center at `(diameter/2, 0)`: `y = sqrt(r² - (x - r)²)` with
`r = diameter/2`.
"""
function circle(x; diameter = 1.0)
    r = diameter / 2
    return @. sqrt(r^2 - (x - r)^2)
end
