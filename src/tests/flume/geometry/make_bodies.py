#!/usr/bin/env python3
"""Parametric FOSSIL bodies for the FLUME immersed-solid cases (issue #170, step 1.1, decision D2).

Writes ASCII STL files (3-D) and FOSSIL curve files (2-D, the ASCII loop format of `curve_object%load_from_file`) from
the parameters of each case, with a manifest line per body that the geometry check (`test_ib_fossil_bodies`) reads:

    <kind> <file> <exact volume or area> <sagitta> <reference radius>

Bodies:
  wedge          2-D isosceles wedge, apex towards -x: half-angle, chord (apex to base along x), flat base.
  wedge-plate    2-D wedge-plate (Album fig. 256): apex towards -x, flanks at the half-angle to the plate's half-
                 thickness, the plate to --plate-end, closed by a flat end beyond the outflow.
  circle         2-D regular N-gon inscribed in a circle (the control of the analytic `analytical_circle`).
  sphere         3-D icosphere inscribed in a sphere (the control of the analytic `analytical_sphere`).
  cone           3-D right circular cone, tip towards -x, flat base.
  cone-cylinder  3-D cone (semi-vertex angle) joined to a cylinder, flat base.
  ogive-cylinder 3-D tangent ogive, cylinder, conical boattail (half-angle), flat base.
  power-cylinder 3-D concave power-law nose r = R (x / L)^n up to x1, a cubic Hermite blend (C1) into the cylinder at
                 x2, cylinder, flat base (Album fig. 260's shock-free forebody, measured on the llm-wiki's trace; not
                 in the default set).

Every body is exact at its vertices (each vertex lies on the analytic surface to round-off) and is inscribed in it, so
the faceted surface lies within the sagitta `s` of the analytic one. The facet count is set by a sagitta target
(`--sagitta`, absolute): azimuthal segments `M` with `R (1 - cos(pi / M)) <= s`, a multiple of 4 so that the planes
y = y0 and z = z0 through the axis are mirror planes of the mesh; ogive arcs sampled with `rho (1 - cos(dphi / 2)) <= s`.
Quads are split along the diagonal that the two mirrors map onto each other (rising in the first and third quadrants,
falling in the second and fourth), so the mesh itself is symmetric about both planes (#170 risk R-2). Bodies of
revolution have their axis along +x through (y0, z0); 2-D bodies lie in the x-y plane (FOSSIL normal_axis 3).
Orientation: outward facet normals (3-D), counter-clockwise loops with the solid on the left (2-D).
"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

ICOSPHERE_MAX_LEVEL = 8  # 20 * 4^8 = 1310720 facets: sagitta 5.8e-7 at R = 0.13, an ASCII STL of ~480 MB


def segments_for_sagitta(radius, sagitta, multiple=4, minimum=8):
    """Azimuthal segments of a circle of `radius` so that its inscribed polygon is within `sagitta`."""
    if radius <= 0.0:
        return minimum
    ratio = min(1.0, sagitta / radius)
    m = math.ceil(math.pi / math.acos(1.0 - ratio)) if ratio < 1.0 else minimum
    m = max(m, minimum)
    return multiple * math.ceil(m / multiple)


def mirror_exact_circle(m):
    """cos and sin of 2 pi k / m (m a multiple of 4), mirror-exact: one table c_j = cos(2 pi j / m), j = 0..m/4, gives
    sin(2 pi j / m) = c_(m/4 - j), and the other quadrants are its reflections, so the point k and its images about both
    axes (k -> m - k, k -> m/2 - k) have bitwise equal or opposite coordinates."""
    q = m // 4
    c1 = np.cos(2.0 * np.pi * np.arange(q + 1) / m)
    c1[q] = 0.0
    s1 = c1[::-1].copy()
    cs, sn = np.empty(m), np.empty(m)
    for k in range(m):
        j, quad = k % q, k // q
        cs[k], sn[k] = [(c1[j], s1[j]), (-s1[j], c1[j]), (-c1[j], -s1[j]), (s1[j], -c1[j])][quad]
    return cs, sn


def polygon_sagitta(radius, m):
    """Sagitta of the regular m-gon inscribed in a circle of `radius`."""
    return radius * (1.0 - math.cos(math.pi / m))


def split_straight(profile, ds):
    """The profile with every segment longer than ds (> 0) split into equal pieces: the points lie on the segment, so a
    straight generator keeps its exact surface (the quads between two rings of one segment are coplanar with the
    unsplit facets), and the load samples (one per facet, #170 4.3) follow the body. ds <= 0: unchanged."""
    if ds <= 0.0:
        return list(profile)
    out = [profile[0]]
    for (xa, ra), (xb, rb) in zip(profile[:-1], profile[1:]):
        n = max(1, math.ceil(math.hypot(xb - xa, rb - ra) / ds))
        out += [(xa + (xb - xa) * k / n, ra + (rb - ra) * k / n) for k in range(1, n + 1)]
    return out


def revolve(profile, m, y0, z0):
    """Triangulate the body of revolution of `profile` (list of (x, r), r = 0 at both ends) about the x axis.

    The profile starts at the tip (r = 0) and ends at the base centre (r = 0); the interior stations have r > 0.
    Returns an array of facets [nf, 3 vertices, 3 coordinates], oriented outward for a profile run tip -> base with
    increasing x first (the caller checks the sign of the volume).
    """
    cs, sn = mirror_exact_circle(m)

    def ring(x, r):
        return np.stack([np.full(m, x), y0 + r * cs, z0 + r * sn], axis=1)

    facets = []
    quadrant = (4 * np.arange(m)) // m  # 0..3, quadrant of the segment [theta_k, theta_k+1)
    n = len(profile)
    for i in range(n - 1):
        (xa, ra), (xb, rb) = profile[i], profile[i + 1]
        if ra == 0.0 and rb == 0.0:
            continue
        if ra == 0.0:  # fan from a point on the axis to the ring b
            p = np.array([xa, y0, z0])
            b = ring(xb, rb)
            for k in range(m):
                facets.append([p, b[(k + 1) % m], b[k]])
        elif rb == 0.0:  # fan from the ring a to a point on the axis
            a = ring(xa, ra)
            p = np.array([xb, y0, z0])
            for k in range(m):
                facets.append([a[k], a[(k + 1) % m], p])
        else:
            a, b = ring(xa, ra), ring(xb, rb)
            for k in range(m):
                k1 = (k + 1) % m
                if quadrant[k] in (0, 2):  # rising diagonal a_k - b_k1
                    facets.append([a[k], b[k1], b[k]])
                    facets.append([a[k], a[k1], b[k1]])
                else:  # falling diagonal a_k1 - b_k
                    facets.append([a[k], a[k1], b[k]])
                    facets.append([a[k1], b[k1], b[k]])
    tri = np.array(facets, dtype=float)
    return orient_outward(tri)


def signed_volume(tri):
    """Volume enclosed by the triangles (divergence theorem), positive for outward orientation."""
    return float(np.einsum("ij,ij->i", tri[:, 0], np.cross(tri[:, 1], tri[:, 2])).sum() / 6.0)


def orient_outward(tri):
    """Flip every facet if the enclosed volume is negative (consistent winding is assumed)."""
    if signed_volume(tri) < 0.0:
        tri = tri[:, [0, 2, 1], :]
    return tri


def tangent_ogive_profile(radius, length, sagitta):
    """Stations (x, r) of a tangent ogive of base `radius` and `length`, tip at x = 0, inscribed within `sagitta`."""
    rho = (radius**2 + length**2) / (2.0 * radius)
    phi_tip = math.asin(length / rho)  # arc half-angle seen from the arc centre (L, R - rho)
    dphi = 2.0 * math.acos(1.0 - min(1.0, sagitta / rho))
    n = max(4, math.ceil(phi_tip / dphi))
    stations = []
    for j in range(n + 1):
        x = length - rho * math.sin(phi_tip * (1.0 - j / n))
        r = math.sqrt(max(0.0, rho**2 - (length - x) ** 2)) + radius - rho
        stations.append((x, 0.0 if j == 0 else r))
    stations[-1] = (length, radius)
    return stations, rho


def ogive_volume(radius, length, rho, samples=200001):
    """Volume of the tangent ogive by composite Simpson's rule on pi r(x)^2."""
    x = np.linspace(0.0, length, samples)
    r = np.sqrt(np.maximum(0.0, rho**2 - (length - x) ** 2)) + radius - rho
    f = np.pi * np.maximum(r, 0.0) ** 2
    h = x[1] - x[0]
    return float(h / 3.0 * (f[0] + f[-1] + 4.0 * f[1:-1:2].sum() + 2.0 * f[2:-1:2].sum()))


def power_nose(radius, length, exponent, x1, x2):
    """r(x) of the power-law nose blended into the cylinder: R (x / L)^n for 0 <= x < x1, the cubic Hermite from
    (x1, r1, r1') to (x2, R, 0) for x1 <= x < x2, R beyond (x from the tip, every length absolute)."""
    r1 = radius * (x1 / length) ** exponent
    s1 = exponent * r1 / x1
    h = x2 - x1

    def f(x):
        if x <= 0.0:
            return 0.0
        if x < x1:
            return radius * (x / length) ** exponent
        if x < x2:
            t = (x - x1) / h
            return ((2 * t**3 - 3 * t**2 + 1) * r1 + (t**3 - 2 * t**2 + t) * h * s1 + (-2 * t**3 + 3 * t**2) * radius)
        return radius

    return f


def curve_stations(f, x0, x1, sagitta, depth=40):
    """Stations of the curve r = f(x) on [x0, x1] by bisection until every chord is within `sagitta` of the curve (the
    vertical distance, sampled at 16 points per chord: it bounds the normal distance)."""
    def dev(a, b):
        fa, fb = f(a), f(b)
        xs = np.linspace(a, b, 18)[1:-1]
        return max(abs(f(x) - (fa + (fb - fa) * (x - a) / (b - a))) for x in xs)

    out = [x0]
    stack = [(x0, x1, 0)]
    while stack:
        a, b, d = stack.pop()
        if d < depth and dev(a, b) > sagitta:
            m = 0.5 * (a + b)
            stack.append((m, b, d + 1))
            stack.append((a, m, d + 1))
        else:
            out.append(b)
    return out


def write_stl(tri, path, name, binary=False):
    """Write facets as ASCII STL, full precision, or as binary STL (single precision: the vertices are rounded to
    float32, so a binary body is inscribed only to that precision; meant for committed regression geometry)."""
    if binary:
        import struct  # noqa: PLC0415

        with open(path, "wb") as f:
            f.write(name.encode("ascii")[:80].ljust(80, b" "))
            f.write(struct.pack("<I", len(tri)))
            for t in tri:
                n = np.cross(t[1] - t[0], t[2] - t[0])
                n /= np.linalg.norm(n)
                f.write(struct.pack("<12fH", *n, *t[0], *t[1], *t[2], 0))
        return
    with open(path, "w", encoding="ascii") as f:
        f.write(f"solid {name}\n")
        for t in tri:
            n = np.cross(t[1] - t[0], t[2] - t[0])
            n /= np.linalg.norm(n)
            f.write("  facet normal {:.16e} {:.16e} {:.16e}\n    outer loop\n".format(*n))
            for v in t:
                f.write("      vertex {:.16e} {:.16e} {:.16e}\n".format(*v))
            f.write("    endloop\n  endfacet\n")
        f.write(f"endsolid {name}\n")


def write_curve(uv, path, name):
    """Write one closed counter-clockwise loop in FOSSIL's ASCII loop format."""
    with open(path, "w", encoding="ascii") as f:
        f.write(f"# {name}\n")
        for u, v in uv:
            f.write(f"{u:.16e} {v:.16e}\n")


def polygon_area(uv):
    """Signed area of a closed polygon (positive counter-clockwise)."""
    u, v = uv[:, 0], uv[:, 1]
    return 0.5 * float(np.dot(u, np.roll(v, -1)) - np.dot(np.roll(u, -1), v))


# --- bodies -----------------------------------------------------------------------------------------------------------


def body_wedge(a):
    """2-D isosceles wedge: apex at (x0, y0), half-angle, chord along +x, flat base."""
    half = math.radians(a.half_angle)
    h = a.chord * math.tan(half)
    uv = np.array([[a.x0, a.y0], [a.x0 + a.chord, a.y0 - h], [a.x0 + a.chord, a.y0 + h]])
    area = a.chord * h
    return "curve", uv, area, 0.0, h


def body_wedge_plate(a):
    """2-D wedge-plate (Album fig. 256): apex at (x0, y0), flanks at the half-angle to the half-thickness h = thickness / 2,
    then a flat plate of thickness 2h to x0 + plate_end, closed there by a flat end (beyond the domain's outflow)."""
    h = 0.5 * a.thickness
    lw = h / math.tan(math.radians(a.half_angle))
    if a.plate_end <= lw:
        sys.exit("make_bodies: wedge-plate needs plate_end beyond the shoulder (h / tan(half_angle))")
    xe = a.x0 + a.plate_end
    uv = np.array([[a.x0, a.y0], [a.x0 + lw, a.y0 - h], [xe, a.y0 - h], [xe, a.y0 + h], [a.x0 + lw, a.y0 + h]])
    area = lw * h + 2.0 * h * (a.plate_end - lw)
    return "curve", uv, area, 0.0, h


def body_circle(a):
    """2-D regular N-gon inscribed in the circle (x0, y0, radius), a vertex at angle 0."""
    m = a.segments or segments_for_sagitta(a.radius, a.sagitta)
    if m % 4:
        sys.exit("make_bodies: circle --segments must be a multiple of 4 (mirror-symmetric polygon)")
    cs, sn = mirror_exact_circle(m)
    uv = np.stack([a.x0 + a.radius * cs, a.y0 + a.radius * sn], axis=1)
    return "curve", uv, math.pi * a.radius**2, polygon_sagitta(a.radius, m), a.radius


def body_sphere(a):
    """3-D icosphere inscribed in the sphere (x0, y0, z0, radius)."""
    t = (1.0 + math.sqrt(5.0)) / 2.0
    v = np.array([[-1, t, 0], [1, t, 0], [-1, -t, 0], [1, -t, 0], [0, -1, t], [0, 1, t], [0, -1, -t], [0, 1, -t],
                  [t, 0, -1], [t, 0, 1], [-t, 0, -1], [-t, 0, 1]], dtype=float)
    f = [[0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11], [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6],
         [7, 1, 8], [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9], [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7],
         [9, 8, 1]]
    tri = v[np.array(f)]
    tri /= np.linalg.norm(tri, axis=2, keepdims=True)
    while True:
        s = a.radius * (1.0 - np.min(np.abs(np.einsum("ij,ij->i", tri[:, 0], unit_normals(tri)))))
        if s <= a.sagitta:
            break
        if len(tri) >= 20 * 4**ICOSPHERE_MAX_LEVEL:
            # the cap used to end the loop silently, so a finer target wrote the capped body (#170 G2, medooza job
            # 1373121: --sagitta 1e-6 gave the 4e-6 icosphere again)
            sys.exit(f"make_bodies: sphere --sagitta {a.sagitta:g} needs more than {len(tri)} facets (icosphere "
                     f"level {ICOSPHERE_MAX_LEVEL}, sagitta {s:.3e} there)")
        m01, m12, m20 = (tri[:, 0] + tri[:, 1]) / 2, (tri[:, 1] + tri[:, 2]) / 2, (tri[:, 2] + tri[:, 0]) / 2
        tri = np.concatenate([np.stack([tri[:, 0], m01, m20], 1), np.stack([m01, tri[:, 1], m12], 1),
                              np.stack([m20, m12, tri[:, 2]], 1), np.stack([m01, m12, m20], 1)])
        tri /= np.linalg.norm(tri, axis=2, keepdims=True)
    tri = orient_outward(tri)
    centre = np.array([a.x0, a.y0, a.z0])
    tri = centre + a.radius * tri
    return "stl", tri, 4.0 / 3.0 * math.pi * a.radius**3, s, a.radius


def unit_normals(tri):
    """Unit normals of the facets."""
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    return n / np.linalg.norm(n, axis=1, keepdims=True)


def body_cone(a):
    """3-D cone: tip at x0, semi-vertex angle, length, flat base."""
    r = a.length * math.tan(math.radians(a.semi_angle))
    m = segments_for_sagitta(r, a.sagitta)
    prof = split_straight([(a.x0, 0.0), (a.x0 + a.length, r), (a.x0 + a.length, 0.0)], a.max_segment)
    tri = revolve(prof, m, a.y0, a.z0)
    return "stl", tri, math.pi * r**2 * a.length / 3.0, polygon_sagitta(r, m), r


def body_cone_cylinder(a):
    """3-D cone (semi-vertex angle) joined to a cylinder of `cylinder` calibres, flat base."""
    r = a.radius
    lc = r / math.tan(math.radians(a.semi_angle))
    ly = 2.0 * r * a.cylinder
    m = segments_for_sagitta(r, a.sagitta)
    prof = split_straight([(a.x0, 0.0), (a.x0 + lc, r), (a.x0 + lc + ly, r), (a.x0 + lc + ly, 0.0)], a.max_segment)
    tri = revolve(prof, m, a.y0, a.z0)
    vol = math.pi * r**2 * lc / 3.0 + math.pi * r**2 * ly
    return "stl", tri, vol, polygon_sagitta(r, m), r


def body_cone_sting(a):
    """3-D cone (semi-vertex angle, base radius `radius`) on a cylindrical sting (`sting_radius`, `sting` calibres long
    from the base): the annular flat base between the two radii, the sting's far end closed by a flat cap."""
    r, rs = a.radius, a.sting_radius
    if not 0.0 < rs < r:
        sys.exit("make_bodies: cone-sting needs 0 < sting_radius < radius")
    lc = r / math.tan(math.radians(a.semi_angle))
    ls = 2.0 * r * a.sting
    m = segments_for_sagitta(r, a.sagitta)
    prof = split_straight([(a.x0, 0.0), (a.x0 + lc, r), (a.x0 + lc, rs), (a.x0 + lc + ls, rs), (a.x0 + lc + ls, 0.0)],
                          a.max_segment)
    tri = revolve(prof, m, a.y0, a.z0)
    vol = math.pi * r**2 * lc / 3.0 + math.pi * rs**2 * ls
    return "stl", tri, vol, polygon_sagitta(r, m), r


def body_ogive_cylinder(a):
    """3-D tangent ogive (`nose` calibres), cylinder (`cylinder` calibres), conical boattail, flat base."""
    r = a.radius
    ln, ly, lb = 2.0 * r * a.nose, 2.0 * r * a.cylinder, 2.0 * r * a.boattail
    rb = r - lb * math.tan(math.radians(a.boattail_angle))
    if rb <= 0.0:
        sys.exit("make_bodies: the boattail closes the base (radius <= 0)")
    stations, rho = tangent_ogive_profile(r, ln, 0.5 * a.sagitta)  # half to the profile, half to the azimuth
    prof = [(a.x0 + x, rr) for x, rr in stations]
    prof += split_straight([prof[-1], (a.x0 + ln + ly, r), (a.x0 + ln + ly + lb, rb), (a.x0 + ln + ly + lb, 0.0)],
                           a.max_segment)[1:]  # the straight part only: the ogive's chords are its sagitta's
    m = segments_for_sagitta(r, 0.5 * a.sagitta)
    tri = revolve(prof, m, a.y0, a.z0)
    vol = ogive_volume(r, ln, rho) + math.pi * r**2 * ly + math.pi * lb / 3.0 * (r**2 + r * rb + rb**2)
    # the profile chords and the azimuthal chords both cut inside the surface: their sagittae add up
    s = polygon_sagitta(r, m) + rho * (1.0 - math.cos(math.asin(ln / rho) / max(4, len(stations) - 1) / 2.0))
    return "stl", tri, vol, s, r


def body_power_cylinder(a):
    """3-D power-law nose (concave for n > 1) blended into a cylinder of `cylinder` calibres, flat base."""
    r = a.radius
    L, x1, x2, ly = (2.0 * r * v for v in (a.power_length, a.blend_start, a.blend_end, a.cylinder))
    if not 0.0 < x1 < x2 or r * (x1 / L) ** a.power_exponent >= r:
        sys.exit("make_bodies: power-cylinder needs 0 < blend_start < blend_end and r(blend_start) < radius")
    f = power_nose(r, L, a.power_exponent, x1, x2)
    xs = curve_stations(f, 0.0, x2, 0.5 * a.sagitta)
    prof = [(a.x0 + x, f(x)) for x in xs]
    prof[0] = (a.x0, 0.0)
    prof[-1] = (a.x0 + x2, r)
    prof += split_straight([prof[-1], (a.x0 + x2 + ly, r), (a.x0 + x2 + ly, 0.0)], a.max_segment)[1:]
    m = segments_for_sagitta(r, 0.5 * a.sagitta)
    tri = revolve(prof, m, a.y0, a.z0)
    xq = np.linspace(0.0, x2, 400001)
    fq = np.pi * np.array([f(x) for x in xq]) ** 2
    h = xq[1] - xq[0]
    vol = float(h / 3.0 * (fq[0] + fq[-1] + 4.0 * fq[1:-1:2].sum() + 2.0 * fq[2:-1:2].sum())) + math.pi * r**2 * ly
    return "stl", tri, vol, polygon_sagitta(r, m) + 0.5 * a.sagitta, r


def exact_radius(body, a):
    """The analytic radius r(x) of a body of revolution (None for the other bodies)."""
    if body == "cone":
        t = math.tan(math.radians(a.semi_angle))
        return lambda x: (x - a.x0) * t
    if body == "cone-cylinder":
        lc = a.radius / math.tan(math.radians(a.semi_angle))
        return lambda x: min(a.radius, (x - a.x0) * a.radius / lc)
    if body == "cone-sting":
        lc = a.radius / math.tan(math.radians(a.semi_angle))
        return lambda x: (x - a.x0) * a.radius / lc if x - a.x0 < lc * (1.0 - 1e-12) else a.sting_radius
    if body == "ogive-cylinder":
        r = a.radius
        ln, ly = 2.0 * r * a.nose, 2.0 * r * a.cylinder
        rho = (r**2 + ln**2) / (2.0 * r)
        t = math.tan(math.radians(a.boattail_angle))

        def f(x):
            xi = x - a.x0
            if xi <= ln:
                return math.sqrt(max(0.0, rho**2 - (ln - xi) ** 2)) + r - rho
            if xi <= ln + ly:
                return r
            return r - (xi - ln - ly) * t

        return f
    if body == "power-cylinder":
        r = a.radius
        f = power_nose(r, 2.0 * r * a.power_length, a.power_exponent, 2.0 * r * a.blend_start, 2.0 * r * a.blend_end)
        return lambda x: f(x - a.x0)
    return None


def same_set(a, b, scale, decimals=9):
    """True if the point (or facet) arrays a and b [n, ..., 3] hold the same elements within 1e-14 scale, in any order.
    Elements are matched by sorting on coordinates rounded to `decimals`; a mirror about an offset plane is not bitwise
    (2 y0 - (y0 + d) is not y0 - d in floating point), hence the tolerance."""
    def canon(x):
        x = x.reshape(len(x), -1, x.shape[-1])
        keys = np.round(x, decimals)
        order = np.lexsort(keys.transpose(2, 0, 1)[::-1], axis=-1) if x.shape[1] > 1 else None
        if order is not None:
            x = np.take_along_axis(x, order[..., None], axis=1)
        flat = x.reshape(len(x), -1)
        idx = np.lexsort(np.round(flat, decimals).T[::-1])
        return flat[idx]

    if a.shape != b.shape:
        return False
    return bool(np.max(np.abs(canon(a) - canon(b))) <= 1.0e-14 * scale)


def verify(body, a, data, kind):
    """Vertices on the analytic surface (max error) and mirror symmetry of the mesh about y = y0 (and z = z0 in 3-D)."""
    scale = float(np.max(np.abs(data)))
    if kind == "curve":
        if body == "circle":
            err = float(np.max(np.abs(np.hypot(data[:, 0] - a.x0, data[:, 1] - a.y0) - a.radius)))
        elif body == "wedge-plate":  # every vertex on the exact profile |y - y0| = min((x - x0) tan, h), or the flat end
            h = 0.5 * a.thickness
            ex = np.minimum((data[:, 0] - a.x0) * math.tan(math.radians(a.half_angle)), h)
            end = np.abs(data[:, 0] - (a.x0 + a.plate_end)) <= 1e-12 * max(1.0, abs(a.plate_end))
            err = float(np.max(np.abs(np.abs(data[~end, 1] - a.y0) - ex[~end])))
            err = max(err, float(np.max(np.abs(np.abs(data[end, 1] - a.y0) - h))))
        else:
            err = 0.0
        mir = data.copy()
        mir[:, 1] = 2.0 * a.y0 - mir[:, 1]
        return err, same_set(mir, data, scale), True
    v = data.reshape(-1, 3)
    if body == "sphere":
        err = float(np.max(np.abs(np.linalg.norm(v - [a.x0, a.y0, a.z0], axis=1) - a.radius)))
    else:
        rfun = exact_radius(body, a)
        xb = float(v[:, 0].max())
        rr = np.hypot(v[:, 1] - a.y0, v[:, 2] - a.z0)
        side = v[:, 0] < xb  # base-cap vertices lie on the plane x = xb by construction
        if body == "cone-sting":  # the annular base: on the plane x = x0 + lc, between the sting's radius and the cone's
            xs = a.x0 + a.radius / math.tan(math.radians(a.semi_angle))
            step = side & (np.abs(v[:, 0] - xs) <= 1e-12 * max(1.0, abs(xs)))
            off = np.maximum(a.sting_radius - rr[step], rr[step] - a.radius)
            err_step = max(float(np.max(off)) if step.any() else 0.0, 0.0)
        else:
            step, err_step = np.zeros_like(side), 0.0
        lat = side & ~step
        err = float(np.max(np.abs(rr[lat] - np.array([rfun(x) for x in v[lat, 0]])))) if lat.any() else 0.0
        err = max(err, err_step)
        err = max(err, float(np.max(np.abs(v[~side, 0] - xb))))
    my, mz = data.copy(), data.copy()
    my[:, :, 1] = 2.0 * a.y0 - my[:, :, 1]
    mz[:, :, 2] = 2.0 * a.z0 - mz[:, :, 2]
    return err, same_set(my, data, scale), same_set(mz, data, scale)


BODIES = {"wedge": body_wedge, "wedge-plate": body_wedge_plate, "circle": body_circle, "sphere": body_sphere,
          "cone": body_cone,
          "cone-cylinder": body_cone_cylinder, "cone-sting": body_cone_sting, "ogive-cylinder": body_ogive_cylinder,
          "power-cylinder": body_power_cylinder}


def emit(body, args, out, manifest):
    """Build one body, write its file, append its manifest line, print a summary."""
    kind, data, exact, sagitta, rref = BODIES[body](args)
    out.parent.mkdir(parents=True, exist_ok=True)
    if kind == "stl":
        write_stl(data, out, body, binary=getattr(args, "binary", False))
        count = len(data)
        measured = signed_volume(data)
    else:
        write_curve(data, out, body)
        count = len(data)
        measured = polygon_area(data)
    err, sym_y, sym_z = verify(body, args, data, kind)
    ok = err <= 1.0e-12 * rref and sym_y and sym_z
    line = f"{kind} {out} {exact:.16e} {sagitta:.16e} {rref:.16e}"
    if manifest is not None:
        with open(manifest, "a", encoding="ascii") as f:
            f.write(line + "\n")
    print(f"{body:15s} {kind:5s} {count:7d} elements, sagitta {sagitta:.3e}, exact {exact:.10e}, "
          f"faceted {measured:.10e}, vertex error {err:.1e}, mirror y {sym_y} z {sym_z} -> {out}")
    if not ok:
        sys.exit(f"make_bodies: {body} fails its checks (vertex error {err:.3e}, mirror y {sym_y} z {sym_z})")


# Default set: the bodies of #170 at the default sagitta (G1), files named after the body.
DEFAULTS = {
    "wedge": dict(half_angle=27.2, chord=1.0),
    "circle": dict(radius=0.13, x0=0.5, y0=0.5),
    "sphere": dict(radius=0.5),
    "cone": dict(semi_angle=12.5, length=1.0),
    "cone-cylinder": dict(semi_angle=12.5, radius=0.5, cylinder=4.0),
    "ogive-cylinder": dict(radius=0.5, nose=3.0, cylinder=3.0, boattail=1.0, boattail_angle=2.0),
}


def parser():
    """Command line."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("body", nargs="?", choices=sorted(BODIES), help="body to write (omit with --all)")
    p.add_argument("--all", metavar="DIR", help="write the default set of every body into DIR (manifest.txt there)")
    p.add_argument("--out", help="output file (default <body>.stl or <body>.dat)")
    p.add_argument("--manifest", help="append the manifest line to this file")
    p.add_argument("--sagitta", type=float, default=2.0e-3, help="absolute sagitta target (default 2e-3)")
    p.add_argument("--binary", action="store_true", help="STL bodies: binary STL (float32 vertices) instead of ASCII")
    p.add_argument("--segments", type=int, default=0, help="circle: exact number of segments (overrides --sagitta)")
    p.add_argument("--x0", type=float, default=0.0)
    p.add_argument("--y0", type=float, default=0.0)
    p.add_argument("--z0", type=float, default=0.0)
    p.add_argument("--radius", type=float, default=0.5, help="circle, sphere, cylinders: radius")
    p.add_argument("--half-angle", type=float, default=27.2, help="wedge: half-angle, degrees")
    p.add_argument("--chord", type=float, default=1.0, help="wedge: apex-to-base length")
    p.add_argument("--thickness", type=float, default=2.0, help="wedge-plate: the plate's thickness 2h")
    p.add_argument("--plate-end", type=float, default=30.0, help="wedge-plate: the closing end's x from the apex")
    p.add_argument("--semi-angle", type=float, default=12.5, help="cone, cone-cylinder: semi-vertex angle, degrees")
    p.add_argument("--length", type=float, default=1.0, help="cone: length")
    p.add_argument("--cylinder", type=float, default=4.0, help="cylinder length, calibres")
    p.add_argument("--sting-radius", type=float, default=0.23, help="cone-sting: the sting's radius")
    p.add_argument("--sting", type=float, default=6.0, help="cone-sting: the sting's length from the base, calibres")
    p.add_argument("--nose", type=float, default=3.0, help="ogive length, calibres")
    p.add_argument("--boattail", type=float, default=1.0, help="boattail length, calibres")
    p.add_argument("--boattail-angle", type=float, default=2.0, help="boattail half-angle, degrees")
    p.add_argument("--power-length", type=float, default=2.81,
                   help="power-cylinder: L of r = R (x / L)^n, calibres (fig. 260: 2.81)")
    p.add_argument("--power-exponent", type=float, default=1.585, help="power-cylinder: n (fig. 260: 1.585)")
    p.add_argument("--blend-start", type=float, default=2.1, help="power-cylinder: x1, the blend's start, calibres")
    p.add_argument("--blend-end", type=float, default=2.87, help="power-cylinder: x2, the cylinder's start, calibres")
    p.add_argument("--max-segment", type=float, default=0.0,
                   help="bodies of revolution: split the straight profile segments (generators, cylinder, boattail, base)"
                        " into pieces no longer than this (0: unsplit); the surface is unchanged, the facets are more")
    return p


def main():
    """Entry point."""
    args = parser().parse_args()
    if args.all:
        root = Path(args.all)
        root.mkdir(parents=True, exist_ok=True)
        manifest = root / "manifest.txt"
        manifest.unlink(missing_ok=True)
        base = vars(parser().parse_args([]))
        for body, params in DEFAULTS.items():
            ns = argparse.Namespace(**{**base, "sagitta": args.sagitta, **params})
            ext = ".stl" if body not in ("wedge", "wedge-plate", "circle") else ".dat"
            emit(body, ns, root / f"{body}{ext}", manifest)
        return
    if args.body is None:
        parser().error("name a body or use --all DIR")
    ext = ".stl" if args.body not in ("wedge", "wedge-plate", "circle") else ".dat"
    emit(args.body, args, Path(args.out or f"{args.body}{ext}"), args.manifest)


if __name__ == "__main__":
    main()
