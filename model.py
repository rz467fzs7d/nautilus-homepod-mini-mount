"""Build the S45 cradle and removable back from the S37 mesh in millimetres."""

from pathlib import Path

import numpy as np
import trimesh as tm
from scipy.interpolate import CubicSpline

BASE = Path(__file__).resolve().parent / "assets/base.stl"
root = BASE.parent.parent / "build"
RECESS = 10.0


def smooth(x):
    t = np.clip(x, 0, 1)
    return t * t * (3 - 2 * t)


import itertools

import manifold3d as md

M = md.Manifold
X, Y, Z = 68.33285, 73.895005, 124.38164
off = np.array([68.33285 - 146.087374, -48, 0.244995115])


def solid(m):
    return M(md.Mesh64(m.vertices.astype("d"), m.faces.astype("uint64")))


def mesh(a):
    t = a.to_mesh64()
    return tm.Trimesh(t.vert_properties[:, :3], t.tri_verts)


def retract(y, z):
    return smooth((y - 85) / 29) * smooth((z - 32) / 43)


def path(assembled=True):
    from scipy.interpolate import BSpline

    controls = np.array(
        [
            [0, 42.4, 100],
            [0, 41, 90],
            [-4, 40, 77],
            [-12, 29, 70],
            [-18, 11, 65],
            [-19, -9, 62],
            [-10, -24, 55],
            [-2, -27, 42],
            [0, -22, 28],
            [0, -17, 15],
            [0, -17, -10],
        ],
        float,
    )
    n = len(controls) - 3
    pts = BSpline(np.r_[[0.0] * 3, np.arange(n + 1), [n] * 3], controls, 3)(
        np.linspace(0, n, 81)
    )
    if assembled:
        pts[:, 1] -= RECESS * retract(pts[:, 1] + Y, pts[:, 2])
    return [pts + [X, Y, 0]]


def sweep(pts, r, side=None):
    ball = M.sphere(r, 24).to_mesh64().vert_properties[:, :3]
    sections = []
    for p in pts:
        q = p + ball
        if side == "open":
            q = np.vstack([q, ball + [p[0], Y + 1, p[2]]])
        if side == "plug":
            q = np.vstack([q, ball + [X, p[1], p[2]]])
        sections.append(q)
    return M.batch_boolean(
        [M.hull_points(np.vstack([a, b])) for a, b in itertools.pairwise(sections)],
        md.OpType.Add,
    )


def shoulders_and_pins(stand):
    base = BASE if stand else BASE.with_name("unmounted.stl")
    m = tm.load(base)
    x, y, z = m.vertices.T.copy()
    dx = x - 68.33
    # Blend only the exposed shoulders. Lock the equator, saddle, pole and cover.
    h = CubicSpline(
        [80, 92, 99, 105, 115, 120, 126, 135, 144, 151],
        [0, 0, 0.08, 0.98, 1.94, 1.94, 1.31, 0.52, 0.1, 0],
        bc_type="clamped",
    )(np.clip(y, 80, 151))
    r = np.hypot(dx, z - 124.832)
    skin = smooth((r - 48.9) / 2.4)
    mask = (x < 122) * smooth((y - 90) / 9) * smooth((151 - y) / 10)
    dz = h * mask * smooth((z - 156) / 15) * skin
    side = (
        mask
        * np.exp(-(((y - 119) / 10) ** 2))
        * smooth((abs(dx) - 39) / 7)
        * smooth((z - 85) / 13)
        * smooth((152 - z) / 15)
        * skin
    )
    m.vertices[:, 2] += dz
    m.vertices[:, 0] += np.sign(dx) * side * 1.18
    print("lift", dz.max(), "side", side.max() * 1.18, "bounds", m.bounds)
    import manifold3d as md

    assert m.is_volume and m.body_count == (2 if stand else 1)
    for c in m.split():
        a = md.Manifold(md.Mesh(c.vertices.astype("f"), c.faces.astype("uint32")))
        assert a.status() == md.Error.NoError
    assert ((m.face_normals * tm.load(base).face_normals).sum(1) > 0).all()
    # Match the crest to a smooth reference curve, without moving the interior.
    from scipy.interpolate import PchipInterpolator

    sample = np.arange(90.0, 151.0, 0.5)
    heights = np.array(
        [
            tm.intersections.mesh_plane(m, [0, 1, 0], [0, p, 0])[:, :, 2].max()
            for p in sample
        ]
    )
    target = PchipInterpolator(
        [90, 94, 100, 110, 124, 138, 150],
        [173.48, 174.19, 175.08, 175.70, 176.13, 176.43, 176.63],
    )
    change = np.interp(y, sample, target(sample) - heights)
    m.vertices[:, 2] += (
        change
        * smooth((m.vertices[:, 2] - 169) / 4)
        * smooth((y - 92) / 5)
        * smooth((148 - y) / 6)
        * (x < 122)
    )
    ref = tm.load(base)
    assert ((m.face_normals * ref.face_normals).sum(1) > 0).all()
    if not stand:
        m = tm.boolean.intersection(
            [m, tm.creation.box([200, 200, 200]).apply_translation([90, 90, 100.45])],
            engine="manifold",
        )
        return m.apply_translation([0, 0, -0.45])
    body, cover = sorted(m.split(), key=lambda p: p.bounds[0, 0])
    # Replace the four solid interference pins by guided pins with three narrow lands.
    face = 121.665005

    def pin(cx, cz):
        a = np.arange(72) * np.pi / 36
        rings = []
        for d, rad, extra in [
            (-0.42, 3.2, 0),
            (0.23, 3.2, 0),
            (0.23, 2.06, 0.16),
            (3.8, 2.06, 0.16),
            (4.8, 2.05, 0),
            (6.4, 1.58, 0),
        ]:
            r = rad + extra * np.maximum(np.cos(a * 3), 0) ** 8
            rings.append(
                np.c_[cx + r * np.cos(a), np.full(len(a), face + d), cz + r * np.sin(a)]
            )
        faces = []
        for i in range(len(rings) - 1):
            for j in range(72):
                k = i * 72 + j
                l = i * 72 + (j + 1) % 72
                faces.extend([(k, k + 72, l), (l, k + 72, l + 72)])
        for j in range(1, 71):
            faces.extend([(0, j, j + 1), (360, 361 + j, 360 + j)])
        p = tm.Trimesh(np.vstack(rings), faces)
        if p.volume < 0:
            p.invert()
        assert p.is_volume
        return p

    cover = tm.boolean.intersection(
        [
            cover,
            tm.creation.box([200, 200, 200]).apply_translation([100, face - 100, 100]),
        ],
        engine="manifold",
    )
    pins = [pin(146.087374 + i, 44.936646 + j) for i in (-14.8, 14.8) for j in (0, 34)]
    cover = tm.boolean.union([cover, *pins], engine="manifold")
    assert cover.is_volume and cover.body_count == 1
    m = tm.util.concatenate([body, cover])
    m = tm.boolean.intersection(
        [m, tm.creation.box([200, 200, 200]).apply_translation([90, 90, 100.45])],
        engine="manifold",
    )
    m.apply_translation([0, 0, -0.45])
    assert m.is_volume and m.body_count == 2
    m.export(root / "S39.stl")
    return m


def recess_windows(m):
    before = m.copy()
    x, y, z = m.vertices.T.copy()
    dx, dz = x - 68.33285, z - 124.38164
    r = np.hypot(dx, dz)
    shoulder = (
        (x < 122)
        * smooth((z - 88) / 17)
        * np.maximum(smooth((abs(dx) - 13) / 15), smooth((dz + 18) / 26))
        * smooth((r - 14) / 16)
    )
    # Recess the inside of the window roots, leaving the crown and contact rim in place.
    back = shoulder * smooth((y - 86) / 26) * smooth((145 - y) / 25)
    back *= 3.8 * smooth((51 - r) / 6) + 6.5 * smooth((47 - r) / 12)
    relief = (
        shoulder
        * smooth((y - 103) / 18)
        * smooth((145 - y) / 17)
        * smooth((51 - r) / 10)
        * 3.7
    )
    m.vertices[:, 1] -= back
    m.vertices[:, 0] += relief * dx / np.maximum(r, 1)
    m.vertices[:, 2] += relief * dz / np.maximum(r, 1)
    print(
        "removed cc",
        (before.volume - m.volume) / 1000,
        "flips",
        ((before.face_normals * m.face_normals).sum(1) <= 0).sum(),
    )
    assert m.is_volume and m.body_count == before.body_count
    if m.body_count == 2:
        m.export(root / "S40.stl")
    return m


def shape(blank, stand):
    if stand:
        body, cover = sorted(blank.split(), key=lambda m: m.bounds[0, 0])
        b, c = solid(body), solid(cover.apply_translation(off))
    else:
        b = solid(blank)
    # The visible crown stays round; the underside grows out gradually from the back.
    n = 192
    a = np.arange(n) * 2 * np.pi / n
    rings = []

    def ring(r, y):
        z = Z + r * np.sin(a)
        run = np.maximum(0, 103 - z)
        run = np.where(run < 4, run**2 / 8, run - 2)
        y -= np.minimum(run * 0.98, 25.0) * ((y - 88) / 26.775)
        rings.append(np.c_[X + r * np.cos(a), y, z])

    for rad in (2, 5, 8, 10, 12, 14, 16, 18, 20, 21.5):
        ring(rad, 114.775)
    for t in np.linspace(0, np.pi / 2, 10)[1:]:
        ring(21.5 + 1.6 * np.sin(t), 113.175 + 1.6 * np.cos(t))
    for t in np.linspace(0, 1, 32)[1:]:
        ring(23.1 + 19.9 * smooth(t), 113.175 - 24.175 * t)
    ring(44, 88)
    faces = []
    for i in range(len(rings) - 1):
        for j in range(n):
            u = i * n + j
            v = i * n + (j + 1) % n
            faces.extend([(u, v, v + n), (u, v + n, u + n)])
    end = (len(rings) - 1) * n
    for j in range(1, n - 1):
        faces.extend([(0, j + 1, j), (end, end + j, end + j + 1)])
    skin = tm.Trimesh(np.vstack(rings), faces)
    if skin.volume < 0:
        skin.invert()
    assert skin.is_volume
    seat = solid(skin)
    assert seat.volume() > 0

    # Broad lower plenum: triangular vault above, free space below.
    def hull(sections):
        return M.hull_points(
            np.array([[X + x, Y + y, z] for y, pts in sections for x, z in pts], float)
        )

    opening = [
        (-12, 97),
        (-10, 88),
        (10, 88),
        (12, 97),
        (12, 98),
        (9, 100),
        (0, 100.5),
        (-9, 100),
        (-12, 98),
    ]
    mid = [(-24, 57), (-16, 51), (12, 51), (14, 69), (10, 84), (0, 97), (-24, 73)]
    throat = [(-26, 53), (10, 53), (10, 71), (-4, 87), (-26, 68)]
    mouth = hull([(61, opening), (35, opening)])
    chamber = hull([(37, opening), (33, mid), (16, mid), (-3, throat)])
    # Straight pull-through for a connector before fitting the post.
    passage = hull(
        [
            (
                y,
                [
                    (-10, 87),
                    (10, 87),
                    (10, 99),
                    (9, 100),
                    (0, 100.5),
                    (-9, 100),
                    (-10, 99),
                ],
            )
            for y in (-3, 56)
        ]
    )
    if not stand:
        # A straight connector path, independent of the stand and its rear cap.
        duct = hull([(y, opening) for y in (-90, 61)])
        parts_in = [(b + seat) - duct]
    else:
        lower = [(-11, 7), (11, 7), (11, 47), (0, 60), (-11, 47)]
        upper = [(-18, 54), (12, 54), (12, 64), (0, 75), (-18, 68)]
        rear = hull([(y, lower + upper) for y in (-34, 2)])
        rear += hull([(y, [(-8, -5), (8, -5), (11, 28), (-11, 28)]) for y in (-26, 2)])
        # Keep the four pin bosses and the matching seats.
        protect = M()
        for x in (-14.8, 14.8):
            for z in (44.73164, 78.73164):
                protect += (
                    M.cylinder(17, 5, 5, 56)
                    .rotate((-90, 0, 0))
                    .translate((X + x, Y - 6, z))
                )
        line = path(False)[0]
        side = sweep(line[6:50], 6)
        b = (b + seat) - ((chamber + passage + mouth + side) - protect)
        c = c - ((rear + sweep(line[33:65], 5.6, "open")) - protect)
        parts_in = [b, c]
    parts = []
    lift = CubicSpline(
        np.arange(30, 97, 3),
        [
            0,
            0.07,
            0.23,
            0.43,
            0.61,
            0.8,
            0.94,
            0.96,
            0.76,
            0.46,
            0.22,
            0.14,
            0.19,
            0.30,
            0.38,
            0.41,
            0.39,
            0.35,
            0.28,
            0.2,
            0.11,
            0.03,
            0,
        ],
        bc_type="clamped",
    )
    for i, part in enumerate(parts_in):
        assert part.status() == md.Error.NoError
        piece = mesh(part.simplify(0.002))
        x, y, z = piece.vertices.T
        z += lift(np.clip(y, 30, 96)) * smooth((z - 100) / 40)
        if not i:
            y -= (
                RECESS
                * retract(y, z)
                * (1 - smooth((abs(x - X) - 14) / 22) * (1 - smooth((z - 76) / 14)))
            )
        else:
            piece.apply_translation(-off)
        print(piece.is_volume, piece.body_count, piece.extents, flush=True)
        assert piece.is_volume and piece.body_count == 1
        parts.append(piece)
    m = tm.util.concatenate(parts)
    raw = root / ("S45.stl" if stand else "unmounted-raw.stl")
    m.export(raw)
    result = tm.load(raw)
    result.update_faces(result.area_faces > 0)
    result.remove_unreferenced_vertices()
    result.export(raw)
    assert tm.load(raw).is_volume
    return raw


def build(variant):
    from continuity import audit
    from fair import fair

    stand = variant == "symfonisk"
    m = shoulders_and_pins(stand)
    m = recess_windows(tm.load(root / "S39.stl") if stand else m)
    raw = shape(tm.load(root / "S40.stl") if stand else m, stand)
    dest = root / f"Nautilus-{variant}.stl"
    fair(raw, dest)
    audit(dest, expected_parts=2 if stand else 1)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--variant", choices=["unmounted", "symfonisk", "all"], default="unmounted"
    )
    parser.add_argument(
        "--baseline", action="store_true", help="Build original S45 stand baseline only"
    )
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    root.mkdir(exist_ok=True)
    if args.baseline:
        shoulders_and_pins(True)
        recess_windows(tm.load(root / "S39.stl"))
        shape(tm.load(root / "S40.stl"), True)
    else:
        for variant in (
            ["unmounted", "symfonisk"] if args.variant == "all" else [args.variant]
        ):
            build(variant)
