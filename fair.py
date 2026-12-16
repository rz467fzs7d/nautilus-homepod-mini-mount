"""Fair only the exterior crest. Keep the S45 fit, column and underside intact."""

from pathlib import Path

import numpy as np
import trimesh as tm
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import gaussian_filter1d

from continuity import OFF, X, profile


def ramp(x):
    x = np.clip(x, 0, 1)
    return x * x * (3 - 2 * x)


def refine(part):
    # Split shared long crest edges on both adjacent triangles to avoid T-junctions.
    for _ in range(6):
        edges = part.edges_unique
        pts = part.vertices[edges]
        x, y, z = pts.mean(axis=1).T
        keep = (
            (abs(x - X) < 34)
            & (y > 36)
            & (y < 158)
            & (z > 138)
            & (np.linalg.norm(pts[:, 0] - pts[:, 1], axis=1) > 0.55)
        )
        ids = part.edges_unique_inverse.reshape(-1, 3)
        length = np.linalg.norm(pts[:, 0] - pts[:, 1], axis=1)
        selected = ids[
            np.arange(len(ids)), np.where(keep[ids], length[ids], -1).argmax(axis=1)
        ]
        keep[ids[(ids != selected[:, None]) & keep[ids]]] = False
        faces, j = np.where(keep[ids])
        if not len(faces):
            return part
        new, ind = np.unique(ids[faces, j], return_inverse=True)
        m = ind + len(part.vertices)
        a, b, c = [part.faces[faces, (j + i) % 3] for i in range(3)]
        part = tm.Trimesh(
            np.vstack([part.vertices, pts[new].mean(axis=1)]),
            np.vstack(
                [np.delete(part.faces, faces, axis=0), np.c_[a, m, c], np.c_[m, b, c]]
            ),
            process=False,
        )
    return part


def blend_rim(body, src, stand):
    from scipy.interpolate import CubicHermiteSpline

    from continuity import silhouette

    ys = np.arange(76.0, 158.01, 0.125)
    target = CubicHermiteSpline(
        [76, 96, 116, 141, 157, 158],
        [170.29, 174.87, 175.73, 176.19, 175.19, 175.12],
        [0.25, 0.097, 0.025, 0, -0.073, -0.1],
    )
    x, y, h = body.vertices.T
    # The top ridge moves outward as the opening divides it into two arms.
    dx = abs(x - X)
    free = (
        1 - (1 - ramp((y - 84.5) / 9.1)) * (1 - ramp((dx - 10.3) / 3.1))
        if stand
        else 1.0
    )
    t = np.clip(
        (y - 78) / (26 + 1.0 * ramp((22 - dx) / 5)) if stand else (y - 78) / 26, 0, 1
    )
    t = t * t * (3 - 2 * t)
    rear = 49 - np.sqrt(np.maximum(1, 49**2 - dx**2))

    peak = 17.6 * t
    d = (dx - peak + np.hypot(dx - peak, 3.2)) / 2
    radius = 1.8 + 26 * (1 - t) ** 1.4
    drop = 0.64 * (np.hypot(d, radius) - radius)
    surface = (
        target(y)
        - drop
        - (1 - ramp((y - 80) / 10)) * (rear - 0.64 * (np.hypot(dx, 27.8) - 27.8))
    )
    if stand:
        # Interpolate between the post seat and the free shoulder before the arms separate.
        guide = CubicHermiteSpline(
            [76, 84.5, 96, 116, 141, 157, 158],
            [170.30, 172.185, 174.77, 175.73, 176.19, 175.19, 175.12],
            [0.26, 0.199, 0.128, 0.025, 0, -0.073, -0.1],
        )
        surface += (guide(y) - target(y)) * ramp((y - 80) / 10) * ramp((23 - dx) / 10)
    shift = surface - h
    src_z = src.ev(dx, y)
    depth = src_z - h
    # Blend along depth so adjacent triangles cannot collapse onto one plane.
    corrected = surface - src_z + 0.92 * depth
    shift = shift * 0.93
    correction = corrected * ramp((1.8 - depth) / 1.5)
    f = ramp((dx - 11) / 3) * ramp((102 - y) / 2)
    blend = (
        ramp((y - 74 + 0.8 * ramp((dx - 21) / 5)) / 8)
        * ramp((109 - y) / 9)
        * ramp((31 - dx) / 4)
    )
    h += (
        free
        * blend
        * (
            correction * f
            + (1 - f) * ramp((shift + 1.5) / 1.0) * ramp((3.5 - shift) / 1.7) * shift
        )
    )
    body.vertices[:, 2] = h
    # Constrain the projected outline after blending the transverse sections.
    if stand:
        target = guide
    for _ in range(2):
        top = silhouette(body, ys)
        depth = np.interp(y, ys, top) - h
        weight = (
            ramp((y - 76) / 6)
            * ramp((158 - y) / 2)
            * ramp((2.7 - depth) / 2.4)
            * np.maximum(
                ramp((114 - y) / 8),
                ramp((np.hypot(x - X, h - 124.38164) - 49.35) / 1.05),
            )
        )
        h += (
            (ramp((y - 84.5) / 1.6) if stand else 1)
            * weight
            * np.interp(y, ys, target(ys) - top)
        )
        body.vertices[:, 2] = h

    if stand:
        # Round the last shoulder-to-finger transition without moving the inner contact surface.
        grid = np.arange(82.0, 100.51, 0.25)
        offsets = np.arange(14.0, 23.1, 0.5)
        outer = np.array([profile(body, d, grid) for d in offsets])
        from scipy.signal import savgol_filter

        smooth_z = savgol_filter(outer, 35, 3, axis=1)
        surf = RectBivariateSpline(offsets, grid, outer)
        adjust = RectBivariateSpline(offsets, grid, smooth_z - outer)
        mask = (
            ramp((y - 83) / 6)
            * ramp((100.5 - y) / 3)
            * ramp((dx - 11) / 3)
            * ramp((23 - dx) / 4)
        )
        h += mask * ramp((h - surf.ev(dx, y) + 1.5) / 1.2) * adjust.ev(dx, y)
        body.vertices[:, 2] = h


def fair(path, dest):
    path = Path(path)
    whole = tm.load(path)
    cap = None
    if whole.body_count == 2:
        body, cap = sorted(whole.split(), key=lambda m: m.bounds[0, 0])
        cap.apply_translation(OFF)
        whole = tm.util.concatenate([body, cap])
    else:
        body = whole
    # Sample the crest past the end of the inspection interval to avoid end bias.
    ys = np.arange(30.0, 100.01, 0.25)
    xs = np.arange(13, 28.1, 1.0)
    z = np.array([profile(whole, x, ys) for x in xs])
    # Smooth in the longitudinal direction and taper displacement at the edges.
    target = gaussian_filter1d(z, 16, axis=1, mode="nearest")
    src = RectBivariateSpline(xs, ys, z)
    dst = RectBivariateSpline(xs, ys, target)
    body = refine(body)
    if cap is not None:
        cap = refine(cap)
    for part in [body] if cap is None else [body, cap]:
        x, y, h = part.vertices.T
        dx = abs(x - X)
        rear = (
            ramp((y - 38) / 8)
            * ramp((68 - y) / 8)
            * ramp((dx - 13) / 3)
            * ramp((28 - dx) / 4)
        )
        error = dst.ev(dx, y) - h
        h += rear * ramp((1 - abs(error)) / 0.6) * error
    before = body.face_normals.copy()
    blend_rim(body, src, cap is not None)
    if np.any((before * body.face_normals).sum(axis=1) <= 0):
        raise ValueError("Crown face inversion")
    if cap is not None:
        cap.apply_translation(-np.array(OFF))
        body = tm.util.concatenate([body, cap])
    body.export(dest)
