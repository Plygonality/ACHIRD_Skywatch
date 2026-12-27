"""Phase 5, top: two black holes, ray-traced per pixel.

Every pixel sends a light ray backwards from the camera. Near one hole a ray obeys the exact
Schwarzschild orbit equation written as a force, ``a = -(3/2) r_s h^2 r_vec / r^5``. Here the forces
of both holes are ADDED. That is an approximation: real gravity does not add. The holes are also held
still while a ray crosses the picture.

INVENTED, not physics: the discs, the stars, the camera angle, and how the two holes slide into one
after the merger. Lengths are in units of G M / c^2, with M the total mass before the merger.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numba import njit, prange
from scipy.ndimage import gaussian_filter
from waveform import C_KM_S, Waveform

CAMERA_DISTANCE = 45.0
CAMERA_ELEVATION = math.radians(17.0)
HALF_WIDTH = 21.0  # half the visible width at the holes
SKY_RADIUS = 60.0  # beyond this a ray counts as escaped to the stars
MERGE_S = 0.004  # time the two drawn holes take to become one after the merger


@dataclass(frozen=True)
class Holes:
    """What the ray tracer needs for one instant."""

    positions: np.ndarray  # shape (2, 3)
    radii: np.ndarray  # Schwarzschild radii, shape (2,)
    separation: float
    spin_phase: float  # turns the pattern in the discs, radians


def drawn_merge(when: np.ndarray | float) -> np.ndarray | float:
    """1 until the merger, then smoothly down to 0: scales the drawn separation (invented)."""
    s = np.clip(np.asarray(when) / MERGE_S, 0, 1)
    return 1 - s * s * (3 - 2 * s)


def holes_at(wave: Waveform, when: float, wave_phase: float = 0.0) -> Holes:
    """Holes at detector time ``when``; ``wave_phase`` is the fitted phase of the wave.

    The orbital phase is half the wave's phase, so the picture and the red curve share one clock.
    """
    unit_km = wave.total_s * C_KM_S
    together = float(drawn_merge(when))
    separation = float(wave.at(wave.separation_km, when)) / unit_km * together
    angle = float(wave.at(wave.phase, when)) + wave_phase / 2
    share = np.array([wave.mass1, wave.mass2]) / (wave.mass1 + wave.mass2)
    direction = np.array([math.cos(angle), math.sin(angle), 0.0])
    positions = np.array([share[1] * separation * direction, -share[0] * separation * direction])
    mass = wave.remnant.mass + (1 - wave.remnant.mass) * together
    # 25 real milliseconds per turn of the disc pattern: slow enough to follow.
    return Holes(positions, 2 * share * mass, separation, 2 * math.pi * when / 0.025)


@njit(cache=True, inline="always")
def _hash(i: int, j: int, k: int) -> float:
    n = (i * 374761393 + j * 668265263 + k * 1274126177) & 0xFFFFFFFF
    n = ((n ^ (n >> 13)) * 1274126177) & 0xFFFFFFFF
    n = ((n ^ (n >> 16)) * 2246822519) & 0xFFFFFFFF
    return ((n ^ (n >> 15)) & 0xFFFFFF) / 16777216.0


@njit(cache=True)
def _noise(x: float, y: float, z: float) -> float:
    """Smooth value noise between 0 and 1."""
    i, j, k = math.floor(x), math.floor(y), math.floor(z)
    u, v, w = x - i, y - j, z - k
    u, v, w = u * u * (3 - 2 * u), v * v * (3 - 2 * v), w * w * (3 - 2 * w)
    total = 0.0
    for a in range(2):
        for b in range(2):
            for c in range(2):
                weight = (u if a else 1 - u) * (v if b else 1 - v) * (w if c else 1 - w)
                total += weight * _hash(i + a, j + b, k + c)
    return total


@njit(cache=True)
def _fbm(x: float, y: float, z: float) -> float:
    return (
        0.5 * _noise(x, y, z)
        + 0.27 * _noise(2.1 * x + 7, 2.1 * y, 2.1 * z)
        + 0.15 * _noise(4.3 * x, 4.3 * y + 3, 4.3 * z)
        + 0.08 * _noise(8.9 * x, 8.9 * y, 8.9 * z + 5)
    )


@njit(cache=True)
def _heat_color(heat: float, out: np.ndarray) -> None:
    """Colour of glowing gas: 0 deep orange, 1 blue-white."""
    out[0] = 1.0
    out[1] = 0.32 + 0.58 * min(heat, 1.2)
    out[2] = 0.08 + 0.95 * min(heat, 1.2) ** 1.7


@njit(cache=True)
def _star_layer(d: np.ndarray, scale: float, density: float, size: float, seed: int, out: np.ndarray) -> None:
    """Point stars in the cells of a cube around the camera."""
    ax, ay, az = abs(d[0]), abs(d[1]), abs(d[2])
    if ax >= ay and ax >= az:
        face, major, a, b = (0 if d[0] > 0 else 1), ax, d[1], d[2]
    elif ay >= az:
        face, major, a, b = (2 if d[1] > 0 else 3), ay, d[0], d[2]
    else:
        face, major, a, b = (4 if d[2] > 0 else 5), az, d[0], d[1]
    a, b = a / major * scale, b / major * scale
    i, j = math.floor(a), math.floor(b)
    key = seed + face
    if _hash(i, j, key) > density:
        return
    da = a - i - (0.2 + 0.6 * _hash(i, j, key + 10))
    db = b - j - (0.2 + 0.6 * _hash(i, j, key + 20))
    sigma = size * scale
    shape = math.exp(-(da * da + db * db) / (2 * sigma * sigma))
    if shape < 1e-3:
        return
    flux = 0.12 + 2.2 * _hash(i, j, key + 30) ** 6
    tint = _hash(i, j, key + 40)
    out[0] += flux * shape * (1.0 - 0.35 * tint)
    out[1] += flux * shape * (0.86 + 0.02 * tint)
    out[2] += flux * shape * (0.65 + 0.45 * tint)


@njit(cache=True)
def _sky(d: np.ndarray, pixel: float, out: np.ndarray) -> None:
    """Invented starfield: a dusty band and point stars."""
    height = 0.30 * d[0] + 0.42 * d[1] + 0.86 * d[2] + 0.12
    band = math.exp(-((height / 0.20) ** 2))
    cloud = _fbm(5 * d[0] + 11, 5 * d[1], 5 * d[2] + 3)
    dust = _fbm(9 * d[0], 9 * d[1] + 23, 9 * d[2])
    glow = 0.10 * band * max(0.0, cloud - 0.25) * (1 - 0.75 * min(1.0, max(0.0, (dust - 0.42) * 6)))
    out[0], out[1], out[2] = 0.003 + 1.05 * glow, 0.004 + 0.92 * glow, 0.008 + 1.05 * glow
    size = 0.95 * pixel
    _star_layer(d, 26.0, 0.14, 1.2 * size, 100, out)
    _star_layer(d, 70.0, 0.16, size, 200, out)
    _star_layer(d, 120.0, 0.06 + 0.25 * band, 0.8 * size, 300, out)


@njit(cache=True)
def _gas(
    px: float, py: float, ray: np.ndarray, inner: float, outer: float, r_s: float, turn: float, warmth: float,
    out: np.ndarray,
) -> float:  # fmt: skip
    """Adds the light of a disc in the orbital plane at offset (px, py); returns its opacity."""
    rho = math.sqrt(px * px + py * py)
    if rho <= inner or rho >= outer:
        return 0.0
    rise = min(1.0, (rho - inner) / (0.18 * inner))
    fall = min(1.0, (outer - rho) / (0.55 * (outer - inner)))
    body = rise * rise * (3 - 2 * rise) * fall * fall * (3 - 2 * fall)
    angle = math.atan2(py, px) - turn + 2.6 * math.log(rho / inner)
    swirl = _fbm(2.2 * math.cos(angle) + 9, 2.2 * math.sin(angle) + 9, 3.5 * rho / r_s)
    body *= 0.35 + 1.3 * swirl

    speed = min(0.62, math.sqrt(0.5 * r_s / max(rho - r_s, 0.6 * r_s)))
    # The ray runs backwards, so gas moving against it moves towards the camera.
    length = math.sqrt(ray[0] ** 2 + ray[1] ** 2 + ray[2] ** 2)
    along = (py * ray[0] - px * ray[1]) / (rho * length) * speed
    shift = math.sqrt(1 - speed * speed) / (1 - along) * math.sqrt(max(0.05, 1 - r_s / rho))
    heat = warmth * (inner / rho) ** 0.9 * shift**1.2
    color = np.empty(3)
    _heat_color(heat, color)
    light = 1.7 * body * (inner / rho) ** 1.8 * min(shift, 1.9) ** 3
    for c in range(3):
        out[c] += light * color[c]
    return min(0.92, 1.1 * body)


@njit(cache=True)
def _plane_light(
    px: float, py: float, ray: np.ndarray, holes: np.ndarray, r_s: np.ndarray, sep: float, turn: float,
    out: np.ndarray,
) -> float:  # fmt: skip
    """Light and opacity of all gas at one point of the orbital plane."""
    clear = 1.0
    for i in range(2):
        inner, outer = 1.45 * r_s[i], min(3.9 * r_s[i], 0.56 * sep)
        if outer > 1.15 * inner:
            fade = min(1.0, (outer / inner - 1.15) / 0.5)
            part = np.zeros(3)
            opacity = _gas(
                px - holes[i, 0],
                py - holes[i, 1],
                ray,
                inner,
                outer,
                r_s[i],
                turn + 2 * i,
                0.75 + 0.3 * i,
                part,
            )
            for c in range(3):
                out[c] += clear * fade * part[c]
            clear *= 1 - fade * opacity
    # A shared disc fades in as the small ones run out of room.
    shared = min(1.0, max(0.0, (7.6 - sep) / 4.0))
    if shared > 0:
        total = r_s[0] + r_s[1]
        inner = max(1.45 * total, 0.80 * sep + 0.8)
        part = np.zeros(3)
        opacity = _gas(px, py, ray, inner, 4.6 * total, total, turn, 0.85, part)
        for c in range(3):
            out[c] += clear * shared * part[c]
        clear *= 1 - shared * opacity
    return 1 - clear


@njit(cache=True, inline="always")
def _bend(
    p: np.ndarray, v: np.ndarray, holes: np.ndarray, r_s: np.ndarray, acc: np.ndarray
) -> None:  # fmt: skip
    """Bending of a ray at ``p`` moving along ``v``: the sum over both holes."""
    acc[0] = acc[1] = acc[2] = 0.0
    for i in range(2):
        x, y, z = p[0] - holes[i, 0], p[1] - holes[i, 1], p[2] - holes[i, 2]
        hx, hy, hz = y * v[2] - z * v[1], z * v[0] - x * v[2], x * v[1] - y * v[0]
        r2 = x * x + y * y + z * z
        pull = -1.5 * r_s[i] * (hx * hx + hy * hy + hz * hz) / (r2 * r2 * math.sqrt(r2))
        acc[0] += pull * x
        acc[1] += pull * y
        acc[2] += pull * z


@njit(cache=True)
def _nearest(p: np.ndarray, holes: np.ndarray, r_s: np.ndarray) -> tuple[float, bool]:
    """Distance to the nearest hole, and whether the ray has fallen into one."""
    near, fallen = 1e9, False
    for i in range(2):
        r = math.sqrt((p[0] - holes[i, 0]) ** 2 + (p[1] - holes[i, 1]) ** 2 + (p[2] - holes[i, 2]) ** 2)
        near = min(near, r)
        fallen = fallen or r < 1.01 * r_s[i]
    return near, fallen


@njit(cache=True, fastmath=True)
def trace(
    p: np.ndarray, v: np.ndarray, holes: np.ndarray, r_s: np.ndarray, sep: float, turn: float,
    light: np.ndarray, accuracy: float = 0.11,
) -> float:  # fmt: skip
    """Follows one ray (RK4, changing ``p`` and ``v``); returns how much starlight it still lets through."""
    clear = 1.0
    a1, a2, a3, a4 = np.empty(3), np.empty(3), np.empty(3), np.empty(3)
    q, u2, u3, u4 = np.empty(3), np.empty(3), np.empty(3), np.empty(3)
    old_p, crossing = np.empty(3), np.empty(3)
    near, _ = _nearest(p, holes, r_s)
    for _ in range(500):
        h = accuracy * near
        old_p[:] = p
        _bend(p, v, holes, r_s, a1)
        for c in range(3):
            u2[c] = v[c] + h / 2 * a1[c]
            q[c] = p[c] + h / 2 * v[c]
        _bend(q, u2, holes, r_s, a2)
        for c in range(3):
            u3[c] = v[c] + h / 2 * a2[c]
            q[c] = p[c] + h / 2 * u2[c]
        _bend(q, u3, holes, r_s, a3)
        for c in range(3):
            u4[c] = v[c] + h * a3[c]
            q[c] = p[c] + h * u3[c]
        _bend(q, u4, holes, r_s, a4)
        for c in range(3):
            p[c] += h / 6 * (v[c] + 2 * u2[c] + 2 * u3[c] + u4[c])
            v[c] += h / 6 * (a1[c] + 2 * a2[c] + 2 * a3[c] + a4[c])
        if old_p[2] * p[2] < 0 and clear > 0.02:
            s = old_p[2] / (old_p[2] - p[2])
            for c in range(3):  # the path inside the step, curved by the bending at its start
                crossing[c] = old_p[c] + s * (p[c] - old_p[c]) - s * (1 - s) * h * h / 2 * a1[c]
            part = np.zeros(3)
            opacity = _plane_light(crossing[0], crossing[1], v, holes, r_s, sep, turn, part)
            for c in range(3):
                light[c] += clear * part[c]
            clear *= 1 - opacity
        near, fallen = _nearest(p, holes, r_s)
        if fallen:
            return 0.0
        outward = p[0] * v[0] + p[1] * v[1] + p[2] * v[2]
        if outward > 0 and p[0] * p[0] + p[1] * p[1] + p[2] * p[2] > SKY_RADIUS**2:
            return clear
    return 0.0  # still circling: it ends in a hole


@njit(cache=True, fastmath=True)
def _pixel(
    a: float, b: float, pixel: float, holes: np.ndarray, r_s: np.ndarray, sep: float, turn: float,
    light: np.ndarray,
) -> None:  # fmt: skip
    """Light arriving from image-plane direction (a, b)."""
    sin_e, cos_e = math.sin(CAMERA_ELEVATION), math.cos(CAMERA_ELEVATION)
    # Camera on the -y side, looking at the centre; x to the right, z up.
    p = np.array([0.0, -CAMERA_DISTANCE * cos_e, CAMERA_DISTANCE * sin_e])
    v = np.array([a, cos_e + b * sin_e, -sin_e + b * cos_e]) / math.sqrt(1 + a * a + b * b)
    light[:] = 0.0
    clear = trace(p, v, holes, r_s, sep, turn, light)
    if clear > 0.01:
        sky = np.empty(3)
        _sky(v / math.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2), max(pixel, 0.00025), sky)
        for c in range(3):
            light[c] += clear * sky[c]


@njit(cache=True, parallel=True, fastmath=True)
def _render(
    width: int, height: int, half_width: float, holes: np.ndarray, r_s: np.ndarray, sep: float, turn: float
) -> np.ndarray:
    """One ray per pixel."""
    image = np.zeros((height, width, 3), np.float32)
    pixel = 2 * half_width / width / CAMERA_DISTANCE
    for row in prange(height):
        light = np.empty(3)
        for col in range(width):
            a, b = (col + 0.5 - width / 2) * pixel, (height / 2 - row - 0.5) * pixel
            _pixel(a, b, pixel, holes, r_s, sep, turn, light)
            for c in range(3):
                image[row, col, c] = light[c]
    return image


@njit(cache=True, parallel=True, fastmath=True)
def _refine(
    image: np.ndarray, where: np.ndarray, half_width: float, holes: np.ndarray, r_s: np.ndarray, sep: float,
    turn: float,
) -> None:  # fmt: skip
    """Replace the pixels in ``where`` (row, column) by the mean of four rays."""
    height, width = image.shape[:2]
    pixel = 2 * half_width / width / CAMERA_DISTANCE
    for n in prange(len(where)):
        row, col = where[n, 0], where[n, 1]
        light, total = np.empty(3), np.zeros(3)
        for k in range(4):
            a = (col + 0.5 - width / 2 + (0.125 if k & 1 else -0.375) + 0.25 * (k >> 1)) * pixel
            b = (height / 2 - row - 0.5 + (0.375 if k >> 1 else -0.125) - 0.25 * (k & 1)) * pixel
            _pixel(a, b, pixel, holes, r_s, sep, turn, light)
            for c in range(3):  # compress before averaging, so bright edges stay smooth
                total[c] += light[c] / (1 + 0.25 * light[c]) / 4
        for c in range(3):
            image[row, col, c] = total[c] / (1 - 0.25 * total[c])


def _edges(image: np.ndarray) -> np.ndarray:
    """Pixels (row, column) that differ visibly from a neighbour."""
    tone = np.sqrt(image.max(axis=2))
    rough = np.zeros(tone.shape, bool)
    for axis in (0, 1):
        jump = np.abs(np.diff(tone, axis=axis)) > 0.06
        first = [slice(None)] * 2
        last = [slice(None)] * 2
        first[axis], last[axis] = slice(None, -1), slice(1, None)
        rough[tuple(first)] |= jump
        rough[tuple(last)] |= jump
    return np.argwhere(rough)


def render(holes: Holes, width: int, height: int, half_width: float, smooth: bool = True) -> np.ndarray:
    """Finished picture (uint8 RGB); ``half_width`` is half the visible width at the holes.

    ``smooth`` traces four more rays in every pixel that lies on an edge.
    """
    scene = (half_width, holes.positions, holes.radii, holes.separation, holes.spin_phase)
    image = _render(width, height, *scene)
    if smooth:
        _refine(image, _edges(image), *scene)
    return develop(image)


def develop(light: np.ndarray) -> np.ndarray:
    """Glow around bright parts, then a film-like curve to 8 bits."""
    height = light.shape[0]
    small = light[: height // 4 * 4, : light.shape[1] // 4 * 4]
    small = small.reshape(height // 4, 4, -1, 4, 3).mean(axis=(1, 3))
    bright = np.maximum(small - 0.35, 0)
    glow = sum(
        weight * gaussian_filter(bright, (height * size / 4, height * size / 4, 0))
        for weight, size in ((0.16, 0.012), (0.10, 0.045), (0.05, 0.13))
    )
    glow = np.repeat(np.repeat(glow, 4, axis=0), 4, axis=1)
    glow = gaussian_filter(glow, (2, 2, 0))
    glow = np.pad(glow, ((0, height - glow.shape[0]), (0, light.shape[1] - glow.shape[1]), (0, 0)), "edge")
    x = 0.85 * (light + glow)
    film = x * (2.51 * x + 0.03) / (x * (2.43 * x + 0.59) + 0.14)
    return (255 * np.clip(film, 0, 1) ** (1 / 2.2) + 0.5).astype(np.uint8)
