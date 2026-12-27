"""Phase 5: the video. Top 60%: the ray-traced pair. Bottom 40%: the recording and the prediction.

python make_video.py                     # 1920 x 1080, about 45 minutes on 4 cores
python make_video.py --height 360        # quick look
python make_video.py --still -0.05       # one picture at 50 ms before the merger
"""

from __future__ import annotations

import argparse
import subprocess
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import matplotlib
import numpy as np
from fetch_data import CREDIT
from matching import DEFAULT, Fit, Matcher
from matplotlib import font_manager
from matplotlib.figure import Figure
from PIL import Image, ImageDraw, ImageFont
from scene import HALF_WIDTH, MERGE_S, holes_at, render
from strain import load_recording
from waveform import C_KM_S, Waveform, simulate

matplotlib.use("Agg")
OUT = Path(__file__).resolve().parent / "results"
FPS = 30
START_S, END_S = -0.2, 0.028  # detector time shown, merger at zero
TURNS_PER_S = 0.30  # orbits per second of video at the start
SPEED_UP = 0.3  # 0: the orbit keeps the same pace on screen. 1: constant slow motion.
HOLD_S = 2.5
INK, MUTED, GRID = "#ffffff", "#b5b4ac", "#2c2c2a"
PANEL, GREY, RED = "#111110", "#9b9a93", "#f0504a"


def playback(wave: Waveform) -> np.ndarray:
    """Detector time of every frame. Time slows down as the orbit speeds up, and never runs back."""
    grid = np.linspace(START_S, END_S, 20001)
    orbits_per_s = wave.at(wave.wave_frequency, grid) / 2
    turns_per_s = TURNS_PER_S * (orbits_per_s / orbits_per_s[0]) ** SPEED_UP
    video_per_real = orbits_per_s / turns_per_s
    steps = (video_per_real[1:] + video_per_real[:-1]) / 2 * np.diff(grid)
    video_time = np.concatenate([[0], np.cumsum(steps)])
    zero = float(np.interp(0.0, grid, video_time))
    # Shift the frame clock so that one frame shows the merger exactly.
    offset = zero * FPS - np.floor(zero * FPS)
    frames = np.arange(offset, video_time[-1] * FPS)
    moving = np.interp(frames / FPS, video_time, grid)
    moving[np.argmin(np.abs(moving))] = 0.0
    return np.concatenate([moving, np.full(int(HOLD_S * FPS), moving[-1])])


def _font(size: float, bold: bool = False) -> ImageFont.FreeTypeFont:
    path = font_manager.findfont(
        font_manager.FontProperties(family="DejaVu Sans", weight="bold" if bold else "normal")
    )
    return ImageFont.truetype(path, max(6, round(size)))


@dataclass
class Movie:
    """Draws frames of one fitted wave on one recording."""

    matcher: Matcher
    wave: Waveform
    fit: Fit
    height: int

    def __post_init__(self) -> None:
        self.width = self.height * 16 // 9 // 2 * 2
        self.top = round(self.height * 0.6 / 2) * 2
        self.scale = self.height / 1080
        self.times = playback(self.wave)

    @cached_property
    def trace_time(self) -> np.ndarray:
        """Time of the samples of the recording, merger at zero."""
        return self.matcher.time - self.fit.merger

    @cached_property
    def layers(self) -> tuple[np.ndarray, np.ndarray, tuple[float, float, float, float]]:
        """Bottom panel without and with the whole red curve, and the plot box in pixels."""
        size = (self.width / 100, (self.height - self.top) / 100)
        figure = Figure(figsize=size, dpi=100, facecolor=PANEL)
        axes = figure.add_axes((0.055, 0.21, 0.925, 0.58), facecolor=PANEL)
        font = 17 * self.scale * 0.72
        near = (self.trace_time > START_S - 0.01) & (self.trace_time < END_S + 0.01)
        when = 1000 * self.trace_time[near]
        axes.plot(when, self.matcher.cleaned[near], color=GREY, lw=2.0 * self.scale)
        limit = 1.12 * np.abs(self.matcher.cleaned[near]).max()
        axes.set(xlim=(1000 * START_S, 1000 * END_S), ylim=(-limit, limit))
        axes.set_xlabel("real time from the merger (milliseconds)", color=MUTED, fontsize=font)
        axes.set_ylabel("strain / noise level", color=MUTED, fontsize=font)
        axes.tick_params(colors=MUTED, labelsize=font, length=0, pad=6 * self.scale)
        axes.grid(color=GRID, lw=1.0 * self.scale)
        axes.set_axisbelow(True)
        for spine in axes.spines.values():
            spine.set_visible(False)
        empty = _pixels(figure)
        axes.plot(when, self.fit.prediction[near], color=RED, lw=3.2 * self.scale, solid_capstyle="round")
        full = _pixels(figure)
        (x0, y0), (x1, y1) = axes.get_window_extent().get_points()
        return empty, full, (x0, empty.shape[0] - y1, x1, empty.shape[0] - y0)

    def cursor(self, when: float) -> float:
        """Horizontal pixel of a time in the plot."""
        x0, _, x1, _ = self.layers[2]
        return x0 + (when - START_S) / (END_S - START_S) * (x1 - x0)

    def slowdown(self, frame: int) -> float:
        """How many times slower than reality the clip runs at a frame."""
        moving = len(self.times) - int(HOLD_S * FPS)
        i = min(max(frame, 1), moving - 1)
        return 1 / FPS / (self.times[i] - self.times[i - 1])

    def frame(self, index: int, smooth: bool = True) -> np.ndarray:
        """Frame ``index`` as RGB bytes."""
        return self.picture(float(self.times[index]), self.slowdown(index), index, smooth)

    def picture(self, when: float, slowdown: float, index: int = 0, smooth: bool = True) -> np.ndarray:
        """The picture at detector time ``when``."""
        holes = holes_at(self.wave, when, self.fit.phase)
        sky = render(holes, self.width, self.top, HALF_WIDTH, smooth)
        empty, full, _ = self.layers
        drawn = round(self.cursor(when))
        bottom = np.concatenate([full[:, :drawn], empty[:, drawn:]], axis=1)
        image = Image.fromarray(np.vstack([sky, bottom]))
        draw = ImageDraw.Draw(image, "RGBA")
        self._scene_text(draw, when, slowdown)
        self._plot_text(draw, when, finished=index >= len(self.times) - HOLD_S * FPS)
        return np.asarray(image)

    def _scene_text(self, draw: ImageDraw.ImageDraw, when: float, slowdown: float) -> None:
        s, right = self.scale, self.width - 36 * self.scale
        edge = {"stroke_width": max(1, round(3 * s)), "stroke_fill": "#0a0a0c"}
        frequency = float(self.wave.at(self.wave.wave_frequency, when))
        if when < 0:
            small, big = "separation", f"{float(self.wave.at(self.wave.separation_km, when)):.0f} km"
        elif when < MERGE_S:
            small, big = "strongest wave", "merging"
        else:
            mass = self.wave.remnant.mass * (self.wave.mass1 + self.wave.mass2)
            small, big = "merged into one hole", f"{mass:.0f} solar masses"
        draw.text((36 * s, 26 * s), small, INK, _font(22 * s), **edge)
        draw.text((36 * s, 52 * s), big, INK, _font(46 * s, bold=True), **edge)
        draw.text((36 * s, 112 * s), f"wave {frequency:.0f} Hz", INK, _font(22 * s), **edge)
        draw.text((right, 26 * s), "slowed down", INK, _font(22 * s), anchor="ra", **edge)
        draw.text(
            (right, 52 * s), f"{slowdown:.0f}\u00d7", INK, _font(46 * s, bold=True), anchor="ra", **edge
        )

        unit_km = self.wave.total_s * C_KM_S
        bar = 500 / unit_km / (2 * HALF_WIDTH) * self.width
        y = self.top - 34 * s
        draw.line((right - bar, y, right, y), INK, max(1, round(3 * s)))
        draw.text((right - bar / 2, y - 10 * s), "500 km", INK, _font(20 * s), anchor="ms", **edge)
        note = "Simulation. Discs and stars are invented."
        draw.text((36 * s, self.top - 26 * s), note, MUTED, _font(18 * s), anchor="ls", **edge)

    def _plot_text(self, draw: ImageDraw.ImageDraw, when: float, finished: bool) -> None:
        s, (x0, y0, x1, y1) = self.scale, self.layers[2]
        y0, y1, x = y0 + self.top, y1 + self.top, self.cursor(when)
        draw.line((x, y0, x, y1), (255, 255, 255, 190), max(1, round(2 * s)))
        value = float(np.interp(when, self.trace_time, self.fit.prediction))
        limit = 1.12 * np.abs(self.matcher.cleaned[self._shown]).max()
        y, r = (y0 + y1) / 2 - value / limit * (y1 - y0) / 2, 7 * s
        draw.ellipse((x - r, y - r, x + r, y + r), RED, PANEL, max(1, round(2 * s)))

        line, font = self.top + 34 * s, _font(21 * s)
        for color, label, left in (
            (GREY, "LIGO Hanford recording, cleaned", x0),
            (RED, "simulated wave, same cleaning", x0 + 440 * s),
        ):
            draw.line((left, line, left + 34 * s, line), color, max(2, round(4 * s)))
            draw.text((left + 46 * s, line), label, INK, font, anchor="lm")
        span = f"whole plot = {END_S - START_S:.3f} s of real time"
        text = f"match {self.fit.score:.2f}     {span}" if finished else span
        draw.text((x1, line), text, INK, font, anchor="rm")
        draw.text((x0, self.height - 12 * s), CREDIT, MUTED, _font(15 * s), anchor="ls")

    @cached_property
    def _shown(self) -> np.ndarray:
        return (self.trace_time > START_S - 0.01) & (self.trace_time < END_S + 0.01)


def _pixels(figure: Figure) -> np.ndarray:
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    return np.asarray(canvas.buffer_rgba())[..., :3].copy()


def make_movie(matcher: Matcher, height: int) -> Movie:
    """The movie for the default masses and distance."""
    wave = simulate(*DEFAULT)
    return Movie(matcher, wave, matcher.fit(wave), height)


def write(movie: Movie, path: Path, smooth: bool = True) -> None:
    """Render every frame into an H.264 file."""
    command = [
        "ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{movie.width}x{movie.height}", "-r", str(FPS), "-i", "-",
        "-c:v", "libx264", "-crf", "17", "-preset", "slow", "-pix_fmt", "yuv420p",
        "-movflags", "+faststart", str(path),
    ]  # fmt: skip
    encoder = subprocess.Popen(command, stdin=subprocess.PIPE)
    moving = len(movie.times) - int(HOLD_S * FPS)
    held = None
    for index in range(len(movie.times)):
        if index < moving:
            image = movie.frame(index, smooth)
        elif held is None:
            image = held = movie.frame(index, smooth)
        else:
            image = held
        encoder.stdin.write(image.tobytes())
        if index % 30 == 0:
            print(f"frame {index}/{len(movie.times)}", flush=True)
    encoder.stdin.close()
    if encoder.wait():
        raise RuntimeError("ffmpeg failed")


def main() -> None:
    parser = argparse.ArgumentParser(description="Render the GW150914 video.")
    parser.add_argument("--height", type=int, default=1080)
    parser.add_argument("--still", type=float, help="write one picture at this time (s from the merger)")
    parser.add_argument("--rough", action="store_true", help="no smoothing of edges")
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    movie = make_movie(Matcher(load_recording()), args.height)
    if args.still is not None:
        index = int(np.argmin(np.abs(movie.times - args.still)))
        path = OUT / f"still_{args.height}p.png"
        Image.fromarray(movie.frame(index, not args.rough)).save(path)
    else:
        path = OUT / f"gw150914_{args.height}p.mp4"
        write(movie, path, not args.rough)
    print(path)


if __name__ == "__main__":
    main()
