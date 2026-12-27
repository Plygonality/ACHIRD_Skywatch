"""Phase 4: interactive window. Move the masses and the distance and watch the match.

python window.py
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from fetch_data import CREDIT
from matching import DEFAULT, WINDOW_S, Matcher
from matplotlib.figure import Figure
from matplotlib.widgets import Button, Slider
from strain import load_recording
from waveform import chirp_mass, simulate

GREY, RED, INK, MUTED = "#a3a29b", "#d03b3b", "#0b0b0b", "#52514e"


class Window:
    """The figure, its three sliders and the live score."""

    def __init__(self, matcher: Matcher):
        self.matcher = matcher
        start = matcher.fit(simulate(*DEFAULT))
        # One constant for the angle of the orbit and the direction on the sky, fitted once at the
        # default setting. Without it the distance slider would only rescale a wave seen face-on.
        self.response = start.scale
        self.milliseconds = 1000 * (matcher.time - matcher.detected)
        self.shown = (self.milliseconds > -200) & (self.milliseconds < 50)

        self.figure: Figure = plt.figure("GW150914", figsize=(11, 6.6), facecolor="#fcfcfb")
        self.axes = self.figure.add_axes((0.08, 0.36, 0.89, 0.47), facecolor="#fcfcfb")
        x = self.milliseconds[self.shown]
        self.axes.axvspan(1000 * WINDOW_S[0], 1000 * WINDOW_S[1], color="#f0efec", lw=0, label="scored part")
        self.axes.plot(x, matcher.cleaned[self.shown], color=GREY, lw=1.6, label="Hanford recording, cleaned")
        (self.curve,) = self.axes.plot(x, x * 0, color=RED, lw=2, label="simulated wave, same cleaning")
        limit = 1.6 * np.abs(matcher.cleaned[self.shown]).max()
        self.axes.set(xlim=(x[0], x[-1]), ylim=(-limit, limit))
        self.axes.set_xlabel("time from the detected merger (ms)", color=MUTED)
        self.axes.set_ylabel("strain / noise level", color=MUTED)
        self.axes.tick_params(colors=MUTED, length=0)
        self.axes.spines[["top", "right", "left"]].set_visible(False)
        self.axes.legend(loc="lower left", frameon=False, ncols=3, fontsize=9)
        self.score_text = self.figure.text(0.08, 0.90, "", fontsize=24, weight="bold", color=INK)
        self.detail_text = self.figure.text(0.36, 0.905, "", fontsize=10.5, color=MUTED, linespacing=1.5)
        self.figure.text(0.08, 0.015, CREDIT, fontsize=8, color=MUTED)

        settings = (
            ("mass 1 (solar masses)", 15, 60, DEFAULT[0], "%.1f"),
            ("mass 2 (solar masses)", 15, 60, DEFAULT[1], "%.1f"),
            ("distance (billion light years)", 0.4, 4.0, DEFAULT[2], "%.2f"),
        )
        self.sliders = []
        for row, (label, low, high, value, style) in enumerate(settings):
            place = self.figure.add_axes((0.30, 0.20 - 0.055 * row, 0.50, 0.03))
            slider = Slider(place, label, low, high, valinit=value, valfmt=style, color="#2a78d6")
            slider.on_changed(self.update)
            self.sliders.append(slider)
        self.reset = Button(self.figure.add_axes((0.88, 0.135, 0.08, 0.05)), "Reset")
        self.reset.on_clicked(lambda _: [slider.reset() for slider in self.sliders])
        self.update()

    def update(self, _: float | None = None) -> None:
        """Simulate, clean, slide and draw the wave for the current sliders."""
        mass1, mass2, distance = (slider.val for slider in self.sliders)
        wave = simulate(mass1, mass2, distance)
        self.fit = fit = self.matcher.fit(wave)
        size = self.response / fit.scale  # drawn at the simulated size, not at the fitted size
        self.curve.set_ydata(size * fit.prediction[self.shown])
        self.score_text.set_text(f"match {fit.score:.3f}")
        self.detail_text.set_text(
            f"chirp mass {chirp_mass(mass1, mass2):.1f} solar masses    redshift {wave.z:.3f}    "
            f"final hole {wave.remnant.mass * (mass1 + mass2):.1f} solar masses\n"
            f"the recorded wave is {fit.scale / self.response:.2f}\u00d7 the drawn size "
            "(the match ignores size)"
        )
        self.figure.canvas.draw_idle()


if __name__ == "__main__":
    window = Window(Matcher(load_recording()))
    plt.show()
