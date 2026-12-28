"""Rest wavelengths of the lines that spectra are compared with.

All values are vacuum wavelengths, in micrometres. Optical spectra from the ground are mostly in air, so
:func:`rest_wavelength` converts to air where that applies (Ciddor 1996, Applied Optics 35, 1566, in the
form of Morton 2000, ApJS 130, 403, for 2000 Å and longer).

Sources: NIST, the NIST Atomic Spectra Database, for atoms and ions; H2 for the pure rotational lines of
molecular hydrogen (Roueff et al. 2019, A&A 630, A58); IR, the forbidden mid-infrared lines as collected for
ISO, Spitzer and JWST (Lutz et al. 2000, ApJ 536, 697; van Hoof 2018, Galaxies 6, 63). A blend has the mean
of its components, because low-resolution spectra show one line.
"""

from __future__ import annotations

from typing import NamedTuple


class Line(NamedTuple):
    name: str
    vacuum_um: float
    source: str


LINES: tuple[Line, ...] = (
    # ultraviolet and optical
    Line("Lyα 1216", 0.121567, "NIST"),
    Line("C IV 1549", 0.154906, "NIST, blend of 1548.20 and 1550.77"),
    Line("C III] 1909", 0.190873, "NIST"),
    Line("Mg II 2798", 0.279912, "NIST, blend of 2796.35 and 2803.53"),
    Line("[O II] 3727", 0.372848, "NIST, blend of 3727.09 and 3729.88"),
    Line("[Ne III] 3869", 0.386986, "NIST"),
    Line("Ca II K", 0.393477, "NIST"),
    Line("Ca II H", 0.396959, "NIST"),
    Line("Hδ", 0.410290, "NIST"),
    Line("Hγ", 0.434169, "NIST"),
    Line("Hβ", 0.486269, "NIST"),
    Line("[O III] 4959", 0.496030, "NIST"),
    Line("[O III] 5007", 0.500824, "NIST"),
    Line("Mg b 5175", 0.517680, "NIST, blend of 5168.76, 5174.12 and 5185.05"),
    Line("He I 5876", 0.587725, "NIST"),
    Line("Na D2", 0.589158, "NIST"),
    Line("Na D1", 0.589756, "NIST"),
    Line("[O I] 6300", 0.630205, "NIST"),
    Line("[N II] 6548", 0.654986, "NIST"),
    Line("Hα", 0.656461, "NIST"),
    Line("[N II] 6583", 0.658527, "NIST"),
    Line("[S II] 6716", 0.671829, "NIST"),
    Line("[S II] 6731", 0.673268, "NIST"),
    Line("Ca II 8542", 0.854444, "NIST"),
    # near infrared
    Line("[S III] 9069", 0.907110, "NIST"),
    Line("[S III] 9531", 0.953320, "NIST"),
    Line("He I 10830", 1.083331, "NIST, strongest components"),
    Line("Paβ", 1.282159, "NIST"),
    Line("[Fe II] 1.257", 1.257021, "NIST"),
    Line("[Fe II] 1.644", 1.644002, "NIST"),
    Line("Paα", 1.875613, "NIST"),
    Line("H2 1-0 S(1)", 2.121834, "H2"),
    Line("Brγ", 2.166120, "NIST"),
    Line("Brβ", 2.625867, "NIST"),
    Line("Brα", 4.052262, "NIST"),
    # mid infrared
    Line("H2 0-0 S(8)", 5.05312, "H2"),
    Line("[Fe II] 5.34", 5.34017, "IR"),
    Line("[Fe VIII] 5.45", 5.4466, "IR"),
    Line("[Mg VII] 5.50", 5.5032, "IR"),
    Line("H2 0-0 S(7)", 5.51118, "H2"),
    Line("[Mg V] 5.61", 5.6099, "IR"),
    Line("H2 0-0 S(6)", 6.10856, "H2"),
    Line("[Ni II] 6.64", 6.6360, "IR"),
    Line("[Fe II] 6.72", 6.7213, "IR"),
    Line("H2 0-0 S(5)", 6.90952, "H2"),
    Line("[Ar II] 6.99", 6.985274, "IR"),
    Line("[Na III] 7.32", 7.3177, "IR"),
    Line("Pfα", 7.459858, "NIST"),
    Line("[Ne VI] 7.65", 7.6524, "IR"),
    Line("[Fe VII] 7.81", 7.8145, "IR"),
    Line("[Ar V] 7.90", 7.9016, "IR"),
    Line("H2 0-0 S(4)", 8.02505, "H2"),
    Line("[Ar III] 8.99", 8.99138, "IR"),
    Line("[Fe VII] 9.53", 9.5267, "IR"),
    Line("H2 0-0 S(3)", 9.66491, "H2"),
    Line("[S IV] 10.51", 10.5105, "IR"),
    Line("H2 0-0 S(2)", 12.27861, "H2"),
    Line("Huα", 12.371898, "NIST"),
    Line("[Ne II] 12.81", 12.813548, "IR"),
    Line("[Ar V] 13.10", 13.1022, "IR"),
    Line("[Mg V] 13.52", 13.5213, "IR"),
    Line("[Ne V] 14.32", 14.3217, "IR"),
    Line("[Cl II] 14.37", 14.3678, "IR"),
    Line("[Ne III] 15.56", 15.5551, "IR"),
    Line("H2 0-0 S(1)", 17.03484, "H2"),
    Line("[P III] 17.89", 17.885, "IR"),
    Line("[Fe II] 17.94", 17.93595, "IR"),
    Line("[S III] 18.71", 18.7130, "IR"),
    Line("[Fe III] 22.93", 22.9250, "IR"),
    Line("[Ne V] 24.32", 24.3175, "IR"),
    Line("[O IV] 25.89", 25.8903, "IR"),
    Line("[Fe II] 25.99", 25.9884, "IR"),
    Line("H2 0-0 S(0)", 28.21883, "H2"),
    Line("[S III] 33.48", 33.4810, "IR"),
    Line("[Si II] 34.82", 34.8152, "IR"),
)
AIR_RANGE_UM = (0.2, 2.5)  # where spectra without a statement about it are taken to be in air


def air_wavelength(vacuum_um: float) -> float:
    """The wavelength in standard air (15 °C, 101325 Pa)."""
    s2 = (1.0 / vacuum_um) ** 2
    n = 1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2)
    return vacuum_um / n


def rest_wavelength(line: Line, medium: str | None) -> tuple[float, str]:
    """The rest wavelength in Å as the spectrum has it, and ``VACUUM`` or ``AIR``.

    ``medium`` is what the file says. Without that, 2000 Å to 2.5 µm counts as air, the custom for spectra
    from the ground.
    """
    low, high = AIR_RANGE_UM
    in_air = line.vacuum_um > low and (medium == "AIR" or medium is None and line.vacuum_um < high)
    return (air_wavelength(line.vacuum_um) if in_air else line.vacuum_um) * 1e4, "AIR" if in_air else "VACUUM"
