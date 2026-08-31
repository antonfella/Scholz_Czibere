"""Schicht 0 -- Meridiankanal und Gittererzeugung.

Die Kontur ist eine **Eingabe**, kein Ergebnis (`Referenz/ARCHITEKTUR.md`,
Schicht 0). Dieses Modul nimmt Nabe und Kranz als Punktfolgen entgegen und
erzeugt daraus ein strukturiertes Gitter. Woher die Kurven stammen -- Bovet fuer
den diagonalen Fall, Nabenverhaeltnis und Thomann-Anhaltswerte fuer den axialen
-- ist ausdruecklich **nicht** Sache dieses Moduls. Die Referenzimplementierung
erzeugt die Kontur intern aus der Schnellläufigkeit; die Autoren nennen das
selbst als Verbesserungsbedarf.

Damit ist der Loeser maschinenklassenunabhaengig: die offene Entscheidung
axial gegen diagonal beruehrt nur, welcher Konturlieferant vorgeschaltet wird.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .mesh import Mesh, build_metric

__all__ = [
    "Channel",
    "annular_duct",
    "build_channel_mesh",
    "axial_bladed_mesh",
    "MeridionalContour",
    "bladed_mesh",
]


def _arclength(r: np.ndarray, z: np.ndarray) -> np.ndarray:
    d = np.hypot(np.diff(r), np.diff(z))
    return np.concatenate([[0.0], np.cumsum(d)])


def _resample(r: np.ndarray, z: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Gleichmaessig ueber die Bogenlaenge neu abtasten."""
    s = _arclength(r, z)
    if s[-1] <= 0.0:
        raise ValueError("Kontur hat verschwindende Laenge")
    ziel = np.linspace(0.0, s[-1], n)
    return np.interp(ziel, s, r), np.interp(ziel, s, z)


@dataclass(frozen=True)
class Channel:
    """Meridiankanal aus Naben- und Kranzkontur.

    Beide Konturen laufen in Durchstroemrichtung. Ein- und Austrittskante werden
    als Bruchteile der Bogenlaenge angegeben; ausserhalb liegt der schaufellose
    Vor- und Nachlauf.
    """

    hub_r: np.ndarray
    hub_z: np.ndarray
    shroud_r: np.ndarray
    shroud_z: np.ndarray
    le_fraction: float = 0.0
    te_fraction: float = 1.0

    def __post_init__(self) -> None:
        if not 0.0 <= self.le_fraction < self.te_fraction <= 1.0:
            raise ValueError("0 <= le_fraction < te_fraction <= 1 verletzt")
        for name in ("hub_r", "hub_z", "shroud_r", "shroud_z"):
            if np.asarray(getattr(self, name)).ndim != 1:
                raise ValueError(f"{name} muss eindimensional sein")
        if len(self.hub_r) != len(self.hub_z):
            raise ValueError("Nabenkontur: r und z verschieden lang")
        if len(self.shroud_r) != len(self.shroud_z):
            raise ValueError("Kranzkontur: r und z verschieden lang")

    def blade_region(self, n_xi: int) -> np.ndarray:
        """Boolesche Maske der Schaufelknoten entlang Xi."""
        frac = np.linspace(0.0, 1.0, n_xi)
        return (frac >= self.le_fraction) & (frac <= self.te_fraction)


def annular_duct(
    r_hub: float, r_shroud: float, length: float, n: int = 201, **kwargs
) -> Channel:
    """Gerader Ringkanal konstanten Querschnitts -- der axiale Grenzfall.

    Dient als analytischer Pruefstein: bei gleichfoermiger Axialgeschwindigkeit
    ist die Stromfunktion dort geschlossen bekannt.
    """
    z = np.linspace(0.0, length, n)
    return Channel(
        hub_r=np.full(n, float(r_hub)),
        hub_z=z,
        shroud_r=np.full(n, float(r_shroud)),
        shroud_z=z.copy(),
        **kwargs,
    )


def build_channel_mesh(channel: Channel, n_xi: int, n_eta: int) -> Mesh:
    """Strukturiertes Gitter durch lineare Ueberblendung Nabe -> Kranz.

    Xi laeuft in Durchstroemrichtung, Eta von der Nabe (Eta = 0) zum Kranz
    (Eta = 1). Beide Konturen werden zuvor gleichmaessig ueber ihre Bogenlaenge
    abgetastet, damit die Iso-Xi-Linien nicht verzerren.

    Die Koordinatenvektoren Xi und Eta sind auf [0, 1] normiert. Das ist wegen
    der Skaleninvarianz des Operators zulaessig und macht die Metrik von der
    Maschinengroesse unabhaengig (siehe Test ``test_skaleninvarianz``).
    """
    if n_xi < 4 or n_eta < 4:
        raise ValueError("mindestens 4 Knoten je Richtung")

    hr, hz = _resample(np.asarray(channel.hub_r, float), np.asarray(channel.hub_z, float), n_xi)
    sr, sz = _resample(
        np.asarray(channel.shroud_r, float), np.asarray(channel.shroud_z, float), n_xi
    )

    w = np.linspace(0.0, 1.0, n_eta)[None, :]
    r = hr[:, None] * (1.0 - w) + sr[:, None] * w
    z = hz[:, None] * (1.0 - w) + sz[:, None] * w

    xi = np.linspace(0.0, 1.0, n_xi)
    eta = np.linspace(0.0, 1.0, n_eta)
    return Mesh(r=r, z=z, xi=xi, eta=eta, metric=build_metric(r, z, xi, eta))


def axial_bladed_mesh(
    r_hub: float,
    r_shroud: float,
    z_le: np.ndarray,
    z_te: np.ndarray,
    n_xi_blade: int,
    n_eta: int,
    inlet_length: float,
    outlet_length: float,
    n_xi_inlet: int,
    n_xi_outlet: int,
) -> tuple[Mesh, int, int]:
    """Gitter fuer ein axiales Laufrad, das den **geschwungenen Kanten folgt**.

    Nabe und Kranz sind Zylinder. Ein- und Austrittskante liegen bei
    spannweitenabhaengigem z -- bei einem Kaplanlaufrad ist die Sehne an der
    Nabe deutlich laenger als an der Spitze. Das Gitter wird deshalb in drei
    Zonen aufgebaut (Einlauf, Schaufel, Auslauf) mit **gleicher Knotenzahl je
    Zone ueber die ganze Spannweite**. Damit fallen Vorder- und Hinterkante auf
    feste Xi-Indizes, wie es der Charakteristikenloeser braucht.

    ``z_le`` und ``z_te`` sind ueber die Spannweite gegeben und werden auf die
    ``n_eta`` Knoten interpoliert.

    Rueckgabe: (Gitter, Index der Vorderkante, Index der Hinterkante).
    """
    if n_xi_blade < 4 or n_eta < 4:
        raise ValueError("mindestens 4 Knoten je Richtung")
    eta = np.linspace(0.0, 1.0, n_eta)
    r_line = r_hub + eta * (r_shroud - r_hub)

    zle_in = np.atleast_1d(np.asarray(z_le, dtype=float))
    zte_in = np.atleast_1d(np.asarray(z_te, dtype=float))
    zle = np.interp(eta, np.linspace(0.0, 1.0, zle_in.size), zle_in)
    zte = np.interp(eta, np.linspace(0.0, 1.0, zte_in.size), zte_in)
    if np.any(zte <= zle):
        raise ValueError("Hinterkante muss stromab der Vorderkante liegen")

    n_xi = n_xi_inlet + n_xi_blade + n_xi_outlet - 2
    z = np.empty((n_xi, eta.size))
    for j in range(eta.size):
        ein = np.linspace(zle[j] - inlet_length, zle[j], n_xi_inlet)
        blatt = np.linspace(zle[j], zte[j], n_xi_blade)
        aus = np.linspace(zte[j], zte[j] + outlet_length, n_xi_outlet)
        z[:, j] = np.concatenate([ein[:-1], blatt, aus[1:]])
    r = np.broadcast_to(r_line[None, :], z.shape).copy()

    xi = np.linspace(0.0, 1.0, n_xi)
    le = n_xi_inlet - 1
    te = le + n_xi_blade - 1
    return Mesh(r=r, z=z, xi=xi, eta=eta, metric=build_metric(r, z, xi, eta)), le, te


# ===================================================================== Schicht 0
# Meridiankontur als **Eingabe** -- Formfamilie erzeugt, Stuetzpunkte editierbar
#
# `axial_bladed_mesh` oben erzwingt zylindrische Nabe und Kranz (r = const ueber
# der Laenge). Diese Bausteine loesen die Beschraenkung ab, **ohne**
# `axial_bladed_mesh` anzutasten -- die ausgelieferte Auslegung MHN-1680 bleibt
# damit bitidentisch reproduzierbar.
#
# Welche Form gebraucht wird, haengt an der Maschine:
#
# * **feste Axialschaufel (Propellerturbine)** -- der Fall dieses Projekts:
#   zylindrische oder kegelige Nabe. Es gibt keinen Schwenkspalt, also auch
#   keinen Grund fuer eine gewoelbte Nabe. Ueblich ist allenfalls eine leichte
#   Verjuengung stromab zum Saugrohr hin.
# * **verstellbare Kaplanschaufel** -- dort ist die Nabe im Schwenkbereich
#   kugelig, damit der Spalt zur Schaufel bei jeder Stellung gleich bleibt:
#
#     "The hub and the shell of the runner casing are only for low heads of
#      cylindrical shape. [...] For higher heads (and frequently even for low
#      heads) the hub is therefore fitted with a spherical surface"
#         -- Nechleba, Hydraulic Turbines, Artia Prag 1957, S. 342
#
#   Die Begruendung dort ist ausdruecklich **nicht** aerodynamisch, sondern der
#   Spalt bei verstellter Schaufel: volumetrischer Wirkungsgrad und
#   Spaltkavitation. Bei fester Schaufel entfaellt sie ersatzlos.
#
# :func:`MeridionalContour.spherical_hub` bleibt deshalb enthalten, ist fuer den
# aktuellen Entwurfsfall aber **nicht einschlaegig**. Sie steht hier, weil die
# Bibliothek nach `Referenz/ARCHITEKTUR.md` maschinenklassenunabhaengig sein
# soll -- die Wahl des Konturlieferanten ist Sache der aufrufenden Schicht.
#
# Recherche und Anhaltswerte: `Literatur/Kaplan_Auslegung/README.md`.


@dataclass(frozen=True)
class MeridionalContour:
    """Meridiankontur: Nabe und Kranz als Punktfolgen in Durchstroemrichtung.

    Das ist die Schnittstelle der Schicht 0 nach `Referenz/ARCHITEKTUR.md`: die
    Kontur ist eine **Eingabe**, kein Ergebnis. Die Klassenmethoden erzeugen
    Vorschlaege aus wenigen Zahlen; das Ergebnis liegt danach als Stuetzpunkte
    vor und laesst sich frei ueberschreiben oder aus einer Datei laden.

    Beide Konturen ueberdecken den **ganzen** Rechenbereich einschliesslich Vor-
    und Nachlauf. Wo die Schaufel sitzt, sagt erst :func:`bladed_mesh` ueber
    Bogenlaengenanteile -- die Kontur selbst weiss davon nichts.
    """

    hub_r: np.ndarray
    hub_z: np.ndarray
    shroud_r: np.ndarray
    shroud_z: np.ndarray

    def __post_init__(self) -> None:
        for name in ("hub_r", "hub_z", "shroud_r", "shroud_z"):
            if np.asarray(getattr(self, name)).ndim != 1:
                raise ValueError(f"{name} muss eindimensional sein")
        if len(self.hub_r) != len(self.hub_z) or len(self.shroud_r) != len(self.shroud_z):
            raise ValueError("r und z einer Kontur muessen gleich lang sein")
        if np.any(np.asarray(self.hub_r) < 0) or np.any(np.asarray(self.shroud_r) < 0):
            raise ValueError("negative Radien")

    # ------------------------------------------------------------ Formfamilien

    @classmethod
    def cylindrical(cls, r_hub: float, r_shroud: float, z_start: float,
                    z_end: float, n: int = 201) -> "MeridionalContour":
        """Nabe und Kranz zylindrisch -- der Fall, den `axial_bladed_mesh` kann.

        Nach Nechleba S. 342 der Fall niedriger Fallhoehen.
        """
        if not r_shroud > r_hub >= 0:
            raise ValueError("r_shroud > r_hub >= 0 verletzt")
        z = np.linspace(float(z_start), float(z_end), n)
        return cls(np.full(n, float(r_hub)), z, np.full(n, float(r_shroud)), z.copy())

    @classmethod
    def conical(cls, r_hub_in: float, r_hub_out: float, r_shroud_in: float,
                r_shroud_out: float, z_start: float, z_end: float,
                n: int = 201) -> "MeridionalContour":
        """Nabe und Kranz kegelig -- lineare Aufweitung oder Verjuengung."""
        z = np.linspace(float(z_start), float(z_end), n)
        w = np.linspace(0.0, 1.0, n)
        hr = float(r_hub_in) + w * (float(r_hub_out) - float(r_hub_in))
        sr = float(r_shroud_in) + w * (float(r_shroud_out) - float(r_shroud_in))
        if np.any(sr <= hr):
            raise ValueError("Kranz muss ueberall ausserhalb der Nabe liegen")
        return cls(hr, z, sr, z.copy())

    @classmethod
    def spherical_hub(cls, r_hub: float, r_shroud: float, z_start: float,
                      z_end: float, z_center: float | None = None,
                      half_angle_deg: float = 45.0, blend_length: float | None = None,
                      n: int = 401, spherical_shroud: bool = False) -> "MeridionalContour":
        """Kaplan-Nabe: Kugelzone im Schaufelbereich, glatt in Zylinder auslaufend.

        **Nur fuer verstellbare Laufschaufeln.** Die Kugelform hat ihren Grund
        allein darin, dass der Spalt zwischen Schaufelfuss und Nabe bei jeder
        Schwenkstellung gleich bleiben soll. Bei **fester** Axialschaufel -- dem
        Fall dieses Projekts -- entfaellt dieser Grund ersatzlos; dort sind
        :meth:`cylindrical` und :meth:`conical` die richtigen Formen.

        Die Kugel hat den Radius ``r_hub`` und ihren Aequator bei ``z_center``
        (Vorgabe oder Mitte des Bereichs) -- das ist die Ebene der
        Schaufeldrehachse, um die die Schaufel schwenkt. Innerhalb von
        ``half_angle_deg`` um den Aequator laeuft die Kontur auf der Kugel.

        Ausserhalb wird sie **tangential angeschlossen und ueber
        ``blend_length`` glatt in einen Zylinder ueberfuehrt**. Eine rein
        tangentiale Fortsetzung ueber die ganze Kanallaenge waere unbrauchbar:
        bei 45 Grad aendert sie den Radius um die Lauflaenge und liefe bei
        einem Rechengebiet von mehreren Sehnenlaengen ins Negative. Reale
        Kaplan-Naben laufen ebenso nach kurzer Strecke in einen Zylinder oder
        leichten Konus aus.

        Die Ueberblendung nutzt g(u) = u - u^2/2 auf u = Abstand/blend_length in
        [0, 1], danach konstant. Damit ist g'(0) = 1 (tangential an die Kugel)
        und g'(1) = 0 (tangential an den Zylinder) -- die Kontur ist an **beiden**
        Nahtstellen knickfrei, was die zweiten Ableitungen der Metrik in
        Schicht 1 sauber haelt. Voreinstellung ``blend_length = r_hub / 2``.

        ``spherical_shroud`` woelbt die Laufradkammer spiegelbildlich nach
        aussen, wie es Nechleba fuer die untere Kammerhaelfte beschreibt.
        """
        R = float(r_hub)
        if not float(r_shroud) > R > 0:
            raise ValueError("r_shroud > r_hub > 0 verletzt")
        if not 0.0 < half_angle_deg < 90.0:
            raise ValueError("half_angle_deg muss zwischen 0 und 90 liegen")
        z0, z1 = float(z_start), float(z_end)
        zc = 0.5 * (z0 + z1) if z_center is None else float(z_center)
        a = np.radians(half_angle_deg)
        za, zb = zc - R * np.sin(a), zc + R * np.sin(a)      # Grenzen der Kugelzone
        if not z0 < za < zb < z1:
            raise ValueError("Kugelzone passt nicht in [z_start, z_end] -- "
                             "half_angle_deg verkleinern oder Bereich vergroessern")
        Lb = 0.5 * R if blend_length is None else float(blend_length)
        if Lb <= 0.0:
            raise ValueError("blend_length muss positiv sein")

        z = np.linspace(z0, z1, n)
        r = np.empty_like(z)
        auf = (z >= za) & (z <= zb)
        r[auf] = np.sqrt(np.maximum(R**2 - (z[auf] - zc) ** 2, 0.0))
        for maske, zr in ((z < za, za), (z > zb, zb)):
            if not np.any(maske):
                continue
            rr = np.sqrt(R**2 - (zr - zc) ** 2)
            steig = abs((zr - zc) / rr)                 # |dr/dz| der Kugel am Zonenrand
            u = np.clip(np.abs(z[maske] - zr) / Lb, 0.0, 1.0)
            r[maske] = rr - steig * Lb * (u - 0.5 * u * u)
        if np.any(r <= 0):
            raise ValueError("Nabenkontur laeuft auf Radius <= 0 -- "
                             "blend_length oder half_angle_deg verkleinern")

        if spherical_shroud:
            Rs = float(r_shroud)
            rs = np.full(n, Rs)
            rs[auf] = Rs + (R - r[auf])
            return cls(r, z, rs, z.copy())
        return cls(r, z, np.full(n, float(r_shroud)), z.copy())

    @classmethod
    def from_points(cls, hub: np.ndarray, shroud: np.ndarray) -> "MeridionalContour":
        """Aus freien Stuetzpunkten, je ein Feld der Form (n, 2), Spalten (z, r)."""
        h = np.asarray(hub, dtype=float)
        s = np.asarray(shroud, dtype=float)
        for p, name in ((h, "hub"), (s, "shroud")):
            if p.ndim != 2 or p.shape[1] != 2 or len(p) < 2:
                raise ValueError(f"{name} braucht die Form (n>=2, 2), Spalten (z, r)")
        return cls(h[:, 1], h[:, 0], s[:, 1], s[:, 0])

    # ----------------------------------------------------------------- Zugriff

    def as_points(self) -> tuple[np.ndarray, np.ndarray]:
        """Stuetzpunkte als (z, r)-Felder -- die editierbare Darstellung."""
        return (np.column_stack([self.hub_z, self.hub_r]),
                np.column_stack([self.shroud_z, self.shroud_r]))

    def arclength(self) -> tuple[float, float]:
        """Meridionale Bogenlaenge von Nabe und Kranz."""
        return (float(_arclength(np.asarray(self.hub_r, float),
                                 np.asarray(self.hub_z, float))[-1]),
                float(_arclength(np.asarray(self.shroud_r, float),
                                 np.asarray(self.shroud_z, float))[-1]))

    def span_line(self, eta: float, n: int = 801
                  ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Zwischenkurve bei der Spannweite ``eta``: ``(r, z, bogenlaenge)``.

        Dieselbe lineare Ueberblendung Nabe -> Kranz, die :func:`bladed_mesh`
        intern verwendet. Herausgegeben, damit die Vorauslegung die Bogenlaenge
        und den Radius an einer Kantenposition erfragen kann, ohne das Gitter
        schon bauen zu muessen.
        """
        if not 0.0 <= eta <= 1.0:
            raise ValueError("eta muss zwischen 0 und 1 liegen")
        hr, hz = _resample(np.asarray(self.hub_r, float),
                           np.asarray(self.hub_z, float), n)
        sr, sz = _resample(np.asarray(self.shroud_r, float),
                           np.asarray(self.shroud_z, float), n)
        r = hr * (1.0 - eta) + sr * eta
        z = hz * (1.0 - eta) + sz * eta
        return r, z, _arclength(r, z)

    def is_cylindrical(self, tol: float = 1e-12) -> bool:
        """Sind beide Konturen Zylinder? Dann ist `axial_bladed_mesh` gleichwertig."""
        return bool(np.ptp(self.hub_r) <= tol * max(np.max(self.hub_r), 1.0)
                    and np.ptp(self.shroud_r) <= tol * max(np.max(self.shroud_r), 1.0))


def _graded_zone(laenge: float, m: int, delta: float) -> np.ndarray:
    """Knotenlagen 0..laenge einer Zone aus m Zellen, geometrisch gestuft.

    Die erste Zelle (am Anschluss) hat die Weite delta*q, die weiteren wachsen
    (oder schrumpfen) mit dem Faktor q, der so bestimmt wird, dass die Summe
    die Zonenlaenge trifft. Damit schliesst die Schrittweite stetig an eine
    Nachbarzone mit Zellweite delta an, statt dort zu springen -- q liegt
    typisch bei 1,1 bis 1,3, waehrend der harte Blockstoss Spruenge um eine
    Groessenordnung erzeugte.
    """
    if m < 1 or laenge <= 0.0 or delta <= 0.0:
        raise ValueError("Zone braucht m >= 1, positive Laenge und Anschlussweite")
    if m == 1:
        return np.array([0.0, laenge])

    k = np.arange(1, m + 1, dtype=float)

    def rest(q: float) -> float:
        with np.errstate(over="ignore"):
            return float(delta * np.sum(q**k) - laenge)

    lo, hi = 1.0, 1.0
    while rest(lo) > 0.0:
        lo *= 0.5
    while rest(hi) < 0.0:
        hi *= 2.0
        if hi > 1e6:
            break
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if rest(mid) > 0.0:
            hi = mid
        else:
            lo = mid
    q = 0.5 * (lo + hi)
    pos = np.concatenate([[0.0], np.cumsum(delta * q**k)])
    return pos * (laenge / pos[-1])


def bladed_mesh(
    contour: MeridionalContour,
    le_fraction: np.ndarray | float,
    te_fraction: np.ndarray | float,
    n_xi_blade: int,
    n_eta: int,
    n_xi_inlet: int,
    n_xi_outlet: int,
) -> tuple[Mesh, int, int]:
    """Beschaufeltes Gitter auf **beliebiger** Meridiankontur.

    Die Verallgemeinerung von :func:`axial_bladed_mesh`: Nabe und Kranz duerfen
    gekruemmt sein. Der Aufbau in drei Zonen mit fester Knotenzahl je Zone
    bleibt, damit Vorder- und Hinterkante auf **feste Xi-Indizes** fallen -- das
    braucht der Charakteristikenloeser in Schicht 4.

    Kantenlage
    ----------
    ``le_fraction`` und ``te_fraction`` sind Anteile der **Meridianbogenlaenge**,
    je Spannweite angebbar (Skalar oder Feld ueber Eta, das interpoliert wird).
    Der Bogenlaengenanteil ist die konturunabhaengige Formulierung: er bleibt
    sinnvoll, wenn die Kontur sich aendert, und traegt unveraendert in den
    diagonalen Fall. Eine Angabe in Metern taete das nicht -- dort kann die
    Kante aus dem Kanal laufen, sobald die Kontur sich aendert.

    Rueckgabe: (Gitter, Index der Vorderkante, Index der Hinterkante).
    """
    if n_xi_blade < 4 or n_eta < 4:
        raise ValueError("mindestens 4 Knoten je Richtung")
    if n_xi_inlet < 2 or n_xi_outlet < 2:
        raise ValueError("Vor- und Nachlauf brauchen mindestens 2 Knoten")

    eta = np.linspace(0.0, 1.0, n_eta)

    def ueber_eta(v, name):
        a = np.atleast_1d(np.asarray(v, dtype=float))
        if a.size == 1:
            return np.full(n_eta, float(a[0]))
        return np.interp(eta, np.linspace(0.0, 1.0, a.size), a)

    lef = ueber_eta(le_fraction, "le_fraction")
    tef = ueber_eta(te_fraction, "te_fraction")
    # **Echte** Schranken: bei lef = 0 oder tef = 1 faellt der Vor- bzw.
    # Nachlauf auf null, die betreffende Zone bekommt lauter gleiche Knoten und
    # die Jacobi-Determinante verschwindet. Der Abbruch kaeme dann erst aus
    # `build_metric` und benennt die Ursache nicht.
    if np.any(lef <= 0.0) or np.any(tef >= 1.0) or np.any(lef >= tef):
        raise ValueError(
            "0 < le_fraction < te_fraction < 1 je Spannweite verletzt -- bei 0 "
            "oder 1 faellt Vor- oder Nachlauf auf null und das Gitter entartet")

    # Beide Konturen gleichmaessig ueber ihre Bogenlaenge abtasten, damit die
    # Ueberblendung Nabe -> Kranz keine Iso-Linien verzerrt (wie build_channel_mesh)
    fein = max(801, 8 * (n_xi_inlet + n_xi_blade + n_xi_outlet))
    hr, hz = _resample(np.asarray(contour.hub_r, float),
                       np.asarray(contour.hub_z, float), fein)
    sr, sz = _resample(np.asarray(contour.shroud_r, float),
                       np.asarray(contour.shroud_z, float), fein)

    n_xi = n_xi_inlet + n_xi_blade + n_xi_outlet - 2
    r = np.empty((n_xi, n_eta))
    z = np.empty((n_xi, n_eta))

    for j, e in enumerate(eta):
        # Zwischenkurve auf der Spannweite e, dann ihre eigene Bogenlaenge
        rl = hr * (1.0 - e) + sr * e
        zl = hz * (1.0 - e) + sz * e
        s = _arclength(rl, zl)
        L = s[-1]
        if L <= 0.0:
            raise ValueError("Kontur hat verschwindende Laenge")

        s_le, s_te = lef[j] * L, tef[j] * L
        # Schaufelzone gleichmaessig; Vor- und Nachlauf geometrisch gestuft, so
        # dass die Zellweite an den Kanten stetig an die Schaufelzone
        # anschliesst. Harte linspace-Bloecke erzeugten dort einen
        # Schrittweitensprung, der mit der Schaufelaufloesung waechst (am Kranz
        # des Reproduzierfalls x15) -- die Metrik am Kantenknoten degeneriert
        # (alpha um Faktor ~30 zu klein) und der periodische Loeser antwortet
        # mit wachsenden Stoerungen bis zum BackflowError. Befund und Messwerte:
        # `Referenz/_vorauslegung/BEFUNDE.md`, Befund 2.
        delta_blatt = (s_te - s_le) / (n_xi_blade - 1)
        blatt = np.linspace(s_le, s_te, n_xi_blade)
        ein = s_le - _graded_zone(s_le, n_xi_inlet - 1, delta_blatt)[::-1]
        aus = s_te + _graded_zone(L - s_te, n_xi_outlet - 1, delta_blatt)
        s_ziel = np.concatenate([ein[:-1], blatt, aus[1:]])

        r[:, j] = np.interp(s_ziel, s, rl)
        z[:, j] = np.interp(s_ziel, s, zl)

    xi = np.linspace(0.0, 1.0, n_xi)
    le = n_xi_inlet - 1
    te = le + n_xi_blade - 1
    return Mesh(r=r, z=z, xi=xi, eta=eta, metric=build_metric(r, z, xi, eta)), le, te
