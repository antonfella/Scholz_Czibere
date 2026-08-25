"""Lesen und Schreiben des `.rtzt`-Formats.

Aufbau, aus `MHN_blade.rtzt` erschlossen:

    " 1 0"                         Kennung
    ""
    "  0.00000000 20 N M"          <Wert> <Zahl der Schnitte> <Flags>
    ""
    "   0.000000000 240"           <Spannweitenanteil> <Zahl der Punkte>
    "   r  theta  z  t"            eine Zeile je Punkt
    ...                            danach der naechste Schnitt

Der Name sagt bereits alles: **r, theta, z, t**. Gespeichert wird die
**Mittelflaeche** samt Dicke -- nicht Druck- und Saugflaeche getrennt. Das ist
genau die Struktur, die `Referenz/ARCHITEKTUR.md` fuer Schicht 7 vorgesehen
hatte: beide Schaufelseiten teilen dasselbe (r, z)-Gitter.

Welche Dicke steht in der t-Spalte?
-----------------------------------
**Die Normaldicke t_n**, also senkrecht zur Mittelflaeche gemessen. Das ist eine
begruendete Festlegung, keine aus der Datei ablesbare Tatsache -- das Format
traegt keine Einheit und keinen Vermerk. Die Begruendung ist die relative Dicke
der Vorlageschaufel MHN1550 unter beiden Lesarten:

    Schnitt   Sehne     t/l wenn Normaldicke   t/l wenn Tangentialdicke
    Nabe      0,680 m         0,099                    0,080
    Mitte     0,835 m         0,054                    0,026
    Kranz     0,844 m         0,040                    0,017

Als Tangentialdicke gelesen waere die Schaufel am Kranz **1,7 % der Sehne** dick
-- weder fertigbar noch fest genug. Die linke Spalte liegt dagegen im ueblichen
Band fuer Wasserturbinen-Laufschaufeln. Nachrechenbar ueber
:meth:`RtztBlade.blade_angle` und die Sehnenlaenge.

Daraus folgt der Umgang im uebrigen Code, und er ist **in sich geschlossen**:
:mod:`app.kern` liest die Spalte als t_n, bildet daraus mit
:func:`inverse_design.fields.tangential_thickness` (LA20 Gl. 25) die
Umfangsdicke t_theta -- **erst diese** trennt die beiden Schaufelseiten in theta
um plus/minus t_theta/2 -- und schreibt beim Export wieder t_n zurueck. Lese- und
Schreibweg sind damit zueinander invers.

*Offen bleibt*, ob der Erzeuger der Vorlagedatei dieselbe Konvention meinte.
Waere sie tangential gemeint, laege t_n an der Nabe rund 28 % zu hoch -- genau
dort, wo der Versperrungsfaktor sein Minimum hat. Zu klaeren waere das nur an
der gebauten Schaufel, nicht am Code.

Die Schnitte liegen auf **Zylinderflaechen** -- r ist innerhalb eines Schnitts
konstant. Das passt zum axialen Fall; fuer diagonale Laufraeder waeren es
allgemeine Rotationsflaechen.
"""

from __future__ import annotations

import io
from dataclasses import dataclass
from pathlib import Path

import numpy as np

__all__ = ["RtztBlade", "read_rtzt", "write_rtzt"]


@dataclass(frozen=True)
class RtztBlade:
    """Schaufel aus einer `.rtzt`-Datei.

    Alle Felder haben die Form (n_schnitte, n_punkte). ``theta`` ist der
    Umschlingungswinkel der Mittelflaeche, ``thickness`` die zugehoerige Dicke.
    """

    span: np.ndarray          # Schnittparameter, 0 = Nabe, 1 = Kranz
    r: np.ndarray
    theta: np.ndarray
    z: np.ndarray
    thickness: np.ndarray
    header: str = " 1 0"
    flags: str = "N M"

    @property
    def n_sections(self) -> int:
        return self.r.shape[0]

    @property
    def radii(self) -> np.ndarray:
        """Radius je Schnitt (innerhalb eines Schnitts konstant)."""
        return self.r[:, 0]

    def meridional_arclength(self) -> np.ndarray:
        """Bogenlaenge in der Meridianebene, je Schnitt bei null beginnend."""
        dr = np.diff(self.r, axis=1)
        dz = np.diff(self.z, axis=1)
        ds = np.hypot(dr, dz)
        return np.concatenate([np.zeros((self.n_sections, 1)), np.cumsum(ds, axis=1)], axis=1)

    def blade_angle(self) -> np.ndarray:
        """Schaufelwinkel beta = arctan(r dtheta/dm) in Grad.

        Gemessen zwischen der Tangente an die Mittelflaeche und der
        Meridianprojektion der Durchstroemrichtung -- dieselbe Definition wie
        in :func:`inverse_design.geometry.blade_angle`.
        """
        m = self.meridional_arclength()
        beta = np.empty_like(self.theta)
        for i in range(self.n_sections):
            dth = np.gradient(self.theta[i], m[i])
            beta[i] = np.degrees(np.arctan(self.r[i] * dth))
        return beta

    def flipped_axis(self) -> "RtztBlade":
        """Achsenrichtung umkehren -- fuer Dateien, deren Stroemung in -z laeuft.

        Gespiegelt werden **z und theta gemeinsam**. Zwei Vorzeichenwechsel
        ergeben eine Drehung mit Determinante +1, die Haendigkeit bleibt also
        erhalten. Nur z zu spiegeln waere genau der Fehler, den der Ausgabeteil
        der Referenzimplementierung macht (siehe `Referenz/ARCHITEKTUR.md`,
        Schicht 7): die Schaufel wuerde spiegelverkehrt.
        """
        return RtztBlade(
            span=self.span, r=self.r.copy(), theta=-self.theta,
            z=-self.z, thickness=self.thickness.copy(),
            header=self.header, flags=self.flags,
        )

    def scaled(self, factor: float) -> "RtztBlade":
        """Geometrisch aehnlich skalierte Schaufel. Winkel bleiben unveraendert."""
        return RtztBlade(
            span=self.span, r=self.r * factor, theta=self.theta.copy(),
            z=self.z * factor, thickness=self.thickness * factor,
            header=self.header, flags=self.flags,
        )


def read_rtzt(path: str | Path) -> RtztBlade:
    zeilen = [z.rstrip("\n") for z in io.open(path, encoding="utf-8", errors="replace")]
    if not zeilen:
        raise ValueError("leere Datei")
    header = zeilen[0]

    flags = "N M"
    for z in zeilen[1:6]:
        tok = z.split()
        if len(tok) >= 3 and not tok[1].replace(".", "").replace("-", "").isdigit():
            pass
        if len(tok) == 4:
            flags = " ".join(tok[2:])
            break

    span_l: list[float] = []
    bloecke: list[np.ndarray] = []
    i = 0
    while i < len(zeilen):
        tok = zeilen[i].split()
        if len(tok) == 2:
            try:
                p, n = float(tok[0]), int(tok[1])
            except ValueError:
                i += 1
                continue
            if n < 1:
                # Die Kennungszeile " 1 0" hat ebenfalls zwei Felder und wuerde
                # sonst als Schnitt ohne Punkte gelesen.
                i += 1
                continue
            i += 1
            daten: list[list[float]] = []
            while len(daten) < n and i < len(zeilen):
                t = zeilen[i].split()
                if len(t) == 4:
                    daten.append([float(x) for x in t])
                i += 1
            if len(daten) == n:
                span_l.append(p)
                bloecke.append(np.array(daten))
            continue
        i += 1

    if not bloecke:
        raise ValueError("keine Schnitte gefunden")
    laengen = {len(b) for b in bloecke}
    if len(laengen) != 1:
        raise ValueError(f"Schnitte verschieden lang: {sorted(laengen)}")

    stapel = np.stack(bloecke)
    return RtztBlade(
        span=np.array(span_l), r=stapel[:, :, 0], theta=stapel[:, :, 1],
        z=stapel[:, :, 2], thickness=stapel[:, :, 3], header=header, flags=flags,
    )


def write_rtzt(blade: RtztBlade, path: str | Path) -> Path:
    """Im gelesenen Format zurueckschreiben."""
    ziel = Path(path)
    with ziel.open("w", encoding="utf-8") as fh:
        fh.write(f"{blade.header}\n\n")
        fh.write(f"  0.00000000 {blade.n_sections} {blade.flags}\n\n")
        for k in range(blade.n_sections):
            fh.write(f"   {blade.span[k]:.9f} {blade.r.shape[1]}\n")
            for j in range(blade.r.shape[1]):
                fh.write("   %15.6f %15.8f %15.6f %15.8f\n" % (
                    blade.r[k, j], blade.theta[k, j], blade.z[k, j], blade.thickness[k, j]))
    return ziel
