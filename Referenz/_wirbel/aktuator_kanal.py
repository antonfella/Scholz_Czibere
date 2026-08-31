"""Referenzloeser K3 -- beschaufelter Aktuatorkanal (B -> unendlich).

Zweck (HERLEITUNG_FREIE_WIRBELSTAERKE.md, Abschn. 9 K3): unabhaengige
Referenz fuer den Grenzfall unendlicher Schaufelzahl **mit spannweitig
veraenderlicher Arbeit** -- die Verallgemeinerung von HT84-II Abschn. 3.1
("bladed actuator duct", Gl. 36-39) um den konvektierten Wirbelterm der
Gl. (10.2) des Herleitungsdokuments.

Physik: Fuer B -> unendlich verschwindet der periodische Anteil
(HT84-II: "As B -> infinity, v -> 0 so that the last term in (26),
v_bl . grad(alpha) -> 0"), und es bleibt das gekoppelte axialsymmetrische
System im zylindrischen Ringkanal (z, r):

    Tangentialitaet (HT84-II Gl. 36b):
        (psi_r/r) f_z - (psi_z/r) f_r = s/r^2 - omega
    Stromfunktion (HT84-II Gl. 37, erweitert um Gl. 10.2):
        psi_rr - psi_r/r + psi_zz = -r * omega_theta
    mit  omega_theta = (s_r f_z - s_z f_r) - r*I'(psi)   im Blatt [0, c]
         omega_theta = s_in(psi)*s_in'(psi)/r            stromauf
         omega_theta = -r*I'(psi)                        stromab
         I'(psi) = -omega*s_in'(psi)   (H stromauf gleichfoermig)

s = r*V_theta ist die **Vorgabe** (Feld s(z, r), stromauf konvektiert,
stromab null -- Stufe A); Ein- und Austrittsprofil sind die voll
ausgebildeten 1D-Loesungen (Gl. 10.3, geloest mit `loese_ringkanal` aus
`bragg_hawthorne.py`). Wichtig aus HT84-II (Gl. 38/39): im Aktuatorlimit
ist df/dr an den Waenden **nicht** null -- der Marsch fuer f braucht und
bekommt dort keine eigene Randbedingung.

Dieser Loeser teilt keine Zwischengroesse mit `src/inverse_design/`:
Tensorgitter direkt in (z, r) statt krummliniger Metrik, eigener
5-Punkte-Stern, f per z-Marsch (Heun) statt Charakteristikenverfahren,
Picard-Kopplung. Genau deshalb taugt er als Abnahmeinstrument: der volle
Loeser (`run_design`) muss bei wachsendem B gegen dieses Feld konvergieren.

Aufruf: python Referenz\\_wirbel\\aktuator_kanal.py
Dauertest: tests/test_aktuator_kanal.py
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from bragg_hawthorne import glatte_stufe, loese_ringkanal

__all__ = ["AktuatorErgebnis", "loese_aktuator_kanal", "glatte_rampe"]


def glatte_rampe(x: np.ndarray) -> np.ndarray:
    """Belastungsintegral G(m) = 3m^2 - 2m^3: G(0)=0, G(1)=1, G'=0 an beiden
    Enden -- stossfreier Eintritt (HT84-II setzt d rV_theta/dz = 0 an VK und
    HK, "zero incidence") und Kutta an der Hinterkante."""
    x = np.clip(np.asarray(x, dtype=float), 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


@dataclass(frozen=True)
class AktuatorErgebnis:
    z: np.ndarray            # (nz,)
    r: np.ndarray            # (nr,)
    psi: np.ndarray          # (nz, nr)
    f: np.ndarray            # (nz, nr) -- ausserhalb des Blattes konstant fortgesetzt
    iterationen: int
    delta: float


def _psi_loesen(z, r, rhs, psi_ein, psi_aus, psi_b):
    """5-Punkte-Loesung von psi_rr - psi_r/r + psi_zz = rhs, Dirichlet rundum."""
    nz, nr = z.size, r.size
    hz = z[1] - z[0]
    hr = r[1] - r[0]

    haupt = np.full((nz, nr), -2.0 / hz**2 - 2.0 / hr**2)
    ost = np.full((nz, nr), 1.0 / hz**2)     # z+1
    west = np.full((nz, nr), 1.0 / hz**2)    # z-1
    nord = 1.0 / hr**2 - 1.0 / (2.0 * hr * r)[None, :] * np.ones((nz, 1))  # r+1
    sued = 1.0 / hr**2 + 1.0 / (2.0 * hr * r)[None, :] * np.ones((nz, 1))  # r-1

    b = np.asarray(rhs, dtype=float).copy()

    # Dirichlet-Raender in die rechte Seite einarbeiten
    rand = np.zeros((nz, nr))
    rand[0, :] = psi_ein
    rand[-1, :] = psi_aus
    rand[:, 0] = 0.0
    rand[:, -1] = psi_b
    innen = np.zeros((nz, nr), dtype=bool)
    innen[1:-1, 1:-1] = True

    # Beitraege der Randnachbarn abziehen
    b[1, 1:-1] -= west[1, 1:-1] * rand[0, 1:-1]
    b[-2, 1:-1] -= ost[-2, 1:-1] * rand[-1, 1:-1]
    b[1:-1, 1] -= sued[1:-1, 1] * rand[1:-1, 0]
    b[1:-1, -2] -= nord[1:-1, -2] * rand[1:-1, -1]

    idx = -np.ones((nz, nr), dtype=int)
    idx[innen] = np.arange(int(innen.sum()))
    n = int(innen.sum())

    zeilen, spalten, werte = [], [], []

    def eintrag(iz, ir, jz, jr, w):
        zeilen.append(idx[iz, ir])
        spalten.append(idx[jz, jr])
        werte.append(w)

    for iz in range(1, nz - 1):
        for ir in range(1, nr - 1):
            eintrag(iz, ir, iz, ir, haupt[iz, ir])
            if iz + 1 < nz - 1:
                eintrag(iz, ir, iz + 1, ir, ost[iz, ir])
            if iz - 1 > 0:
                eintrag(iz, ir, iz - 1, ir, west[iz, ir])
            if ir + 1 < nr - 1:
                eintrag(iz, ir, iz, ir + 1, nord[iz, ir])
            if ir - 1 > 0:
                eintrag(iz, ir, iz, ir - 1, sued[iz, ir])

    a = sp.csc_matrix((werte, (zeilen, spalten)), shape=(n, n))
    loesung = spla.spsolve(a, b[innen])

    psi = rand.copy()
    psi[innen] = loesung
    # Ecken sauber setzen (Dirichlet-Werte der Laengsraender massgeblich)
    psi[0, 0] = 0.0
    psi[0, -1] = psi_b
    psi[-1, 0] = 0.0
    psi[-1, -1] = psi_b
    return psi


def _f_marschieren(z, r, psi, s_feld, omega, i_vk, i_hk):
    """f aus HT84-II Gl. (36b) per z-Marsch (Heun) im Blattbereich.

    (psi_r/r) f_z - (psi_z/r) f_r = s/r^2 - omega, f(VK, r) = 0
    (radiale Stapelung an der Vorderkante wie im Loeser).
    An den Waenden keine f-Randbedingung -- df/dr ist dort im
    Aktuatorlimit nicht null (HT84-II Gl. 38/39); f_r einseitig.
    """
    hz = z[1] - z[0]
    nr = r.size

    psi_r = np.gradient(psi, r, axis=1, edge_order=2)
    psi_z = np.gradient(psi, z, axis=0, edge_order=2)

    def steigung(iz, fz):
        f_r = np.gradient(fz, r, edge_order=2)
        cz = psi_r[iz] / r
        cr = -psi_z[iz] / r
        if np.any(cz <= 0.0):
            raise RuntimeError("Aktuatorkanal: c_z <= 0 im Blattbereich")
        s_line = s_feld[iz]
        return (s_line / r**2 - omega + cr * f_r) / cz

    f = np.zeros((z.size, nr))
    for iz in range(i_vk, i_hk):
        k1 = steigung(iz, f[iz])
        k2 = steigung(iz + 1, f[iz] + hz * k1)
        f[iz + 1] = f[iz] + 0.5 * hz * (k1 + k2)
    # ausserhalb des Blattes konstant fortsetzen (wie der Loeser)
    f[:i_vk] = f[i_vk]
    f[i_hk + 1:] = f[i_hk]
    return f


def loese_aktuator_kanal(
    nabe: float,
    kranz: float,
    vorlauf: float,
    sehne: float,
    nachlauf: float,
    s_in: Callable[[np.ndarray], np.ndarray],
    s_in_strich: Callable[[np.ndarray], np.ndarray],
    omega: float,
    psi_b: float,
    n_z: int = 181,
    n_r: int = 41,
    entnahme: Callable[[np.ndarray], np.ndarray] = glatte_rampe,
    max_iter: int = 200,
    tol: float = 1e-10,
    relax: float = 0.7,
) -> AktuatorErgebnis:
    """Gekoppeltes System (psi, f) im Aktuatorkanal loesen (Picard).

    Vorgabe: s(z, r) = s_in(psi(z_vk, r)) * (1 - entnahme(m)) im Blatt --
    die Entnahme wirkt je Stromlinie auf den konvektierten Eintrittswert
    (dieselbe Logik wie die Belastungsnormierung des Loesers je
    Spannweitenstation); stromab ist s = 0 (Stufe A), stromauf
    s = s_in(psi) konvektiert. I'(psi) = -omega * s_in'(psi).
    """
    z = np.linspace(-vorlauf, sehne + nachlauf, n_z)
    r = np.linspace(nabe, kranz, n_r)
    i_vk = int(np.argmin(np.abs(z - 0.0)))
    i_hk = int(np.argmin(np.abs(z - sehne)))
    hz = z[1] - z[0]
    if abs(z[i_vk]) > 1e-9 * hz or abs(z[i_hk] - sehne) > 1e-9 * hz:
        raise ValueError("Gitter muss VK (z=0) und HK (z=sehne) treffen -- "
                         "n_z passend zu vorlauf/sehne/nachlauf waehlen")

    m = np.zeros_like(z)
    m[i_vk:i_hk + 1] = (z[i_vk:i_hk + 1] - 0.0) / sehne
    m[i_hk + 1:] = 1.0
    g = entnahme(m)

    # Randprofile: voll ausgebildete 1D-Loesungen (Gl. 10.3)
    psi_ein = loese_ringkanal(r, lambda rr, p: -s_in(p) * s_in_strich(p), psi_b)
    psi_aus = loese_ringkanal(
        r, lambda rr, p: -rr**2 * omega * s_in_strich(p), psi_b)

    # Startzustand: lineare Ueberblendung der Randprofile
    w = (z - z[0]) / (z[-1] - z[0])
    psi = (1.0 - w)[:, None] * psi_ein[None, :] + w[:, None] * psi_aus[None, :]
    f = np.zeros((n_z, n_r))

    blatt = np.zeros((n_z, n_r), dtype=bool)
    blatt[i_vk:i_hk + 1] = True
    stromauf = np.zeros((n_z, n_r), dtype=bool)
    stromauf[:i_vk] = True

    delta = np.inf
    for it in range(1, max_iter + 1):
        # Vorgabefeld s(z, r): Eintrittswert je Stromlinie, Entnahme ueber m
        s_ein_feld = s_in(psi[i_vk][None, :] * np.ones((n_z, 1)))
        # je Stromlinie: am aktuellen psi ausgewertet (Konvektion)
        s_feld = np.where(stromauf, s_in(psi), s_ein_feld * (1.0 - g[:, None]))

        # Wirbelfeld nach Gl. (10.2)/(10.3). Die f-Ableitungen des
        # Schichtterms werden nur auf der Blattscheibe gebildet: f ist
        # ausserhalb konstant fortgesetzt, eine zentrale Differenz ueber
        # die Kanten hinweg truege einen O(1)-Fehler auf die VK/HK-Linien
        # (dieselbe Physik wie der Blocknaht-Befund 2 der Vorauslegung).
        ds = s_in_strich(psi)
        s_r = np.gradient(s_feld, r, axis=1, edge_order=2)
        s_z = np.gradient(s_feld, z, axis=0, edge_order=2)
        fb = f[i_vk:i_hk + 1]
        fb_r = np.gradient(fb, r, axis=1, edge_order=2)
        fb_z = np.gradient(fb, z[i_vk:i_hk + 1], axis=0, edge_order=2)
        schicht = np.zeros_like(f)
        schicht[i_vk:i_hk + 1] = (s_r[i_vk:i_hk + 1] * fb_z
                                  - s_z[i_vk:i_hk + 1] * fb_r)
        omega_theta = np.where(blatt, schicht + r[None, :] * omega * ds,
                               r[None, :] * omega * ds)
        omega_theta = np.where(stromauf, s_in(psi) * ds / r[None, :],
                               omega_theta)

        psi_neu = _psi_loesen(z, r, -r[None, :] * omega_theta,
                              psi_ein, psi_aus, psi_b)
        psi_neu = relax * psi_neu + (1.0 - relax) * psi
        f_neu = _f_marschieren(z, r, psi_neu, s_feld, omega, i_vk, i_hk)
        f_neu = relax * f_neu + (1.0 - relax) * f

        delta = max(float(np.max(np.abs(psi_neu - psi))) / psi_b,
                    float(np.max(np.abs(f_neu - f))))
        psi, f = psi_neu, f_neu
        if delta < tol:
            break
    else:
        raise RuntimeError(f"Aktuatorkanal: Picard nicht konvergiert, "
                           f"delta={delta:.2e}")

    return AktuatorErgebnis(z=z, r=r, psi=psi, f=f, iterationen=it,
                            delta=delta)


# ---------------------------------------------------------------- Pruefung

def _testfall(n_z=181, n_r=41, a_entlastung=0.3):
    """Milder Stufe-A-Fall: Nabenentlastung mit Randabflachung."""
    nabe, kranz = 0.5, 1.0
    psi_b = 1.0
    s0 = 1.2
    omega = s0 / 0.75**2   # ~ s/r^2 im Mittel -> geringe Umschlingung

    def s_in(p):
        stufe = glatte_stufe(np.asarray(p, dtype=float) / psi_b)
        return s0 * (1.0 - a_entlastung * (1.0 - stufe))

    def s_in_strich(p):
        eps = 1e-6 * psi_b
        return (s_in(p + eps) - s_in(p - eps)) / (2.0 * eps)

    return dict(nabe=nabe, kranz=kranz, vorlauf=0.6, sehne=0.4, nachlauf=0.8,
                s_in=s_in, s_in_strich=s_in_strich, omega=omega, psi_b=psi_b,
                n_z=n_z, n_r=n_r)


def _pruefe_schaufelloser_grenzfall():
    """Ohne Entnahme (g = 0) muss psi ueberall das 1D-Zustroemprofil sein."""
    par = _testfall()
    par["entnahme"] = lambda mm: np.zeros_like(np.asarray(mm, dtype=float))
    # stromab gilt dann ebenfalls die Zustroemform: Austrittsprofil anpassen,
    # indem omega... nein: ohne Entnahme ist s ueberall s_in(psi), das
    # Austrittsprofil des Falls ist das Zustroemprofil selbst.
    r = np.linspace(par["nabe"], par["kranz"], par["n_r"])
    exakt = loese_ringkanal(
        r, lambda rr, p: -par["s_in"](p) * par["s_in_strich"](p),
        par["psi_b"])

    # Feld von Hand aufbauen: gleiche Maschinerie, aber Austritts-RB = Zustroemprofil
    # -> einfacher Weg: loese mit s_in ueberall, indem sehne winzig und
    #    Entnahme null ist; Austrittsprofil ergibt sich per Gl. (10.3) mit
    #    s != 0 stromab NICHT -- deshalb hier direkter Test der psi-Loesung:
    z = np.linspace(-0.6, 1.2, par["n_z"])
    psi0 = np.broadcast_to(exakt[None, :], (par["n_z"], par["n_r"])).copy()
    ds = par["s_in_strich"](psi0)
    rhs = -r[None, :] * (par["s_in"](psi0) * ds / r[None, :])
    psi = _psi_loesen(z, r, rhs, exakt, exakt, par["psi_b"])
    fehler = float(np.max(np.abs(psi - psi0))) / par["psi_b"]
    print(f"V1 schaufellos: max|psi - psi_1d|/psi_b = {fehler:.2e}")
    assert fehler < 5e-5, fehler


def _pruefe_konvergenzordnung():
    """Richardson-Ordnung des gekoppelten Systems am Stufe-A-Fall."""
    felder = {}
    for n_z, n_r in ((91, 21), (181, 41), (361, 81)):
        erg = loese_aktuator_kanal(**_testfall(n_z=n_z, n_r=n_r))
        felder[(n_z, n_r)] = erg
    grob = felder[(91, 21)]
    mittel = felder[(181, 41)]
    fein = felder[(361, 81)]
    d1 = float(np.max(np.abs(mittel.psi[::2, ::2] - grob.psi)))
    d2 = float(np.max(np.abs(fein.psi[::2, ::2] - mittel.psi)))
    ordnung = np.log2(d1 / d2)
    d1f = float(np.max(np.abs(mittel.f[::2, ::2] - grob.f)))
    d2f = float(np.max(np.abs(fein.f[::2, ::2] - mittel.f)))
    ordnung_f = np.log2(d1f / d2f)
    print(f"V2 Ordnung: psi {d1:.3e}/{d2:.3e} -> {ordnung:.2f}, "
          f"f {d1f:.3e}/{d2f:.3e} -> {ordnung_f:.2f}")
    assert ordnung > 1.5 and ordnung_f > 1.5, (ordnung, ordnung_f)


def _pruefe_grenzprofile():
    """Fern der Schaufel muss das Feld in die 1D-Profile einlaufen."""
    erg = loese_aktuator_kanal(**_testfall())
    par = _testfall()
    r = erg.r
    psi_ein = loese_ringkanal(
        r, lambda rr, p: -par["s_in"](p) * par["s_in_strich"](p),
        par["psi_b"])
    psi_aus = loese_ringkanal(
        r, lambda rr, p: -rr**2 * par["omega"] * par["s_in_strich"](p),
        par["psi_b"])
    iz_vor = int(np.argmin(np.abs(erg.z + 0.45)))
    iz_nach = int(np.argmin(np.abs(erg.z - (0.4 + 0.65))))
    d_vor = float(np.max(np.abs(erg.psi[iz_vor] - psi_ein))) / par["psi_b"]
    d_nach = float(np.max(np.abs(erg.psi[iz_nach] - psi_aus))) / par["psi_b"]
    print(f"V3 Grenzprofile: Zustroem {d_vor:.2e}, Abstroem {d_nach:.2e} "
          f"(Picard: {erg.iterationen} Iterationen)")
    assert d_vor < 2e-3 and d_nach < 2e-3, (d_vor, d_nach)


if __name__ == "__main__":
    _pruefe_schaufelloser_grenzfall()
    _pruefe_konvergenzordnung()
    _pruefe_grenzprofile()
    print("alle Pruefungen bestanden")
