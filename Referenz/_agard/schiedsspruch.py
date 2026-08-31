"""Schritt 4 der AGARD-Abnahme: der Schiedsspruch zur Faktor-B-Frage.

Aufbau
------
Unsere Schaufel wird im 2D-Grenzfall entworfen (ruhendes ebenes Gitter:
schmaler Ring bei grossem Radius, omega = 0, Dicke null, **asymmetrische**
Belastung -- der symmetrische Fall ist blind, siehe `grenzfall_2d.py`) und
mit der unabhaengigen Schlichting-Analyse (`schlichting.py`, verifiziert
gegen das publizierte Rechenbeispiel) nachgerechnet.

Die Abwindfunktionen der Analyse liegen fuer t/l = 0,75 und lambda = 30 Grad
vor (Tafel 4.8; profilunabhaengig). Der Entwurf wird deshalb je Variante mit
zwei Stellgroessen (Drall -> Staffelungswinkel, Radius -> Teilung) exakt auf

    t/l = 0,750     und     beta_S = 60 Grad ( = 90 - lambda, Gl. 4.81)

eingestellt. Verglichen wird die Umlenkung:

    Soll:     cot(beta1) - cot(beta2) = Delta(c_theta) / c_z   (Drallvorgabe)
    Analyse:  Gl. (4.82):  pi (l/t) cos(a)/sin(beta_S - a) * (c0 + ca tan a)

mit a = alpha_inf = beta_S - beta_inf (Gl. 4.81), c0/ca aus Gl. (4.78).

Bias-Kalibrierung
-----------------
Analyse und Entwurf tragen gemeinsame systematische Fehler (3-Punkt-
Kollokation der Analyse, Sehnenextraktion, Restspannweite von 4 %). Ein
**symmetrisch** belasteter Fall -- dort sind beide Normierungen praktisch
identisch -- misst diesen gemeinsamen Bias; die Residuen der Varianten
werden um ihn korrigiert. Der Schiedsspruch steht im Differenzbild, in dem
sich alles Gemeinsame heraushebt.
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import PchipInterpolator

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
sys.path.insert(0, os.path.join(_HIER, "..", "..", "src"))

import inverse_design as idx  # noqa: E402
from schlichting import (  # noqa: E402
    GitterDaten, NACA8410_BEISPIEL, PIVOT_X_L, analysiere,
)

BETA_S_ZIEL = 60.0      # Grad gegen die Gitterfront ( = 90 - lambda )
T_L_ZIEL = 0.75
B_SCHAUFELN = 60        # gross: 2D-Naeherung des Rings wird gut
SPANN = 0.20            # Ringhoehe; bei r ~ 5 sind das 4 % Restspannweite
AXIAL = 1.00            # Gebietslaenge; Schaufel von 20 % bis 80 %

ASYMMETRISCH = idx.SpanwiseLoading(idx.LoadingParameters(0.18, 0.62, 0.9),
                                   idx.LoadingParameters(0.18, 0.62, 0.9))
SYMMETRISCH = idx.SpanwiseLoading(idx.LoadingParameters(0.25, 0.75, 0.0),
                                  idx.LoadingParameters(0.25, 0.75, 0.0))


@dataclass
class Messung:
    """Ergebnis eines Entwurfslaufs samt Extraktion und Analyse."""

    t_l: float
    beta_s_grad: float
    alpha_inf_grad: float
    l_sehne: float
    dyf_pivots: tuple[float, float, float]
    dcot_soll: float
    dcot_analyse: float

    @property
    def residuum(self) -> float:
        """(Analyse - Soll) / Soll -- relative Verfehlung der Umlenkung."""
        return (self.dcot_analyse - self.dcot_soll) / self.dcot_soll


def entwurf_2d(drall: float, r_m: float, belastung, referenz: bool,
               n_xi: int = 161, n_eta: int = 11, n_harm: int = 1):
    """Ein Lauf des Inversverfahrens im 2D-Grenzfall."""
    mesh = idx.build_channel_mesh(
        idx.annular_duct(r_m - SPANN / 2, r_m + SPANN / 2, AXIAL, n=801),
        n_xi, n_eta)
    le, te = int(round(0.20 * (n_xi - 1))), int(round(0.80 * (n_xi - 1)))
    frac = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]), 0.0, 1.0)
    M = np.broadcast_to(frac[:, None], mesh.shape)
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    ext = belastung.normalized(M, S, drall, axis=0)
    ext[:le] = 0.0
    ext[te + 1:] = 0.0
    swirl = idx.swirl_from_extraction(ext, M, drall, axis=0)
    q = 2.0 * math.pi * r_m * SPANN * 1.0          # c_z = 1 m/s nominell
    erg = idx.run_design(mesh, swirl, np.zeros(mesh.shape), np.zeros(n_eta),
                         B_SCHAUFELN, 0.0, q, le_index=le, te_index=te,
                         n_harmonics=n_harm, max_iterations=80,
                         tol_f_deg=1e-3, tol_c_rel=1e-6, periodic_ramp=1,
                         reference_normalisation=referenz)
    return mesh, erg, swirl, le, te


def vermesse(mesh, erg, swirl, le, te) -> Messung:
    """Skelettlinie in den Sehnenrahmen bringen, analysieren, vergleichen."""
    j = mesh.shape[1] // 2
    r = float(mesh.r[le, j])
    z = mesh.z[le:te + 1, j].astype(float)
    u = r * erg.f[le:te + 1, j].astype(float)      # Umfangskoordinate

    # Sehnenrahmen: x von -l/2 (VK) bis +l/2 (HK), y zur konvexen Seite
    vk = np.array([u[0], z[0]])
    hk = np.array([u[-1], z[-1]])
    l = float(np.hypot(*(hk - vk)))
    ex = (hk - vk) / l
    ey = np.array([-ex[1], ex[0]])
    pkt = np.stack([u, z], axis=1) - vk
    y = pkt @ ey
    if float(np.trapezoid(y, pkt @ ex)) < 0.0:
        ey = -ey
        y = -y
    x_l = (pkt @ ex) / l - 0.5
    dyf = PchipInterpolator(x_l, y / l).derivative()(np.array(PIVOT_X_L))

    # Stroemungsgroessen am Mittelschnitt
    i_m = (le + te) // 2
    c_z = float(erg.mean.c_z[i_m, j])
    cth1 = float(swirl[le, j]) / r
    cth2 = float(swirl[te, j]) / r
    w = np.array([0.5 * (cth1 + cth2), c_z])       # (Umfang, axial)
    beta_s = math.degrees(math.atan2(ex[1], ex[0]))          # gegen die Front
    alpha = math.degrees(math.atan2(float(w @ ey), float(w @ ex)))
    beta_inf = beta_s - alpha                                 # Gl. (4.81)

    t = 2.0 * math.pi * r / B_SCHAUFELN
    d = GitterDaten(dyf=tuple(dyf), dyd=(0.0, 0.0, 0.0),
                    gy=NACA8410_BEISPIEL.gy, gx=NACA8410_BEISPIEL.gx,
                    qy=NACA8410_BEISPIEL.qy, qx=NACA8410_BEISPIEL.qx)
    e = analysiere(d)
    a = math.radians(alpha)
    dcot_an = (math.pi * (l / t) * math.cos(a)
               / math.sin(math.radians(beta_inf))
               * (e.c0 + e.ca * math.tan(a)))
    return Messung(t_l=t / l, beta_s_grad=beta_s, alpha_inf_grad=alpha,
                   l_sehne=l, dyf_pivots=tuple(dyf),
                   dcot_soll=(cth1 - cth2) / c_z, dcot_analyse=dcot_an)


def eingestellt(belastung, referenz: bool, *, n_xi=161, n_eta=11, n_harm=1,
                drall0=5.6, r_m0=4.9, protokoll=None) -> Messung:
    """Drall und Radius so nachstellen, dass beta_S und t/l die Ziele treffen."""
    x = np.array([drall0, r_m0])

    def f(xx):
        mesh, erg, swirl, le, te = entwurf_2d(xx[0], xx[1], belastung, referenz,
                                              n_xi, n_eta, n_harm)
        m = vermesse(mesh, erg, swirl, le, te)
        return m, np.array([m.beta_s_grad - BETA_S_ZIEL, m.t_l - T_L_ZIEL])

    m, res = f(x)
    # Jacobi einmal per Differenzen, dann Newton -- die Abbildung ist glatt
    jac = np.zeros((2, 2))
    for k, dx in enumerate((0.15, 0.08)):
        xp = x.copy()
        xp[k] += dx
        _, rp = f(xp)
        jac[:, k] = (rp - res) / dx
    for it in range(10):
        if abs(res[0]) < 0.01 and abs(res[1]) < 2e-4:
            break
        x = x - np.linalg.solve(jac, res)
        m, res = f(x)
        if protokoll is not None:
            protokoll.append(f"    Einstellung {it + 1}: drall={x[0]:.4f}, "
                             f"r_m={x[1]:.4f} -> beta_S={m.beta_s_grad:.3f}, "
                             f"t/l={m.t_l:.5f}")
    else:
        raise RuntimeError("Zielwerte (beta_S, t/l) nicht erreicht")
    return m


def schiedsspruch(n_xi=161, n_eta=11, n_harm=1, ausgabe=print):
    ausgabe(f"Gitter {n_xi}x{n_eta}, {n_harm} Harmonische, B = {B_SCHAUFELN}, "
            f"Ziel beta_S = {BETA_S_ZIEL} Grad, t/l = {T_L_ZIEL}")
    faelle = (("Kalibrierung (symmetrisch, publiziert)", SYMMETRISCH, False),
              ("Kalibrierung (symmetrisch, Referenz)", SYMMETRISCH, True),
              ("asymmetrisch, publizierte Skalierung", ASYMMETRISCH, False),
              ("asymmetrisch, Referenzskalierung 1/B", ASYMMETRISCH, True))
    mess = {}
    for name, last, ref in faelle:
        m = eingestellt(last, ref, n_xi=n_xi, n_eta=n_eta, n_harm=n_harm)
        mess[name] = m
        ausgabe(f"  {name:42s} alpha_inf={m.alpha_inf_grad:+6.2f} Grad, "
                f"Soll {m.dcot_soll:.5f}, Analyse {m.dcot_analyse:.5f}, "
                f"Residuum {100 * m.residuum:+.3f} %")
    b0 = mess[faelle[0][0]].residuum
    b1 = mess[faelle[1][0]].residuum
    bias = 0.5 * (b0 + b1)
    ausgabe(f"  Kalibrier-Bias: {100 * bias:+.3f} % "
            f"(Normierungsabhaengigkeit der Kalibrierung: {100 * abs(b0 - b1):.4f} %)")
    for name in (faelle[2][0], faelle[3][0]):
        korr = mess[name].residuum - bias
        ausgabe(f"  {name:42s} bias-korrigiertes Residuum {100 * korr:+.3f} %")
    return mess, bias


if __name__ == "__main__":
    stufen = [(161, 11, 1)]
    if "--fein" in sys.argv:
        stufen += [(321, 11, 1), (321, 11, 2)]
    for nx, ne, nh in stufen:
        schiedsspruch(nx, ne, nh)
        print()
