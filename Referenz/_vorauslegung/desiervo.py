"""Hauptabmessungen einer Kaplanturbine aus (H, Q, n) -- Statistikkorrelationen.

Quelle der Gleichungen
----------------------
de Siervo, F.; de Leva, F.: *Modern trends in selecting and designing Kaplan
turbines.* Water Power & Dam Construction, Teil 1: **29** (1977) 12, S. 51-56;
Teil 2: **30** (1978) 1, S. 52-58. Datenbasis > 130 Maschinen, Baujahre
1960-1976.

Digitalisat, Konventionen und Plausibilitaetspruefung der Gleichungen:
`Literatur/Kaplan_Auslegung/DESIERVO_GLEICHUNGEN.md`. Dort ist auch belegt,
dass die Konstante 84,5 exakt 60*sqrt(2g)/pi ist und dass die im Aufsatz
gedruckte Tafel II beim Nabendurchmesser fehlerhaft ist.

Das Nabenverhaeltnis wird **zweigleisig** ausgewiesen: nach de Siervo und nach
der Tafel Nechleba (1957), S. 342, ausgewertet in
`Literatur/Kaplan_Auslegung/README.md`, Abschnitt 1.1.

!!! WAS DIESES MODUL IST UND WAS NICHT !!!
------------------------------------------
Es ist eine **statistische Vorbelegung** von Hauptabmessungen, keine Auslegung.
Alle Werte tragen die Streuung ihrer Regression (s-Werte mitgegeben). Die
Schaufelgeometrie entsteht nicht hier, sondern im Inversverfahren
(`src/inverse_design/`) -- dieses Modul liefert dessen Eingaben D_a, Nabenver-
haeltnis und einen Anhalt fuer die Schaufelzahl.

Fallstrick, der Geld kostet
---------------------------
**n_s wird hier durchgaengig mit P in kW gerechnet** (so der Aufsatz).
Nechleba rechnet mit P in metrischen PS; das ist derselbe Wert mal 1,166. Wer
das verwechselt, liegt bei k_u und damit bei D_M rund 9 % daneben.
Umrechnung auf die im Projekt sonst benutzte Kennzahl n_q = n*sqrt(Q)/H^0,75:

    n_s(kW) = n_q * sqrt(g * eta)          exakt fuer rho = 1000 kg/m^3
"""

from __future__ import annotations

import math
from dataclasses import dataclass

G = 9.806
RHO = 1000.0

__all__ = ["Hauptabmessungen", "hauptabmessungen", "nechleba_nabenverhaeltnis",
           "nechleba_schaufelzahl"]


# --------------------------------------------------------- Nechleba, S. 342
# Tafel: spezifische Drehzahl in **PS**-Konvention gegen Nabenverhaeltnis und
# Schaufelzahl. Absichtlich als Tafel und nicht als Formel -- die Quelle sagt
# ausdruecklich "approximately".
_NECHLEBA_NS_PS = (300.0, 350.0, 400.0, 600.0, 800.0, 1000.0)
_NECHLEBA_DD = (0.70, 0.60, 0.55, 0.50, 0.40, 0.30)
_NECHLEBA_Z = (10.0, 8.0, 6.0, 5.0, 4.0, 3.0)


def _interp_fallend(x: float, xs, ys) -> float:
    """Lineare Interpolation auf einer nach x aufsteigenden Stuetzstellenfolge."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            w = (x - xs[i]) / (xs[i + 1] - xs[i])
            return ys[i] + w * (ys[i + 1] - ys[i])
    raise AssertionError


def nechleba_nabenverhaeltnis(n_s_kw: float) -> float:
    """d/D nach Nechleba S. 342, gelesen ueber die **n_s-Zeile**.

    Lesefalle: die Tafel ueber die Fallhoehenspalte gelesen liegt grob falsch;
    sie unterstellt die 1957 typische Zuordnung von Fallhoehe zu
    Schnelllaeufigkeit.

    Einschraenkung: Nechleba begruendet das Nabenverhaeltnis mit dem Platzbedarf
    fuer Schaufelfuss **und Verstellmechanismus**. Bei fester Schaufel ist der
    Wert eher eine Obergrenze als eine Vorschrift.
    """
    return _interp_fallend(n_s_kw / math.sqrt(0.7355), _NECHLEBA_NS_PS, _NECHLEBA_DD)


def nechleba_schaufelzahl(n_s_kw: float) -> float:
    """Schaufelzahl nach derselben Tafel -- **schwaecherer** Anhalt als d/D.

    An MHN-1680 gemessen gibt die Tafel 4,5 Schaufeln, gebaut sind 6. Sie
    unterschaetzt in diesem Maschinenfeld. Die tragfaehigere Wahl laeuft ueber
    die Solidity (siehe Modulkopf und `preliminary.py`).
    """
    return _interp_fallend(n_s_kw / math.sqrt(0.7355), _NECHLEBA_NS_PS, _NECHLEBA_Z)


# ---------------------------------------------------------------- Ergebnis

@dataclass
class Hauptabmessungen:
    # Vorgabe
    h: float
    q: float
    n_rpm: float
    eta_t: float
    # Kennzahlen
    p_kw: float
    n_s: float          # P in kW
    n_s_ps: float       # P in metrischen PS (Nechleba-Konvention)
    n_q: float
    n_qe: float
    # Laufrad
    k_u: float
    d_m_aussen: float   # D_M [m]
    nu_desiervo: float
    nu_nechleba: float
    d_nabe: float       # aus nu_desiervo
    h_m: float          # Nabenhoehe nach Fig. 9 [m]
    h_1: float          # H_1 nach Fig. 9 [m]
    # Betriebskennwerte
    sigma: float
    h_s: float          # zulaessige statische Saughoehe [m], h_b - h_w = 9.8 m
    n_f: float          # Durchgangsdrehzahl [min-1]
    # Anhalt Schaufelzahl
    z_nechleba: float
    # Trendabgleich
    n_s_trend: float    # n_s, das die Statistik bei dieser Fallhoehe erwartet
    n_trend: float      # zugehoerige Drehzahl [min-1]
    f_ist: float        # Q / D_M^2
    # Saugrohr (Teil 2, Fig. 15/17)
    saugrohr: dict

    def bericht(self) -> str:
        z = []
        a = z.append
        a("Vorgabe")
        a(f"  H_n = {self.h:.2f} m,  Q = {self.q:.2f} m3/s,  n = {self.n_rpm:.1f} min-1")
        a(f"  eta_t = {self.eta_t:.3f} (Annahme des Aufsatzes: 0,93)")
        a("")
        a("Kennzahlen")
        a(f"  P        = {self.p_kw:8.1f} kW")
        a(f"  n_s (kW) = {self.n_s:8.1f}      <- Konvention de Siervo")
        a(f"  n_s (PS) = {self.n_s_ps:8.1f}      <- Konvention Nechleba")
        a(f"  n_q      = {self.n_q:8.1f}      <- Projektkonvention")
        a(f"  n_QE     = {self.n_qe:8.4f}      <- ESHA/IEC")
        a("")
        a("Laufrad")
        a(f"  k_u                = {self.k_u:7.4f}   (s = 0,1)")
        a(f"  D_M  Aussendurchm. = {self.d_m_aussen:7.3f} m")
        a(f"  Nabenverhaeltnis   = {self.nu_desiervo:7.3f}   de Siervo (s = 0,04)")
        a(f"                       {self.nu_nechleba:7.3f}   Nechleba S. 342")
        a(f"  D_m  Nabendurchm.  = {self.d_nabe:7.3f} m  (aus de Siervo)")
        a(f"  H_m  Nabenhoehe    = {self.h_m:7.3f} m   (s = 0,07*D_M)")
        a(f"  H_1                = {self.h_1:7.3f} m   (s = 0,03*D_M)")
        a(f"  Schaufelzahl z     = {self.z_nechleba:7.1f}     Nechleba, schwacher Anhalt")
        a("")
        a("Betriebskennwerte (statistische Anhalte)")
        a(f"  sigma (Thoma)      = {self.sigma:7.3f}   (s = 0,14)")
        a(f"  h_s zulaessig      = {self.h_s:+7.2f} m  bei h_b - h_w = 9,8 m")
        a(f"  n_f Durchgang      = {self.n_f:7.0f} min-1  (r = 0,09 -- Band 2,0..3,5 * n)")
        a("")
        a("Trendabgleich")
        a(f"  n_s aus Gl. (2), 1970-76, bei H = {self.h:.1f} m : {self.n_s_trend:.0f}")
        a(f"  -> statistisch erwartete Drehzahl              : {self.n_trend:.0f} min-1")
        a(f"  Q / D_M^2 = {self.f_ist:.2f}   (Statistik der Quelle: 7,3 .. 7,8)")
        a("")
        a("Saugrohr (Teil 2, Bezeichnungen nach Fig. 15)")
        for k, v in self.saugrohr.items():
            a(f"  {k:3s} = {v:7.3f} m")
        return "\n".join(z)


def hauptabmessungen(h: float, q: float, n_rpm: float,
                     eta_t: float = 0.93) -> Hauptabmessungen:
    """Hauptabmessungen aus Fallhoehe, Volumenstrom und Drehzahl.

    ``eta_t`` ist der **Gesamtwirkungsgrad der Turbine**, mit dem die Quelle die
    Leistung bildet (dort 0,93). Er geht nur ueber P in n_s ein; die
    Empfindlichkeit ist gering.
    """
    if h <= 0 or q <= 0 or n_rpm <= 0:
        raise ValueError("H, Q und n muessen positiv sein")
    if not 0.5 < eta_t <= 1.0:
        raise ValueError("eta_t unplausibel")

    p_kw = RHO * G * q * h * eta_t / 1000.0
    n_s = n_rpm * math.sqrt(p_kw) * h ** -1.25              # Gl. (1), P in kW
    n_s_ps = n_s / math.sqrt(0.7355)
    n_q = n_rpm * math.sqrt(q) / h ** 0.75
    n_qe = (n_rpm / 60.0) * math.sqrt(q) / (G * h) ** 0.75

    k_u = 0.79 + 1.61e-3 * n_s                              # Gl. (4)
    d_M = 84.5 * k_u * math.sqrt(h) / n_rpm                 # = 60*sqrt(2g)/pi * ...

    nu_ds = 0.25 + 94.64 / n_s                              # Fig. 9
    nu_ne = nechleba_nabenverhaeltnis(n_s)
    d_nabe = nu_ds * d_M
    # Fig. 9, Nenner D_M nach der CORRECTIONS-Box in Teil 2, S. 57
    h_m = 6.94 * n_s ** -0.403 * d_M
    h_1 = (0.38 + 5.17e-5 * n_s) * d_M

    sigma = 6.40e-5 * n_s ** 1.46                           # Teil 1, S. 54
    h_s = 9.8 - sigma * h
    n_f = (2.44 + 2.04e-4 * n_s) * n_rpm                    # Teil 1, S. 55

    n_s_trend = 2419.0 * h ** -0.489                        # Gl. (2), 1970-76
    n_trend = n_s_trend * h ** 1.25 / math.sqrt(p_kw)

    saugrohr = {                                            # Teil 2, S. 56
        "H_t": (0.24 + 7.82e-5 * n_s) * d_M,
        "N": (2.00 - 2.14e-6 * n_s) * d_M,
        "O": (1.40 - 1.67e-5 * n_s) * d_M,
        "P": (1.26 - 16.35 / n_s) * d_M,
        "Q": (0.66 - 18.40 / n_s) * d_M,
        "R": (1.25 - 7.98e-5 * n_s) * d_M,
        "S": (4.26 + 201.51 / n_s) * d_M,
        "T": (1.20 + 5.12e-4 * n_s) * d_M,
        "Z": (2.58 + 102.66 / n_s) * d_M,
    }

    return Hauptabmessungen(
        h=h, q=q, n_rpm=n_rpm, eta_t=eta_t, p_kw=p_kw,
        n_s=n_s, n_s_ps=n_s_ps, n_q=n_q, n_qe=n_qe,
        k_u=k_u, d_m_aussen=d_M, nu_desiervo=nu_ds, nu_nechleba=nu_ne,
        d_nabe=d_nabe, h_m=h_m, h_1=h_1,
        sigma=sigma, h_s=h_s, n_f=n_f,
        z_nechleba=nechleba_schaufelzahl(n_s),
        n_s_trend=n_s_trend, n_trend=n_trend, f_ist=q / d_M ** 2,
        saugrohr=saugrohr,
    )


if __name__ == "__main__":
    import sys
    if len(sys.argv) >= 4:
        H, Q, N = (float(v) for v in sys.argv[1:4])
    else:
        H, Q, N = 15.0, 21.0, 180.0
    print(hauptabmessungen(H, Q, N).bericht())
