"""Diagnose zu BEFUNDE.md, Befund 4 (umgedeutet): Herkunft der ~4%-Luecke
zwischen Druckintegral und Drallbilanz bei starkem periodischem Anteil.

Theoretischer Rahmen, der die Diagnose scharf macht
----------------------------------------------------
Der mittlere Anteil des Druckintegrals ist ueber die Stromfunktion exakt an
die Drallbilanz gekoppelt: mit Bf*r*c_r = -Psi_z und Bf*r*c_z = +Psi_r ist

    Bf r (c_mittel . grad(rCtheta)) = J(Psi, rCtheta)

eine Jacobi-Determinante, ihr Gebietsintegral also ein reines Randintegral,
und das ergibt genau rho*Q*(s_ein - s_aus) mit **dPsi-gewichteten** (also
massenstromgewichteten) Mittelwerten von s = r*c_theta. Im Kontinuum gilt
daher T_mittel = T_euler exakt -- und weil der Momentensatz fuer das
Gesamtmodell ebenfalls exakt gilt, muss der periodische Beitrag

    T_per = -2 pi rho B/B * Int c_bl . grad(s) r dA  ->  0

exakt verschwinden. Jede Abweichung von T_per von null und von T_mittel von
der dPsi-Bilanz ist reiner Auswertungsfehler (Fourier-Abschneidung,
Kantenbehandlung, Quadratur), kein Modellfehler.

Vorgehen: Der Reproduzierfall wird einmal konvergiert gerechnet
(kern.entwerfen). Danach wird NUR die Auswertung variiert -- Geometrie
(f, swirl, Gitter, Versperrung, mittlere Stroemung) bleibt eingefroren.

A) Zerlegung T_druck = T_mittel + T_per; T_mittel gegen die exakte
   dPsi-Bilanz (Quadraturfehler) und gegen kern._mittel (Gewichtsfehler).
B) Harmonischen-Studie: T_per(N) fuer N = 1..Nmax (Phasengrenze pi),
   je Harmonische unabhaengig geloest -- reine Auswertungsstudie.
C) Sehnenverteilung: wo sitzt der periodische Beitrag (VK/HK-Zellen)?

Aufruf: python Referenz\\_vorauslegung\\debug_druckintegral.py [grob|mittel|fein]
"""

from __future__ import annotations

import os
import sys

import numpy as np

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(_HIER, "..", "..", "app"))
sys.path.insert(0, os.path.join(_HIER, "..", "..", "src"))

from inverse_design.fd import d1  # noqa: E402
from inverse_design.loads import (  # noqa: E402
    physical_periodic_velocity,
    pressure_difference,
    torque_from_pressure,
)
from inverse_design.periodic import phase_step, solve_periodic  # noqa: E402
import inverse_design as idx  # noqa: E402
from inverse_design.channel import MeridionalContour, bladed_mesh  # noqa: E402
from kern import (  # noqa: E402
    RHO, VORLAGE_STANDARD, Belastung, Betriebspunkt, Kanten, Rechenoptionen,
    entwerfen, kanten_aus_spannwinkel, vorlage_laden,
)


def dpsi_gewichtetes_mittel(s_linie: np.ndarray, psi_linie: np.ndarray) -> float:
    """Massenstromgewichtetes Mittel von s auf einer Iso-Xi-Linie.

    Gewichtet wird mit dPsi -- das ist die Gewichtung, mit der das
    Randintegral der Jacobi-Determinante exakt zerfaellt. Versperrung und
    Geschwindigkeitsverteilung stecken vollstaendig in Psi.
    """
    dpsi = np.diff(psi_linie)
    beitrag = 0.5 * (s_linie[1:] + s_linie[:-1]) * dpsi
    return float(np.sum(beitrag) / np.sum(dpsi))


def moment_je_sehnenzelle(mesh, dp, n_blades: int, le: int, te: int) -> np.ndarray:
    """Wie torque_from_pressure, aber als Beitrag je Xi-Zelle (le..te-1)."""
    beitraege = np.zeros(te - le)
    for i in range(le, te):
        summe = 0.0
        for j in range(mesh.shape[1] - 1):
            r_e = np.array([mesh.r[i, j], mesh.r[i, j + 1],
                            mesh.r[i + 1, j + 1], mesh.r[i + 1, j]])
            z_e = np.array([mesh.z[i, j], mesh.z[i, j + 1],
                            mesh.z[i + 1, j + 1], mesh.z[i + 1, j]])
            flaeche = 0.5 * abs(np.dot(r_e, np.roll(z_e, -1))
                                - np.dot(z_e, np.roll(r_e, -1)))
            m_dp = 0.25 * (dp[i, j] + dp[i, j + 1] + dp[i + 1, j + 1] + dp[i + 1, j])
            summe += m_dp * flaeche * float(np.mean(r_e))
        beitraege[i - le] = -summe * n_blades
    return beitraege


def korrelationsfluss(mesh, per, n_blades: int, index: int) -> float:
    """Deterministischer Spannungsfluss F = Int <c'_m * r c'_theta> . n r dl
    durch die Iso-Xi-Linie ``index``.

    Der Umfangsmittelwert des Produkts zweier Harmonischenreihen ist
    1/2 * Summe_n (cos-Koeffizienten-Produkt + sin-Koeffizienten-Produkt).
    Aus dem Code der Auswertung (periodic.solve_periodic):

        c'^xi(theta)  = Sum_n (a pc_xi + b pc_eta) cos(nB th) + (a ps_xi + b ps_eta) sin(nB th)
        c'_theta(th)  = Sum_n  nB/r * (ps cos(nB th) - pc sin(nB th))

    also fuer r*c'_theta: cos-Koeffizient nB*ps, sin-Koeffizient -nB*pc.
    """
    m = mesh.metric
    korr_r = np.zeros(mesh.shape)
    korr_z = np.zeros(mesh.shape)
    for k, (pc, ps) in enumerate(zip(per.phi_cos, per.phi_sin)):
        nb = (k + 1) * n_blades
        pc_xi, pc_eta = d1(pc, mesh.xi, axis=0), d1(pc, mesh.eta, axis=1)
        ps_xi, ps_eta = d1(ps, mesh.xi, axis=0), d1(ps, mesh.eta, axis=1)
        a_xi = m.alpha * pc_xi + m.beta * pc_eta     # cos-Koeff. von c'^xi
        b_xi = m.alpha * ps_xi + m.beta * ps_eta     # sin-Koeff. von c'^xi
        a_eta = m.beta * pc_xi + m.gamma * pc_eta
        b_eta = m.beta * ps_xi + m.gamma * ps_eta
        a_r, a_z = physical_periodic_velocity(mesh, a_xi, a_eta)
        b_r, b_z = physical_periodic_velocity(mesh, b_xi, b_eta)
        rct_cos = nb * ps
        rct_sin = -nb * pc
        korr_r += 0.5 * (a_r * rct_cos + b_r * rct_sin)
        korr_z += 0.5 * (a_z * rct_cos + b_z * rct_sin)

    r = mesh.r[index]
    z = mesh.z[index]
    t_r, t_z = np.gradient(r), np.gradient(z)
    laenge = np.hypot(t_r, t_z)
    n_r, n_z = -t_z / laenge, t_r / laenge
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(r), np.diff(z)))])
    integrand = r * (korr_r[index] * n_r + korr_z[index] * n_z)
    return float(np.trapezoid(integrand, s))


def kern_mittel(erg, mesh, feld, i: int) -> float:
    """Die Gewichtung aus kern.entwerfen (c_z * r, Trapez in eta) -- zum Vergleich."""
    g = erg.mean.c_z[i] * mesh.r[i]
    return float(np.trapezoid(feld[i] * g, mesh.eta) / np.trapezoid(g, mesh.eta))


def zerlegung(bp, mesh, le, te, erg, swirl):
    """T_mittel, T_per und die dPsi-Drallbilanz des konvergierten Zustands."""
    null = np.zeros(mesh.shape)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True
    dp_mittel = pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                    null, null, erg.blockage, bp.b, RHO,
                                    blade_region=ber)
    c_r_bl, c_z_bl = physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    dp_per = pressure_difference(mesh, swirl, null, null, c_r_bl, c_z_bl,
                                 erg.blockage, bp.b, RHO, blade_region=ber)
    t_mittel = torque_from_pressure(mesh, dp_mittel, bp.b, le, te)
    t_per = torque_from_pressure(mesh, dp_per, bp.b, le, te)
    psi = erg.mean.psi
    ref = RHO * bp.q * (dpsi_gewichtetes_mittel(swirl[0], psi[0])
                        - dpsi_gewichtetes_mittel(swirl[-1], psi[-1]))
    return t_mittel, t_per, ref


def _aufbau_repro(bp, kant, opt):
    """Gitter, Dicke, M/S-Felder wie in kern.entwerfen (spannwinkel-Pfad)."""
    vorl, span_v = vorlage_laden(VORLAGE_STANDARD, bp.r_a)
    sehne = float(np.mean(vorl.z[:, -1] - vorl.z[:, 0]))
    z_le, z_te = vorl.z[:, 0], vorl.z[:, -1]
    z0 = float(z_le.min()) - 1.5 * sehne
    z1 = float(z_te.max()) + 2.5 * sehne
    kontur = MeridionalContour.cylindrical(bp.r_h, bp.r_a, z0, z1)
    lef, tef = kanten_aus_spannwinkel(bp, kontur, kant, opt.n_eta)
    mesh, le, te = bladed_mesh(kontur, lef, tef, opt.n_blade, opt.n_eta,
                               n_xi_inlet=21, n_xi_outlet=31)

    mhat_line = np.clip((mesh.xi - mesh.xi[le]) / (mesh.xi[te] - mesh.xi[le]),
                        0.0, 1.0)
    M = np.broadcast_to(mhat_line[:, None], mesh.shape)
    t_n = np.zeros(mesh.shape)
    for j, e in enumerate(mesh.eta):
        k = np.interp(e, span_v, np.arange(vorl.n_sections))
        k0, k1 = int(np.floor(k)), min(int(np.ceil(k)), vorl.n_sections - 1)
        w = k - k0
        dick = (1 - w) * vorl.thickness[k0] + w * vorl.thickness[k1]
        z_v = (1 - w) * vorl.z[k0] + w * vorl.z[k1]
        m_v = (z_v - z_v[0]) / (z_v[-1] - z_v[0])
        t_n[:, j] = np.interp(M[:, j], m_v, dick)
    t_n[:le] = 0.0
    t_n[te + 1:] = 0.0
    S = np.broadcast_to(mesh.eta[None, :], mesh.shape)
    return mesh, le, te, t_n, M, S


def _repro_fall():
    bp = Betriebspunkt(d_a=2.393, nu=0.569, n_rpm=180.0, h=15.0, q=21.0,
                       b=5, eta_h=0.92)
    kant = Kanten(quelle="spannwinkel", phi_r_grad=(91.3, 70.7, 60.4),
                  hk_anteil=0.42)
    return bp, kant


def _swirl_skaliert(bp, mesh, le, te, M, S, lam: float):
    rcu = np.full(mesh.shape[1], lam * bp.rcu_ein)
    ext = Belastung().als_spanwise().normalized(M, S, rcu, axis=0)
    ext[:le] = 0.0
    ext[te + 1:] = 0.0
    return idx.swirl_from_extraction(ext, M, rcu, axis=0)


def dickenstudie(faktoren=(1.0, 0.5, 0.2, 0.0)) -> None:
    """E1: Entwurf mit skalierter Schaufeldicke, mittleres Gitter.

    Der periodische Loeser sieht die Dicke nicht (kein Blockagefaktor,
    Modulkopf periodic.py). Skaliert die Luecke mit der Dicke, waere die
    fehlende Dickenkopplung des periodischen Anteils die Ursache.
    """
    bp, kant = _repro_fall()
    opt = Rechenoptionen.stufe("mittel")
    mesh, le, te, t_n, M, S = _aufbau_repro(bp, kant, opt)
    swirl = _swirl_skaliert(bp, mesh, le, te, M, S, 1.0)

    print("=== E1: Dickenstudie (mittleres Gitter, Entwurf je Faktor neu) ===")
    print(f"{'Faktor':>7} {'konv.':>6} {'Bf_min':>7} {'T_mittel-Luecke':>16} "
          f"{'T_per-Luecke':>13}")
    for fak in faktoren:
        erg = idx.run_design(mesh, swirl, fak * t_n, np.zeros(opt.n_eta),
                             bp.b, bp.omega, bp.q, le_index=le, te_index=te,
                             n_harmonics=opt.n_harmonics,
                             max_iterations=opt.max_iterations)
        t_m, t_p, ref = zerlegung(bp, mesh, le, te, erg, swirl)
        print(f"{fak:7.2f} {str(erg.converged):>6} {erg.blockage.min():7.3f} "
              f"{100 * (t_m - ref) / ref:+15.2f}% {100 * t_p / ref:+12.2f}%")


def belastungsstudie(faktoren=(1.0, 0.75, 0.5, 0.25)) -> None:
    """E2: Entwurf mit skaliertem Eintrittsdrall (lambda * rcu_ein).

    Hypothese Linearisierung: Der periodische Anteil ist linear in der
    Belastung geloest; die Drehmomentbilanz des linearisierten Modells hat
    einen Restterm zweiter Ordnung (Korrelation <c' . grad(r c'_theta)>, bei
    vorgeschriebenem mittleren Drall nicht ausgeglichen). Dann gilt
    T_per ~ lambda^2, Referenzmoment ~ lambda, also **Luecke ~ lambda**.
    Skaliert die Luecke linear mit lambda, ist die Linearisierung die
    Ursache -- ein Modellrest, kein Implementierungsfehler.
    """
    bp, kant = _repro_fall()
    opt = Rechenoptionen.stufe("mittel")
    mesh, le, te, t_n, M, S = _aufbau_repro(bp, kant, opt)

    print("=== E2: Belastungsstudie (mittleres Gitter, volle Dicke) ===")
    print(f"{'lambda':>7} {'konv.':>6} {'T_euler(dPsi)':>14} "
          f"{'T_mittel-Luecke':>16} {'T_per-Luecke':>13} {'Luecke/lambda':>14}")
    for lam in faktoren:
        swirl = _swirl_skaliert(bp, mesh, le, te, M, S, lam)
        erg = idx.run_design(mesh, swirl, t_n, np.zeros(opt.n_eta),
                             bp.b, bp.omega, bp.q, le_index=le, te_index=te,
                             n_harmonics=opt.n_harmonics,
                             max_iterations=opt.max_iterations)
        t_m, t_p, ref = zerlegung(bp, mesh, le, te, erg, swirl)
        luecke = 100 * t_p / ref
        print(f"{lam:7.2f} {str(erg.converged):>6} {ref:14.1f} "
              f"{100 * (t_m - ref) / ref:+15.2f}% {luecke:+12.2f}% "
              f"{luecke / lam:+13.2f}%")


def untersuchen(stufe: str) -> None:
    bp = Betriebspunkt(d_a=2.393, nu=0.569, n_rpm=180.0, h=15.0, q=21.0,
                       b=5, eta_h=0.92)
    kant = Kanten(quelle="spannwinkel", phi_r_grad=(91.3, 70.7, 60.4),
                  hk_anteil=0.42)
    opt = Rechenoptionen.stufe(stufe)

    print(f"=== Reproduzierfall, Stufe {stufe}: {opt.n_blade}x{opt.n_eta}, "
          f"{opt.n_harmonics} Harmonische (Entwurf) ===")
    e = entwerfen(bp, Belastung(), opt, kanten=kant)
    mesh, le, te = e.mesh, e.le, e.te
    erg, swirl = e.erg, e.swirl
    print(f"konvergiert: {erg.converged} nach {len(erg.history)} Durchlaeufen; "
          f"le={le}, te={te}, n_xi={mesh.shape[0]}")

    # ---------------------------------------------------------- A) Zerlegung
    null = np.zeros(mesh.shape)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True

    dp_mittel = pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                    null, null, erg.blockage, bp.b, RHO,
                                    blade_region=ber)
    c_r_bl, c_z_bl = physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    dp_per = pressure_difference(mesh, swirl, null, null, c_r_bl, c_z_bl,
                                 erg.blockage, bp.b, RHO, blade_region=ber)

    t_mittel = torque_from_pressure(mesh, dp_mittel, bp.b, le, te)
    t_per = torque_from_pressure(mesh, dp_per, bp.b, le, te)

    # Euler in drei Fassungen: kern-Gewichtung, dPsi-Gewichtung an den
    # Kanten, dPsi-Gewichtung an den Gebietsraendern (dort ist der
    # periodische Anteil exakt null und die Stroemung gleichfoermig).
    me_kern = e.moment_euler
    psi = erg.mean.psi
    me_dpsi_kanten = RHO * bp.q * (dpsi_gewichtetes_mittel(swirl[le], psi[le])
                                   - dpsi_gewichtetes_mittel(swirl[te], psi[te]))
    me_dpsi_fern = RHO * bp.q * (dpsi_gewichtetes_mittel(swirl[0], psi[0])
                                 - dpsi_gewichtetes_mittel(swirl[-1], psi[-1]))

    print("\n--- A) Zerlegung des Druckintegrals ---")
    print(f"T_druck (gesamt)              = {e.moment_druck:12.1f} Nm")
    print(f"  davon mittlerer Anteil      = {t_mittel:12.1f} Nm")
    print(f"  davon periodischer Anteil   = {t_per:12.1f} Nm"
          f"   (soll exakt 0 sein)")
    print(f"T_euler (kern, c_z*r-Gewicht) = {me_kern:12.1f} Nm")
    print(f"T_euler (dPsi, an VK/HK)      = {me_dpsi_kanten:12.1f} Nm")
    print(f"T_euler (dPsi, Gebietsraender)= {me_dpsi_fern:12.1f} Nm")
    print(f"Austrittsdrall (dPsi-Mittel)  = "
          f"{dpsi_gewichtetes_mittel(swirl[te], psi[te]):+.4f} m2/s")
    ref = me_dpsi_fern
    print(f"\nLuecken, bezogen auf T_euler (dPsi, fern) = {ref:.1f} Nm:")
    print(f"  T_druck gesamt   : {100 * (e.moment_druck - ref) / ref:+7.2f} %")
    print(f"  T_mittel allein  : {100 * (t_mittel - ref) / ref:+7.2f} %"
          f"   <- Quadratur-/Kantenfehler des Flaechenintegrals")
    print(f"  T_per allein     : {100 * t_per / ref:+7.2f} %"
          f"   <- Fourier-Abschneidung + Auswertung")
    print(f"  kern-Euler-Gewicht: {100 * (me_kern - ref) / ref:+7.2f} %"
          f"   <- Fehler der c_z*r-Gewichtung in kern._mittel")

    # ------------------------------------- B) Harmonische, nur Auswertung
    print("\n--- B) T_per(N): dp-Auswertung mit mehr Harmonischen, "
          "Geometrie eingefroren ---")
    n_max = 1
    while phase_step(mesh, erg.f, bp.b, n_max + 1) <= np.pi:
        n_max += 1
    print(f"Phasengrenze: N_max = {n_max} "
          f"(Schritt bei N_max: {phase_step(mesh, erg.f, bp.b, n_max):.2f} rad)")
    t_per_n = []
    for n in range(1, n_max + 1):
        per = solve_periodic(mesh, swirl, erg.f, bp.b, n)
        cr, cz = physical_periodic_velocity(mesh, per.c_xi_bl, per.c_eta_bl)
        dp_n = pressure_difference(mesh, swirl, null, null, cr, cz,
                                   erg.blockage, bp.b, RHO, blade_region=ber)
        t_n = torque_from_pressure(mesh, dp_n, bp.b, le, te)
        t_per_n.append(t_n)
        marke = " <- Entwurfswert" if n == opt.n_harmonics else ""
        print(f"  N = {n:2d}: T_per = {t_n:10.1f} Nm = {100 * t_n / ref:+6.2f} %"
              f"   Gesamtluecke {100 * (t_mittel + t_n - ref) / ref:+6.2f} %{marke}")

    # --------------------------------------------- C) Sehnenverteilung
    print("\n--- C) Verteilung ueber die Sehne (Zellbeitraege, % von T_euler) ---")
    bz_m = moment_je_sehnenzelle(mesh, dp_mittel, bp.b, le, te)
    per_voll = solve_periodic(mesh, swirl, erg.f, bp.b, n_max)
    cr, cz = physical_periodic_velocity(mesh, per_voll.c_xi_bl, per_voll.c_eta_bl)
    dp_voll = pressure_difference(mesh, swirl, null, null, cr, cz,
                                  erg.blockage, bp.b, RHO, blade_region=ber)
    bz_p_entwurf = moment_je_sehnenzelle(mesh, dp_per, bp.b, le, te)
    bz_p_voll = moment_je_sehnenzelle(mesh, dp_voll, bp.b, le, te)
    n_z = te - le
    print(f"{'Zelle':>6} {'mhat':>6} {'mittel':>8} {'per(N_E)':>9} {'per(Nmax)':>10}")
    for k in range(n_z):
        mhat = (k + 0.5) / n_z
        # nur VK-/HK-nahe und jede vierte Zelle drucken
        if k < 3 or k >= n_z - 3 or k % 4 == 0:
            print(f"{k:6d} {mhat:6.3f} {100 * bz_m[k] / ref:8.3f} "
                  f"{100 * bz_p_entwurf[k] / ref:9.3f} {100 * bz_p_voll[k] / ref:10.3f}")
    for name, bz in (("mittel", bz_m), ("per(N_Entwurf)", bz_p_entwurf),
                     (f"per(N={n_max})", bz_p_voll)):
        r3 = 100 * (bz[0] + bz[-1]) / ref
        print(f"  {name:>16}: Summe {100 * np.sum(bz) / ref:+7.2f} %,  "
              f"davon VK+HK-Zelle {r3:+6.2f} %")

    # ---------------- D) Deterministischer Spannungsfluss an VK/HK-Ebenen
    print("\n--- D) Impulsbilanz mit Korrelationsterm: "
          "T = rho Q ds + 2 pi rho [F(HK) - F(VK)] ---")
    print("Die Drallbilanz rho*Q*ds ignoriert den Fluss der deterministischen")
    print("Spannung <c'_m * r c'_theta> durch die Bilanzebenen; an VK/HK ist")
    print("das periodische Feld nicht null. Ist die Luecke dieser Term?")
    for name, per in ((f"N = {opt.n_harmonics} (Entwurf)", erg.periodic),
                      (f"N = {n_max}", per_voll)):
        f_vk = korrelationsfluss(mesh, per, bp.b, le)
        f_hk = korrelationsfluss(mesh, per, bp.b, te)
        f_0 = korrelationsfluss(mesh, per, bp.b, 0)
        f_n = korrelationsfluss(mesh, per, bp.b, -1)
        dt = 2.0 * np.pi * RHO * (f_hk - f_vk)
        print(f"  {name}:")
        print(f"    F(Eintritt) = {2 * np.pi * RHO * f_0:10.1f} Nm-Aequiv., "
              f"F(Austritt) = {2 * np.pi * RHO * f_n:10.1f}  (Kontrolle, soll ~0)")
        print(f"    2 pi rho [F(HK) - F(VK)] = {dt:10.1f} Nm = "
              f"{100 * dt / ref:+6.2f} %   (T_per zum Vergleich: "
              f"{100 * (t_per if per is erg.periodic else t_per_n[-1]) / ref:+6.2f} %)")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else "mittel"
    if arg == "dicke":
        dickenstudie()
    elif arg == "belastung":
        belastungsstudie()
    elif arg == "mhn":
        # E3: Gegenprobe an MHN-1680 (Vorlagenpfad, maessige Belastung):
        # sitzt auch dort die gesamte Luecke im periodischen Anteil?
        bp = Betriebspunkt()          # Voreinstellung = MHN-1680
        opt = Rechenoptionen()
        e = entwerfen(bp, Belastung(), opt)
        t_m, t_p, ref = zerlegung(bp, e.mesh, e.le, e.te, e.erg, e.swirl)
        print("=== E3: MHN-1680, Zerlegung (Vorlagenpfad, 61x21, 2 H.) ===")
        print(f"T_euler (dPsi, fern)  = {ref:12.1f} Nm")
        print(f"T_druck gesamt        = {e.moment_druck:12.1f} Nm "
              f"({100 * (e.moment_druck - ref) / ref:+.2f} %)")
        print(f"  T_mittel-Luecke     = {100 * (t_m - ref) / ref:+.2f} %")
        print(f"  T_per-Luecke        = {100 * t_p / ref:+.2f} %")
    else:
        untersuchen(arg)
