"""Auswertung des MHN-1680-Laufs: der Austrittsdrall gegen die Vorhersage.

    python CFD/auswertung.py [FALL]

Kernaussage des Verfahrens ist r*c_theta = 0 ueber den ganzen Radius hinter der
Hinterkante (CFD_UEBERGABE.md Abschnitt 5). Gemessen wird **massengemittelt**
in Ringbaendern -- nur die massengemittelte Groesse erhaelt den Drallfluss.

Zusaetzlich: Bilanzkontrolle. Drehmoment aus der Drallbilanz gegen das
Druckintegral des Loesers; weichen sie ab, stimmt die Aufsetzung nicht.
"""

import os
import sys

import numpy as np
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foam_hilfen import u_absolut  # noqa: E402

RHO, OMEGA, B = 1000.0, 20.944, 6
RCU_EIN = 2.2399
Z_MESS = 3.336          # m, rund 30 mm hinter der stromabwaertigsten HK
N_BAND = 40


def lade(fall):
    marke = os.path.join(fall, "fall.foam")
    open(marke, "w").close()
    leser = pv.OpenFOAMReader(marke)
    leser.set_active_time_value(leser.time_values[-1])
    leser.enable_all_patch_arrays()
    print(f"Zeit: {leser.time_values[-1]:.0f}")
    return leser.read()


G = 9.81


def querschnittswerte(intern, z0):
    """Flaechen- und massenstromgewichtete Werte einer Ebene.

    p ist kinematisch (m2/s2), also  H = (p + |c|^2/2) / g.
    Die Zellflaechen des Schnitts gehen explizit in den Volumenstrom und die
    Massenmittelung ein. Rueckstroemung wird im Netto-Volumenstrom und im
    Energie- beziehungsweise Drallstrom mit seinem Vorzeichen erfasst. Nur
    diese vorzeichenbehaftete Flussmittelung erhaelt die Bilanz an Ebenen mit
    lokaler Rueckstroemung.
    """
    s = intern.slice(normal=(0, 0, 1), origin=(0, 0, z0))
    if s.n_cells == 0:
        raise ValueError(f"Schnittebene z = {z0} ist leer")
    s = s.cell_data_to_point_data()
    u_punkt, _ = u_absolut(s.point_data, s.points)
    s.point_data["_U_abs"] = u_punkt
    s.point_data["_p_eval"] = s.point_data["p"]
    zellen = s.point_data_to_cell_data(pass_point_data=False)
    zellen = zellen.compute_cell_sizes(
        length=False, area=True, volume=False
    )
    u = np.asarray(zellen.cell_data["_U_abs"])
    p = np.asarray(zellen.cell_data["_p_eval"])
    a = np.asarray(zellen.cell_data["Area"])
    cz = u[:, 2]
    q = float(np.sum(cz * a))
    if q <= 0:
        return {name: np.nan for name in
                ("q", "q_vor", "q_rueck", "h_tot", "h_stat", "h_kin", "rct")}
    kin = 0.5 * np.einsum("ij,ij->i", u, u)
    mitte = zellen.cell_centers().points
    rct = mitte[:, 0] * u[:, 1] - mitte[:, 1] * u[:, 0]
    return {
        "q": q,
        "q_vor": float(np.sum(np.maximum(cz, 0.0) * a)),
        "q_rueck": float(-np.sum(np.minimum(cz, 0.0) * a)),
        "h_tot": float(np.sum((p + kin) / G * cz * a) / q),
        "h_stat": float(np.sum(p / G * cz * a) / q),
        "h_kin": float(np.sum(kin / G * cz * a) / q),
        "rct": float(np.sum(rct * cz * a) / q),
    }


def totalhoehe(intern, z0):
    """Kompatible Kurzform fuer die drei Hoehenanteile."""
    w = querschnittswerte(intern, z0)
    return w["h_tot"], w["h_stat"], w["h_kin"]


def ebene_auswerten(intern, z0, titel):
    """r*c_theta und c_m, massengemittelt in Ringbaendern bei z = z0."""
    s = intern.slice(normal=(0, 0, 1), origin=(0, 0, z0))
    if s.n_cells == 0:
        raise SystemExit(f"Schnittebene z = {z0} leer")
    s = s.cell_data_to_point_data()
    u_punkt, _ = u_absolut(s.point_data, s.points)
    s.point_data["_U_abs"] = u_punkt
    s = s.point_data_to_cell_data(pass_point_data=False)
    s = s.compute_cell_sizes(length=False, area=True, volume=False)
    p = s.cell_centers().points
    U = np.asarray(s.cell_data["_U_abs"])
    flaeche = np.asarray(s.cell_data["Area"])
    r = np.hypot(p[:, 0], p[:, 1])
    et = np.column_stack([-p[:, 1] / r, p[:, 0] / r, np.zeros_like(r)])
    ct = np.einsum("ij,ij->i", U, et)
    cz = U[:, 2]

    kanten = np.linspace(r.min(), r.max(), N_BAND + 1)
    idx = np.clip(np.digitize(r, kanten) - 1, 0, N_BAND - 1)
    rm, rct, cm = [], [], []
    for k in range(N_BAND):
        m = idx == k
        if m.sum() < 3:
            continue
        w = np.maximum(cz[m], 0.0) * flaeche[m]  # Massenstromwichtung
        if w.sum() <= 0:
            continue
        rm.append(np.average(r[m], weights=w))
        rct.append(np.average((r * ct)[m], weights=w))
        cm.append(np.average(cz[m], weights=w))
    return np.array(rm), np.array(rct), np.array(cm)


def main():
    fall = sys.argv[1] if len(sys.argv) > 1 else "CFD/lauf"
    daten = lade(fall)
    intern = daten["internalMesh"]
    print(f"{intern.n_cells:,} Zellen\n")

    r_e, rct_e, cm_e = ebene_auswerten(intern, 2.30, "Eintritt")
    r_a, rct_a, cm_a = ebene_auswerten(intern, Z_MESS, "Austritt")

    print("Eintrittsebene z = 2,300 m  (Sollwert r*c_theta = +2,2399 m2/s)")
    print(f"  r*c_theta  {rct_e.min():+.4f} ... {rct_e.max():+.4f}   "
          f"Mittel {rct_e.mean():+.4f}")
    print(f"  c_m        {cm_e.min():.3f} ... {cm_e.max():.3f}   "
          f"Mittel {cm_e.mean():.3f}  (Soll 6,788)")

    print(f"\nAustrittsebene z = {Z_MESS:.3f} m  (Sollwert r*c_theta = 0)")
    print(f"  r*c_theta  {rct_a.min():+.4f} ... {rct_a.max():+.4f}   "
          f"Mittel {rct_a.mean():+.4f}")
    eff = float(np.sqrt(np.mean(rct_a**2)))
    print(f"  Effektivwert {eff:.4f} m2/s = {eff / RCU_EIN * 100:.1f} % "
          f"des Eintrittsdralls")

    # Endwandbaender getrennt ausweisen. Die beiden wandnaechsten Baender
    # tragen den Endwandeffekt; der Rest ist die Aussage ueber das VERFAHREN.
    # Ohne diese Trennung mischt der Effektivwert beides.
    innen = rct_a[1:-1]
    eff_i = float(np.sqrt(np.mean(innen**2)))
    print(f"  davon Innenbereich (ohne die 2 wandnaechsten Baender): "
          f"{eff_i:.4f} m2/s = {eff_i / RCU_EIN * 100:.1f} %")
    print(f"  Nabenband  r = {r_a[0]:.4f}: {rct_a[0]:+.4f}")
    print(f"  Kranzband  r = {r_a[-1]:.4f}: {rct_a[-1]:+.4f}")

    print("\n  r [m]    r*c_theta [m2/s]   c_m [m/s]")
    for i in range(0, len(r_a), max(1, len(r_a) // 12)):
        print(f"  {r_a[i]:.4f}   {rct_a[i]:+12.4f}   {cm_a[i]:8.3f}")

    # --- Totaldruckhoehe -------------------------------------------------
    print("\nTotaldruckhoehe, massengemittelt (p ist kinematisch, H = (p+c^2/2)/g)")
    print(f"  {'Ebene z [m]':>12s} {'H_tot [m]':>11s} {'H_stat [m]':>11s} "
          f"{'H_kin [m]':>10s} {'Q [m3/s]':>10s} {'Q_rueck':>9s}")
    z_max = float(intern.bounds[5])
    z_aus = z_max - min(0.03, 0.05 * (z_max - Z_MESS))
    ebenen = [z for z in [2.30, 2.60, Z_MESS, 3.60, 3.80, 4.00,
                           4.20, 4.30, z_aus]
              if intern.bounds[4] < z < z_max]
    ebenen = list(dict.fromkeys(round(z, 6) for z in ebenen))
    werte = {}
    for z0 in ebenen:
        schnitt = querschnittswerte(intern, z0)
        werte[z0] = schnitt
        print(f"  {z0:12.3f} {schnitt['h_tot']:11.4f} "
              f"{schnitt['h_stat']:11.4f} {schnitt['h_kin']:10.4f} "
              f"{schnitt['q']:10.4f} {schnitt['q_rueck']:9.4f}")

    dh = werte[2.30]["h_tot"] - werte[Z_MESS]["h_tot"]
    print(f"\n  Gefaelle ueber das Laufrad (2,300 -> {Z_MESS:.3f} m): {dh:+.4f} m")
    print(f"  Euler-Arbeit des Entwurfs: omega*r*c_theta,ein/g = "
          f"{OMEGA * RCU_EIN / 9.81:.4f} m   (= eta_h * H = 0,92 * 5,2)")
    print(f"  Austrittsgeschwindigkeitshoehe (Rest im Abstrom): "
          f"{werte[Z_MESS]['h_kin']:.4f} m")
    if dh > 0:
        print("  -> Vorzeichen richtig: die Maschine ENTNIMMT Energie.")
    else:
        print("  -> WARNUNG: negatives Gefaelle, die Maschine FOERDERT.")

    # --- Bilanzkontrolle -------------------------------------------------
    ein = werte[2.30]
    aus_laufrad = werte[Z_MESS]
    aus = werte[round(z_aus, 6)]
    q = 0.5 * (ein["q"] + aus["q"])
    m_punkt = RHO * q
    t_euler = m_punkt * (ein["rct"] - aus_laufrad["rct"])
    print(f"\nBilanzkontrolle (Sektor)")
    print(f"  Durchfluss        {q:.4f} m3/s   (Soll 2,000)")
    print(f"  Bilanz Eintritt/Auslass "
          f"{ein['q']:+.5f} / {aus['q']:+.5f} m3/s")
    print(f"  Rueckstrom am Auslass {aus['q_rueck']:.5f} m3/s")
    print(f"  Massenstrom       {m_punkt:.1f} kg/s")
    print(f"  M aus Drallbilanz {t_euler:9.1f} Nm je Schaufel   (Soll 4480)")

    dat = os.path.join(fall, "postProcessing", "kraefte")
    if os.path.isdir(dat):
        letzte = sorted(os.listdir(dat))[-1]
        pfad = os.path.join(dat, letzte, "moment.dat")
        if os.path.exists(pfad):
            zeile = [z for z in open(pfad) if not z.startswith("#")][-1]
            mz = float(zeile.replace("(", " ").replace(")", " ").split()[3])
            print(f"  M aus Druckintegral {mz:9.1f} Nm je Schaufel")
            print(f"  Abweichung          {abs(mz - t_euler) / max(abs(t_euler), 1e-9) * 100:6.2f} %")
            print(f"\n  Maschine: {mz * B:.0f} Nm, {mz * B * OMEGA / 1000:.1f} kW"
                  f"   (Soll 26 879 Nm, 562,9 kW)")

            mz_rotor = mz
            dat_rotor = os.path.join(fall, "postProcessing", "kraefte_rotor")
            if os.path.isdir(dat_rotor):
                letzte_rotor = sorted(os.listdir(dat_rotor))[-1]
                pfad_rotor = os.path.join(dat_rotor, letzte_rotor, "moment.dat")
                if os.path.exists(pfad_rotor):
                    zeile_rotor = [z for z in open(pfad_rotor)
                                   if not z.startswith("#")][-1]
                    mz_rotor = float(zeile_rotor.replace("(", " ").replace(")", " ").split()[3])
                    print(f"  Gesamtrotor inkl. Nabe/Konus: {mz_rotor:.1f} Nm je Sektor")

            # Die erweiterte Domaene erlaubt erstmals eine Energiebilanz bis
            # kurz vor den numerischen Saugrohrauslass. Bei alten geraden
            # Faellen bleibt die Ausgabe ebenfalls sinnvoll, ist dann aber
            # lediglich eine Abstrombilanz.
            verlust = aus_laufrad["h_tot"] - aus["h_tot"]
            druckgewinn = aus["h_stat"] - aus_laufrad["h_stat"]
            kin_abgebaut = aus_laufrad["h_kin"] - aus["h_kin"]
            cp = druckgewinn / aus_laufrad["h_kin"]
            eta_diff = druckgewinn / kin_abgebaut if kin_abgebaut > 0 else np.nan
            h_welle = mz_rotor * OMEGA / (RHO * G * q)
            h_modell = ein["h_tot"] - aus["h_tot"]
            eta_modell = h_welle / h_modell if h_modell > 0 else np.nan
            print(f"\nAbstrom-/Saugrohrbilanz ({Z_MESS:.3f} -> {z_aus:.3f} m)")
            print(f"  statische Druckrueckgewinnung {druckgewinn:+.4f} m")
            print(f"  abgebaute Geschwindigkeitshoehe {kin_abgebaut:+.4f} m")
            print(f"  Totalhoehenverlust             {verlust:+.4f} m")
            print(f"  Druckrueckgewinnbeiwert C_p    {cp:+.4f}")
            print(f"  Diffusor-Wirkungsgrad          {eta_diff:+.4f}")
            print(f"\nErweiterte Modellbilanz (2.300 -> {z_aus:.3f} m)")
            print(f"  Totalhoehengefaelle            {h_modell:+.4f} m")
            print(f"  Wellenarbeit aus Drehmoment     {h_welle:+.4f} m")
            print(f"  eta_h des gerechneten Modells   {eta_modell * 100:.2f} %")
            if verlust < 0 or eta_diff > 1.0:
                print("  -> NICHT GUELTIG: Das Auslassgebiet erzeugt bilanziell "
                      "Totalhoehe. eta_h ist nur ein Diagnosewert.")


if __name__ == "__main__":
    main()
