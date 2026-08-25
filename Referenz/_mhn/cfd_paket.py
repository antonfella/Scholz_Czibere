"""Uebergabepaket fuer die CFD-Validierung von MHN-1680.

Erzeugt neben der bereits vorhandenen Schaufeldatei alles, was ein Rechennetz
und ein sinnvoller Vergleich brauchen:

    MHN1680_kanal.csv        Nabe- und Kranzkontur samt Ein- und Auslaufstrecke
    MHN1680_eintritt.csv     Eintrittsprofil c_m, c_theta, r*c_theta ueber r
    MHN1680_vorhersage.csv   radiale Sollverteilungen zum Abgleich
    CFD_UEBERGABE.md         Randbedingungen, Konventionen, Vorhersagen

**Wozu die Vorhersagedatei.** Eine CFD, die nur Wirkungsgrad und Fallhoehe
ausgibt, kann das Verfahren nicht widerlegen -- diese beiden Zahlen stimmen fast
immer ungefaehr. Falsifizierbar wird der Vergleich erst ueber die **radiale
Verteilung des Austrittsdralls** und die **Druckdifferenz ueber der Sehne**:
Ersteres prueft die Euler-Vorgabe punktweise, Letzteres die Belastungsvorgabe,
und beide sind genau die Groessen, die das Verfahren vorgibt statt nachrechnet.
"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "src"))
import inverse_design as idx  # noqa: E402
from auslegung import (  # noqa: E402
    B, D_A, G, H, N_RPM, OMEGA, Q, RCU_EIN, R_A, R_H,
)
from entwurf_final import STANDARD, auslegen  # noqa: E402

HIER = os.path.dirname(__file__)
RHO = 1000.0


def schreiben(name, kopf, spalten, fmt="%.6f"):
    ziel = os.path.join(HIER, name)
    daten = np.column_stack(spalten)
    with open(ziel, "w", encoding="utf-8", newline="\n") as f:
        f.write(kopf + "\n")
        for zeile in daten:
            f.write(",".join(fmt % v for v in zeile) + "\n")
    return ziel, daten.shape[0]


def main():
    erg, mesh, le, te, t_n, swirl, alt, span_alt = auslegen(STANDARD)

    # ------------------------------------------------------------ Kanalkontur
    # In Dateikonvention: z laeuft stromab ins Negative, wie in der .rtzt
    z_datei = -mesh.z
    kopf = ("# MHN-1680 Kanalkontur, Konvention der .rtzt-Datei (z faellt stromab)\n"
            "# z_nabe_m,r_nabe_m,z_kranz_m,r_kranz_m")
    ziel_k, n_k = schreiben("MHN1680_kanal.csv", kopf,
                            (z_datei[:, 0], mesh.r[:, 0], z_datei[:, -1], mesh.r[:, -1]))

    # ----------------------------------------------------------- Eintritt
    # Freiwirbel: r*c_theta = const. c_m aus der Kontinuitaet an der Eintrittsebene.
    r_ein = np.linspace(R_H, R_A, 41)
    c_m_ein = Q / (np.pi * (R_A**2 - R_H**2)) * np.ones_like(r_ein)
    c_th_ein = RCU_EIN / r_ein
    kopf = ("# MHN-1680 Eintrittsrandbedingung an der Ebene z der Kanaldatei-Zeile 0\n"
            "# Freiwirbel r*c_theta = %.6f m2/s, c_m aus Kontinuitaet\n"
            "# r_m,c_meridian_ms,c_theta_ms,rc_theta_m2s" % RCU_EIN)
    ziel_e, n_e = schreiben("MHN1680_eintritt.csv", kopf,
                            (r_ein, c_m_ein, c_th_ein, r_ein * c_th_ein))

    # ----------------------------------------------------------- Vorhersagen
    c_r_bl, c_z_bl = idx.physical_periodic_velocity(
        mesh, erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)
    ber = np.zeros(mesh.shape, bool)
    ber[le:te + 1] = True
    dp = idx.pressure_difference(mesh, swirl, erg.mean.c_r, erg.mean.c_z,
                                 c_r_bl, c_z_bl, erg.blockage, B, RHO, blade_region=ber)
    Td = idx.torque_from_pressure(mesh, dp, B, le, te)
    Te = idx.torque_from_euler(RHO, Q, float(np.mean(swirl[le])), float(np.mean(swirl[te])))

    r_te = mesh.r[te]
    kopf = ("# MHN-1680 Sollverteilungen zum CFD-Abgleich\n"
            "# austritt: unmittelbar hinter der Hinterkante, umfangsgemittelt\n"
            "# r_m,rc_theta_austritt_m2s,c_theta_austritt_ms,c_meridian_austritt_ms")
    ziel_v, n_v = schreiben("MHN1680_vorhersage.csv", kopf,
                            (r_te, swirl[te], swirl[te] / r_te, erg.mean.c_z[te]))

    # Belastung ueber der Sehne an drei Stationen
    mhat = np.linspace(0.0, 1.0, te - le + 1)
    sp = [(0, "nabe"), (mesh.shape[1] // 2, "mitte"), (mesh.shape[1] - 1, "kranz")]
    kopf = ("# MHN-1680 vorgegebene Drall- und Druckverteilung ueber der Sehne\n"
            "# mhat," + ",".join("rc_theta_%s_m2s,dp_%s_Pa" % (n, n) for _, n in sp))
    spalten = [mhat]
    for j, _ in sp:
        spalten += [swirl[le:te + 1, j], dp[le:te + 1, j]]
    ziel_b, n_b = schreiben("MHN1680_belastung.csv", kopf, spalten)

    kenn = dict(
        drehmoment_druck=Td, drehmoment_euler=Te, leistung_kW=Te * OMEGA / 1000,
        dp_max_kPa=np.max(np.abs(dp)) / 1000, blockage_min=erg.blockage.min(),
        austrittsdrall_max=float(np.max(np.abs(swirl[te]))),
        z_ein=float(z_datei[0, 0]), z_aus=float(z_datei[-1, 0]),
        z_vk=float(z_datei[le, 0]), z_hk=float(z_datei[te, 0]),
    )
    return kenn, [(ziel_k, n_k), (ziel_e, n_e), (ziel_v, n_v), (ziel_b, n_b)]


if __name__ == "__main__":
    kenn, dateien = main()
    print("MHN-1680 CFD-Uebergabe\n")
    for z, n in dateien:
        print("  %-28s %4d Zeilen" % (os.path.basename(z), n))
    print("\n  Drehmoment %.1f Nm (Druck) / %.1f Nm (Euler), Leistung %.1f kW"
          % (kenn["drehmoment_druck"], kenn["drehmoment_euler"], kenn["leistung_kW"]))
    print("  max |dp| %.1f kPa, Blockage min %.3f, max Austrittsdrall %.2e m2/s"
          % (kenn["dp_max_kPa"], kenn["blockage_min"], kenn["austrittsdrall_max"]))
    print("  z: Eintritt %+.4f  VK %+.4f  HK %+.4f  Austritt %+.4f m"
          % (kenn["z_ein"], kenn["z_vk"], kenn["z_hk"], kenn["z_aus"]))
