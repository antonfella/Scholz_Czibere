"""Gemeinsame Hilfen fuer die Auswertung.

Der entscheidende Punkt: **SRFSimpleFoam speichert die Relativgeschwindigkeit
`Urel`, simpleFoam die absolute `U`.** Alle Vergleichsgroessen des Entwurfs --
Eintrittsdrall, Austrittsdrall, Totaldruckhoehe -- sind ABSOLUT definiert.
Wer `Urel` als `U` auswertet, bekommt am Austritt scheinbar Starrkoerper-
rotation und einen Drall von r*c_theta ~ omega*r^2.
"""

import numpy as np

OMEGA = 20.944          # 1/s um +z
RHO, G = 1000.0, 9.81
RCU_EIN = 2.2399


def u_absolut(daten, punkte):
    """Absolutgeschwindigkeit aus einem pyvista-Datensatz.

    Nimmt `U`, wenn vorhanden; sonst `Urel` und addiert omega x r.
    """
    if "U" in daten:
        return np.asarray(daten["U"]), "U"
    if "Urel" in daten:
        urel = np.asarray(daten["Urel"])
        fuehr = np.column_stack([-OMEGA * punkte[:, 1],
                                 OMEGA * punkte[:, 0],
                                 np.zeros(punkte.shape[0])])
        return urel + fuehr, "Urel + omega x r"
    raise KeyError("weder U noch Urel im Datensatz")


def drall(U, punkte):
    """r * c_theta = x*U_y - y*U_x."""
    return punkte[:, 0] * U[:, 1] - punkte[:, 1] * U[:, 0]
