"""K3-Abnahme -- Aktuatorkanal-Grenzfall B -> unendlich (Abschn. 9 K3).

Der volle Loeser (`run_design`, Modellerweiterung Stufe A aktiv) muss bei
wachsender Schaufelzahl gegen den unabhaengigen Aktuatorkanal-Loeser
konvergieren (`Referenz/_wirbel/aktuator_kanal.py`: HT84-II Abschn. 3.1,
verallgemeinert um den konvektierten Wirbelterm der Gl. 10.2; eigenes
Gitter in (z, r), eigener 5-Punkte-Stern, f per z-Marsch statt
Charakteristikenverfahren -- keine geteilte Zwischengroesse).

Das ist das Abnahmeinstrument, das die Momentbilanz nicht ersetzen kann
(Befund 6: die Bilanz sieht die Mittelstroemungs-Erweiterung nicht).
"""

import os
import sys

import numpy as np

from inverse_design.channel import annular_duct, build_channel_mesh
from inverse_design.iterate import run_design

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..",
                                "Referenz", "_wirbel"))

from aktuator_kanal import glatte_rampe, loese_aktuator_kanal  # noqa: E402
from bragg_hawthorne import glatte_stufe, loese_ringkanal  # noqa: E402

NABE, KRANZ = 0.5, 1.0
VORLAUF, SEHNE, NACHLAUF = 0.6, 0.4, 0.8
PSI_B = 1.0
Q = 2.0 * np.pi * PSI_B
S0, A_ENT = 1.2, 0.3
OMEGA = S0 / 0.75**2
N_XI, N_ETA = 91, 21
LE, TE = 30, 50


def _s_in(p):
    return S0 * (1.0 - A_ENT * (1.0 - glatte_stufe(np.asarray(p) / PSI_B)))


def _s_in_strich(p):
    eps = 1e-6 * PSI_B
    return (_s_in(p + eps) - _s_in(p - eps)) / (2.0 * eps)


def _referenz():
    return loese_aktuator_kanal(NABE, KRANZ, VORLAUF, SEHNE, NACHLAUF,
                                _s_in, _s_in_strich, OMEGA, PSI_B,
                                n_z=N_XI, n_r=N_ETA)


def _loeserlauf(ref, n_blades):
    mesh = build_channel_mesh(
        annular_duct(NABE, KRANZ, VORLAUF + SEHNE + NACHLAUF, n=361),
        N_XI, N_ETA)
    rcu = _s_in(ref.psi[LE])
    m = np.zeros(N_XI)
    m[LE:TE + 1] = (np.arange(LE, TE + 1) - LE) / (TE - LE)
    m[TE + 1:] = 1.0
    swirl = rcu[None, :] * (1.0 - glatte_rampe(m))[:, None]
    erg = run_design(mesh, swirl, np.zeros(mesh.shape), np.zeros(N_ETA),
                     n_blades, OMEGA, Q, le_index=LE, te_index=TE,
                     n_harmonics=1, max_iterations=120, free_vorticity=True)
    assert erg.converged
    df = float(np.max(np.abs(erg.f[LE:TE + 1] - ref.f[LE:TE + 1])))
    dpsi = float(np.max(np.abs(erg.mean.psi - ref.psi))) / PSI_B
    per = float(np.max(np.hypot(erg.periodic.c_xi_bl, erg.periodic.c_eta_bl)))
    return df, dpsi, per


def test_referenz_grenzprofile():
    """Selbstwaechter der Referenz: fern der Schaufel laufen die Felder in
    die voll ausgebildeten 1D-Profile ein (Messwerte 30.08.2026: ~2e-4)."""
    ref = _referenz()
    r = ref.r
    psi_ein = loese_ringkanal(
        r, lambda rr, p: -_s_in(p) * _s_in_strich(p), PSI_B)
    psi_aus = loese_ringkanal(
        r, lambda rr, p: -rr**2 * OMEGA * _s_in_strich(p), PSI_B)
    iz_vor = int(np.argmin(np.abs(ref.z + 0.45)))
    iz_nach = int(np.argmin(np.abs(ref.z - (SEHNE + 0.65))))
    assert float(np.max(np.abs(ref.psi[iz_vor] - psi_ein))) / PSI_B < 2e-3
    assert float(np.max(np.abs(ref.psi[iz_nach] - psi_aus))) / PSI_B < 2e-3


def test_k3_loeser_konvergiert_gegen_den_aktuatorkanal():
    """K3: mit wachsendem B fallen f- und psi-Abstand zum Aktuatorkanal und
    die periodische Geschwindigkeit (Messwerte 30.08.2026, 91x21:
    B=8: df 2.6e-2, dpsi 2.1e-3, c' 0.11; B=32: 3.9e-3, 2.2e-4, 2.2e-2)."""
    ref = _referenz()
    df8, dpsi8, per8 = _loeserlauf(ref, 8)
    df32, dpsi32, per32 = _loeserlauf(ref, 32)

    assert df32 < 0.5 * df8, (df8, df32)
    assert dpsi32 < 0.5 * dpsi8, (dpsi8, dpsi32)
    assert per32 < 0.5 * per8, (per8, per32)
    # Absolutniveau am Diskretisierungsboden dieses Gitterpaars
    assert df32 < 8e-3, df32
    assert dpsi32 < 5e-4, dpsi32
