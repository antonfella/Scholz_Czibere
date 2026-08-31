"""Schicht 0 -- Meridiankontur und beschaufeltes Gitter.

Diese Datei fehlte bis zum 15.08.2026 als einzige Schichtpruefung. Sie deckt
zweierlei ab:

* die **Vertraeglichkeit** von :func:`bladed_mesh` mit dem aelteren
  :func:`axial_bladed_mesh` -- der zylindrische Fall muss beide Wege gleich
  beantworten, sonst waere die Verallgemeinerung keine;
* die **Eigenschaften, auf die sich Schicht 4 verlaesst**: feste Kantenindizes,
  radiale Erstreckung trifft Nabe und Kranz, Knoten liegen gleichmaessig auf der
  Bogenlaenge.

Die Zahlenanhalte der Formfamilien stammen aus Nechleba (1957), S. 342; siehe
`Literatur/Kaplan_Auslegung/README.md`.
"""

import numpy as np
import pytest

from inverse_design.channel import (
    MeridionalContour,
    axial_bladed_mesh,
    bladed_mesh,
)

R_HUB, R_SHROUD = 0.378, 0.840
Z0, Z1 = -1.2, 1.6
N_BLADE, N_ETA, N_IN, N_OUT = 41, 15, 21, 31


def _zylinderkontur():
    return MeridionalContour.cylindrical(R_HUB, R_SHROUD, Z0, Z1, n=401)


# ------------------------------------------------------- Vertraeglichkeit

def test_zylinderfall_stimmt_mit_axial_bladed_mesh_ueberein():
    """Auf zylindrischer Kontur muessen beide Erzeuger dasselbe Gitter liefern.

    Das ist die tragende Pruefung dieser Datei: sie belegt, dass `bladed_mesh`
    eine **Verallgemeinerung** ist und kein zweites, abweichendes Verfahren.
    Die ausgelieferte Auslegung MHN-1680 laeuft weiterhin ueber
    `axial_bladed_mesh`, deshalb darf sich dort nichts verschieben.
    """
    z_le, z_te = -0.30, 0.30
    alt, le_a, te_a = axial_bladed_mesh(
        R_HUB, R_SHROUD, np.array([z_le]), np.array([z_te]),
        N_BLADE, N_ETA, inlet_length=z_le - Z0, outlet_length=Z1 - z_te,
        n_xi_inlet=N_IN, n_xi_outlet=N_OUT,
    )
    laenge = Z1 - Z0
    neu, le_n, te_n = bladed_mesh(
        _zylinderkontur(), (z_le - Z0) / laenge, (z_te - Z0) / laenge,
        N_BLADE, N_ETA, N_IN, N_OUT,
    )

    assert (le_a, te_a) == (le_n, te_n)
    assert alt.shape == neu.shape
    # Identitaet gilt seit dem 29.08.2026 im **Schaufelbereich** und an den
    # Gebietsraendern: Vor- und Nachlauf sind in `bladed_mesh` geometrisch
    # gestuft (Befund 2, `Referenz/_vorauslegung/BEFUNDE.md`), waehrend
    # `axial_bladed_mesh` fuer die Bitidentitaet der ausgelieferten Auslegung
    # bei harten linspace-Bloecken bleibt.
    blatt = slice(le_n, te_n + 1)
    assert np.allclose(alt.r[blatt], neu.r[blatt], atol=1e-12)
    assert np.allclose(alt.z[blatt], neu.z[blatt], atol=1e-10)
    assert np.allclose(alt.z[0], neu.z[0], atol=1e-12)
    assert np.allclose(alt.z[-1], neu.z[-1], atol=1e-10)
    assert np.all(np.diff(neu.z[:, 0]) > 0)


def test_metrik_stimmt_im_zylinderfall_im_schaufelinneren_ueberein():
    """Im Schaufelinneren (Stencils beruehren nur Schaufelknoten) exakt gleich."""
    z_le, z_te = -0.30, 0.30
    alt, le, te = axial_bladed_mesh(
        R_HUB, R_SHROUD, np.array([z_le]), np.array([z_te]),
        N_BLADE, N_ETA, inlet_length=z_le - Z0, outlet_length=Z1 - z_te,
        n_xi_inlet=N_IN, n_xi_outlet=N_OUT,
    )
    laenge = Z1 - Z0
    neu, _, _ = bladed_mesh(
        _zylinderkontur(), (z_le - Z0) / laenge, (z_te - Z0) / laenge,
        N_BLADE, N_ETA, N_IN, N_OUT,
    )
    innen = slice(le + 1, te)
    for name in ("alpha", "beta", "gamma", "jacobian"):
        a, n = getattr(alt.metric, name)[innen], getattr(neu.metric, name)[innen]
        assert np.allclose(a, n, rtol=1e-8, atol=1e-8), name


def test_schrittweite_schliesst_an_den_kanten_stetig_an():
    """Der Wächter zu Befund 2: kein Schrittweitensprung an den Zonennaehten.

    Harte linspace-Bloecke erzeugten am Kranz des Reproduzierfalls einen
    Sprung x15, der mit der Schaufelaufloesung waechst; die Metrik am
    Kantenknoten degenerierte (alpha ~30-fach zu klein) und der periodische
    Loeser divergierte bis zum BackflowError. Die gestufte Verteilung haelt
    das Verhaeltnis benachbarter Zellen an beiden Naehten klein -- auch bei
    feiner Schaufel und stark unterschiedlich langen Zonen.
    """
    lef = np.array([0.13, 0.20, 0.29])          # stark gepfeilte Vorderkante
    tef = 0.42
    mesh, le, te = bladed_mesh(_zylinderkontur(), lef, tef, 101, 9, 21, 31)
    for j in (0, 4, 8):
        ds = np.hypot(np.diff(mesh.z[:, j]), np.diff(mesh.r[:, j]))
        for naht in (le, te):
            verh = max(ds[naht] / ds[naht - 1], ds[naht - 1] / ds[naht])
            assert verh < 1.5, f"Sprung {verh:.2f} an xi={naht}, eta={j}"
        # Metrik am Kantenknoten in der Groessenordnung der Schaufelseite
        a = mesh.metric.alpha[:, j]
        assert a[te] > 0.4 * a[te - 1]
        assert a[le] > 0.4 * a[le + 1]


# ------------------------------------------------------------ Kantenlage

def test_kantenindizes_liegen_fest_und_unabhaengig_von_der_spannweite():
    """Der Charakteristikenloeser braucht Vorder- und Hinterkante auf festem Xi."""
    lef = np.array([0.28, 0.32, 0.36])          # gepfeilte Vorderkante
    tef = np.array([0.70, 0.70, 0.70])          # radiale Hinterkante
    mesh, le, te = bladed_mesh(_zylinderkontur(), lef, tef,
                               N_BLADE, N_ETA, N_IN, N_OUT)
    assert le == N_IN - 1
    assert te == le + N_BLADE - 1
    assert mesh.shape == (N_IN + N_BLADE + N_OUT - 2, N_ETA)
    # Die Hinterkante ist radial vorgegeben -> gleiches z ueber die Spannweite
    assert np.ptp(mesh.z[te]) < 1e-12
    # Die Vorderkante ist gepfeilt -> messbar veraenderlich, monoton
    assert np.all(np.diff(mesh.z[le]) > 0)


def test_kantenanteile_werden_eingehalten():
    """LE und TE sitzen auf dem vorgegebenen Bogenlaengenanteil."""
    lef, tef = 0.25, 0.65
    mesh, le, te = bladed_mesh(_zylinderkontur(), lef, tef,
                               N_BLADE, N_ETA, N_IN, N_OUT)
    laenge = Z1 - Z0
    assert np.allclose(mesh.z[le], Z0 + lef * laenge, atol=1e-10)
    assert np.allclose(mesh.z[te], Z0 + tef * laenge, atol=1e-10)


@pytest.mark.parametrize("lef,tef", [(0.6, 0.4), (-0.1, 0.5), (0.2, 1.4), (0.3, 0.3)])
def test_unsinnige_kantenlage_wird_zurueckgewiesen(lef, tef):
    with pytest.raises(ValueError):
        bladed_mesh(_zylinderkontur(), lef, tef, N_BLADE, N_ETA, N_IN, N_OUT)


@pytest.mark.parametrize("n_blade,n_eta,n_in,n_out", [(3, 15, 21, 31), (41, 3, 21, 31),
                                                      (41, 15, 1, 31), (41, 15, 21, 1)])
def test_zu_grobe_knotenzahl_wird_zurueckgewiesen(n_blade, n_eta, n_in, n_out):
    with pytest.raises(ValueError):
        bladed_mesh(_zylinderkontur(), 0.3, 0.6, n_blade, n_eta, n_in, n_out)


# -------------------------------------------------- gekruemmte Konturen

def test_kugelnabe_trifft_ihren_radius():
    """Kaplan-Nabe: der Aequator liegt auf r_hub und ist zugleich das Maximum."""
    zc = 0.0
    k = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1,
                                        z_center=zc, half_angle_deg=45.0, n=2001)
    i = int(np.argmin(np.abs(k.hub_z - zc)))
    assert k.hub_r[i] == pytest.approx(R_HUB, rel=1e-6)
    assert k.hub_r.max() == pytest.approx(R_HUB, rel=1e-6)
    assert np.all(k.hub_r > 0)
    assert np.all(k.shroud_r > k.hub_r)


def test_kugelnabe_ist_knickfrei():
    """Knickfreiheit ueber das **Verfeinerungsverhalten**, nicht ueber eine Schranke.

    Die groesste Steigungsaenderung zwischen Nachbarknoten misst bei einer
    glatten Kurve die Kruemmung: sie faellt proportional zur Schrittweite. Ein
    echter Knick -- etwa bei rein zylindrischer statt ueberblendeter
    Fortsetzung -- bliebe dagegen unter Verfeinerung **stehen**. Genau das
    unterscheidet die beiden Faelle; eine feste Schranke koennte es nicht.
    """
    def max_steigungssprung(n):
        k = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1,
                                            z_center=0.0, half_angle_deg=45.0, n=n)
        return float(np.max(np.abs(np.diff(np.gradient(k.hub_r, k.hub_z)))))

    grob, fein = max_steigungssprung(2001), max_steigungssprung(4001)
    # halbe Schrittweite -> etwa halber Sprung; ein Knick gaebe Verhaeltnis ~1
    assert fein / grob == pytest.approx(0.5, abs=0.08)


def test_kugelnabe_verengt_den_kanal_gegenueber_dem_zylinder():
    """Die Woelbung muss die Ringflaeche am Aequator gerade nicht veraendern,
    stromauf und stromab aber vergroessern -- die Nabe faellt dort ab."""
    zyl = MeridionalContour.cylindrical(R_HUB, R_SHROUD, Z0, Z1, n=2001)
    kug = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1,
                                          z_center=0.0, half_angle_deg=45.0, n=2001)
    assert np.all(kug.hub_r <= zyl.hub_r + 1e-12)
    assert kug.hub_r[0] < zyl.hub_r[0]


def test_gitter_auf_kugelnabe_trifft_die_kontur():
    """Die Randlinien des Gitters muessen auf den vorgegebenen Konturen liegen."""
    k = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1,
                                        z_center=0.0, half_angle_deg=45.0, n=2001)
    mesh, le, te = bladed_mesh(k, 0.35, 0.60, N_BLADE, N_ETA, N_IN, N_OUT)
    # Eta = 0 liegt auf der Nabe, Eta = 1 auf dem Kranz
    r_soll = np.interp(mesh.z[:, 0], k.hub_z, k.hub_r)
    assert np.allclose(mesh.r[:, 0], r_soll, atol=1e-5)
    assert np.allclose(mesh.r[:, -1], R_SHROUD, atol=1e-9)
    assert np.all(np.diff(mesh.r[le], ) > 0)     # radiale Erstreckung monoton


def test_kegelkontur_weitet_sich_auf():
    k = MeridionalContour.conical(0.30, 0.36, 0.84, 0.90, Z0, Z1, n=401)
    mesh, _, _ = bladed_mesh(k, 0.3, 0.6, N_BLADE, N_ETA, N_IN, N_OUT)
    assert mesh.r[0, 0] < mesh.r[-1, 0]          # Nabe waechst stromab
    assert mesh.r[0, -1] < mesh.r[-1, -1]        # Kranz ebenso


def test_knotenabstand_ist_je_zone_gleichmaessig():
    """Innerhalb einer Zone gleiche Bogenlaengenschritte -- auch auf der Kugel."""
    k = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1,
                                        z_center=0.0, half_angle_deg=45.0, n=4001)
    mesh, le, te = bladed_mesh(k, 0.35, 0.60, N_BLADE, N_ETA, N_IN, N_OUT)
    rr, zz = mesh.r[le:te + 1, 0], mesh.z[le:te + 1, 0]
    ds = np.hypot(np.diff(rr), np.diff(zz))
    assert np.ptp(ds) / ds.mean() < 5e-3


# ------------------------------------------------------- Kontur-Objekt

def test_stuetzpunkte_sind_rundreisefest():
    """Formfamilie -> Punkte -> Kontur muss dieselbe Kontur ergeben.

    Das ist die Zusage, auf der die Bedienung beruht: die Familie erzeugt einen
    Vorschlag, der danach als editierbare Punktliste weiterlebt.
    """
    k = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1, n=301)
    hub, shroud = k.as_points()
    zurueck = MeridionalContour.from_points(hub, shroud)
    assert np.allclose(zurueck.hub_r, k.hub_r)
    assert np.allclose(zurueck.hub_z, k.hub_z)
    assert np.allclose(zurueck.shroud_r, k.shroud_r)
    assert np.allclose(zurueck.shroud_z, k.shroud_z)


def test_is_cylindrical_unterscheidet_die_familien():
    assert MeridionalContour.cylindrical(R_HUB, R_SHROUD, Z0, Z1).is_cylindrical()
    assert not MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1).is_cylindrical()
    assert not MeridionalContour.conical(0.30, 0.36, 0.84, 0.84, Z0, Z1).is_cylindrical()


def test_bogenlaenge_des_zylinders_ist_die_baulaenge():
    k = MeridionalContour.cylindrical(R_HUB, R_SHROUD, Z0, Z1)
    lh, ls = k.arclength()
    assert lh == pytest.approx(Z1 - Z0)
    assert ls == pytest.approx(Z1 - Z0)


def test_kugelnabe_ist_laenger_als_der_zylinder():
    """Eine gewoelbte Nabe hat mehr Bogenlaenge als die gerade Strecke."""
    zyl = MeridionalContour.cylindrical(R_HUB, R_SHROUD, Z0, Z1, n=2001)
    kug = MeridionalContour.spherical_hub(R_HUB, R_SHROUD, Z0, Z1, n=2001)
    assert kug.arclength()[0] > zyl.arclength()[0]


@pytest.mark.parametrize("kwargs", [
    dict(r_hub=0.9, r_shroud=0.8),                       # Nabe aussen
    dict(r_hub=0.378, r_shroud=0.84, half_angle_deg=0.0),
    dict(r_hub=0.378, r_shroud=0.84, half_angle_deg=95.0),
])
def test_unsinnige_kugelnabe_wird_zurueckgewiesen(kwargs):
    with pytest.raises(ValueError):
        MeridionalContour.spherical_hub(z_start=Z0, z_end=Z1, **kwargs)


def test_kugelzone_muss_in_den_bereich_passen():
    """Bei zu kurzem Bereich ist die Kugelzone nicht unterbringbar."""
    with pytest.raises(ValueError, match="Kugelzone"):
        MeridionalContour.spherical_hub(R_HUB, R_SHROUD, -0.05, 0.05,
                                        half_angle_deg=80.0)


def test_negative_radien_werden_zurueckgewiesen():
    with pytest.raises(ValueError):
        MeridionalContour(np.array([-0.1, -0.1]), np.array([0.0, 1.0]),
                          np.array([0.8, 0.8]), np.array([0.0, 1.0]))


def test_ungleich_lange_konturfelder_werden_zurueckgewiesen():
    with pytest.raises(ValueError):
        MeridionalContour(np.array([0.3, 0.3, 0.3]), np.array([0.0, 1.0]),
                          np.array([0.8, 0.8]), np.array([0.0, 1.0]))


# --------------------------------------- Randfaelle, die frueher durchrutschten

def test_verschwindender_vorlauf_wird_benannt():
    """lef = 0 laesst die Einlaufzone entarten -- und muss das auch sagen.

    Vorher rutschte der Fall durch die Bereichspruefung und brach erst in
    `build_metric` mit "Gitter entartet" ab; die Ursache stand nicht dabei.
    """
    with pytest.raises(ValueError, match="entartet"):
        bladed_mesh(_zylinderkontur(), 0.0, 0.6, N_BLADE, N_ETA, N_IN, N_OUT)


def test_verschwindender_nachlauf_wird_benannt():
    with pytest.raises(ValueError, match="entartet"):
        bladed_mesh(_zylinderkontur(), 0.3, 1.0, N_BLADE, N_ETA, N_IN, N_OUT)


def test_gepfeilte_kante_auf_gekruemmter_kontur_trifft_die_bogenlaenge():
    """Die Kanten muessen auf dem vorgegebenen Bogenlaengenanteil sitzen --
    auch auf **innerer** Spannweite und gekruemmter Kontur.

    Die uebrigen Pruefungen schauen nur auf Nabe und Kranz. Dort fallen
    Bogenlaengenanteil und Punktindex zusammen, weil `_resample` beide Konturen
    gleichmaessig abtastet; eine Interpolation ueber den Index bliebe deshalb
    unentdeckt. Auf halber Spannweite einer Kegelkontur laufen sie auseinander.
    """
    k = MeridionalContour.conical(0.30, 0.42, 0.84, 0.92, Z0, Z1, n=801)
    lef = np.array([0.28, 0.34, 0.40])          # gepfeilt
    tef = 0.72
    mesh, le, te = bladed_mesh(k, lef, tef, N_BLADE, N_ETA, N_IN, N_OUT)

    for j in (0, N_ETA // 2, N_ETA - 1):
        e = mesh.eta[j]
        r_l, z_l, s = k.span_line(e)
        soll_le = np.interp(np.interp(e, np.linspace(0, 1, lef.size), lef) * s[-1], s, z_l)
        soll_te = np.interp(tef * s[-1], s, z_l)
        assert mesh.z[le, j] == pytest.approx(soll_le, abs=2e-3), f"VK bei eta={e}"
        assert mesh.z[te, j] == pytest.approx(soll_te, abs=2e-3), f"HK bei eta={e}"


def test_span_line_liefert_konsistente_bogenlaenge():
    """`span_line` muss an den Raendern genau Nabe und Kranz zurueckgeben."""
    k = MeridionalContour.conical(0.30, 0.42, 0.84, 0.92, Z0, Z1, n=801)
    r0, z0_, s0 = k.span_line(0.0)
    r1, z1_, s1 = k.span_line(1.0)
    assert r0[0] == pytest.approx(0.30, abs=1e-9)
    assert r0[-1] == pytest.approx(0.42, abs=1e-9)
    assert r1[0] == pytest.approx(0.84, abs=1e-9)
    assert r1[-1] == pytest.approx(0.92, abs=1e-9)
    # die Kegelkontur ist laenger als ihre z-Erstreckung
    assert s0[-1] > (Z1 - Z0)
