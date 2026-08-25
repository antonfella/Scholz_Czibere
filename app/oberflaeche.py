"""Entwurfsoberflaeche fuer das inverse Auslegungsverfahren.

Start:  python app/oberflaeche.py

Reines tkinter mit eingebettetem matplotlib -- keine zusaetzlichen Pakete. Der
Rechenkern steht in `kern.py` und weiss nichts von der Oberflaeche; die
Oberflaeche haelt umgekehrt keine Physik.

Bedienung
---------
Links stehen Betriebspunkt und Belastungsparameter, rechts die Bilder. Ein
Entwurf auf grobem Gitter braucht rund anderthalb Sekunden, deshalb laesst sich
die automatische Neuberechnung einschalten: dann wird nach jeder Aenderung neu
gerechnet und man sieht unmittelbar, was ein Parameter bewirkt. Fuer die
Ausgabe an die CFD sollte auf **fein** umgestellt werden.

Die Rechnung laeuft in einem eigenen Faden; die Oberflaeche bleibt bedienbar und
zeigt Fehler als Klartext an, statt zu blockieren oder abzustuerzen.
"""

from __future__ import annotations

import json
import os
import queue
import sys
import threading
import tkinter as tk
import traceback
from tkinter import filedialog, messagebox, ttk

import matplotlib
import numpy as np

matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import (  # noqa: E402
    FigureCanvasTkAgg, NavigationToolbar2Tk,
)
from matplotlib.figure import Figure  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
from kern import (  # noqa: E402
    VORLAGE_STANDARD, Belastung, Betriebspunkt, Drall, Ergebnis, Kanten,
    Meridian, Rechenoptionen, als_rtzt, cfd_paket, entwerfen, schaufelflaechen,
)
from inverse_design.rtzt import write_rtzt  # noqa: E402

# Geprueftes Farbschema: Nabe / Mitte / Kranz, bei normaler Sicht und bei
# Rot-Gruen-Schwaeche unterscheidbar.
FARBE = ["#3b6fd4", "#c8532a", "#00916e"]
INK, INK2, MUTED, GRID = "#1a1a19", "#55554e", "#8a8a80", "#e6e6e0"
FLAECHE = "#fcfcfb"

STATIONEN = [("Nabe", 0.0), ("Mitte", 0.5), ("Kranz", 1.0)]


def _achse(ax, titel="", x="", y=""):
    ax.set_facecolor(FLAECHE)
    if titel:
        ax.set_title(titel, loc="left", fontsize=9.5, fontweight="bold", color=INK, pad=6)
    ax.set_xlabel(x, fontsize=8.5, color=INK2)
    ax.set_ylabel(y, fontsize=8.5, color=INK2)
    ax.tick_params(labelsize=8, colors=INK2)
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
    return ax


class Oberflaeche(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Inverses Auslegungsverfahren — Axialturbine")
        self.geometry("1480x900")
        self.minsize(1180, 720)

        self.ergebnis: Ergebnis | None = None
        self.vorlage_pfad = tk.StringVar(value=os.path.normpath(VORLAGE_STANDARD))
        self.post: queue.Queue = queue.Queue()
        self.rechnet = False
        self._geplant = None

        self._variablen()
        self._aufbau()
        self.after(100, self._posteingang)
        self.rechnen()

    # ------------------------------------------------------------- Variablen
    def _variablen(self):
        bp, bel = Betriebspunkt(), Belastung()
        self.v_bp = {
            "d_a": tk.DoubleVar(value=bp.d_a),
            "nu": tk.DoubleVar(value=bp.nu),
            "n_rpm": tk.DoubleVar(value=bp.n_rpm),
            "h": tk.DoubleVar(value=bp.h),
            "q": tk.DoubleVar(value=bp.q),
            "b": tk.IntVar(value=bp.b),
            "eta_h": tk.DoubleVar(value=bp.eta_h),
        }
        self.v_bel = [tk.DoubleVar(value=float(x)) for x in bel.werte]
        # Meridiankontur (Schicht 0). Voreinstellung "Vorlage" = bisheriger Weg.
        # Die Kugelnabe fehlt bewusst: sie haelt den Spalt bei **verstellter**
        # Schaufel konstant, hier werden feste Axialschaufeln entworfen.
        self.v_mer_form = tk.StringVar(value="Vorlage (zylindrisch)")
        self.v_mer = {
            "nabe_aus": tk.DoubleVar(value=round(bp.r_h, 4)),
            "kranz_aus": tk.DoubleVar(value=round(bp.r_a, 4)),
        }
        # Kantenlage: aus der Vorlage oder aus dem Schaufelspannwinkel
        self.v_kant_quelle = tk.StringVar(value="aus der Vorlage")
        self.v_phi_r = tk.DoubleVar(value=66.5)
        # Spannweitige Drallverteilung. Freiwirbel folgt aus konstanter Arbeit
        # bei drallfreiem Austritt; bei kleiner Nabe ueberlastet er sie.
        self.v_drall = tk.StringVar(value="Freiwirbel  r·c_θ = const")
        self.v_drall_exp = tk.DoubleVar(value=1.0)
        self.v_stufe = tk.StringVar(value="grob")
        self.v_auto = tk.BooleanVar(value=True)
        self.v_ansicht = tk.StringVar(value="Übersicht")
        self.v_status = tk.StringVar(value="bereit")
        self.v_alle = tk.BooleanVar(value=True)
        self.v_nabe = tk.BooleanVar(value=True)

    DRALL_ARTEN = {
        "Freiwirbel  r·c_θ = const": ("freiwirbel", 0.0),
        "c_θ = const über r": ("exponent", 1.0),
        "Exponent frei  r·c_θ ~ rⁿ": ("exponent", None),
    }

    KANT_QUELLEN = {
        "aus der Vorlage": "vorlage",
        "aus Spannwinkel φ_r": "spannwinkel",
    }

    MER_FORMEN = {
        "Vorlage (zylindrisch)": "vorlage",
        "zylindrisch": "zylindrisch",
        "kegelig": "konisch",
    }

    def _lesen(self):
        bp = Betriebspunkt(**{k: v.get() for k, v in self.v_bp.items()})
        bel = Belastung(np.array([v.get() for v in self.v_bel], float))
        form = self.MER_FORMEN[self.v_mer_form.get()]
        mer = Meridian(form=form,
                       nabe_aus=self.v_mer["nabe_aus"].get() if form == "konisch" else None,
                       kranz_aus=self.v_mer["kranz_aus"].get() if form == "konisch" else None)
        kant = Kanten(quelle=self.KANT_QUELLEN[self.v_kant_quelle.get()],
                      phi_r_grad=self.v_phi_r.get())
        art, fest = self.DRALL_ARTEN[self.v_drall.get()]
        dra = Drall(verteilung=art,
                    exponent=self.v_drall_exp.get() if fest is None else fest)
        return bp, bel, Rechenoptionen.stufe(self.v_stufe.get()), mer, kant, dra

    # ----------------------------------------------------------------- Aufbau
    def _aufbau(self):
        s = ttk.Style(self)
        try:
            s.theme_use("vista")
        except tk.TclError:
            pass
        s.configure("Kopf.TLabel", font=("Segoe UI", 10, "bold"))
        s.configure("Wert.TLabel", font=("Consolas", 9))

        links = ttk.Frame(self, padding=(10, 8))
        links.pack(side="left", fill="y")
        rechts = ttk.Frame(self, padding=(4, 8))
        rechts.pack(side="right", fill="both", expand=True)

        self._feld_betriebspunkt(links)
        self._feld_meridian(links)
        self._feld_belastung(links)
        self._feld_rechnung(links)
        self._feld_ergebnis(links)
        self._feld_ausgabe(links)
        self._feld_bilder(rechts)

    def _zeile(self, eltern, zeile, text, var, einheit="", breite=9):
        ttk.Label(eltern, text=text).grid(row=zeile, column=0, sticky="w", pady=1)
        e = ttk.Entry(eltern, textvariable=var, width=breite, justify="right")
        e.grid(row=zeile, column=1, sticky="e", padx=(6, 2))
        e.bind("<Return>", lambda _ev: self.rechnen())
        e.bind("<FocusOut>", lambda _ev: self._vielleicht_auto())
        ttk.Label(eltern, text=einheit, foreground=INK2).grid(row=zeile, column=2, sticky="w")
        return e

    def _feld_betriebspunkt(self, eltern):
        g = ttk.LabelFrame(eltern, text=" Betriebspunkt ", padding=(8, 6))
        g.pack(fill="x", pady=(0, 8))
        for i, (schl, txt, eh) in enumerate((
            ("d_a", "Außendurchmesser D_a", "m"),
            ("nu", "Nabenverhältnis ν", "—"),
            ("n_rpm", "Drehzahl n", "min⁻¹"),
            ("h", "Nettofallhöhe H", "m"),
            ("q", "Volumenstrom Q", "m³/s"),
            ("b", "Schaufelzahl B", "—"),
            ("eta_h", "hydr. Wirkungsgrad η_h", "—"),
        )):
            self._zeile(g, i, txt, self.v_bp[schl], eh)
        self.l_abgeleitet = ttk.Label(g, text="", style="Wert.TLabel", foreground=INK2)
        self.l_abgeleitet.grid(row=8, column=0, columnspan=3, sticky="w", pady=(6, 0))

    def _feld_meridian(self, eltern):
        """Meridiankontur -- Schicht 0 als Eingabe.

        Nur die Formen, die fuer eine **feste** Axialschaufel in Frage kommen.
        Die Kugelnabe der verstellbaren Kaplanschaufel ist in der Bibliothek
        vorhanden, hier aber nicht angeboten: ohne Blattverstellung gibt es
        keinen Schwenkspalt, den sie konstant halten muesste.
        """
        g = ttk.LabelFrame(eltern, text=" Meridiankontur ", padding=(8, 6))
        g.pack(fill="x", pady=(0, 8))
        ttk.Label(g, text="Form").grid(row=0, column=0, sticky="w")
        w = ttk.Combobox(g, textvariable=self.v_mer_form, state="readonly", width=19,
                         values=tuple(self.MER_FORMEN))
        w.grid(row=0, column=1, columnspan=2, sticky="e", padx=(6, 2))
        w.bind("<<ComboboxSelected>>", lambda _ev: self._meridian_gewechselt())

        self.f_konisch = ttk.Frame(g)
        self.f_konisch.grid(row=1, column=0, columnspan=3, sticky="ew", pady=(4, 0))
        self._zeile(self.f_konisch, 0, "Nabenradius Austritt", self.v_mer["nabe_aus"], "m")
        self._zeile(self.f_konisch, 1, "Kranzradius Austritt", self.v_mer["kranz_aus"], "m")

        ttk.Separator(g, orient="horizontal").grid(
            row=2, column=0, columnspan=3, sticky="ew", pady=(6, 5))
        ttk.Label(g, text="Kantenlage").grid(row=3, column=0, sticky="w")
        wk = ttk.Combobox(g, textvariable=self.v_kant_quelle, state="readonly", width=19,
                          values=tuple(self.KANT_QUELLEN))
        wk.grid(row=3, column=1, columnspan=2, sticky="e", padx=(6, 2))
        wk.bind("<<ComboboxSelected>>", lambda _ev: self._meridian_gewechselt())

        self.f_phi = ttk.Frame(g)
        self.f_phi.grid(row=4, column=0, columnspan=3, sticky="ew", pady=(4, 0))
        self._zeile(self.f_phi, 0, "Spannwinkel φ_r", self.v_phi_r, "°")

        self.l_mer = ttk.Label(g, text="", foreground=INK2, font=("Segoe UI", 8),
                               justify="left")
        self.l_mer.grid(row=5, column=0, columnspan=3, sticky="w", pady=(5, 0))
        self._meridian_gewechselt(rechnen=False)

    def _meridian_gewechselt(self, rechnen=True):
        konisch = self.MER_FORMEN[self.v_mer_form.get()] == "konisch"
        if konisch:
            self.f_konisch.grid()
            # sinnvolle Startwerte aus dem aktuellen Betriebspunkt, solange
            # der Nutzer sie nicht selbst angefasst hat
            try:
                bp = Betriebspunkt(**{k: v.get() for k, v in self.v_bp.items()})
                if abs(self.v_mer["kranz_aus"].get()) < 1e-9:
                    self.v_mer["kranz_aus"].set(round(bp.r_a, 4))
                if abs(self.v_mer["nabe_aus"].get()) < 1e-9:
                    self.v_mer["nabe_aus"].set(round(bp.r_h, 4))
            except tk.TclError:
                pass
        else:
            self.f_konisch.grid_remove()
        self.l_mer.configure(text={
            "vorlage": "Nabe und Kranz zylindrisch aus D_a und ν,\n"
                       "Kantenlage aus der Vorlageschaufel.",
            "zylindrisch": "wie Vorlage, aber über den allgemeinen\n"
                           "Konturweg gerechnet.",
            "konisch": "Nabe und Kranz laufen linear auf die\n"
                       "Austrittsradien zu. Kanten folgen der Kontur.",
        }[self.MER_FORMEN[self.v_mer_form.get()]])
        if rechnen:
            self._vielleicht_auto()

    def _feld_belastung(self, eltern):
        g = ttk.LabelFrame(eltern, text=" Belastungsverteilung ", padding=(8, 6))
        g.pack(fill="x", pady=(0, 8))
        for j, kopf in enumerate(("N_C", "N_D", "SLOPE")):
            ttk.Label(g, text=kopf, style="Kopf.TLabel").grid(row=0, column=j + 1, padx=3)
        for i, (name, _) in enumerate(STATIONEN):
            ttk.Label(g, text=name, foreground=FARBE[i]).grid(row=i + 1, column=0, sticky="w")
            for j in range(3):
                e = ttk.Entry(g, textvariable=self.v_bel[3 * i + j], width=7, justify="right")
                e.grid(row=i + 1, column=j + 1, padx=3, pady=1)
                e.bind("<Return>", lambda _ev: self.rechnen())
                e.bind("<FocusOut>", lambda _ev: self._vielleicht_auto())
        ttk.Label(g, text="N_C, N_D = Knickpunkte  ·  SLOPE = Steigung des Mittelteils\n"
                          "0 < N_C < N_D < 1  ·  klein = vorderlastig",
                  foreground=INK2, font=("Segoe UI", 8)).grid(
            row=4, column=0, columnspan=4, sticky="w", pady=(6, 0))

        ttk.Separator(g, orient="horizontal").grid(
            row=5, column=0, columnspan=4, sticky="ew", pady=(7, 5))
        ttk.Label(g, text="Drall über r").grid(row=6, column=0, sticky="w")
        wd = ttk.Combobox(g, textvariable=self.v_drall, state="readonly", width=22,
                          values=tuple(self.DRALL_ARTEN))
        wd.grid(row=6, column=1, columnspan=3, sticky="e", padx=(6, 2))
        wd.bind("<<ComboboxSelected>>", lambda _ev: self._drall_gewechselt())

        self.f_dexp = ttk.Frame(g)
        self.f_dexp.grid(row=7, column=0, columnspan=4, sticky="ew", pady=(4, 0))
        self._zeile(self.f_dexp, 0, "Exponent n", self.v_drall_exp, "—")

        self.l_drall = ttk.Label(g, text="", foreground=INK2, font=("Segoe UI", 8),
                                 justify="left")
        self.l_drall.grid(row=8, column=0, columnspan=4, sticky="w", pady=(5, 0))
        self._drall_gewechselt(rechnen=False)

    def _drall_gewechselt(self, rechnen=True):
        art, fest = self.DRALL_ARTEN[self.v_drall.get()]
        if art == "exponent" and fest is None:
            self.f_dexp.grid()
        else:
            self.f_dexp.grid_remove()
        self.l_drall.configure(text={
            "freiwirbel": ("Folgt aus konstanter Arbeit über den Radius.\n"
                           "Bei kleiner Nabe wird dort c_θ > u — dann ist\n"
                           "die Umlenkung nicht mehr darstellbar."),
            "exponent": ("⚠ Vom Modell nicht gedeckt: veränderliche\n"
                         "Zirkulation lässt freie Wirbel abgehen, die das\n"
                         "Verfahren nicht führt. Diagnose, kein Entwurf."),
        }[art])
        if rechnen:
            self._vielleicht_auto()

    def _feld_rechnung(self, eltern):
        g = ttk.LabelFrame(eltern, text=" Rechnung ", padding=(8, 6))
        g.pack(fill="x", pady=(0, 8))
        ttk.Label(g, text="Gitter").grid(row=0, column=0, sticky="w")
        for j, (n, txt) in enumerate((("grob", "grob ~1 s"), ("mittel", "mittel ~3 s"),
                                      ("fein", "fein ~9 s"))):
            ttk.Radiobutton(g, text=txt, value=n, variable=self.v_stufe,
                            command=self._vielleicht_auto).grid(
                row=j, column=1, sticky="w", padx=(6, 0))
        ttk.Checkbutton(g, text="automatisch neu rechnen", variable=self.v_auto).grid(
            row=3, column=0, columnspan=2, sticky="w", pady=(6, 0))
        self.b_rechnen = ttk.Button(g, text="Rechnen  (F5)", command=self.rechnen)
        self.b_rechnen.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        self.bind("<F5>", lambda _ev: self.rechnen())

    def _feld_ergebnis(self, eltern):
        g = ttk.LabelFrame(eltern, text=" Ergebnis ", padding=(8, 6))
        g.pack(fill="both", expand=True, pady=(0, 8))
        self.t_ergebnis = tk.Text(g, height=13, width=42, font=("Consolas", 9),
                                  relief="flat", background=FLAECHE, wrap="none")
        self.t_ergebnis.pack(fill="both", expand=True)
        self.t_ergebnis.tag_configure("warn", foreground="#c8532a")
        self.t_ergebnis.tag_configure("gut", foreground="#00916e")
        self.t_ergebnis.configure(state="disabled")

    def _feld_ausgabe(self, eltern):
        g = ttk.Frame(eltern)
        g.pack(fill="x")
        ttk.Button(g, text=".rtzt speichern", command=self.speichern_rtzt).pack(
            fill="x", pady=1)
        ttk.Button(g, text="CFD-Paket schreiben", command=self.speichern_paket).pack(
            fill="x", pady=1)
        ttk.Button(g, text="3D im Browser ansehen", command=self.zeige_3d_browser).pack(
            fill="x", pady=1)
        z = ttk.Frame(g)
        z.pack(fill="x", pady=(6, 0))
        ttk.Button(z, text="Parameter laden", command=self.laden_json, width=17).pack(side="left")
        ttk.Button(z, text="sichern", command=self.sichern_json, width=17).pack(side="right")
        ttk.Label(g, textvariable=self.v_status, foreground=INK2,
                  font=("Segoe UI", 8)).pack(anchor="w", pady=(6, 0))

    def _feld_bilder(self, eltern):
        kopf = ttk.Frame(eltern)
        kopf.pack(fill="x")
        ttk.Label(kopf, text="Ansicht").pack(side="left", padx=(6, 6))
        w = ttk.Combobox(kopf, textvariable=self.v_ansicht, state="readonly", width=26,
                         values=("Übersicht", "Meridiankontur", "Schaufel", "3D-Ansicht",
                                 "Belastung und Drall", "Vergleich mit der Vorlage",
                                 "Konvergenz"))
        w.pack(side="left")
        w.bind("<<ComboboxSelected>>", lambda _ev: self._ansicht_gewechselt())

        # Nur fuer die 3D-Ansicht sinnvoll, deshalb ausgeblendet, solange
        # eine andere Ansicht gewaehlt ist
        self.f_3d = ttk.Frame(kopf)
        ttk.Checkbutton(self.f_3d, text="alle Schaufeln", variable=self.v_alle,
                        command=self.zeichnen).pack(side="left", padx=(14, 0))
        ttk.Checkbutton(self.f_3d, text="Nabe", variable=self.v_nabe,
                        command=self.zeichnen).pack(side="left", padx=(10, 0))
        ttk.Label(self.f_3d, text="mit der Maus drehen", foreground=INK2,
                  font=("Segoe UI", 8)).pack(side="left", padx=(14, 0))

        self.fig = Figure(figsize=(9.6, 7.0), dpi=100, facecolor=FLAECHE)
        self.canvas = FigureCanvasTkAgg(self.fig, master=eltern)
        self.canvas.get_tk_widget().pack(fill="both", expand=True, pady=(6, 0))
        leiste = NavigationToolbar2Tk(self.canvas, eltern, pack_toolbar=False)
        leiste.update()
        leiste.pack(fill="x")

    # ------------------------------------------------------------- Rechnung
    def _vielleicht_auto(self):
        if not self.v_auto.get():
            return
        if self._geplant is not None:
            self.after_cancel(self._geplant)
        self._geplant = self.after(350, self.rechnen)

    def rechnen(self):
        self._geplant = None
        if self.rechnet:
            return
        try:
            bp, bel, opt, mer, kant, dra = self._lesen()
        except (tk.TclError, ValueError, KeyError):
            self.v_status.set("Eingabe unvollständig — bitte Zahlen prüfen")
            return
        self.rechnet = True
        self.b_rechnen.configure(state="disabled")
        self.v_status.set("rechnet auf %s Gitter …" % self.v_stufe.get())
        pfad = self.vorlage_pfad.get()

        def arbeit():
            try:
                self.post.put(("fertig", entwerfen(bp, bel, opt, pfad, mer, kant, dra)))
            except Exception as e:  # noqa: BLE001 -- als Klartext an die Oberflaeche
                self.post.put(("fehler", (type(e).__name__, str(e), traceback.format_exc())))

        threading.Thread(target=arbeit, daemon=True).start()

    def _posteingang(self):
        try:
            while True:
                art, nutzlast = self.post.get_nowait()
                self.rechnet = False
                self.b_rechnen.configure(state="normal")
                if art == "fertig":
                    self.ergebnis = nutzlast
                    self.v_status.set("fertig")
                    self._ergebnis_schreiben()
                    self.zeichnen()
                else:
                    name, text, _spur = nutzlast
                    self.v_status.set("%s: %s" % (name, text))
                    self._ergebnis_schreiben(fehler="%s\n\n%s" % (name, text))
        except queue.Empty:
            pass
        self.after(100, self._posteingang)

    def _ergebnis_schreiben(self, fehler=None):
        t = self.t_ergebnis
        t.configure(state="normal")
        t.delete("1.0", "end")
        if fehler is not None:
            t.insert("end", "Rechnung abgebrochen\n\n", "warn")
            t.insert("end", fehler)
            t.configure(state="disabled")
            return
        e = self.ergebnis
        bp, k = e.bp, e.kennzahlen
        self.l_abgeleitet.configure(
            text="ω %.3f s⁻¹   c_m %.2f m/s   n_q %.0f\nr·c̄_θ,ein %.4f m²/s   Sektor %.1f°"
                 % (bp.omega, bp.c_m, bp.n_q, bp.rcu_ein, 360.0 / bp.b))

        t.insert("end", "%-22s %10.1f kW\n" % ("Leistung", k["Leistung [kW]"]))
        t.insert("end", "%-22s %10.0f Nm\n" % ("Moment (Drallbilanz)", k["Moment (Drall) [Nm]"]))
        t.insert("end", "%-22s %10.0f Nm\n" % ("Moment (Druck)", k["Moment (Druck) [Nm]"]))
        abw = k["Abweichung [%]"]
        t.insert("end", "%-22s %10.2f %%\n" % ("  Abweichung", abw),
                 "gut" if abw < 2.0 else "warn")
        t.insert("end", "%-22s %10.1f kPa\n" % ("max |Δp|", k["max |dp| [kPa]"]))
        vmin = k["Versperrung min"]
        t.insert("end", "%-22s %10.3f\n" % ("Versperrung min", vmin),
                 "gut" if vmin > 0.5 else "warn")
        t.insert("end", "%-22s %10.0f\n" % ("n_q", k["n_q"]))

        # Zwei Groessen, die ueber die Darstellbarkeit entscheiden und sonst
        # nirgends sichtbar sind:
        #   c_theta/u an der Nabe -- ueber 1 laeuft die Stroemung der Schaufel
        #     voraus, die Umlenkung geht durch die Achsrichtung. Ab etwa 1,1
        #     bricht die Rechnung ab.
        #   c_z-Spanne -- misst, wie stark eine veraenderliche Drallverteilung
        #     das Meridianfeld verzerrt. Beim Freiwirbel rund 17 %.
        rcu_nabe = float(e.swirl[e.le, 0])
        u_nabe = bp.omega * float(e.mesh.r[e.le, 0])
        verh = rcu_nabe / (u_nabe * float(e.mesh.r[e.le, 0]))
        cz = e.erg.mean.c_z[e.le]
        spanne = 100.0 * (float(cz.max()) / max(float(cz.min()), 1e-9) - 1.0)
        t.insert("end", "%-22s %10.2f\n" % ("c_θ/u an der Nabe", verh),
                 "gut" if verh < 1.0 else "warn")
        t.insert("end", "%-22s %9.0f %%\n" % ("c_z-Spanne über r", spanne),
                 "gut" if spanne < 40.0 else "warn")
        t.insert("end", "\n%-22s %10d\n" % ("Durchläufe", k["Durchlaeufe"]))
        t.insert("end", "%-22s %10s\n" % ("konvergiert", "ja" if k["konvergiert"] else "NEIN"),
                 "gut" if k["konvergiert"] else "warn")
        if e.erg.limiters_active:
            t.insert("end", "\nBegrenzer aktiv:\n", "warn")
            for b in e.erg.limiters_active:
                t.insert("end", "  · %s\n" % b, "warn")

        beta = e.winkel()
        t.insert("end", "\nSchaufelwinkel |β| gegen Meridian\n")
        t.insert("end", "  Station   r [m]    VK     HK\n")
        for name, sp in STATIONEN:
            j = int(round(sp * (e.mesh.shape[1] - 1)))
            t.insert("end", "  %-8s %6.3f  %5.1f  %5.1f\n"
                     % (name, e.mesh.r[0, j], abs(beta[e.le + 2, j]), abs(beta[e.te - 2, j])))
        t.configure(state="disabled")

    # -------------------------------------------------------------- Bilder
    def _ansicht_gewechselt(self):
        if self.v_ansicht.get() == "3D-Ansicht":
            self.f_3d.pack(side="left")
        else:
            self.f_3d.pack_forget()
        self.zeichnen()

    def zeichnen(self):
        self.fig.clear()
        e = self.ergebnis
        if e is None:
            self.canvas.draw_idle()
            return
        # Eine Zeichenroutine gibt True zurueck, wenn sie ihr Layout selbst
        # gesetzt hat. Das betrifft die raeumliche Ansicht und die
        # Schaufelansicht mit ihrem eigenen Gridspec -- in beiden Faellen kaeme
        # tight_layout durcheinander und warnte.
        selbst = {
            "Übersicht": self._b_uebersicht,
            "Meridiankontur": self._b_meridiankontur,
            "Schaufel": self._b_schaufel,
            "3D-Ansicht": self._b_dreid,
            "Belastung und Drall": self._b_belastung,
            "Vergleich mit der Vorlage": self._b_vergleich,
            "Konvergenz": self._b_konvergenz,
        }[self.v_ansicht.get()](e)
        if not selbst:
            self.fig.tight_layout(pad=1.6)
        self.canvas.draw_idle()

    def _stationen(self, e):
        for i, (name, sp) in enumerate(STATIONEN):
            yield i, name, FARBE[i], int(round(sp * (e.mesh.shape[1] - 1)))

    def _mhat(self, e):
        return np.linspace(0.0, 1.0, e.te - e.le + 1)

    def _rand(self, e):
        """Maske ohne Kantenrundung -- dort ist beta eine Kanten-, keine Profilgroesse."""
        mh = self._mhat(e)
        return mh, (mh >= 0.03) & (mh <= 0.97)

    def _meridian(self, ax, e, nur_schaufel=True):
        m = e.mesh
        ax.plot(m.z[:, 0], m.r[:, 0], color=MUTED, lw=1.2)
        ax.plot(m.z[:, -1], m.r[:, -1], color=MUTED, lw=1.2)
        for i in (e.le, e.te):
            ax.plot(m.z[i], m.r[i], color=INK, lw=1.8)
        ax.fill_betweenx(m.r[e.le], m.z[e.le], m.z[e.te], color=FARBE[0], alpha=0.12, lw=0)
        # Grenzen von Hand: mit "equal" wuerde matplotlib sonst den Datenbereich
        # aufblaehen und der Ringraum verschwaende in leerer Flaeche
        rand = 0.28 if nur_schaufel else 0.0
        z0, z1 = (m.z[e.le].min() - rand, m.z[e.te].max() + rand) if nur_schaufel \
            else (m.z.min(), m.z.max())
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(z0, z1)
        ax.set_ylim(m.r.min() - 0.04, m.r.max() + 0.04)

    def _b_uebersicht(self, e):
        self._meridian(_achse(self.fig.add_subplot(221), "① Meridianschnitt",
                              "z  [m]", "r  [m]"), e)

        mh = self._mhat(e)
        ax = _achse(self.fig.add_subplot(222), "② Drall  r·c̄$_θ$", "m̂", "[m²/s]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.swirl[e.le:e.te + 1, j], color=col, lw=2.0, label=name)
        ax.legend(fontsize=8, frameon=False)

        ax = _achse(self.fig.add_subplot(223), "③ Belastung  ∂(r·c̄$_θ$)/∂m̂", "m̂", "[m²/s]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.ext[e.le:e.te + 1, j], color=col, lw=2.0)
        ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))

        beta = e.winkel()
        mh, g = self._rand(e)
        ax = _achse(self.fig.add_subplot(224), "④ Schaufelwinkel |β|", "m̂", "[°]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh[g], np.abs(beta[e.le:e.te + 1, j])[g], color=col, lw=2.0)

    def _b_meridiankontur(self, e):
        """Der ganze Kanal mit dem Rechengitter -- die Vorschau der Schicht 0.

        Die Uebersicht zeigt nur den Schaufelbereich; beim Entwerfen der Kontur
        will man dagegen sehen, wie Vor- und Nachlauf liegen und wie das Gitter
        der Kontur folgt.
        """
        m = e.mesh
        ax = _achse(self.fig.add_subplot(211), "① Meridiankanal mit Rechengitter",
                    "z  [m]", "r  [m]")
        # Gitterlinien ausgeduennt -- bei feinem Gitter waeren es sonst hunderte
        si = max(1, m.shape[0] // 60)
        sj = max(1, m.shape[1] // 12)
        for i in range(0, m.shape[0], si):
            ax.plot(m.z[i], m.r[i], color=GRID, lw=0.6)
        for j in range(0, m.shape[1], sj):
            ax.plot(m.z[:, j], m.r[:, j], color=GRID, lw=0.6)
        ax.plot(m.z[:, 0], m.r[:, 0], color=INK, lw=2.0)
        ax.plot(m.z[:, -1], m.r[:, -1], color=INK, lw=2.0)
        for i, name in ((e.le, "VK"), (e.te, "HK")):
            ax.plot(m.z[i], m.r[i], color=FARBE[0], lw=2.2)
            ax.annotate(name, xy=(m.z[i, -1], m.r[i, -1]), xytext=(0, 6),
                        textcoords="offset points", ha="center",
                        fontsize=8, color=FARBE[0], fontweight="bold")
        ax.fill_betweenx(m.r[e.le], m.z[e.le], m.z[e.te], color=FARBE[0], alpha=0.10, lw=0)
        ax.set_aspect("equal", adjustable="box")
        ax.set_ylim(0.0, m.r.max() * 1.10)

        ax = _achse(self.fig.add_subplot(212), "② Konturradien über der Achse",
                    "z  [m]", "r  [m]")
        ax.plot(m.z[:, 0], m.r[:, 0], color=FARBE[2], lw=2.0, label="Nabe")
        ax.plot(m.z[:, -1], m.r[:, -1], color=FARBE[1], lw=2.0, label="Kranz")
        for i in (e.le, e.te):
            ax.axvline(np.mean(m.z[i]), color=MUTED, lw=0.9, ls=(0, (4, 3)))
        ax.legend(fontsize=8, frameon=False)
        sp = ("Nabe  %.3f → %.3f m      Kranz  %.3f → %.3f m\n"
              "Ringfläche  %.3f → %.3f m²      Kanallänge  %.3f m"
              % (m.r[0, 0], m.r[-1, 0], m.r[0, -1], m.r[-1, -1],
                 np.pi * (m.r[0, -1] ** 2 - m.r[0, 0] ** 2),
                 np.pi * (m.r[-1, -1] ** 2 - m.r[-1, 0] ** 2),
                 float(np.mean(m.z[-1] - m.z[0]))))
        # in den leeren Streifen zwischen Nabe und Kranz, nicht auf die Kurven
        ax.annotate(sp, xy=(0.02, 0.52), xycoords="axes fraction", va="center",
                    fontsize=8, color=INK2, family="Consolas")

    def _b_schaufel(self, e):
        # Die drei Ansichten haben sehr verschiedene Seitenverhaeltnisse; nebeneinander
        # in gleich breiten Feldern bliebe viel leere Flaeche. Der flache
        # Meridianschnitt bekommt deshalb die ganze obere Zeile.
        f, r, z = e.erg.f, e.mesh.r, e.mesh.z
        gs = self.fig.add_gridspec(2, 2, height_ratios=[0.62, 1.0], hspace=0.42, wspace=0.24)
        ax = _achse(self.fig.add_subplot(gs[0, :]), "① Meridianschnitt", "z  [m]", "r  [m]")
        for _, name, col, j in self._stationen(e):
            ax.plot(z[e.le:e.te + 1, j], r[e.le:e.te + 1, j], color=col, lw=1.6)
        self._meridian(ax, e)

        ax = _achse(self.fig.add_subplot(gs[1, 0]), "② Axialprojektion", "x  [m]", "y  [m]")
        ph = np.linspace(0, 2 * np.pi, 240)
        for rad in (r[0, 0], r[0, -1]):
            ax.plot(rad * np.cos(ph), rad * np.sin(ph), color=GRID, lw=1.0)
        for kante in (e.le, e.te):
            ax.plot(r[kante] * np.cos(f[kante]), r[kante] * np.sin(f[kante]),
                    color=MUTED, lw=1.2)
        for _, name, col, j in self._stationen(e):
            th = f[e.le:e.te + 1, j]
            ax.plot(r[e.le:e.te + 1, j] * np.cos(th), r[e.le:e.te + 1, j] * np.sin(th),
                    color=col, lw=2.0)
        x = np.concatenate([r[e.le:e.te + 1] * np.cos(f[e.le:e.te + 1])])
        y = np.concatenate([r[e.le:e.te + 1] * np.sin(f[e.le:e.te + 1])])
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(min(x.min(), 0.0) - 0.1, x.max() + 0.1)
        ax.set_ylim(min(y.min(), 0.0) - 0.1, y.max() + 0.1)

        ax = _achse(self.fig.add_subplot(gs[1, 1]), "③ Abgewickelte Schnitte — die Profile",
                    "Meridianbogenlänge  [m]", "r·(θ−θ$_{VK}$)  [m]")
        for _, name, col, j in self._stationen(e):
            rr = r[e.le:e.te + 1, j]
            zz = z[e.le:e.te + 1, j]
            m = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(rr), np.diff(zz)))])
            u = rr * (f[e.le:e.te + 1, j] - f[e.le, j])
            t = 0.5 * e.t_n[e.le:e.te + 1, j]
            dm, du = np.gradient(m), np.gradient(u)
            L = np.hypot(dm, du)
            nx, ny = -du / L, dm / L
            ax.fill(np.concatenate([m + t * nx, (m - t * nx)[::-1]]),
                    np.concatenate([u + t * ny, (u - t * ny)[::-1]]),
                    color=col, alpha=0.20, lw=0)
            ax.plot(m, u, color=col, lw=1.6, label=name)
        ax.set_aspect("equal", adjustable="box")
        ax.legend(fontsize=8, frameon=False)
        self.fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.08)
        return True

    def _b_dreid(self, e):
        """Das Laufrad raeumlich.

        Druck- und Saugseite werden als **getrennte** Flaechen gezeichnet, nicht
        als eine geschlossene. Grund: mplot3d hat keinen Tiefenpuffer und sortiert
        nur je Flaeche nach mittlerer Tiefe. Bei einer Schaufel von 72 mm Dicke
        auf 1,68 m Durchmesser liegen beide Seiten so dicht beieinander, dass in
        einer gemeinsamen Flaeche die abgewandten Facetten durchschlagen und ein
        Gittermuster erzeugen. Getrennt sortieren sie sauber -- und man erkennt
        nebenbei an der Helligkeit, welche Seite man sieht.

        Vorder- und Hinterkante werden mit je einem schmalen Band geschlossen.
        Offen bleiben Nabe und Kranz; dort ist die Schaufel tatsaechlich
        abgeschnitten.
        """
        bl = schaufelflaechen(e)
        # Bei feinem Gitter waeren es zehntausende Facetten mal Schaufelzahl;
        # fuer die Ansicht reicht deutlich weniger, und sie bleibt drehbar.
        sx = max(1, bl.r.shape[0] // 70)
        sy = max(1, bl.r.shape[1] // 26)
        r, z = bl.r[::sx, ::sy], bl.z[::sx, ::sy]
        tp, ts = bl.theta_pressure[::sx, ::sy], bl.theta_suction[::sx, ::sy]
        # Kantenbaender: zwei Zeilen, von Druck- auf Saugseite
        kanten = [(np.stack([r[i], r[i]]), np.stack([z[i], z[i]]),
                   np.stack([tp[i], ts[i]])) for i in (0, -1)]

        ax = self.fig.add_subplot(111, projection="3d")
        ax.set_facecolor(FLAECHE)
        ax.set_proj_type("ortho")

        # Nabe zuerst, damit die Schaufeln in der Tiefensortierung obenauf
        # liegen. Wichtig: **nur das Schaufelgebiet** plus ein Rand -- mplot3d
        # schneidet Flaechen nicht an den Achsengrenzen ab, der volle Kanal
        # wuerde als langer Zylinder alles verdecken.
        m = e.mesh
        if self.v_nabe.get():
            rand_i = max(2, (e.te - e.le) // 6)
            i0 = max(0, e.le - rand_i)
            i1 = min(m.shape[0] - 1, e.te + rand_i)
            st = max(1, (i1 - i0) // 50)
            ph = np.linspace(0, 2 * np.pi, 97)
            rn, zn = m.r[i0:i1 + 1:st, 0], m.z[i0:i1 + 1:st, 0]
            P, ZN = np.meshgrid(ph, zn)
            RN = np.repeat(rn[:, None], ph.size, axis=1)
            ax.plot_surface(RN * np.cos(P), RN * np.sin(P), ZN, color="#c9c9c0",
                            edgecolor="none", linewidth=0, shade=True,
                            rstride=1, cstride=1, antialiased=False)

        anzahl = e.bp.b if self.v_alle.get() else 1
        stuecke = [(r, z, tp, "#2f5cb0"), (r, z, ts, FARBE[0])] + \
                  [(rk, zk, tk, "#24488c") for rk, zk, tk in kanten]
        for k in range(anzahl):
            d = 2.0 * np.pi * k / e.bp.b
            for rr, zz, tt, farbe in stuecke:
                ax.plot_surface(rr * np.cos(tt + d), rr * np.sin(tt + d), zz,
                                color=farbe, edgecolor="none", linewidth=0, shade=True,
                                rstride=1, cstride=1, antialiased=False)

        # Kranz nur als Ringe -- eine geschlossene Flaeche wuerde alles verdecken
        ph = np.linspace(0, 2 * np.pi, 145)
        for i in (e.le, e.te):
            ra = m.r[i, -1]
            ax.plot(ra * np.cos(ph), ra * np.sin(ph),
                    np.full_like(ph, m.z[i, -1]), color=MUTED, lw=1.0)

        ra = float(m.r.max())
        zl, zh = float(m.z[e.le].min()), float(m.z[e.te].max())
        rand = 0.24 * (zh - zl)
        ax.set_xlim(-ra, ra)
        ax.set_ylim(-ra, ra)
        ax.set_zlim(zl - rand, zh + rand)
        ax.set_box_aspect((2 * ra, 2 * ra, (zh - zl) + 2 * rand))
        ax.view_init(elev=26, azim=-62)
        ax.set_xlabel("x  [m]", fontsize=8.5, color=INK2)
        ax.set_ylabel("y  [m]", fontsize=8.5, color=INK2)
        ax.set_zlabel("z  [m]", fontsize=8.5, color=INK2)
        ax.tick_params(labelsize=7.5, colors=INK2)
        for pane in (ax.xaxis, ax.yaxis, ax.zaxis):
            pane.pane.set_facecolor(FLAECHE)
            pane.pane.set_edgecolor(GRID)
            pane._axinfo["grid"]["color"] = GRID
        ax.set_title("Laufrad %s — %d Schaufeln, D$_a$ %.0f mm"
                     % ("vollständig" if self.v_alle.get() else "eine Schaufel",
                        e.bp.b, 1000 * e.bp.d_a),
                     loc="left", fontsize=10, fontweight="bold", color=INK)
        self.fig.subplots_adjust(left=0.02, right=0.98, top=0.94, bottom=0.04)
        return True

    def _b_belastung(self, e):
        mh = self._mhat(e)
        ax = _achse(self.fig.add_subplot(221), "① Drall  r·c̄$_θ$", "m̂", "[m²/s]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.swirl[e.le:e.te + 1, j], color=col, lw=2.0, label=name)
        ax.axhline(e.bp.rcu_ein, color=MUTED, lw=1.0, ls=(0, (4, 3)))
        ax.legend(fontsize=8, frameon=False)

        ax = _achse(self.fig.add_subplot(222), "② Belastung  ∂(r·c̄$_θ$)/∂m̂", "m̂", "[m²/s]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.ext[e.le:e.te + 1, j], color=col, lw=2.0)
        ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
        ax.annotate("Vorgabe, nicht Ergebnis — null an der Hinterkante (Kutta)",
                    xy=(0.02, 0.95), xycoords="axes fraction", fontsize=8, color=INK2)

        ax = _achse(self.fig.add_subplot(223), "③ Druckdifferenz Δp", "m̂", "[kPa]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.dp[e.le:e.te + 1, j] / 1000.0, color=col, lw=2.0)
        ax.axhline(0, color=MUTED, lw=0.8, ls=(0, (4, 3)))
        ax.annotate("Δp < 0 ist richtig: r·c̄$_θ$ fällt stromab, das Rad nimmt Moment auf.\n"
                    "An der Hinterkante geht Δp gegen null — Kutta-Bedingung.",
                    xy=(0.02, 0.93), xycoords="axes fraction", va="top",
                    fontsize=8, color=INK2)

        ax = _achse(self.fig.add_subplot(224), "④ Versperrungsfaktor B$_f$", "m̂", "[—]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh, e.erg.blockage[e.le:e.te + 1, j], color=col, lw=2.0)
        ax.axhline(1.0, color=MUTED, lw=0.8, ls=(0, (4, 3)))

    def _b_vergleich(self, e):
        """Entwurf gegen die Vorlageschaufel -- beide auf denselben Durchmesser."""
        v, sv = e.vorlage, e.span_vorlage
        beta = e.winkel()
        mh, g = self._rand(e)
        bv = v.blade_angle()

        ax = _achse(self.fig.add_subplot(121), "① Schaufelwinkel |β| gegen Meridian",
                    "m̂", "[°]")
        for _, name, col, j in self._stationen(e):
            ax.plot(mh[g], np.abs(beta[e.le:e.te + 1, j])[g], color=col, lw=2.0, label=name)
        mv = np.linspace(0.0, 1.0, bv.shape[1])
        gv = (mv >= 0.03) & (mv <= 0.97)
        for i, (name, sp) in enumerate(STATIONEN):
            k = int(np.argmin(np.abs(sv - sp)))
            ax.plot(mv[gv], np.abs(bv[k])[gv], color=FARBE[i], lw=1.5, ls=(0, (5, 2.5)))
        ax.legend(fontsize=8, frameon=False, title="ausgezogen: Entwurf\ngestrichelt: Vorlage",
                  title_fontsize=8)

        ax = _achse(self.fig.add_subplot(122), "② Umschlingung an der Hinterkante",
                    "Spannweite  (0 = Nabe)", "[°]")
        ax.plot(e.mesh.eta, np.degrees(e.erg.f[e.te]), color=FARBE[0], lw=2.2,
                label="Entwurf")
        ax.plot(sv, -np.degrees(v.theta[:, -1] - v.theta[:, 0]), color=FARBE[1],
                lw=1.8, ls=(0, (5, 2.5)), label="Vorlage")
        ax.legend(fontsize=8, frameon=False, loc="upper left")
        # Platz unter den Kurven schaffen, damit die Erlaeuterung nichts verdeckt
        u, o = ax.get_ylim()
        ax.set_ylim(u - 0.42 * (o - u), o)
        ax.annotate("Die Vorlage trägt eine empirische Minderumlenkungs-Zugabe,\n"
                    "das Inversverfahren nicht — eine Differenz ist zu erwarten.\n"
                    "Ihr Höcker bei ⅓ Spannweite ist mit drei Stützstellen\n"
                    "grundsätzlich nur begrenzt nachbildbar.",
                    xy=(0.02, 0.015), xycoords="axes fraction", va="bottom",
                    fontsize=8, color=INK2)

    def _b_konvergenz(self, e):
        h = e.erg.history
        it = [r.iteration for r in h]
        ax = _achse(self.fig.add_subplot(121), "① Änderung der Skelettfläche je Durchlauf",
                    "Durchlauf", "Δf  [°]")
        ax.semilogy(it, [r.df_max_deg for r in h], color=FARBE[0], lw=2.0, label="Maximum")
        ax.semilogy(it, [r.df_l2_deg for r in h], color=FARBE[1], lw=2.0, label="Effektivwert")
        ax.legend(fontsize=8, frameon=False)

        ax = _achse(self.fig.add_subplot(122), "② Relaxationsfaktoren", "Durchlauf", "[—]")
        ax.plot(it, [r.relax_f for r in h], color=FARBE[0], lw=2.0, label="f")
        ax.plot(it, [r.relax_c for r in h], color=FARBE[2], lw=2.0, label="periodischer Anteil")
        ax.set_ylim(0, 1.05)
        ax.legend(fontsize=8, frameon=False)
        if e.erg.limiters_active:
            ax.annotate("Begrenzer wirkten bis zuletzt:\n" + "\n".join(
                "· " + b for b in e.erg.limiters_active),
                xy=(0.03, 0.06), xycoords="axes fraction", fontsize=8, color="#c8532a")

    # -------------------------------------------------------------- Ausgabe
    def _bereit(self):
        if self.ergebnis is None:
            messagebox.showinfo("Noch kein Ergebnis", "Bitte zuerst rechnen lassen.")
            return False
        return True

    def speichern_rtzt(self):
        if not self._bereit():
            return
        p = filedialog.asksaveasfilename(defaultextension=".rtzt", initialfile="entwurf.rtzt",
                                         filetypes=[("rtzt-Datei", "*.rtzt")])
        if p:
            write_rtzt(als_rtzt(self.ergebnis), p)
            self.v_status.set("geschrieben: %s" % os.path.basename(p))

    def speichern_paket(self):
        if not self._bereit():
            return
        if self.ergebnis.opt.n_blade < 101:
            if not messagebox.askokcancel(
                    "Grobes Gitter",
                    "Das Ergebnis stammt von einem groben Gitter.\n\n"
                    "Für die CFD sollte auf »fein« umgestellt und neu gerechnet werden.\n"
                    "Trotzdem schreiben?"):
                return
        ordner = filedialog.askdirectory(title="Ordner für das CFD-Paket")
        if ordner:
            dat = cfd_paket(self.ergebnis, ordner)
            self.v_status.set("%d Dateien in %s" % (len(dat), os.path.basename(ordner)))

    def zeige_3d_browser(self):
        """Laufrad als eigenstaendige HTML-Datei schreiben und oeffnen.

        Die eingebaute 3D-Ansicht benutzt mplot3d und hat deshalb keinen
        Tiefenpuffer -- eine grosse Nabe verdeckt dort die Schaufeln, obwohl sie
        davor liegen. Der Browser rechnet mit echtem Tiefentest je Bildpunkt.
        """
        if not self._bereit():
            return
        import tempfile
        import webbrowser

        from webgl import als_html
        try:
            pfad = os.path.join(tempfile.gettempdir(), "laufrad_3d.html")
            als_html(self.ergebnis, pfad, schaufelflaechen, ausduennen=2)
        except Exception as ex:  # noqa: BLE001 -- als Klartext an die Oberflaeche
            messagebox.showerror("3D-Ausgabe fehlgeschlagen",
                                 "%s: %s" % (type(ex).__name__, ex))
            return
        self.v_status.set("3D-Ansicht geöffnet: %s" % os.path.basename(pfad))
        webbrowser.open("file:///" + pfad.replace("\\", "/"))

    def sichern_json(self):
        p = filedialog.asksaveasfilename(defaultextension=".json", initialfile="entwurf.json",
                                         filetypes=[("JSON", "*.json")])
        if not p:
            return
        with open(p, "w", encoding="utf-8") as f:
            json.dump({"betriebspunkt": {k: v.get() for k, v in self.v_bp.items()},
                       "belastung": [v.get() for v in self.v_bel],
                       "meridian": {"form": self.v_mer_form.get(),
                                    **{k: v.get() for k, v in self.v_mer.items()}},
                       "kanten": {"quelle": self.v_kant_quelle.get(),
                                  "phi_r_grad": self.v_phi_r.get()},
                       "drall": {"art": self.v_drall.get(),
                                 "exponent": self.v_drall_exp.get()},
                       "gitter": self.v_stufe.get(),
                       "vorlage": self.vorlage_pfad.get()}, f, indent=2, ensure_ascii=False)
        self.v_status.set("Parameter gesichert")

    def laden_json(self):
        p = filedialog.askopenfilename(filetypes=[("JSON", "*.json")])
        if not p:
            return
        try:
            with open(p, encoding="utf-8") as f:
                d = json.load(f)
            for k, v in d.get("betriebspunkt", {}).items():
                if k in self.v_bp:
                    self.v_bp[k].set(v)
            for i, v in enumerate(d.get("belastung", [])[:9]):
                self.v_bel[i].set(v)
            mer = d.get("meridian", {})
            if mer.get("form") in self.MER_FORMEN:
                self.v_mer_form.set(mer["form"])
            for k, v in self.v_mer.items():
                if k in mer:
                    v.set(mer[k])
            kant = d.get("kanten", {})
            if kant.get("quelle") in self.KANT_QUELLEN:
                self.v_kant_quelle.set(kant["quelle"])
            if "phi_r_grad" in kant:
                self.v_phi_r.set(kant["phi_r_grad"])
            dra = d.get("drall", {})
            if dra.get("art") in self.DRALL_ARTEN:
                self.v_drall.set(dra["art"])
            if "exponent" in dra:
                self.v_drall_exp.set(dra["exponent"])
            self._meridian_gewechselt(rechnen=False)
            self._drall_gewechselt(rechnen=False)
            if d.get("gitter"):
                self.v_stufe.set(d["gitter"])
            if d.get("vorlage"):
                self.vorlage_pfad.set(d["vorlage"])
        except Exception as ex:  # noqa: BLE001
            messagebox.showerror("Laden fehlgeschlagen", str(ex))
            return
        self.rechnen()


if __name__ == "__main__":
    Oberflaeche().mainloop()
