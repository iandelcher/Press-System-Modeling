"""
============================================================================
 COPV BLOWDOWN -- ANIMATED SCHEMATIC + LIVE PLOTS
============================================================================
 Pops up a Tkinter window showing, synchronised on one clock:

   * a P&ID-style schematic of the COPV -> tee -> (fuel BB valve, LOX BB
     valve) -> propellant tanks, with solid fill levels that drain in real
     time and P / T / rho metadata printed inside every volume
   * fuel ullage pressure vs time with the deadbands drawn in
   * LOX  ullage pressure vs time with the deadbands drawn in
   * COPV pressure + temperature vs time with the 600 psi floor
   * duty cycle (demand/supply, and rolling valve-open fraction)

 The physics is NOT touched -- this file only imports the simulation,
 replays the logged history, and draws it.

 Usage:
     python blowdown_viz.py            # uses cached run if inputs unchanged
     python blowdown_viz.py --fresh    # force a re-run of the solver
============================================================================
"""

import os
import sys
import hashlib
from time import perf_counter

import numpy as np

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle, FancyBboxPatch, FancyArrow
from matplotlib.lines import Line2D
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

import tkinter as tk
from tkinter import ttk

# ---------------------------------------------------------------------------
# Import the simulation module.  Prefer a patched COPV_blowdown.py (one that
# exposes HISTORY); otherwise fall back to COPV_blowdown_logged.py.
# ---------------------------------------------------------------------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

M = None
for _name in ("COPV_blowdown_logged", "COPV_blowdown"):
    try:
        _mod = __import__(_name)
    except ImportError:
        continue
    if hasattr(_mod, "HISTORY"):
        M = _mod
        break
if M is None:
    raise ImportError(
        "Could not find a blowdown module exposing HISTORY.\n"
        "Put COPV_blowdown_logged.py next to this file."
    )

PSI = M.PSI_TO_PA

# ---------------------------------------------------------------------------
# COLOURS
# ---------------------------------------------------------------------------
C_BG        = "#f4f6f8"
C_INK       = "#1b1f24"
C_GAS       = "#3a7bd5"   # nitrogen in the COPV
C_ULLAGE    = "#c9d6e3"   # nitrogen ullage in the prop tanks
C_RP1       = "#c8791f"   # RP-1
C_LOX       = "#5ec8e8"   # LOX
C_PIPE      = "#7c8894"
C_PIPE_HOT  = "#00c2ff"
C_OPEN      = "#25b05f"
C_SHUT      = "#b03025"
C_SHELL     = "#4a545e"
C_DEAD      = "#1f9e4f"
C_STARVE    = "#e8452c"

MONO = ("Consolas", 9)
MONO_B = ("Consolas", 9, "bold")


# ===========================================================================
# 1.  RUN (or load) THE SIMULATION
# ===========================================================================
def _param_signature():
    """Hash of every input that changes the answer -> used as a cache key."""
    keys = [
        M.SV, M.FUEL_MDOT_REQ, M.LOX_MDOT_REQ, M.P_SET, M.UPPER_DEAD,
        M.LOWER_DEAD, M.BURN_DURATION, M.OD, M.ID, M.V_COPV, M.R, M.P_0,
        M.T_0, M.V_FPROP, M.V_FTANK, M.T_FTANK, M.RHO_RP1, M.FCD, M.F_ORF_D,
        M.V_OPROP, M.V_OTANK, M.T_OTANK, M.RHO_LOX, M.OCD, M.O_ORF_D,
        M.t_step,
    ]
    return hashlib.md5(repr([float(k) for k in keys]).encode()).hexdigest()


def get_history(force_fresh=False):
    cache = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "blowdown_history.npz")
    sig = _param_signature()

    if not force_fresh and os.path.exists(cache):
        try:
            z = np.load(cache, allow_pickle=True)
            if str(z["__sig__"]) == sig:
                print("[viz] loaded cached run (delete blowdown_history.npz "
                      "or pass --fresh to re-solve)")
                return {k: z[k] for k in z.files if k != "__sig__"}
        except Exception as exc:                       # corrupt / old cache
            print("[viz] cache unusable (%s), re-running" % exc)

    print("[viz] running blowdown solver, this takes a moment ...")
    M.blowdown()
    hist = dict(M.HISTORY)
    try:
        np.savez_compressed(cache, __sig__=sig,
                            **{k: np.asarray(v) for k, v in hist.items()})
    except Exception as exc:
        print("[viz] could not write cache: %s" % exc)
    return hist


# ===========================================================================
# 2.  THE WINDOW
# ===========================================================================
class BlowdownViewer:

    FRAME_MS = 33                       # ~30 fps

    def __init__(self, root, H):
        self.root = root
        self.H = H
        self.N = len(H["t"])
        self.t = H["t"]
        self.dt = float(self.t[1] - self.t[0]) if self.N > 1 else M.t_step

        self.idx = 0
        self._wall0 = perf_counter()
        self._sim0 = 0.0
        self.playing = False
        self.speed = 1.0
        self._slider_lock = False
        self._dash_phase = 0.0

        root.title("COPV Blowdown -- Live Schematic & Telemetry")
        root.configure(bg=C_BG)

        self._precompute()
        self._build_header()
        self._build_controls()   # before the figure: reserves the bottom strip
        self._build_figure()
        self._draw_static()
        self.update_frame(0)

    # ------------------------------------------------------------------ #
    # derived series
    # ------------------------------------------------------------------ #
    def _precompute(self):
        H = self.H
        # pressure-hold demand is optional (older runs / older sim module)
        def _has(k):
            return k in H and len(np.atleast_1d(H[k])) == self.N
        self.has_pc = _has("f_demand_pc")
        self.has_pc_o = _has("o_demand_pc")
        with np.errstate(divide="ignore", invalid="ignore"):
            self.f_duty = 100.0 * H["f_demand"] / H["f_supply"]
            self.o_duty = 100.0 * H["o_demand"] / H["o_supply"]
            self.f_duty_pc = (100.0 * H["f_demand_pc"] / H["f_supply"]
                              if self.has_pc else self.f_duty)
            self.o_duty_pc = (100.0 * H["o_demand_pc"] / H["o_supply"]
                              if self.has_pc_o else self.o_duty)
        # collapse factor: read straight off the sim module, LOX side only
        self.CF = float(getattr(M, "CF_LOX", 1.0))
        self.o_duty_cf = self.CF * self.o_duty_pc

        for a in ("f_duty", "o_duty", "f_duty_pc", "o_duty_pc", "o_duty_cf"):
            setattr(self, a, np.nan_to_num(getattr(self, a), nan=0.0,
                                           posinf=0.0, neginf=0.0))

        # The instantaneous duty swings hard within every bang-bang cycle,
        # because dT/dt flips sign each time a slug of gas arrives.  For
        # sizing, the cycle-averaged value is the meaningful one, so the
        # plotted curves are a 1 s rolling mean of the raw series.
        for a in ("f_duty_pc", "o_duty_pc", "o_duty_cf"):
            setattr(self, a, self._smooth(getattr(self, a), 2.0))

        # first sustained crossing of 100%, using the sim's own starve dwell
        hold = float(getattr(M, "STARVE_TIME_LIMIT", 0.2))
        self.t_starve_ideal_o = self._first_cross(self.o_duty_pc, hold)
        self.t_starve_cons_o = self._first_cross(self.o_duty_cf, hold)
        self.t_starve_ideal_f = self._first_cross(self.f_duty_pc, hold)

        self.m_copv0 = float(H["copv_m"][0])

    def _smooth(self, y, seconds):
        w = max(1, int(round(seconds / self.dt)))
        w += (w + 1) % 2                       # force odd
        if w < 3:
            return y
        pad = w // 2
        k = np.ones(w) / w
        return np.convolve(np.pad(y, (pad, pad), mode="edge"), k, mode="valid")

    BLANK_S = 2.0        # ignore the startup pressurization transient

    def _first_cross(self, d, hold):
        """First time d stays above 100% for `hold` seconds.

        The startup pressurization transient is blanked, EXCEPT when the
        curve is over 100% for essentially all of that window -- that means
        there was never any margin, and 0.0 is returned to say so.
        """
        n = max(1, int(round(hold / self.dt)))
        b = max(1, int(round(self.BLANK_S / self.dt)))
        if np.mean(d[:b] > 100.0) > 0.9:
            return 0.0
        run = np.convolve((d > 100.0).astype(int), np.ones(n), mode="valid")
        hit = np.flatnonzero(run >= n)
        hit = hit[hit >= b]
        return float(self.t[hit[0]]) if hit.size else None

    # ------------------------------------------------------------------ #
    # header: initial conditions & mass flow rates
    # ------------------------------------------------------------------ #
    def _build_header(self):
        bar = tk.Frame(self.root, bg="#e8edf2", bd=1, relief="solid")
        bar.pack(side="top", fill="x", padx=6, pady=(6, 3))

        cols = [
            ("COPV  (initial conditions)", [
                ("Working fluid",   "Nitrogen (HEOS)"),
                ("Volume",          "%.1f L" % (M.V_COPV * 1000)),
                ("Pressure  P0",    "%.0f psi  (%.2f MPa)" % (M.P_0 / PSI, M.P_0 / 1e6)),
                ("Temperature T0",  "%.1f K" % M.T_0),
                ("Density  rho0",   "%.2f kg/m^3" % M.RHO_PRESS),
                ("Gas mass  m0",    "%.3f kg" % M.M_0_COPV),
                ("gamma_0",         "%.3f" % M.GAMMA_0),
                ("Process",         "isentropic, s = %.1f J/kg-K" % M.S_CONSTANT),
            ]),
            ("FUEL TANK  (RP-1)", [
                ("MASS FLOW  m_dot", "%.3f kg/s" % M.FUEL_MDOT_REQ),
                ("Volumetric V_dot", "%.3f L/s" % (M.VDOT_F * 1000)),
                ("Propellant rho",   "%.0f kg/m^3" % M.RHO_RP1),
                ("Tank volume",      "%.2f L" % (M.V_FTANK * 1000)),
                ("Propellant load",  "%.2f L  (90%%)" % (M.V_FPROP * 1000)),
                ("Initial ullage",   "%.2f L" % (M.V_FULL * 1000)),
                ("Ullage T0",        "%.1f K" % M.T_FTANK),
                ("Orifice",          "%.3f in dia, Cd %.2f" % (M.F_ORF_D * 39.37, M.FCD)),
            ]),
            ("LOX TANK", [
                ("MASS FLOW  m_dot", "%.3f kg/s" % M.LOX_MDOT_REQ),
                ("Volumetric V_dot", "%.3f L/s" % (M.VDOT_LOX * 1000)),
                ("Propellant rho",   "%.0f kg/m^3" % M.RHO_LOX),
                ("Tank volume",      "%.2f L" % (M.V_OTANK * 1000)),
                ("Propellant load",  "%.2f L  (90%%)" % (M.V_OPROP * 1000)),
                ("Initial ullage",   "%.2f L" % (M.V_OULL * 1000)),
                ("Ullage T",         "%.1f K  (held const)" % M.T_OTANK),
                ("Orifice",          "%.3f in dia, Cd %.2f" % (M.O_ORF_D * 39.37, M.OCD)),
            ]),
            ("CONTROL / RUN", [
                ("Set pressure",     "%.0f psi" % (M.P_SET / PSI)),
                ("Deadband",         "-%.0f / +%.0f psi" % (M.LOWER_DEAD / PSI,
                                                            M.UPPER_DEAD / PSI)),
                ("Valve signal lag", "0.075 s"),
                ("Burn duration",    "%.0f s" % M.BURN_DURATION),
                ("Solver timestep",  "%.3f s" % M.t_step),
                ("Switch valve",     "ENABLED" if M.SV else "disabled"),
                ("Switch line",      "%.3f in ID" % (M.ID * 39.37)),
                ("Sim length",       "%d steps, %.2f s" % (self.N, self.t[-1])),
            ]),
        ]

        for c, (title, rows) in enumerate(cols):
            frm = tk.Frame(bar, bg="#e8edf2")
            frm.grid(row=0, column=c, sticky="nw", padx=10, pady=6)
            tk.Label(frm, text=title, bg="#e8edf2", fg=C_INK,
                     font=("Consolas", 9, "bold")).grid(row=0, column=0,
                                                        columnspan=2, sticky="w")
            for r, (k, v) in enumerate(rows, start=1):
                bold = k.isupper() or k.startswith("MASS")
                tk.Label(frm, text=k, bg="#e8edf2", fg="#54606c",
                         font=MONO).grid(row=r, column=0, sticky="w")
                tk.Label(frm, text="  " + v, bg="#e8edf2",
                         fg=("#0b6ec4" if bold else C_INK),
                         font=(MONO_B if bold else MONO)).grid(row=r, column=1,
                                                               sticky="w")
            bar.grid_columnconfigure(c, weight=1)

    # ------------------------------------------------------------------ #
    # figure
    # ------------------------------------------------------------------ #
    def _build_figure(self):
        self.fig = Figure(figsize=(17.0, 8.2), dpi=100, facecolor=C_BG)
        gs = self.fig.add_gridspec(
            2, 3, width_ratios=[1.22, 1.0, 1.0], height_ratios=[1, 1],
            left=0.012, right=0.965, top=0.955, bottom=0.075,
            wspace=0.30, hspace=0.30)

        self.ax_s = self.fig.add_subplot(gs[:, 0])
        self.ax_f = self.fig.add_subplot(gs[0, 1])
        self.ax_o = self.fig.add_subplot(gs[1, 1])
        self.ax_c = self.fig.add_subplot(gs[0, 2])
        self.ax_d = self.fig.add_subplot(gs[1, 2])

        self.canvas = FigureCanvasTkAgg(self.fig, master=self.root)
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True,
                                         padx=6)

    # ------------------------------------------------------------------ #
    # controls
    # ------------------------------------------------------------------ #
    def _build_controls(self):
        bar = tk.Frame(self.root, bg=C_BG)
        bar.pack(side="bottom", fill="x", padx=10, pady=(2, 8))

        self.btn_play = tk.Button(bar, text="> PLAY", width=10,
                                  font=("Consolas", 10, "bold"),
                                  command=self.toggle_play)
        self.btn_play.pack(side="left")

        tk.Button(bar, text="|<< Reset", width=9, font=MONO,
                  command=self.reset).pack(side="left", padx=(6, 14))

        tk.Label(bar, text="Speed", bg=C_BG, font=MONO).pack(side="left")
        self.cmb = ttk.Combobox(bar, width=6, state="readonly", font=MONO,
                                values=["0.25x", "0.5x", "1x", "2x", "5x",
                                        "10x", "25x"])
        self.cmb.set("1x")
        self.cmb.bind("<<ComboboxSelected>>", self._speed_changed)
        self.cmb.pack(side="left", padx=(4, 16))

        self.lbl_t = tk.Label(bar, text="t = 0.000 s", bg=C_BG,
                              font=("Consolas", 11, "bold"), fg="#0b6ec4",
                              width=16, anchor="w")
        self.lbl_t.pack(side="left")

        self.slider = tk.Scale(bar, from_=0, to=self.N - 1, orient="horizontal",
                               showvalue=False, bg=C_BG, highlightthickness=0,
                               troughcolor="#dbe2e9", command=self._slider_moved)
        self.slider.pack(side="left", fill="x", expand=True, padx=8)

        self.root.bind("<space>", lambda e: self.toggle_play())
        self.root.bind("<Left>",  lambda e: self.step(-int(1 / self.dt)))
        self.root.bind("<Right>", lambda e: self.step(int(1 / self.dt)))

    # ------------------------------------------------------------------ #
    # static artwork
    # ------------------------------------------------------------------ #
    def _draw_static(self):
        self._draw_schematic()
        self._draw_plots()
        self.canvas.draw()

    # ---------------- schematic ---------------- #
    def _draw_schematic(self):
        ax = self.ax_s
        ax.set_xlim(0, 100)
        ax.set_ylim(-9, 131)
        ax.axis("off")
        ax.set_facecolor(C_BG)

        # ---- geometry -------------------------------------------------
        # COPV
        self.cx0, self.cy0, self.cw, self.ch = 31, 88, 36, 32
        # prop tanks
        self.fx0, self.fy0, self.tw, self.th = 4, 10, 32, 41
        self.ox0, self.oy0 = 64, 10
        y_tee = 80
        x_fl, x_ol = 20, 80
        y_vtop, y_vbot = 72, 64

        def pipe(xs, ys, **kw):
            ln = Line2D(xs, ys, lw=3.4, color=C_PIPE, solid_capstyle="round",
                        zorder=2, **kw)
            ax.add_line(ln)
            return ln

        # trunk : COPV outlet -> tee
        self.pipe_trunk = pipe([49, 49], [self.cy0, y_tee])
        self.pipe_tee_f = pipe([49, x_fl, x_fl], [y_tee, y_tee, y_vtop])
        self.pipe_tee_o = pipe([49, x_ol, x_ol], [y_tee, y_tee, y_vtop])
        self.pipe_f_dn = pipe([x_fl, x_fl], [y_vbot, self.fy0 + self.th])
        self.pipe_o_dn = pipe([x_ol, x_ol], [y_vbot, self.oy0 + self.th])

        # tee node dot
        ax.plot([49], [y_tee], "o", ms=7, color=C_SHELL, zorder=3)

        # ---- COPV vessel ---------------------------------------------
        self.copv_fill = Rectangle((self.cx0, self.cy0), self.cw, self.ch,
                                   fc=C_GAS, ec="none", zorder=1.5)
        ax.add_patch(self.copv_fill)
        ax.add_patch(FancyBboxPatch((self.cx0, self.cy0), self.cw, self.ch,
                                    boxstyle="round,pad=0,rounding_size=3",
                                    fc="none", ec=C_SHELL, lw=2.6, zorder=4))
        ax.text(self.cx0 + self.cw / 2, self.cy0 + self.ch + 4.6, "COPV",
                ha="center", va="bottom", fontsize=13, fontweight="bold",
                color=C_INK)
        ax.text(self.cx0 + self.cw / 2, self.cy0 + self.ch + 1.4,
                "Nitrogen  |  %.0f L  |  %.0f psi / %.0f K initial"
                % (M.V_COPV * 1000, M.P_0 / PSI, M.T_0),
                ha="center", va="bottom", fontsize=7.5, color="#5b6773")

        self.txt_copv = ax.text(
            self.cx0 + self.cw / 2, self.cy0 + self.ch * 0.62, "",
            ha="center", va="center", fontsize=8.2, family="monospace",
            zorder=6, bbox=dict(boxstyle="round,pad=0.40", fc="white",
                                ec="#9aa7b4", alpha=0.93))
        self.txt_copv_m = ax.text(
            self.cx0 + self.cw / 2, self.cy0 + 3.4, "", ha="center",
            va="center", fontsize=7.6, family="monospace", color="white",
            fontweight="bold", zorder=6,
            bbox=dict(boxstyle="round,pad=0.24", fc="#16324f", ec="none",
                      alpha=0.72))

        # ---- bang-bang valves ----------------------------------------
        def valve(xc):
            box = FancyBboxPatch((xc - 7, y_vbot), 14, y_vtop - y_vbot,
                                 boxstyle="round,pad=0,rounding_size=1.5",
                                 fc=C_SHUT, ec=C_SHELL, lw=2.0, zorder=5)
            ax.add_patch(box)
            return box

        self.f_valve_box = valve(x_fl)
        self.o_valve_box = valve(x_ol)
        ax.text(x_fl, y_vtop + 1.2, "FUEL BANG-BANG", ha="center", va="bottom",
                fontsize=8, fontweight="bold", color=C_INK)
        ax.text(x_ol, y_vtop + 1.2, "LOX BANG-BANG", ha="center", va="bottom",
                fontsize=8, fontweight="bold", color=C_INK)
        self.txt_fvalve = ax.text(x_fl, y_vbot + 4.0, "", ha="center",
                                  va="center", fontsize=8, fontweight="bold",
                                  color="white", zorder=6, family="monospace")
        self.txt_ovalve = ax.text(x_ol, y_vbot + 4.0, "", ha="center",
                                  va="center", fontsize=8, fontweight="bold",
                                  color="white", zorder=6, family="monospace")
        # actuation counters sit inboard of each valve, clear of the tank titles
        self.txt_facts = ax.text(x_fl + 9.5, y_vbot + 4.0, "", ha="left",
                                 va="center", fontsize=7.2, color="#5b6773",
                                 family="monospace")
        self.txt_oacts = ax.text(x_ol - 9.5, y_vbot + 4.0, "", ha="right",
                                 va="center", fontsize=7.2, color="#5b6773",
                                 family="monospace")

        # ---- propellant tanks ----------------------------------------
        def tank(x0, y0, label, sub, liq_color, lvl_fc):
            # ullage (drawn full height, liquid painted over it)
            ull = Rectangle((x0, y0), self.tw, self.th, fc=C_ULLAGE, ec="none",
                            zorder=1.4)
            liq = Rectangle((x0, y0), self.tw, self.th, fc=liq_color, ec="none",
                            zorder=1.5)
            ax.add_patch(ull)
            ax.add_patch(liq)
            ax.add_patch(FancyBboxPatch((x0, y0), self.tw, self.th,
                                        boxstyle="round,pad=0,rounding_size=2.5",
                                        fc="none", ec=C_SHELL, lw=2.6, zorder=4))
            ax.text(x0 + self.tw / 2, y0 + self.th + 4.4, label, ha="center",
                    va="bottom", fontsize=11.5, fontweight="bold", color=C_INK)
            ax.text(x0 + self.tw / 2, y0 + self.th + 1.4, sub, ha="center",
                    va="bottom", fontsize=7.5, color="#5b6773")
            meta = ax.text(x0 + self.tw / 2, y0 + self.th - 8.0, "",
                           ha="center", va="center", fontsize=8.2,
                           family="monospace", zorder=6,
                           bbox=dict(boxstyle="round,pad=0.40", fc="white",
                                     ec="#9aa7b4", alpha=0.93))
            lvl = ax.text(x0 + self.tw / 2, y0 + 3.4, "", ha="center",
                          va="center", fontsize=7.8, family="monospace",
                          color="white", fontweight="bold", zorder=6,
                          bbox=dict(boxstyle="round,pad=0.24", fc=lvl_fc,
                                    ec="none", alpha=0.75))
            return ull, liq, meta, lvl

        (_, self.f_liq, self.txt_f, self.txt_flvl) = tank(
            self.fx0, self.fy0, "FUEL TANK",
            "RP-1  |  %.1f L of %.1f L" % (M.V_FPROP * 1000, M.V_FTANK * 1000),
            C_RP1, "#553108")
        (_, self.o_liq, self.txt_o, self.txt_olvl) = tank(
            self.ox0, self.oy0, "LOX TANK",
            "LOX  |  %.1f L of %.1f L" % (M.V_OPROP * 1000, M.V_OTANK * 1000),
            C_LOX, "#0d3b4c")

        # ---- engine-side mass flow arrows ----------------------------
        for x0, mdot, vdot, col, name in (
                (self.fx0, M.FUEL_MDOT_REQ, M.VDOT_F, C_RP1, "RP-1"),
                (self.ox0, M.LOX_MDOT_REQ, M.VDOT_LOX, C_LOX, "LOX")):
            xc = x0 + self.tw / 2
            ax.add_patch(FancyArrow(xc, self.fy0 - 0.6, 0, -6.5, width=1.5,
                                    head_width=4.6, head_length=2.8,
                                    length_includes_head=True, fc=col,
                                    ec=C_SHELL, lw=0.8, zorder=3))
            ax.text(xc, self.fy0 - 8.4,
                    "TO ENGINE\nm_dot = %.3f kg/s\n(%.3f L/s %s)"
                    % (mdot, vdot * 1000, name),
                    ha="center", va="top", fontsize=8, fontweight="bold",
                    color=C_INK, family="monospace")

        # ---- run clock ------------------------------------------------
        self.txt_clock = ax.text(1, 130, "", ha="left", va="top", fontsize=12,
                                 fontweight="bold", color="#0b6ec4",
                                 family="monospace")
        self.txt_flag = ax.text(99, 130, "", ha="right", va="top", fontsize=9,
                                fontweight="bold", color=C_STARVE,
                                family="monospace")

    # ---------------- plots ---------------- #
    def _style(self, ax, title, ylab, xlab=False):
        ax.set_title(title, fontsize=10, fontweight="bold", color=C_INK, pad=6)
        ax.set_ylabel(ylab, fontsize=8.5)
        if xlab:
            ax.set_xlabel("Time (s)", fontsize=8.5)
        ax.grid(True, which="both", ls=":", alpha=0.45)
        ax.tick_params(labelsize=8)
        ax.set_facecolor("white")
        ax.set_xlim(0, self.t[-1] * 1.02)

    def _pressure_panel(self, ax, y, color, title, starve_times, marks=()):
        t = self.t
        ax.plot(t, y, color=color, lw=1.0, alpha=0.20)
        prog, = ax.plot([], [], color=color, lw=1.7, zorder=4)
        dot, = ax.plot([], [], "o", ms=6, mfc=color, mec="white", mew=1.2,
                       zorder=6)

        up = (M.P_SET + M.UPPER_DEAD) / PSI
        lo = (M.P_SET - M.LOWER_DEAD) / PSI
        ax.axhspan(lo, up, color=C_DEAD, alpha=0.10, zorder=0)
        ax.axhline(up, color=C_DEAD, ls="--", lw=1.1,
                   label="Deadband +%.0f psi" % (M.UPPER_DEAD / PSI))
        ax.axhline(lo, color=C_DEAD, ls="--", lw=1.1,
                   label="Deadband -%.0f psi" % (M.LOWER_DEAD / PSI))
        ax.axhline(M.P_SET / PSI, color="black", ls=":", lw=1.0, alpha=0.55,
                   label="Set %.0f psi" % (M.P_SET / PSI))

        for i, st in enumerate(starve_times):
            ax.axvline(st, color="orange", ls="--", lw=1.1,
                       label="Sim starvation flag" if i == 0 else None)

        # duty-cycle crossings: ideal, and collapse-factor corrected
        for tm, col, lab in marks:
            if tm is None:
                continue
            txt = ("%s: no margin at any point" % lab if tm == 0.0
                   else "%s (%.1f s)" % (lab, tm))
            ax.axvline(tm, color=col, ls="--", lw=1.3, zorder=5, label=txt)

        cur = ax.axvline(0, color="#333", lw=1.0, alpha=0.75, zorder=5)

        pad = max(2.0, 0.10 * (np.nanmax(y) - np.nanmin(y)))
        ax.set_ylim(min(np.nanmin(y), lo) - pad, max(np.nanmax(y), up) + pad)
        self._style(ax, title, "Pressure (psi)", xlab=True)
        ax.legend(fontsize=6.8, loc="lower left", ncol=2, framealpha=0.9)
        return prog, dot, cur

    def _draw_plots(self):
        H, t = self.H, self.t

        # -- fuel & lox ullage pressure --
        self.f_prog, self.f_dot, self.f_cur = self._pressure_panel(
            self.ax_f, H["f_P"], "#1f5fd0", "Fuel Ullage Pressure",
            H.get("f_starve_times", []),
            marks=[(self.t_starve_ideal_f, "#5b1fd0", "Ideal starvation")])
        self.o_prog, self.o_dot, self.o_cur = self._pressure_panel(
            self.ax_o, H["o_P"], "#d02020", "LOX Ullage Pressure",
            H.get("o_starve_times", []),
            marks=[(self.t_starve_ideal_o, "#5b1fd0", "Ideal starvation"),
                   (self.t_starve_cons_o, "#8b1a1a",
                    "Conservative CF %.1f" % self.CF)])

        # -- COPV P & T --
        ax = self.ax_c
        ax.plot(t, H["copv_P"], color="#1f5fd0", lw=1.0, alpha=0.20)
        self.c_prog, = ax.plot([], [], color="#1f5fd0", lw=1.7, zorder=4)
        self.c_dot, = ax.plot([], [], "o", ms=6, mfc="#1f5fd0", mec="white",
                              mew=1.2, zorder=6)
        ax.axhline(600, color=C_STARVE, ls="--", lw=1.2,
                   label="600 psi RCS/pneumatics floor")
        self._style(ax, "COPV Pressure & Temperature", "Pressure (psi)",
                    xlab=True)
        ax.set_ylabel("Pressure (psi)", color="#1f5fd0", fontsize=8.5)
        ax.tick_params(axis="y", labelcolor="#1f5fd0")

        axt = ax.twinx()
        axt.plot(t, H["copv_T"], color="#e08a1e", lw=1.0, alpha=0.20)
        self.cT_prog, = axt.plot([], [], color="#e08a1e", lw=1.7, zorder=4)
        self.cT_dot, = axt.plot([], [], "o", ms=6, mfc="#e08a1e", mec="white",
                                mew=1.2, zorder=6)
        axt.set_ylabel("Temperature (K)", color="#e08a1e", fontsize=8.5)
        axt.tick_params(axis="y", labelcolor="#e08a1e", labelsize=8)
        span = max(1.0, H["copv_T"].max() - H["copv_T"].min())
        axt.set_ylim(H["copv_T"].min() - 0.12 * span,
                     H["copv_T"].max() + 0.12 * span)
        self.c_cur = ax.axvline(0, color="#333", lw=1.0, alpha=0.75, zorder=5)
        h1, l1 = ax.get_legend_handles_labels()
        ax.legend(h1 + [Line2D([], [], color="#1f5fd0"),
                        Line2D([], [], color="#e08a1e")],
                  l1 + ["COPV pressure", "COPV temperature"],
                  fontsize=6.8, loc="lower left", framealpha=0.9)

        # -- duty cycle --
        ax = self.ax_d
        for y, c in ((self.f_duty_pc, "#1f5fd0"),
                     (self.o_duty_pc, "#d02020"),
                     (self.o_duty_cf, "#8b1a1a")):
            ax.plot(t, y, color=c, lw=0.8, alpha=0.16)

        self.d_fpc, = ax.plot([], [], color="#1f5fd0", lw=1.2, zorder=4,
                              label="Fuel  ideal")
        self.d_opc, = ax.plot([], [], color="#d02020", lw=1.2, zorder=4,
                              label="LOX   ideal")
        self.d_ocf, = ax.plot([], [], color="#8b1a1a", lw=1.4, zorder=5,
                              label="LOX   conservative (CF %.1f)" % self.CF)
        ax.axhline(100, color="black", ls=":", lw=1.1, alpha=0.6)
        ax.axhspan(100, 400, color=C_STARVE, alpha=0.07, zorder=0)
        top = min(260.0, max(130.0, 1.15 * float(np.nanmax(np.concatenate(
            [self.f_duty_pc, self.o_duty_pc, self.o_duty_cf])))))
        ax.set_ylim(0, top)
        self.d_cur = ax.axvline(0, color="#333", lw=1.0, alpha=0.75, zorder=5)
        self._style(ax, "Duty Cycle  --  Demand / Orifice Supply  (2 s mean)",
                    "Duty (%)", xlab=True)
        ax.legend(fontsize=7.0, loc="lower left", framealpha=0.95)

        self.txt_duty = ax.text(
            0.982, 0.972, "", transform=ax.transAxes, ha="right", va="top",
            fontsize=6.9, family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#9aa7b4",
                      alpha=0.92))

    # ------------------------------------------------------------------ #
    # per-frame update
    # ------------------------------------------------------------------ #
    def update_frame(self, i):
        i = int(np.clip(i, 0, self.N - 1))
        self.idx = i
        H = self.H
        sl = slice(0, i + 1)
        t_now = float(self.t[i])

        # ---------- schematic ----------
        # COPV fill by remaining gas mass
        frac = float(H["copv_m"][i]) / self.m_copv0
        self.copv_fill.set_height(self.ch * max(frac, 0.0))
        self.txt_copv.set_text(
            "P   %8.1f psi\nT   %8.2f K\nrho %8.2f kg/m3"
            % (H["copv_P"][i], H["copv_T"][i], H["copv_rho"][i]))
        self.txt_copv_m.set_text("N2  %.2f kg  (%.0f%%)"
                                 % (H["copv_m"][i], 100 * frac))

        # propellant levels
        ff = float(H["v_prop_f"][i]) / M.V_FTANK
        of = float(H["v_prop_o"][i]) / M.V_OTANK
        self.f_liq.set_height(self.th * max(ff, 0.0))
        self.o_liq.set_height(self.th * max(of, 0.0))

        self.txt_f.set_text(
            "ULLAGE (N2)\nP   %8.2f psi\nT   %8.2f K\nrho %8.3f kg/m3"
            % (H["f_P"][i], H["f_T"][i], H["f_rho"][i]))
        self.txt_o.set_text(
            "ULLAGE (N2)\nP   %8.2f psi\nT   %8.2f K\nrho %8.3f kg/m3"
            % (H["o_P"][i], H["o_T"][i], H["o_rho"][i]))
        self.txt_flvl.set_text("RP-1  %.1f L  (%.0f%%)"
                               % (H["v_prop_f"][i] * 1000, 100 * ff))
        self.txt_olvl.set_text("LOX   %.1f L  (%.0f%%)"
                               % (H["v_prop_o"][i] * 1000, 100 * of))

        # valves
        fo = bool(H["f_valve"][i])
        oo = bool(H["o_valve"][i])
        self.f_valve_box.set_facecolor(C_OPEN if fo else C_SHUT)
        self.o_valve_box.set_facecolor(C_OPEN if oo else C_SHUT)
        self.txt_fvalve.set_text("OPEN" if fo else "CLOSED")
        self.txt_ovalve.set_text("OPEN" if oo else "CLOSED")
        self.txt_facts.set_text("actuations: %d" % H["f_acts"][i])
        self.txt_oacts.set_text("actuations: %d" % H["o_acts"][i])

        # flowing pipes
        if self.playing:
            self._dash_phase = (self._dash_phase + 1.4) % 8.0
        ph = self._dash_phase
        for ln, hot in ((self.pipe_trunk, fo or oo),
                        (self.pipe_tee_f, fo), (self.pipe_f_dn, fo),
                        (self.pipe_tee_o, oo), (self.pipe_o_dn, oo)):
            if hot:
                ln.set_color(C_PIPE_HOT)
                ln.set_linewidth(4.6)
                ln.set_linestyle((ph, (5, 3)))
            else:
                ln.set_color(C_PIPE)
                ln.set_linewidth(3.4)
                ln.set_linestyle("solid")

        self.txt_clock.set_text("t = %6.2f s" % t_now)
        flags = []
        if bool(H["f_starve"][i]):
            flags.append("FUEL STARVED")
        if bool(H["o_starve"][i]):
            flags.append("LOX STARVED")
        if H["copv_P"][i] < 600:
            flags.append("COPV < 600 psi")
        self.txt_flag.set_text("  |  ".join(flags))

        # ---------- plots ----------
        tt = self.t[sl]
        self.f_prog.set_data(tt, H["f_P"][sl])
        self.o_prog.set_data(tt, H["o_P"][sl])
        self.c_prog.set_data(tt, H["copv_P"][sl])
        self.cT_prog.set_data(tt, H["copv_T"][sl])
        self.d_fpc.set_data(tt, self.f_duty_pc[sl])
        self.d_opc.set_data(tt, self.o_duty_pc[sl])
        self.d_ocf.set_data(tt, self.o_duty_cf[sl])

        self.f_dot.set_data([t_now], [H["f_P"][i]])
        self.o_dot.set_data([t_now], [H["o_P"][i]])
        self.c_dot.set_data([t_now], [H["copv_P"][i]])
        self.cT_dot.set_data([t_now], [H["copv_T"][i]])

        for cur in (self.f_cur, self.o_cur, self.c_cur, self.d_cur):
            cur.set_xdata([t_now, t_now])

        fpc = H["f_demand_pc"][i] if self.has_pc else H["f_demand"][i]
        opc = H["o_demand_pc"][i] if self.has_pc_o else H["o_demand"][i]
        self.txt_duty.set_text(
            "         supply   demand    duty\n"
            "FUEL   %7.4f  %7.4f  %5.1f%%\n"
            "LOX    %7.4f  %7.4f  %5.1f%%\n"
            "LOX xCF%7s  %7.4f  %5.1f%%"
            % (H["f_supply"][i], fpc, self.f_duty_pc[i],
               H["o_supply"][i], opc, self.o_duty_pc[i],
               "", opc * self.CF, self.o_duty_cf[i]))

        self.lbl_t.config(text="t = %.3f s" % t_now)
        if not self._slider_lock:
            self._slider_lock = True
            self.slider.set(i)
            self._slider_lock = False

        self.canvas.draw_idle()

    # ------------------------------------------------------------------ #
    # transport
    # ------------------------------------------------------------------ #
    def _rebase(self):
        """Anchor the wall clock to the current sim time."""
        self._wall0 = perf_counter()
        self._sim0 = float(self.t[self.idx])

    def toggle_play(self):
        if self.idx >= self.N - 1:
            self.idx = 0
            self.update_frame(0)
        self.playing = not self.playing
        self.btn_play.config(text="|| PAUSE" if self.playing else "> PLAY")
        if self.playing:
            self._rebase()
            self._tick()

    def reset(self):
        self.playing = False
        self.btn_play.config(text="> PLAY")
        self.update_frame(0)
        self._rebase()

    def step(self, n):
        self.update_frame(self.idx + n)
        self._rebase()

    def _speed_changed(self, _evt=None):
        self.speed = float(self.cmb.get().rstrip("x"))
        self._rebase()

    def _slider_moved(self, val):
        if self._slider_lock:
            return
        self.update_frame(float(val))
        self._rebase()

    def _tick(self):
        """Wall-clock paced: drops frames rather than falling behind."""
        if not self.playing:
            return
        t0 = perf_counter()
        sim_t = self._sim0 + (t0 - self._wall0) * self.speed
        i = int(np.searchsorted(self.t, sim_t))

        if i >= self.N - 1:
            self.update_frame(self.N - 1)
            self.playing = False
            self.btn_play.config(text="> PLAY")
            return

        self.update_frame(i)
        # keep the requested frame rate, but never schedule a zero-delay loop
        spent_ms = (perf_counter() - t0) * 1000.0
        self.root.after(max(5, int(self.FRAME_MS - spent_ms)), self._tick)


# ===========================================================================
def main():
    hist = get_history(force_fresh="--fresh" in sys.argv)
    root = tk.Tk()
    try:
        root.state("zoomed")                       # maximise on Windows
    except tk.TclError:
        root.geometry("1750x1050")
    BlowdownViewer(root, hist)
    root.mainloop()


if __name__ == "__main__":
    main()
