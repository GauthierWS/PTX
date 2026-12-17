"""
Identification de systèmes LTI — entrées multiples & Bode
==========================================================
Modèles :
  Ordre 1 / Ordre 1+retard / Ordre 2 / Ordre 2+retard / FT personnalisée

Entrées supportées :
  Échelon · Rampe · Sinusoïde · Impulsion · Entrée CSV importée

Import de données :
  • Sortie seule (CSV 2 colonnes : t, y)  — entrée choisie dans l'appli
  • Entrée+Sortie (CSV 3 colonnes : t, u, y) — entrée mesurée

Identification :
  Grille grossière + Nelder-Mead sur lsim (moteur générique)

Onglets :
  Réponse temporelle | Diagramme de Bode

Correctifs macOS :
  pas de QThread, pas de fork, backend qtagg, debounce 30 ms

Dépendances :
    pip install PySide6 matplotlib numpy scipy
"""

import sys, csv, re, itertools
import numpy as np
from scipy import signal
from scipy.optimize import minimize

import matplotlib
matplotlib.use("qtagg")
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QTabWidget,
    QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QSlider, QPushButton, QLineEdit,
    QGroupBox, QFrame, QSizePolicy, QComboBox,
    QFileDialog, QMessageBox, QScrollArea,
)
from PySide6.QtCore import Qt, Signal, QTimer
from PySide6.QtGui import QFont, QPalette, QColor

# ─── Palette ──────────────────────────────────────────────────────────────────
BG_MAIN    = "#0f1117"
BG_PANEL   = "#181c27"
BG_CARD    = "#1e2235"
BORDER     = "#2a2f45"
ACCENT     = "#00d4ff"
ACCENT2    = "#ff6b6b"
ACCENT3    = "#ffd166"
ACCENT4    = "#a8ff78"
ACCENT5    = "#ff78f0"
ACCENT6    = "#ffaa44"   # couleur entrée u(t)
TEXT       = "#e8eaf0"
TEXT_MUTED = "#6b7280"
GRID_COLOR = "#252a3d"
MONO       = "Menlo"

BTN_STYLE = f"""
    QPushButton {{
        background:{BG_CARD}; color:{TEXT};
        border:1px solid {BORDER}; border-radius:6px;
        padding:6px 12px; font-family:{MONO}; font-size:9px; letter-spacing:1px;
    }}
    QPushButton:hover   {{ border-color:{ACCENT}; color:{ACCENT}; }}
    QPushButton:pressed {{ background:{BORDER}; }}
    QPushButton:disabled {{ color:{TEXT_MUTED}; border-color:{BORDER}; }}
"""
GBX_STYLE = f"""
    QGroupBox {{
        border:1px solid {BORDER}; border-radius:8px;
        margin-top:12px; padding:12px 10px 10px 10px;
        font-family:{MONO}; font-size:9px; color:{TEXT_MUTED}; letter-spacing:1px;
    }}
    QGroupBox::title {{
        subcontrol-origin:margin; subcontrol-position:top left;
        padding:0 8px; color:{ACCENT}; font-weight:bold;
    }}
"""
EDIT_STYLE = f"""QLineEdit{{
    background:{BG_CARD}; color:{TEXT}; border:1px solid {BORDER};
    border-radius:4px; padding:4px 6px; font-family:{MONO}; font-size:9px;
}}
QLineEdit:focus{{ border-color:{ACCENT}; }}"""

COMBO_STYLE = f"""
    QComboBox {{ background:{BG_CARD}; color:{TEXT};
        border:1px solid {BORDER}; border-radius:5px;
        padding:5px 8px; font-family:{MONO}; font-size:9px; }}
    QComboBox::drop-down {{ border:none; }}
    QComboBox QAbstractItemView {{
        background:{BG_CARD}; color:{TEXT};
        selection-background-color:{BORDER}; border:1px solid {BORDER}; }}
"""


# ══════════════════════════════════════════════════════════════════════════════
#  MODÈLES
# ══════════════════════════════════════════════════════════════════════════════
MODELS = {
    "Ordre 1":           {"params": ["K", "τ"],             "latex": "K / (1+τs)"},
    "Ordre 1 + retard":  {"params": ["K", "τ", "L"],        "latex": "K·e^(-Ls) / (1+τs)"},
    "Ordre 2":           {"params": ["K", "ω₀", "ξ"],       "latex": "K·ω₀²/(s²+2ξω₀s+ω₀²)"},
    "Ordre 2 + retard":  {"params": ["K", "ω₀", "ξ", "L"], "latex": "K·ω₀²·e^(-Ls)/(s²+2ξω₀s+ω₀²)"},
    "FT personnalisée":  {"params": [],                      "latex": "num(s) / den(s)"},
}
PARAM_DEFAULTS = {
    "K":  (0.01, 20.0,  1.0),
    "τ":  (0.01, 100.0, 1.0),
    "ω₀": (0.01, 200.0, 5.0),
    "ξ":  (0.01, 5.0,   0.5),
    "L":  (0.0,  20.0,  0.0),
}
PARAM_LOG = {"ω₀", "τ"}

# ══════════════════════════════════════════════════════════════════════════════
#  ENTRÉES
# ══════════════════════════════════════════════════════════════════════════════
INPUT_TYPES = ["Échelon", "Rampe", "Sinusoïde", "Impulsion", "Entrée CSV"]

# Paramètres texte par type d'entrée : (nom, valeur_défaut, unité, tooltip)
INPUT_PARAMS = {
    "Échelon":    [("Amplitude", "1.0", "",      "Hauteur de l'échelon"),
                   ("Retard",    "0.0", "s",     "Instant d'application")],
    "Rampe":      [("Pente",     "1.0", "/s",    "dy/dt de la rampe"),
                   ("Retard",    "0.0", "s",     "Instant de départ")],
    "Sinusoïde":  [("Amplitude", "1.0", "",      "Amplitude crête"),
                   ("Fréq. ω",   "1.0", "rad/s", "Pulsation"),
                   ("Phase φ",   "0.0", "°",     "Phase initiale en degrés")],
    "Impulsion":  [("Amplitude", "1.0", "",      "Aire de l'impulsion")],
    "Entrée CSV": [],   # entrée chargée depuis fichier
}


def generate_input(input_type, params_dict, t):
    """Génère u(t) sur le vecteur t (uniforme)."""
    dt = t[1] - t[0] if len(t) > 1 else 1e-3
    u  = np.zeros_like(t)

    if input_type == "Échelon":
        A    = float(params_dict.get("Amplitude", 1.0))
        t0   = float(params_dict.get("Retard",    0.0))
        u[t >= t0] = A

    elif input_type == "Rampe":
        a    = float(params_dict.get("Pente",  1.0))
        t0   = float(params_dict.get("Retard", 0.0))
        u    = np.where(t >= t0, a * (t - t0), 0.0)

    elif input_type == "Sinusoïde":
        A    = float(params_dict.get("Amplitude", 1.0))
        w    = float(params_dict.get("Fréq. ω",   1.0))
        phi  = np.radians(float(params_dict.get("Phase φ", 0.0)))
        u    = A * np.sin(w * t + phi)

    elif input_type == "Impulsion":
        A    = float(params_dict.get("Amplitude", 1.0))
        # Un seul pas dt d'aire A
        idx  = np.argmin(np.abs(t))
        u[idx] = A / dt

    return u


def build_tf(model_name, params, num_custom=None, den_custom=None):
    """Retourne (num, den, delay)."""
    if model_name == "Ordre 1":
        K, tau = params;  return [K], [tau, 1.0], 0.0
    elif model_name == "Ordre 1 + retard":
        K, tau, L = params; return [K], [tau, 1.0], max(L, 0.0)
    elif model_name == "Ordre 2":
        K, w0, xi = params
        return [K*w0**2], [1.0, 2*xi*w0, w0**2], 0.0
    elif model_name == "Ordre 2 + retard":
        K, w0, xi, L = params
        return [K*w0**2], [1.0, 2*xi*w0, w0**2], max(L, 0.0)
    elif model_name == "FT personnalisée":
        if num_custom is None or den_custom is None:
            raise ValueError("num/den non définis — appliquez d'abord la FT.")
        return list(num_custom), list(den_custom), 0.0
    raise ValueError(f"Modèle inconnu : {model_name}")


def simulate_lsim(num, den, delay, t_uni, u_uni):
    """
    Simulation générique par lsim sur grille UNIFORME.
    Le retard est appliqué en décalant u(t) avant simulation.
    """
    if delay > 0:
        dt    = t_uni[1] - t_uni[0]
        npts  = int(round(delay / dt))
        u_uni = np.concatenate([np.zeros(npts), u_uni[:-npts if npts else len(u_uni)]])
        u_uni = u_uni[:len(t_uni)]
    sys_tf = signal.TransferFunction(num, den)
    _, y, _ = signal.lsim(sys_tf, U=u_uni, T=t_uni)
    return np.real(y)


def simulate_on_data(model_name, params, t_data, u_data,
                     num_custom=None, den_custom=None):
    """
    Simule sur les instants t_data (pas potentiellement irréguliers).
    u_data : signal d'entrée aux instants t_data.
    Interpolation sur grille uniforme → lsim → interpolation retour.
    """
    try:
        num, den, delay = build_tf(model_name, params, num_custom, den_custom)
        n_uni   = max(len(t_data) * 3, 800)
        t_uni   = np.linspace(t_data[0], t_data[-1], n_uni)
        u_uni   = np.interp(t_uni, t_data, u_data)
        y_uni   = simulate_lsim(num, den, delay, t_uni, u_uni)
        return np.interp(t_data, t_uni, y_uni)
    except Exception:
        return np.full(len(t_data), 1e6)


# ══════════════════════════════════════════════════════════════════════════════
#  IDENTIFICATION
# ══════════════════════════════════════════════════════════════════════════════
def identify(model_name, t, y, u, num_custom=None, den_custom=None):
    """
    Identification par grille grossière + Nelder-Mead.
    u : signal d'entrée aux instants t (même longueur que y).
    """

    # ── FT personnalisée ──────────────────────────────────────────────────────
    if model_name == "FT personnalisée":
        if num_custom is None or den_custom is None:
            raise ValueError("Définissez d'abord num et den.")
        n_num, n_den = len(num_custom), len(den_custom)
        p0 = np.array(list(num_custom) + list(den_custom[1:]), dtype=float)

        def cost_custom(p):
            num_p = list(p[:n_num])
            den_p = [1.0] + list(p[n_num:])
            y_sim = simulate_on_data("FT personnalisée", [], t, u, num_p, den_p)
            return float(np.sum((y_sim - y)**2))

        best_c, best_p = np.inf, p0.copy()
        for scale in [0.3, 0.6, 1.0, 1.5, 2.5]:
            c = cost_custom(p0 * scale)
            if c < best_c: best_c, best_p = c, p0 * scale

        res     = minimize(cost_custom, best_p, method="Nelder-Mead",
                           options={"xatol":1e-9,"fatol":1e-11,
                                    "maxiter":10000,"adaptive":True})
        num_opt = list(res.x[:n_num])
        den_opt = [1.0] + list(res.x[n_num:])
        y_fit   = simulate_on_data("FT personnalisée", [], t, u, num_opt, den_opt)
        ss_res  = np.sum((y - y_fit)**2)
        ss_tot  = np.sum((y - np.mean(y))**2)
        r2      = 1 - ss_res/ss_tot if ss_tot > 0 else 0.0
        params_dict = {f"num[{i}]": float(v) for i,v in enumerate(num_opt)}
        params_dict.update({f"den[{i}]": float(v) for i,v in enumerate(den_opt)})
        return {"params": params_dict, "r2": float(r2),
                "rmse": float(np.sqrt(ss_res/len(y))),
                "y_fit": y_fit, "num_opt": num_opt, "den_opt": den_opt}

    # ── Estimations initiales depuis y ───────────────────────────────────────
    y_amp = max(float(np.max(np.abs(y))), 1e-6)
    u_amp = max(float(np.max(np.abs(u))), 1e-6)
    K0    = y_amp / u_amp
    try:
        i90   = np.where(np.abs(y) >= 0.9 * y_amp)[0][0]
        tau0  = max(t[i90] / 2.2, 0.01)
        w0_0  = max(1.8 / max(t[i90], 1e-9), 0.1)
    except IndexError:
        tau0, w0_0 = 1.0, 5.0

    def cost(p):
        return float(np.sum(
            (simulate_on_data(model_name, np.abs(p), t, u,
                              num_custom, den_custom) - y)**2))

    grids = {
        "Ordre 1":          ([K0*f for f in (.4,.7,1,1.4,2.2)],
                             [tau0*f for f in (.2,.5,1,2,4)]),
        "Ordre 1 + retard": ([K0*f for f in (.4,.7,1,1.4,2.2)],
                             [tau0*f for f in (.2,.5,1,2,4)],
                             [0, tau0*.1, tau0*.3, tau0*.6]),
        "Ordre 2":          ([K0*f for f in (.4,.7,1,1.4,2.2)],
                             [w0_0*f for f in (.2,.5,1,2,4)],
                             [.05,.2,.5,.9,1.5]),
        "Ordre 2 + retard": ([K0*f for f in (.4,.7,1,1.4,2.2)],
                             [w0_0*f for f in (.2,.5,1,2,4)],
                             [.05,.2,.5,.9,1.5],
                             [0, .1/w0_0, .3/w0_0, .7/w0_0]),
    }

    axes = grids[model_name]
    best_c, best_p = np.inf, [a[len(a)//2] for a in axes]
    for combo in itertools.product(*axes):
        c = cost(list(combo))
        if c < best_c: best_c, best_p = c, list(combo)

    res    = minimize(cost, best_p, method="Nelder-Mead",
                      options={"xatol":1e-9,"fatol":1e-11,
                               "maxiter":10000,"adaptive":True})
    p_opt  = np.abs(res.x)
    y_fit  = simulate_on_data(model_name, p_opt, t, u, num_custom, den_custom)
    ss_res = np.sum((y - y_fit)**2)
    ss_tot = np.sum((y - np.mean(y))**2)
    r2     = 1 - ss_res/ss_tot if ss_tot > 0 else 0.0
    pnames = MODELS[model_name]["params"]
    return {"params": dict(zip(pnames, p_opt)),
            "r2": float(r2), "rmse": float(np.sqrt(ss_res/len(y))),
            "y_fit": y_fit}


# ══════════════════════════════════════════════════════════════════════════════
#  WIDGETS UTILITAIRES
# ══════════════════════════════════════════════════════════════════════════════
class ParamSlider(QWidget):
    valueChanged = Signal(float)

    def __init__(self, name, vmin, vmax, value, log=False, decimals=3):
        super().__init__()
        self.vmin, self.vmax = vmin, vmax
        self.log, self.decimals = log, decimals

        lay = QVBoxLayout(self); lay.setContentsMargins(0,0,0,0); lay.setSpacing(4)
        row = QHBoxLayout()
        lb  = QLabel(name); lb.setFont(QFont(MONO,9))
        lb.setStyleSheet(f"color:{TEXT_MUTED};")
        self.lbl_val = QLabel(f"{value:.{decimals}f}")
        self.lbl_val.setFont(QFont(MONO,10,QFont.Weight.Bold))
        self.lbl_val.setStyleSheet(f"color:{ACCENT};")
        self.lbl_val.setAlignment(Qt.AlignmentFlag.AlignRight)
        row.addWidget(lb); row.addWidget(self.lbl_val)
        lay.addLayout(row)

        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.slider.setRange(0,1000)
        self.slider.setStyleSheet(f"""
            QSlider::groove:horizontal{{height:4px;background:{BORDER};border-radius:2px;}}
            QSlider::handle:horizontal{{background:{ACCENT};width:14px;height:14px;
                margin:-5px 0;border-radius:7px;}}
            QSlider::sub-page:horizontal{{
                background:qlineargradient(x1:0,y1:0,x2:1,y2:0,
                    stop:0 {ACCENT}88,stop:1 {ACCENT});border-radius:2px;}}
        """)
        self._set(value); self.slider.valueChanged.connect(self._changed)
        lay.addWidget(self.slider)

    def _v2s(self,v):
        v=max(self.vmin,min(self.vmax,v))
        if self.log:
            lmin,lmax=np.log10(max(self.vmin,1e-12)),np.log10(self.vmax)
            return int((np.log10(max(v,1e-12))-lmin)/(lmax-lmin)*1000)
        return int((v-self.vmin)/(self.vmax-self.vmin)*1000)
    def _s2v(self,s):
        if self.log:
            lmin,lmax=np.log10(max(self.vmin,1e-12)),np.log10(self.vmax)
            return 10**(lmin+s/1000*(lmax-lmin))
        return self.vmin+s/1000*(self.vmax-self.vmin)
    def _set(self,v):
        self.slider.blockSignals(True); self.slider.setValue(self._v2s(v))
        self.slider.blockSignals(False)
    def _changed(self,s):
        v=self._s2v(s); self.lbl_val.setText(f"{v:.{self.decimals}f}")
        self.valueChanged.emit(v)
    def set_value(self,v):
        v=max(self.vmin,min(self.vmax,v)); self._set(v)
        self.lbl_val.setText(f"{v:.{self.decimals}f}"); self.valueChanged.emit(v)
    def get_value(self): return self._s2v(self.slider.value())


def sep_line():
    f=QFrame(); f.setFrameShape(QFrame.Shape.HLine)
    f.setStyleSheet(f"color:{BORDER};border:none;"); return f

def small_label(txt,color=None):
    lb=QLabel(txt); lb.setFont(QFont(MONO,7))
    lb.setStyleSheet(f"color:{color or TEXT_MUTED};border:none;")
    lb.setWordWrap(True); return lb

def result_label(name):
    lb=QLabel(f"{name} : —"); lb.setFont(QFont(MONO,8))
    lb.setStyleSheet(f"color:{TEXT};border:none;"); return lb


# ══════════════════════════════════════════════════════════════════════════════
#  PANNEAU ENTRÉE
# ══════════════════════════════════════════════════════════════════════════════
class InputPanel(QGroupBox):
    """Sélection et paramétrage de l'entrée u(t)."""
    changed = Signal()
    csv_loaded = Signal(object, object)   # t_u, u_data

    def __init__(self):
        super().__init__("SIGNAL D'ENTRÉE u(t)")
        self._u_csv_t = None
        self._u_csv_u = None
        self._param_edits: dict[str, QLineEdit] = {}

        lay = QVBoxLayout(self); lay.setSpacing(6)

        self.combo = QComboBox()
        self.combo.addItems(INPUT_TYPES)
        self.combo.setStyleSheet(COMBO_STYLE)
        self.combo.currentTextChanged.connect(self._on_type_changed)
        lay.addWidget(self.combo)

        # Zone paramètres dynamiques
        self.param_widget = QWidget()
        self.param_widget.setStyleSheet("background:transparent;border:none;")
        self._param_lay = QGridLayout(self.param_widget)
        self._param_lay.setContentsMargins(0,4,0,0); self._param_lay.setSpacing(4)
        lay.addWidget(self.param_widget)

        # Bouton import CSV entrée
        self.btn_csv = QPushButton("📂  Charger entrée CSV…")
        self.btn_csv.clicked.connect(self._load_csv)
        self.btn_csv.setVisible(False)
        lay.addWidget(self.btn_csv)
        self.lbl_csv = small_label("")
        lay.addWidget(self.lbl_csv)

        self._on_type_changed(self.combo.currentText())

    def _on_type_changed(self, itype):
        # Vider la grille
        while self._param_lay.count():
            item = self._param_lay.takeAt(0)
            if item.widget(): item.widget().deleteLater()
        self._param_edits.clear()

        self.btn_csv.setVisible(itype == "Entrée CSV")
        self.lbl_csv.setVisible(itype == "Entrée CSV")

        for row, (name, default, unit, tip) in enumerate(INPUT_PARAMS.get(itype, [])):
            lb = QLabel(f"{name} :")
            lb.setFont(QFont(MONO,8)); lb.setStyleSheet(f"color:{TEXT_MUTED};border:none;")
            lb.setToolTip(tip)
            ed = QLineEdit(default); ed.setStyleSheet(EDIT_STYLE)
            ed.setToolTip(tip)
            ed.textChanged.connect(lambda _: self.changed.emit())
            if unit:
                ul = QLabel(unit); ul.setFont(QFont(MONO,7))
                ul.setStyleSheet(f"color:{TEXT_MUTED};border:none;")
                self._param_lay.addWidget(lb, row, 0)
                self._param_lay.addWidget(ed, row, 1)
                self._param_lay.addWidget(ul, row, 2)
            else:
                self._param_lay.addWidget(lb, row, 0)
                self._param_lay.addWidget(ed, row, 1, 1, 2)
            self._param_edits[name] = ed

        self.changed.emit()

    def _load_csv(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Charger l'entrée u(t)", "",
            "Données (*.csv *.txt *.dat);;Tous (*)")
        if not path: return
        try:
            tl, ul = [], []
            with open(path, newline="", encoding="utf-8-sig") as f:
                sample = f.read(4096); f.seek(0)
                sep = max([",",";","\t"," "], key=lambda s: sample.count(s))
                for i, row in enumerate(csv.reader(f, delimiter=sep)):
                    row = [c.strip() for c in row if c.strip()]
                    if len(row) < 2: continue
                    try:
                        tl.append(float(row[0].replace(",",".")))
                        ul.append(float(row[1].replace(",",".")))
                    except ValueError:
                        if i==0: continue; raise
            if len(tl) < 5: raise ValueError("Moins de 5 points")
            t = np.array(tl); u = np.array(ul)
            idx = np.argsort(t); t, u = t[idx], u[idx]
            self._u_csv_t, self._u_csv_u = t, u
            fname = path.replace("\\","/").split("/")[-1]
            self.lbl_csv.setText(f"✓ {fname} ({len(t)} pts)")
            self.lbl_csv.setStyleSheet(f"color:{ACCENT4};border:none;")
            self.csv_loaded.emit(t, u)
            self.changed.emit()
        except Exception as e:
            QMessageBox.critical(self, "Erreur", f"Impossible de lire :\n{e}")

    def current_type(self): return self.combo.currentText()

    def get_params(self):
        p = {}
        for name, ed in self._param_edits.items():
            try: p[name] = float(ed.text().replace(",","."))
            except ValueError: p[name] = 0.0
        return p

    def get_u(self, t):
        """Retourne u(t) sur le vecteur t fourni."""
        itype = self.current_type()
        if itype == "Entrée CSV":
            if self._u_csv_t is None:
                return np.zeros_like(t)
            return np.interp(t, self._u_csv_t, self._u_csv_u,
                             left=0.0, right=self._u_csv_u[-1])
        return generate_input(itype, self.get_params(), t)


# ══════════════════════════════════════════════════════════════════════════════
#  CANVAS TEMPOREL
# ══════════════════════════════════════════════════════════════════════════════
class TimeCanvas(FigureCanvas):
    def __init__(self):
        self.fig = Figure(facecolor=BG_PANEL)
        super().__init__(self.fig)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        # 2 axes : sortie (haut) + entrée (bas)
        self.ax_y, self.ax_u = self.fig.subplots(
            2, 1, gridspec_kw={"height_ratios": [3, 1]}, sharex=True)
        self._style()
        self.fig.tight_layout(pad=2)

        self._t_data = self._y_data = self._u_data_meas = None
        self._y_fit = self._id_info = None

    def _style(self):
        for ax, ylabel in [(self.ax_y,"Sortie y(t)"), (self.ax_u,"Entrée u(t)")]:
            ax.set_facecolor(BG_CARD)
            ax.tick_params(colors=TEXT_MUTED, labelsize=8)
            for sp in ax.spines.values(): sp.set_color(BORDER)
            ax.yaxis.label.set_color(TEXT_MUTED)
            ax.xaxis.label.set_color(TEXT_MUTED)
            ax.grid(True, color=GRID_COLOR, linestyle="--", lw=0.6, alpha=0.8)
            ax.set_ylabel(ylabel, fontsize=8, fontfamily=MONO)
        self.ax_u.set_xlabel("Temps (s)", fontsize=9, fontfamily=MONO)

    def set_data(self, t, y, u_meas=None):
        self._t_data = t; self._y_data = y; self._u_data_meas = u_meas
        self._y_fit = self._id_info = None

    def clear_data(self):
        self._t_data=self._y_data=self._u_data_meas=None
        self._y_fit=self._id_info=None

    def set_fit(self, y_fit, info):
        self._y_fit = y_fit; self._id_info = info

    def redraw(self, model_name, param_values, input_panel,
               num_custom=None, den_custom=None):
        self.ax_y.cla(); self.ax_u.cla(); self._style()

        # ── Construire u(t) et simuler ───────────────────────────────────────
        try:
            num, den, delay = build_tf(model_name, param_values,
                                       num_custom, den_custom)
            if self._t_data is not None:
                t_end = float(self._t_data[-1]) * 1.05
            else:
                try:
                    poles = np.roots(den)
                    real_neg = [abs(p.real) for p in poles if p.real < -1e-9]
                    slowest  = min(real_neg) if real_neg else 1.0
                    t_end    = min(max(15/slowest, 5.0), 300.0)
                except Exception:
                    t_end = 20.0

            t_uni = np.linspace(0, t_end, 2000)
            u_uni = input_panel.get_u(t_uni)
            y_sim = simulate_lsim(num, den, delay, t_uni, u_uni)

        except Exception as e:
            self.ax_y.text(0.5,0.5,f"Erreur modèle :\n{e}",
                           transform=self.ax_y.transAxes,
                           ha="center", color=ACCENT2, fontsize=9)
            self.fig.tight_layout(pad=2); self.draw(); return

        # ── Données expérimentales ───────────────────────────────────────────
        if self._t_data is not None:
            self.ax_y.scatter(self._t_data, self._y_data,
                              color=ACCENT4, s=12, alpha=0.65, zorder=7,
                              label=f"Données y  (n={len(self._t_data)})")
            # entrée mesurée ou générée sur t_data
            u_data_plot = (self._u_data_meas
                           if self._u_data_meas is not None
                           else input_panel.get_u(self._t_data))
            self.ax_u.scatter(self._t_data, u_data_plot,
                              color=ACCENT6, s=8, alpha=0.5, zorder=7,
                              label="u mesuré")

        # ── Courbe identifiée ────────────────────────────────────────────────
        if self._y_fit is not None and self._id_info is not None:
            p = self._id_info
            lbl = "  ".join(f"{k}={v:.3f}" for k,v in p["params"].items()
                            if not k.startswith("num") and not k.startswith("den"))
            if not lbl: lbl = "FT custom"
            lbl += f"  R²={p['r2']:.4f}"
            self.ax_y.plot(self._t_data, self._y_fit,
                           color=ACCENT5, lw=2.2, ls="-.", zorder=8,
                           label=f"Identifié  {lbl}")

        # ── Modèle courant ───────────────────────────────────────────────────
        self.ax_y.plot(t_uni, y_sim, color=ACCENT, lw=2.0, label="Modèle y(t)", zorder=5)
        self.ax_y.fill_between(t_uni, 0, y_sim, alpha=0.06, color=ACCENT)

        # ── Entrée simulée ───────────────────────────────────────────────────
        self.ax_u.plot(t_uni, u_uni, color=ACCENT6, lw=1.5, label="u(t) simulé")
        self.ax_u.fill_between(t_uni, 0, u_uni, alpha=0.15, color=ACCENT6)

        # ── Titre & métriques ────────────────────────────────────────────────
        itype = input_panel.current_type()
        self.ax_y.set_title(
            f"{model_name}  —  entrée : {itype}",
            fontsize=9, fontfamily=MONO, color=TEXT, pad=8)

        for ax in [self.ax_y, self.ax_u]:
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=7, facecolor=BG_CARD, edgecolor=BORDER,
                          labelcolor=TEXT, loc="upper right")
        self.ax_y.set_xlim(left=0)
        self.fig.tight_layout(pad=2); self.draw()


# ══════════════════════════════════════════════════════════════════════════════
#  CANVAS BODE
# ══════════════════════════════════════════════════════════════════════════════
class BodeCanvas(FigureCanvas):
    def __init__(self):
        self.fig = Figure(facecolor=BG_PANEL)
        super().__init__(self.fig)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.ax_mag, self.ax_ph = self.fig.subplots(2,1,sharex=True)
        self._style()

    def _style(self):
        for ax in [self.ax_mag, self.ax_ph]:
            ax.set_facecolor(BG_CARD)
            ax.tick_params(colors=TEXT_MUTED, labelsize=8)
            for sp in ax.spines.values(): sp.set_color(BORDER)
            ax.xaxis.label.set_color(TEXT_MUTED); ax.yaxis.label.set_color(TEXT_MUTED)
            ax.grid(True, color=GRID_COLOR, linestyle="--", lw=0.6, alpha=0.8)
        self.ax_mag.set_ylabel("Module (dB)", fontsize=9, fontfamily=MONO)
        self.ax_ph.set_ylabel("Phase (°)",    fontsize=9, fontfamily=MONO)
        self.ax_ph.set_xlabel("Fréquence (rad/s)", fontsize=9, fontfamily=MONO)

    def redraw(self, model_name, param_values, num_custom=None, den_custom=None):
        self.ax_mag.cla(); self.ax_ph.cla(); self._style()
        try:
            num, den, delay = build_tf(model_name, param_values,
                                       num_custom, den_custom)
            sys_tf = signal.TransferFunction(num, den)
            w, mag_db, phase_deg = signal.bode(sys_tf, n=800)
            if delay > 0:
                phase_deg = phase_deg - np.degrees(delay * w)
        except Exception as e:
            self.ax_mag.text(0.5,0.5,f"Erreur :\n{e}",
                             transform=self.ax_mag.transAxes,
                             ha="center", color=ACCENT2, fontsize=9)
            self.fig.tight_layout(pad=2); self.draw(); return

        self.ax_mag.semilogx(w, mag_db, color=ACCENT, lw=2.0)
        self.ax_mag.axhline(-3,  color=ACCENT3, lw=0.8, ls="--", alpha=0.7, label="-3 dB")
        self.ax_mag.axhline(0,   color=BORDER,  lw=0.5)
        self.ax_ph.semilogx(w, phase_deg, color=ACCENT5, lw=2.0)
        self.ax_ph.axhline(-180, color=ACCENT2, lw=0.8, ls="--", alpha=0.7, label="-180°")
        self.ax_ph.axhline(0,   color=BORDER,  lw=0.5)

        # Marge de gain
        try:
            idx = np.where(np.diff(np.sign(phase_deg+180)))[0]
            if len(idx):
                i = idx[0]
                w_pc  = np.interp(-180, phase_deg[i:i+2][::-1], w[i:i+2][::-1])
                gm_db = -float(np.interp(w_pc, w, mag_db))
                for ax in [self.ax_mag, self.ax_ph]:
                    ax.axvline(w_pc, color=ACCENT2, lw=1.0, ls=":", alpha=0.8)
                self.ax_mag.text(w_pc, mag_db.min()+2,
                                 f" Gm={gm_db:+.1f}dB", color=ACCENT2,
                                 fontsize=7.5, fontfamily=MONO)
        except Exception: pass

        # Marge de phase
        try:
            idx = np.where(np.diff(np.sign(mag_db)))[0]
            if len(idx):
                i    = idx[0]
                w_gc = np.interp(0, mag_db[i:i+2][::-1], w[i:i+2][::-1])
                pm   = 180 + float(np.interp(w_gc, w, phase_deg))
                for ax in [self.ax_mag, self.ax_ph]:
                    ax.axvline(w_gc, color=ACCENT3, lw=1.0, ls=":", alpha=0.8)
                self.ax_ph.text(w_gc, phase_deg.max()-10,
                                f" Pm={pm:+.1f}°", color=ACCENT3,
                                fontsize=7.5, fontfamily=MONO)
        except Exception: pass

        # Fréquence propre
        try:
            poles = np.roots(den)
            for p in poles:
                if abs(p.imag) > 1e-6:
                    for ax in [self.ax_mag, self.ax_ph]:
                        ax.axvline(abs(p), color="#ffffff22", lw=0.8, ls="--")
                    break
        except Exception: pass

        for ax in [self.ax_mag, self.ax_ph]:
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=7.5, facecolor=BG_CARD,
                          edgecolor=BORDER, labelcolor=TEXT)
        self.ax_mag.set_title(
            f"Bode — {model_name}  |  {MODELS[model_name]['latex']}",
            fontsize=9, fontfamily=MONO, color=TEXT, pad=8)
        self.fig.tight_layout(pad=2); self.draw()


# ══════════════════════════════════════════════════════════════════════════════
#  PANNEAU GAUCHE (modèle + import + identification)
# ══════════════════════════════════════════════════════════════════════════════
class ParamPanel(QWidget):
    sig_refresh     = Signal()
    sig_data_loaded = Signal(object, object, object)  # t, y, u_meas|None
    sig_data_cleared= Signal()
    sig_identify    = Signal()

    def __init__(self):
        super().__init__()
        self._id_result   = None
        self._num_custom  = None
        self._den_custom  = None
        self.setStyleSheet(
            f"background:{BG_PANEL};border-radius:10px;border:1px solid {BORDER};"
            + GBX_STYLE + BTN_STYLE)

        outer = QVBoxLayout(self)
        outer.setContentsMargins(0,0,0,0)

        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setStyleSheet(f"""
            QScrollArea{{border:none;background:transparent;}}
            QScrollBar:vertical{{background:{BG_MAIN};width:6px;border-radius:3px;}}
            QScrollBar::handle:vertical{{background:{BORDER};border-radius:3px;}}
        """)
        inner = QWidget(); inner.setStyleSheet("background:transparent;border:none;")
        self._lay = QVBoxLayout(inner)
        self._lay.setContentsMargins(14,14,14,14); self._lay.setSpacing(12)
        self._build_ui()
        scroll.setWidget(inner)
        outer.addWidget(scroll)

    def _build_ui(self):
        lay = self._lay

        # Titre
        t = QLabel("MODÈLE & PARAMÈTRES")
        t.setFont(QFont(MONO,8,QFont.Weight.Bold))
        t.setStyleSheet(f"color:{ACCENT};letter-spacing:3px;border:none;")
        t.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(t); lay.addWidget(sep_line())

        # ── Sélection modèle ──
        grp_m = QGroupBox("MODÈLE")
        gml = QVBoxLayout(grp_m); gml.setSpacing(6)
        self.combo_model = QComboBox()
        self.combo_model.addItems(list(MODELS.keys()))
        self.combo_model.setStyleSheet(COMBO_STYLE)
        self.combo_model.setCurrentIndex(2)
        self.combo_model.currentTextChanged.connect(self._on_model_changed)
        gml.addWidget(self.combo_model)
        self.lbl_formula = QLabel()
        self.lbl_formula.setFont(QFont(MONO,8))
        self.lbl_formula.setStyleSheet(f"color:{ACCENT3};border:none;")
        self.lbl_formula.setAlignment(Qt.AlignmentFlag.AlignCenter)
        gml.addWidget(self.lbl_formula)
        lay.addWidget(grp_m)

        # ── Sliders ──
        self.grp_sliders = QGroupBox("PARAMÈTRES")
        self._sliders_lay = QVBoxLayout(self.grp_sliders)
        self._sliders_lay.setSpacing(14)
        self._sliders: dict[str, ParamSlider] = {}
        lay.addWidget(self.grp_sliders)

        # ── FT custom ──
        self.grp_custom = QGroupBox("COEFFICIENTS (FT PERSONNALISÉE)")
        cl = QVBoxLayout(self.grp_custom); cl.setSpacing(6)
        cl.addWidget(small_label("Puissances décroissantes, ex: 1,0 / 1,2,1"))
        for label, attr, default in [
            ("Num :", "edit_num", "1"),
            ("Den :", "edit_den", "1,1"),
        ]:
            row = QHBoxLayout()
            row.addWidget(QLabel(label))
            ed = QLineEdit(default); ed.setStyleSheet(EDIT_STYLE)
            setattr(self, attr, ed); row.addWidget(ed)
            cl.addLayout(row)
        self.btn_apply_custom = QPushButton("✓  Appliquer la FT")
        self.btn_apply_custom.clicked.connect(self._apply_custom)
        cl.addWidget(self.btn_apply_custom)
        self.lbl_custom_err = small_label("")
        cl.addWidget(self.lbl_custom_err)
        lay.addWidget(self.grp_custom)

        # ── Import données (sortie + entrée optionnelle) ──
        grp_imp = QGroupBox("DONNÉES EXPÉRIMENTALES")
        il = QVBoxLayout(grp_imp); il.setSpacing(6)
        il.addWidget(small_label(
            "2 colonnes : t, y  (entrée = signal appli)\n"
            "3 colonnes : t, u, y  (entrée mesurée)"))
        self.btn_import = QPushButton("📂  Importer sortie y(t)…")
        self.btn_import.clicked.connect(self._import)
        il.addWidget(self.btn_import)
        self.lbl_file = small_label("Aucun fichier chargé")
        il.addWidget(self.lbl_file)
        self.btn_clear_data = QPushButton("✕  Effacer")
        self.btn_clear_data.clicked.connect(self._clear_data)
        self.btn_clear_data.setEnabled(False)
        il.addWidget(self.btn_clear_data)
        lay.addWidget(grp_imp)

        # ── Identification ──
        grp_id = QGroupBox("IDENTIFICATION AUTOMATIQUE")
        idl = QVBoxLayout(grp_id); idl.setSpacing(6)
        idl.addWidget(small_label("Grille + Nelder-Mead\nsur lsim (entrée quelconque)"))
        self.btn_ident = QPushButton("⚡  Identifier")
        self.btn_ident.setEnabled(False)
        self.btn_ident.clicked.connect(lambda: self.sig_identify.emit())
        self.btn_ident.setStyleSheet(
            BTN_STYLE +
            f"QPushButton{{border-color:{ACCENT5};}}"
            f"QPushButton:hover{{color:{ACCENT5};border-color:{ACCENT5};}}")
        idl.addWidget(self.btn_ident)

        self.id_box = QWidget()
        self.id_box.setStyleSheet(
            f"background:{BG_CARD};border-radius:6px;border:1px solid {BORDER};")
        self.id_box.setVisible(False)
        ibl = QVBoxLayout(self.id_box)
        ibl.setContentsMargins(10,8,10,8); ibl.setSpacing(3)
        rt = QLabel("RÉSULTATS"); rt.setFont(QFont(MONO,7,QFont.Weight.Bold))
        rt.setStyleSheet(f"color:{ACCENT5};border:none;letter-spacing:2px;")
        ibl.addWidget(rt)
        self._id_labels: dict[str,QLabel] = {}
        self._id_param_labels: dict[str,QLabel] = {}
        for n in ["r2","rmse"]:
            lb = result_label(n); ibl.addWidget(lb); self._id_labels[n] = lb
        self.btn_apply_id = QPushButton("↑  Appliquer aux sliders")
        self.btn_apply_id.setFont(QFont(MONO,7))
        self.btn_apply_id.clicked.connect(self._apply_id)
        ibl.addWidget(self.btn_apply_id)
        idl.addWidget(self.id_box)
        lay.addWidget(grp_id)
        lay.addStretch()

        self._on_model_changed(self.combo_model.currentText())

    # ── Modèle ────────────────────────────────────────────────────────────────
    def _on_model_changed(self, model_name):
        self.lbl_formula.setText(MODELS[model_name]["latex"])
        while self._sliders_lay.count():
            item = self._sliders_lay.takeAt(0)
            if item.widget(): item.widget().deleteLater()
        self._sliders.clear()
        for name in MODELS[model_name]["params"]:
            vmin, vmax, val = PARAM_DEFAULTS[name]
            sl = ParamSlider(name, vmin, vmax, val, log=(name in PARAM_LOG))
            sl.valueChanged.connect(lambda _: self.sig_refresh.emit())
            self._sliders[name] = sl
            self._sliders_lay.addWidget(sl)
        self.grp_custom.setVisible(model_name == "FT personnalisée")
        self.grp_sliders.setVisible(bool(MODELS[model_name]["params"]))
        self.sig_refresh.emit()

    def current_model(self): return self.combo_model.currentText()
    def get_params(self):
        return [self._sliders[n].get_value()
                for n in MODELS[self.current_model()]["params"]]
    def set_slider(self, name, val):
        if name in self._sliders: self._sliders[name].set_value(val)

    # ── FT custom ──────────────────────────────────────────────────────────────
    def _parse_coefs(self, text):
        return [float(p) for p in re.split(r"[,;\s]+", text.strip()) if p]

    def _apply_custom(self):
        try:
            self._num_custom = self._parse_coefs(self.edit_num.text())
            self._den_custom = self._parse_coefs(self.edit_den.text())
            if not self._num_custom or not self._den_custom:
                raise ValueError("Champs vides")
            self.lbl_custom_err.setText("")
            self.sig_refresh.emit()
        except Exception as e:
            self.lbl_custom_err.setText(f"Erreur : {e}")

    def get_custom(self): return self._num_custom, self._den_custom

    def apply_custom_result(self, num_opt, den_opt):
        self._num_custom = num_opt; self._den_custom = den_opt
        self.edit_num.setText(", ".join(f"{v:.4f}" for v in num_opt))
        self.edit_den.setText(", ".join(f"{v:.4f}" for v in den_opt))
        self.lbl_custom_err.setText("✓ Coefficients mis à jour")
        self.lbl_custom_err.setStyleSheet(f"color:{ACCENT4};border:none;")

    # ── Import données ─────────────────────────────────────────────────────────
    def _import(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Ouvrir des données", "",
            "Données (*.csv *.txt *.dat);;Tous (*)")
        if not path: return
        try:
            tl, ul, yl = [], [], []
            has_u = False
            with open(path, newline="", encoding="utf-8-sig") as f:
                sample = f.read(4096); f.seek(0)
                sep = max([",",";","\t"," "], key=lambda s: sample.count(s))
                for i, row in enumerate(csv.reader(f, delimiter=sep)):
                    row = [c.strip() for c in row if c.strip()]
                    if len(row) < 2: continue
                    try:
                        if len(row) >= 3:
                            tl.append(float(row[0].replace(",",".")))
                            ul.append(float(row[1].replace(",",".")))
                            yl.append(float(row[2].replace(",",".")))
                            has_u = True
                        else:
                            tl.append(float(row[0].replace(",",".")))
                            yl.append(float(row[1].replace(",",".")))
                    except ValueError:
                        if i==0: continue; raise
            if len(tl) < 5: raise ValueError("Moins de 5 points valides")
            t = np.array(tl); y = np.array(yl)
            u_meas = np.array(ul) if has_u else None
            idx = np.argsort(t); t = t[idx]; y = y[idx]
            if u_meas is not None: u_meas = u_meas[idx]
            fname = path.replace("\\","/").split("/")[-1]
            ncols  = "3 colonnes (t, u, y)" if has_u else "2 colonnes (t, y)"
            self.lbl_file.setText(f"✓ {fname}\n{len(t)} pts — {ncols}")
            self.lbl_file.setStyleSheet(f"color:{ACCENT4};border:none;")
            self.btn_clear_data.setEnabled(True)
            self.btn_ident.setEnabled(True)
            self.id_box.setVisible(False)
            self.sig_data_loaded.emit(t, y, u_meas)
        except Exception as e:
            QMessageBox.critical(self,"Erreur d'import",
                f"Impossible de lire :\n{e}\n\n"
                "Format : 2 col (t,y) ou 3 col (t,u,y).")

    def _clear_data(self):
        self.lbl_file.setText("Aucun fichier chargé")
        self.lbl_file.setStyleSheet(f"color:{TEXT_MUTED};border:none;")
        self.btn_clear_data.setEnabled(False)
        self.btn_ident.setEnabled(False)
        self.id_box.setVisible(False)
        self._id_result = None
        self.sig_data_cleared.emit()

    # ── Résultats identification ───────────────────────────────────────────────
    def identification_done(self, result):
        self._id_result = result
        self.btn_ident.setEnabled(True)
        self.btn_ident.setText("⚡  Identifier")
        # Vider anciens labels params
        for lb in self._id_param_labels.values(): lb.setParent(None)
        self._id_param_labels.clear()
        ibl = self.id_box.layout()
        insert_idx = 1
        for name, val in result["params"].items():
            lb = result_label(name); lb.setText(f"{name} : {val:.4f}")
            ibl.insertWidget(insert_idx, lb)
            self._id_param_labels[name] = lb; insert_idx += 1
        r2  = result["r2"]
        col = ACCENT4 if r2>.99 else (ACCENT3 if r2>.95 else ACCENT2)
        self._id_labels["r2"].setText(f"R²   : {r2:.5f}")
        self._id_labels["r2"].setStyleSheet(
            f"color:{col};border:none;font-weight:bold;")
        self._id_labels["rmse"].setText(f"RMSE : {result['rmse']:.5f}")
        self.id_box.setVisible(True)

    def _apply_id(self):
        if self._id_result is None: return
        for name, val in self._id_result["params"].items():
            self.set_slider(name, val)
        self.sig_refresh.emit()


# ══════════════════════════════════════════════════════════════════════════════
#  FENÊTRE PRINCIPALE
# ══════════════════════════════════════════════════════════════════════════════
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Identification LTI — Entrées multiples & Bode")
        self.setMinimumSize(1280, 760)
        self._t_data = self._y_data = self._u_data_meas = None

        self._refresh_timer = QTimer(self)
        self._refresh_timer.setSingleShot(True)
        self._refresh_timer.setInterval(35)
        self._refresh_timer.timeout.connect(self._do_refresh)

        self.setStyleSheet(
            f"QMainWindow,QWidget{{background:{BG_MAIN};color:{TEXT};}}"
            + GBX_STYLE + BTN_STYLE +
            f"QLabel{{border:none;}}"
            f"QTabWidget::pane{{border:1px solid {BORDER};border-radius:8px;"
            f"background:{BG_PANEL};}}"
            f"QTabBar::tab{{background:{BG_CARD};color:{TEXT_MUTED};"
            f"border:1px solid {BORDER};border-bottom:none;"
            f"padding:7px 20px;font-family:{MONO};font-size:9px;letter-spacing:1px;}}"
            f"QTabBar::tab:selected{{background:{BG_PANEL};color:{ACCENT};"
            f"border-bottom:2px solid {ACCENT};}}"
        )

        central = QWidget(); self.setCentralWidget(central)
        root = QHBoxLayout(central)
        root.setContentsMargins(16,16,16,16); root.setSpacing(16)

        # ── Panneau gauche ────────────────────────────────────────────────────
        self.panel = ParamPanel(); self.panel.setFixedWidth(295)
        self.panel.sig_refresh.connect(self._schedule_refresh)
        self.panel.sig_data_loaded.connect(self._on_data_loaded)
        self.panel.sig_data_cleared.connect(self._on_data_cleared)
        self.panel.sig_identify.connect(self._run_identification)
        root.addWidget(self.panel)

        # ── Colonne centrale droite ───────────────────────────────────────────
        right = QVBoxLayout(); right.setSpacing(8)

        # Panneau entrée (compact, horizontal)
        self.input_panel = InputPanel()
        self.input_panel.changed.connect(self._schedule_refresh)
        self.input_panel.csv_loaded.connect(self._on_input_csv)
        right.addWidget(self.input_panel)

        # Onglets
        self.tabs = QTabWidget()
        self.time_canvas = TimeCanvas()
        self.bode_canvas = BodeCanvas()
        self.tabs.addTab(self.time_canvas, "📈  Réponse temporelle")
        self.tabs.addTab(self.bode_canvas, "📊  Diagramme de Bode")
        self.tabs.currentChanged.connect(lambda _: self._schedule_refresh())
        right.addWidget(self.tabs, stretch=1)
        root.addLayout(right, stretch=1)

        self._do_refresh()

    # ── données ───────────────────────────────────────────────────────────────
    def _on_data_loaded(self, t, y, u_meas):
        self._t_data, self._y_data, self._u_data_meas = t, y, u_meas
        self.time_canvas.set_data(t, y, u_meas)
        self._do_refresh()

    def _on_data_cleared(self):
        self._t_data = self._y_data = self._u_data_meas = None
        self.time_canvas.clear_data()
        self._do_refresh()

    def _on_input_csv(self, t_u, u_data):
        # L'entrée CSV est gérée directement par input_panel.get_u()
        self._schedule_refresh()

    # ── refresh ───────────────────────────────────────────────────────────────
    def _schedule_refresh(self): self._refresh_timer.start()

    def _do_refresh(self):
        model  = self.panel.current_model()
        params = self.panel.get_params()
        nc, dc = self.panel.get_custom()
        if self.tabs.currentIndex() == 0:
            self.time_canvas.redraw(model, params, self.input_panel, nc, dc)
        else:
            self.bode_canvas.redraw(model, params, nc, dc)

    # ── identification ────────────────────────────────────────────────────────
    def _run_identification(self):
        if self._t_data is None:
            self.panel.btn_ident.setEnabled(True)
            self.panel.btn_ident.setText("⚡  Identifier")
            return
        model  = self.panel.current_model()
        nc, dc = self.panel.get_custom()

        # Entrée : mesurée si disponible, sinon générée depuis le panneau
        if self._u_data_meas is not None:
            u_id = self._u_data_meas
        else:
            u_id = self.input_panel.get_u(self._t_data)

        self.panel.btn_ident.setText("⏳  Calcul…")
        QApplication.processEvents()

        try:
            result = identify(model, self._t_data, self._y_data, u_id, nc, dc)
            if model == "FT personnalisée" and "num_opt" in result:
                self.panel.apply_custom_result(result["num_opt"], result["den_opt"])
            self.time_canvas.set_fit(result["y_fit"], result)
            self.panel.identification_done(result)
            self._do_refresh()
        except Exception as e:
            self.panel.btn_ident.setEnabled(True)
            self.panel.btn_ident.setText("⚡  Identifier")
            QMessageBox.critical(self, "Erreur d'identification", str(e))


# ══════════════════════════════════════════════════════════════════════════════
#  POINT D'ENTRÉE
# ══════════════════════════════════════════════════════════════════════════════
if __name__ == "__main__":
    import multiprocessing
    multiprocessing.set_start_method("spawn", force=True)

    app = QApplication(sys.argv)
    app.setStyle("Fusion")
    palette = QPalette()
    for role, color in [
        (QPalette.ColorRole.Window,          BG_MAIN),
        (QPalette.ColorRole.WindowText,      TEXT),
        (QPalette.ColorRole.Base,            BG_CARD),
        (QPalette.ColorRole.AlternateBase,   BG_PANEL),
        (QPalette.ColorRole.Text,            TEXT),
        (QPalette.ColorRole.Button,          BG_PANEL),
        (QPalette.ColorRole.ButtonText,      TEXT),
        (QPalette.ColorRole.Highlight,       ACCENT),
        (QPalette.ColorRole.HighlightedText, BG_MAIN),
    ]:
        palette.setColor(role, QColor(color))
    app.setPalette(palette)

    win = MainWindow()
    win.show()
    sys.exit(app.exec())
