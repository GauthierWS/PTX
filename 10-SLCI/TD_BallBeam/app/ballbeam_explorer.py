#!/usr/bin/env python3
"""
Ball on beam : explorateur de correcteurs (version Python).

Trace en direct le diagramme de Bode de la FTBO (réel et asymptotique) et la réponse à un
échelon de consigne x_c = 10 cm, avec les marges, les pôles de la boucle fermée et le
cahier des charges du TD.

Modèles du servomoteur : 1 = gain pur (theta = theta_c), 2 = premier ordre 1/(1 + tau p).
Correcteurs : P, PD = Kp (1 + Td p), avance de phase = Kc (1 + aT p)/(1 + T p).
On règle directement les produits Kp*k et Kc*k (en s^-2), avec k = 5g/7 ~ 7 m.s^-2.rad^-1.

Dépendances : numpy, matplotlib (pip install numpy matplotlib).
Lancement   : python3 ballbeam_explorer.py
"""
import textwrap
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider, RadioButtons, CheckButtons, Button

K_BILLE = 7.0
W = np.logspace(-1, 3, 800)

# ----------------------------------------------------------------------------- modèle
def ftbo(st, model):
    """FTBO = K * prod(1 + z p) / [p^2 * prod(1 + c p)]  ->  (K, zéros, pôles)."""
    z, pl = [], []
    if st["corr"] == "P":
        K = st["Kpk"]
    elif st["corr"] == "PD":
        K = st["Kpk"]; z.append(st["Td"])
    else:
        K = st["Kck"]; z.append(st["a"] * st["T"]); pl.append(st["T"])
    if model == 2:
        pl.append(st["tau"])
    return K, z, pl


def freq(H, w, asym=False):
    """Gain (dB) et phase (°), phase calculée comme somme d'arguments."""
    K, z, pl = H
    w = np.asarray(w, dtype=float)
    g = 20 * np.log10(K) - 40 * np.log10(w)
    ph = np.full_like(w, -180.0)
    for c in z:
        if asym:
            g = g + np.where(c * w > 1, 20 * np.log10(c * w), 0); ph = ph + np.where(c * w > 1, 90, 0)
        else:
            g = g + 10 * np.log10(1 + (c * w) ** 2); ph = ph + np.degrees(np.arctan(c * w))
    for c in pl:
        if asym:
            g = g - np.where(c * w > 1, 20 * np.log10(c * w), 0); ph = ph - np.where(c * w > 1, 90, 0)
        else:
            g = g - 10 * np.log10(1 + (c * w) ** 2); ph = ph - np.degrees(np.arctan(c * w))
    return g, ph


def polys(H):
    """Numérateur et dénominateur de la FTBO (numpy : puissances décroissantes)."""
    K, z, pl = H
    N = np.array([K])
    D = np.array([1.0, 0.0, 0.0])            # p^2
    for c in z:
        N = np.polymul(N, [c, 1])
    for c in pl:
        D = np.polymul(D, [c, 1])
    return N, D


def step_response(H, tmax):
    """Réponse indicielle de N/(N+D) : forme compagne + Runge-Kutta 4."""
    N, D = polys(H)
    Den = np.polyadd(N, D)
    poles = np.roots(Den)
    a = Den / Den[0]
    n = len(a) - 1
    b = np.zeros(n); Nn = N / Den[0]; b[n - len(Nn):] = Nn      # numérateur de degré < n
    A = np.zeros((n, n)); A[:-1, 1:] = np.eye(n - 1); A[-1, :] = -a[::-1][:-1]
    Bv = np.zeros(n); Bv[-1] = 1.0
    Cv = b[::-1]
    fastest = max(np.abs(poles).max(), 1.0)
    dt = min(tmax / 2000, 0.2 / fastest)
    ns = int(np.ceil(tmax / dt))
    x = np.zeros(n); T = [0.0]; Y = [0.0]
    f = lambda x: A @ x + Bv
    every = max(1, ns // 1500)
    for k in range(1, ns + 1):
        k1 = f(x); k2 = f(x + dt / 2 * k1); k3 = f(x + dt / 2 * k2); k4 = f(x + dt * k3)
        x = x + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if k % every == 0:
            y = Cv @ x; T.append(k * dt); Y.append(y)
            if abs(y) > 1e3:
                break
    return np.array(T), np.array(Y), poles


def _bisect(fn, lo, hi):
    """Racine de fn entre lo et hi (changement de signe), en échelle log."""
    flo = fn(lo)
    for _ in range(60):
        mid = np.sqrt(lo * hi); fm = fn(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return np.sqrt(lo * hi)


def margins(H):
    g, ph = freq(H, W)
    gain = lambda w: freq(H, [w])[0][0]
    phase = lambda w: freq(H, [w])[1][0] + 180
    wc = phc = w180 = MG = None
    i = np.where((g[:-1] > 0) & (g[1:] <= 0))[0]
    if len(i):
        wc = _bisect(gain, W[i[0]], W[i[0] + 1]); phc = phase(wc) - 180
    s = ph + 180
    j = np.where((np.abs(s[:-1]) > 1e-9) & (np.abs(s[1:]) > 1e-9) & (np.sign(s[:-1]) != np.sign(s[1:])))[0]
    if len(j):
        w180 = _bisect(phase, W[j[0]], W[j[0] + 1]); MG = -gain(w180)
    flat = bool(np.all(np.abs(s) < 1e-9))
    above = phase(1.0) > 0
    return dict(wc=wc, phc=phc, Mphi=None if wc is None else 180 + phc, w180=w180, MG=MG, flat=flat, above=above)


def indicators(T, Y):
    i = int(np.argmax(Y)); D1 = Y[i] - 1
    out = np.where(np.abs(Y - 1) > 0.05)[0]
    t5 = T[out[-1] + 1] if len(out) and out[-1] + 1 < len(T) else None
    return D1, T[i], t5

# ----------------------------------------------------------------------------- interface
st = dict(model=2, tau=0.02, corr="AV", Kpk=4.0, Td=1.0, Kck=3.0, a=9.0, T=1 / 9, tmax=4.0,
          compare=False, asym=True, showC=False)

fig = plt.figure(figsize=(15, 8.6))
fig.canvas.manager.set_window_title("Ball on beam : explorateur de correcteurs")
axG = fig.add_axes([0.30, 0.55, 0.33, 0.38])
axP = fig.add_axes([0.30, 0.08, 0.33, 0.38], sharex=axG)
axS = fig.add_axes([0.68, 0.55, 0.30, 0.38])
axT = fig.add_axes([0.68, 0.04, 0.30, 0.44]); axT.axis("off")

ax_model = fig.add_axes([0.02, 0.86, 0.22, 0.09]); ax_model.set_title("Servomoteur", fontsize=10, loc="left")
rb_model = RadioButtons(ax_model, ["Modèle 1 : gain pur", "Modèle 2 : 1er ordre"], active=1)
ax_corr = fig.add_axes([0.02, 0.72, 0.22, 0.11]); ax_corr.set_title("Correcteur", fontsize=10, loc="left")
rb_corr = RadioButtons(ax_corr, ["P", "PD", "Avance de phase"], active=2)
ax_chk = fig.add_axes([0.02, 0.58, 0.22, 0.11])
cb = CheckButtons(ax_chk, ["Superposer l'autre modèle", "Asymptotes", "Bode du correcteur"], [False, True, False])

def mk(y, label, vmin, vmax, val, step=None, fmt="%.2f"):
    ax = fig.add_axes([0.06, y, 0.16, 0.025])
    return Slider(ax, label, vmin, vmax, valinit=val, valstep=step, valfmt=fmt)

s_tau = mk(0.52, "τ (s)", 0.005, 0.2, st["tau"], 0.005, "%.3f")
s_Kpk = mk(0.47, "Kp·k", 0.5, 40, st["Kpk"], 0.5, "%.1f")
s_Td = mk(0.42, "Td (s)", 0.01, 3, st["Td"], 0.01)
s_Kck = mk(0.37, "Kc·k", 0.2, 60, st["Kck"], 0.1, "%.1f")
s_a = mk(0.32, "a", 1.5, 30, st["a"], 0.5, "%.1f")
s_T = mk(0.27, "T (s)", 0.01, 1, st["T"], 0.001, "%.3f")
s_tmax = mk(0.22, "durée (s)", 1, 20, st["tmax"], 1, "%.0f")
b_xi = Button(fig.add_axes([0.02, 0.15, 0.10, 0.04]), "Td pour ξ = 1")
b_wm = Button(fig.add_axes([0.13, 0.15, 0.11, 0.04]), "Kc pour ωc0dB = ωm")
b_p = [Button(fig.add_axes([0.02 + 0.075 * (i % 3), 0.09 - 0.045 * (i // 3), 0.07, 0.035]), lab)
       for i, lab in enumerate(["P gain pur", "P 1er ordre", "PD 1er ordre", "AV gain pur", "AV 1er ordre", "PD Td<τ"])]
PRESETS = [dict(model=1, corr="P", tmax=10), dict(model=2, corr="P", compare=True, tmax=15), dict(model=2, corr="PD"),
           dict(model=1, corr="AV"), dict(model=2, corr="AV"), dict(model=2, corr="PD", Td=0.015, tmax=10)]
BASE = dict(model=2, tau=0.02, corr="AV", Kpk=4.0, Td=1.0, Kck=3.0, a=9.0, T=1 / 9, tmax=4.0, compare=False)

busy = [False]

def analyse(model):
    H = ftbo(st, model)
    m = margins(H)
    T, Y, poles = step_response(H, st["tmax"])
    stable = np.all(poles.real < -1e-7)
    limite = (not stable) and np.all(poles.real <= 1e-7)
    ind = indicators(T, Y) if stable else None
    return H, m, T, Y, poles, stable, limite, ind

def fnum(v, d=2):
    return "—" if v is None else f"{v:.{d}f}".replace(".", ",")

def redraw(_=None):
    if busy[0]:
        return
    H, m, T, Y, poles, stable, limite, ind = analyse(st["model"])
    other = 1 if st["model"] == 2 else 2
    B = analyse(other) if st["compare"] else None
    for ax in (axG, axP, axS):
        ax.cla()
    g, ph = freq(H, W)
    if st["asym"]:
        ga, pa = freq(H, W, asym=True)
        axG.semilogx(W, ga, "--", color="0.55", lw=1.3, label="asymptotes")
        axP.semilogx(W, pa, "--", color="0.55", lw=1.3)
    if B:
        g2, p2 = freq(B[0], W)
        axG.semilogx(W, g2, ":", color="#c76a00", lw=2, label=f"modèle {other}")
        axP.semilogx(W, p2, ":", color="#c76a00", lw=2)
    if st["showC"]:
        _, z, pl = ftbo(st, 1)
        gc, pc = freq((1.0, z, pl), W)
        gc += 40 * np.log10(W); pc += 180          # retirer le 1/p^2 : correcteur seul
        axG.semilogx(W, gc, color="#1b7a3c", lw=1.6, label="C(p)/K")
        axP.semilogx(W, pc, color="#1b7a3c", lw=1.6)
    axG.semilogx(W, g, color="#00468c", lw=2.2, label=f"FTBO (modèle {st['model']})")
    axP.semilogx(W, ph, color="#00468c", lw=2.2)
    axG.axhline(0, color="k", lw=0.8); axP.axhline(-180, color="k", lw=0.8)
    if m["wc"]:
        axG.axvline(m["wc"], color="#b3261e", ls="--", lw=1)
        axP.axvline(m["wc"], color="#b3261e", ls="--", lw=1)
        if abs(m["Mphi"]) > 0.3:
            axP.annotate("", (m["wc"], m["phc"]), (m["wc"], -180), arrowprops=dict(arrowstyle="<->", color="#b3261e", lw=2))
        axP.text(m["wc"] * 1.12, (m["phc"] - 180) / 2, f"Mφ = {fnum(m['Mphi'], 1)}°", color="#b3261e", fontweight="bold")
    if m["w180"]:
        g180 = freq(H, [m["w180"]])[0][0]
        axG.annotate("", (m["w180"], g180), (m["w180"], 0), arrowprops=dict(arrowstyle="<->", color="#7a1fa2", lw=2))
        axG.text(m["w180"] * 1.12, g180 / 2, f"MG = {fnum(m['MG'], 1)} dB", color="#7a1fa2", fontweight="bold")
        axP.axvline(m["w180"], color="#7a1fa2", ls="--", lw=1)
    axG.set_ylim(-100, 60); axG.set_ylabel("G (dB)"); axG.grid(True, which="both", alpha=0.3); axG.legend(fontsize=8, loc="lower left")
    axG.set_title("Bode de la FTBO", loc="left", fontsize=11, color="#00468c")
    lo = min(-270, np.floor(ph.min() / 45) * 45); hi = max(-90, np.ceil(max(ph.max(), 90 if st["showC"] else -90) / 45) * 45)
    axP.set_ylim(lo, hi); axP.set_yticks(np.arange(lo, hi + 1, 45)); axP.set_xlim(0.1, 1000)
    axP.set_xlabel("ω (rad/s)"); axP.set_ylabel("φ (°)"); axP.grid(True, which="both", alpha=0.3)
    # réponse indicielle
    clip = lambda y: np.clip(10 * y, -60, 60)
    axS.axhspan(9.5, 10.5, color="#1b7a3c", alpha=0.12)
    axS.axhline(10, color="0.5", ls="--", lw=1)
    if B:
        axS.plot(B[2], clip(B[3]), "--", color="#c76a00", lw=1.8, label=f"modèle {other}")
    axS.plot(T, clip(Y), color="#00468c", lw=2.2, label=f"modèle {st['model']}")
    if ind:
        D1, tpk, t5 = ind
        if D1 > 0.005:
            axS.annotate("", (tpk, 10 * (1 + D1)), (tpk, 10), arrowprops=dict(arrowstyle="<->", color="#b3261e", lw=2))
            axS.text(tpk + 0.03 * st["tmax"], 10 * (1 + D1), f"D₁ = {fnum(100 * D1, 1)} %", color="#b3261e")
        if t5:
            axS.axvline(t5, color="#1b7a3c", ls="--", lw=1)
            axS.text(t5 + 0.02 * st["tmax"], 1, f"t₅% = {fnum(t5)} s", color="#1b7a3c")
    axS.set_xlim(0, st["tmax"]); axS.set_xlabel("t (s)"); axS.set_ylabel("x (cm)"); axS.grid(alpha=0.3)
    axS.set_ylim(min(0, np.floor(clip(Y).min())), max(14, np.ceil(clip(Y).max()) + 1))
    axS.legend(fontsize=8, loc="lower right")
    axS.set_title("Réponse à un échelon x_c = 10 cm", loc="left", fontsize=11, color="#00468c")
    # texte pédagogique
    axT.cla(); axT.axis("off")
    etat = "STABLE" if stable else ("JUSTE OSCILLANT" if limite else "INSTABLE")
    mg = (f"{fnum(m['MG'], 1)} dB (ω-180 = {fnum(m['w180'], 1)} rad/s)" if m["w180"]
          else ("infinie (la phase ne coupe jamais -180°)" if (m["above"] and not m["flat"]) else "— (phase ≤ -180°)"))
    lines = [f"État de la boucle fermée : {etat}",
             f"ωc0dB = {fnum(m['wc'])} rad/s     Mφ = {fnum(m['Mphi'], 1)}°   (CdC ≥ 45°)",
             f"Marge de gain : {mg}   (CdC ≥ 10 dB)"]
    if ind:
        lines.append(f"D1 = {fnum(100 * ind[0], 1)} %  (CdC ≤ 30 %)     t5% = {fnum(ind[2])} s  (CdC ≤ 2,5 s)")
    lines.append("Pôles BF : " + "  ".join(f"{p.real:.2f}{'' if abs(p.imag) < 1e-6 else f'{p.imag:+.2f}j'}" for p in sorted(poles, key=lambda p: -p.real)))
    lines.append("")
    if st["corr"] == "P":
        lines += ["P : augmenter Kp déplace ωc0dB = √(Kp·k) mais ne remonte pas la phase.",
                  "Gain pur : φ = -180° partout, Mφ = 0° (ξ = 0, oscillations entretenues).",
                  "1er ordre : coefficient en p nul -> instable quel que soit Kp."]
    elif st["corr"] == "PD":
        xi = st["Td"] * np.sqrt(st["Kpk"]) / 2
        lines += [f"PD : zéro en -1/Td = {-1 / st['Td']:.2f} s⁻¹, jusqu'à +90° de phase. Sans servo : ξ = {xi:.2f}.",
                  "Le dépassement existe même pour ξ ≥ 1 : effet du zéro de la FTBF.",
                  f"Avec servo : stable ⟺ Td > τ  (Td = {st['Td']:.3f} s, τ = {st['tau']:.3f} s).",
                  "Défaut : gain non borné en HF (bruit), PD pur non réalisable."]
    else:
        wm = 1 / (st["T"] * np.sqrt(st["a"])); phim = np.degrees(np.arcsin((st["a"] - 1) / (st["a"] + 1)))
        lines += [f"Avance : ωm = 1/(T√a) = {wm:.2f} rad/s, φm = {phim:.1f}°, gain en ωm = 10 log a = {10 * np.log10(st['a']):.1f} dB.",
                  "Réglage optimal : Kc tel que ωc0dB = ωm (bouton).",
                  "Gain borné à 20 log a en HF : PD filtré, réalisable."]
        if st["model"] == 2 and m["wc"]:
            lines.append(f"Le servo retire arctan(τ·ωc0dB) ≈ {np.degrees(np.arctan(st['tau'] * m['wc'])):.1f}° et rend MG finie.")
    if B:
        e2 = "stable" if B[5] else ("juste oscillant" if B[6] else "instable")
        lines += ["", f"Comparaison : modèle {st['model']} {etat.lower()}, modèle {other} {e2}."]
    col = "#1b7a3c" if stable else ("#c76a00" if limite else "#b3261e")
    axT.text(0, 1, lines[0], fontsize=12, fontweight="bold", color=col, va="top", transform=axT.transAxes)
    body = "\n".join("\n".join(textwrap.wrap(l, 78)) if l else "" for l in lines[1:])
    axT.text(0, 0.92, body, fontsize=9.5, va="top", transform=axT.transAxes, linespacing=1.6)
    fig.canvas.draw_idle()

def set_sliders():
    busy[0] = True
    for s, k in [(s_tau, "tau"), (s_Kpk, "Kpk"), (s_Td, "Td"), (s_Kck, "Kck"), (s_a, "a"), (s_T, "T"), (s_tmax, "tmax")]:
        s.set_val(st[k])
    rb_model.set_active(st["model"] - 1)
    rb_corr.set_active(["P", "PD", "AV"].index(st["corr"]))
    if cb.get_status()[0] != st["compare"]:
        cb.set_active(0)
    busy[0] = False
    redraw()

def on_slider(key):
    def f(v):
        st[key] = float(v); redraw()
    return f

for s, k in [(s_tau, "tau"), (s_Kpk, "Kpk"), (s_Td, "Td"), (s_Kck, "Kck"), (s_a, "a"), (s_T, "T"), (s_tmax, "tmax")]:
    s.on_changed(on_slider(k))
rb_model.on_clicked(lambda lab: (st.update(model=1 if lab.startswith("Modèle 1") else 2), redraw()))
rb_corr.on_clicked(lambda lab: (st.update(corr={"P": "P", "PD": "PD"}.get(lab, "AV")), redraw()))
def on_check(lab):
    stat = cb.get_status(); st.update(compare=stat[0], asym=stat[1], showC=stat[2]); redraw()
cb.on_clicked(on_check)
b_xi.on_clicked(lambda e: (st.update(Td=min(3, 2 / np.sqrt(st["Kpk"]))), set_sliders()))
def wm_click(e):
    wm = 1 / (st["T"] * np.sqrt(st["a"])); st["Kck"] = min(60, wm ** 2 / np.sqrt(st["a"])); set_sliders()
b_wm.on_clicked(wm_click)
for btn, pr in zip(b_p, PRESETS):
    btn.on_clicked(lambda e, pr=pr: (st.update(BASE), st.update(pr), set_sliders()))
fig.text(0.02, 0.125, "Scénarios du TD :", fontsize=9)

redraw()
plt.show()
