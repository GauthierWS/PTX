#!/usr/bin/env python3
"""Génère les données pgfplots et les figures du TD « gamme stabilité ».

Chaque FTBO est décrite par ses facteurs élémentaires :
  K, classe n (p^-n), zéros (constantes de temps), pôles (constantes de temps),
  seconds ordres (w0, xi) au dénominateur, retard T.
Sorties : data/*.dat, figs/gXX.tex (figure avec annotations \\ifcorrige),
          resultats.tex (macros des valeurs lues), et un résumé console.
"""
import numpy as np, os, sys

OUT = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(OUT, 'data'); F = os.path.join(OUT, 'figs')
os.makedirs(D, exist_ok=True); os.makedirs(F, exist_ok=True)


class FTBO:
    def __init__(s, K, n=0, zeros=(), poles=(), so=(), T=0.0):
        s.K, s.n, s.zeros, s.poles, s.so, s.T = K, n, list(zeros), list(poles), list(so), T

    def gain(s, w):
        w = np.asarray(w, float)
        g = 20*np.log10(s.K) - 20*s.n*np.log10(w)
        for t in s.zeros: g += 10*np.log10(1+(t*w)**2)
        for t in s.poles: g -= 10*np.log10(1+(t*w)**2)
        for w0, xi in s.so:
            u = w/w0; g -= 10*np.log10((1-u**2)**2+(2*xi*u)**2)
        return g

    def phase(s, w):
        w = np.asarray(w, float)
        ph = -90.0*s.n + 0*w
        for t in s.zeros: ph += np.degrees(np.arctan(t*w))
        for t in s.poles: ph -= np.degrees(np.arctan(t*w))
        for w0, xi in s.so:
            u = w/w0; ph -= np.degrees(np.arctan2(2*xi*u, 1-u**2))
        ph -= np.degrees(s.T*w)
        return ph

    def asym(s, w):
        w = np.asarray(w, float)
        g = 20*np.log10(s.K) - 20*s.n*np.log10(w)
        for t in s.zeros: g += np.where(w > 1/t, 20*np.log10(w*t), 0)
        for t in s.poles: g -= np.where(w > 1/t, 20*np.log10(w*t), 0)
        for w0, xi in s.so: g -= np.where(w > w0, 40*np.log10(w/w0), 0)
        return g

    def breaks(s):
        b = [1/t for t in s.zeros+s.poles] + [w0 for w0, _ in s.so]
        return sorted(b)

    def polys(s):
        """Numérateur et dénominateur (coefficients puissances décroissantes), sans retard."""
        num = np.array([s.K], float); den = np.array([1.0])
        for t in s.zeros: num = np.polymul(num, [t, 1])
        for t in s.poles: den = np.polymul(den, [t, 1])
        for w0, xi in s.so: den = np.polymul(den, [1/w0**2, 2*xi/w0, 1])
        den = np.polymul(den, [1]+[0]*s.n)
        return num, den


def crossings(f, target, wmin, wmax):
    w = np.logspace(np.log10(wmin), np.log10(wmax), 20000)
    y = f(w)-target
    res = []
    for i in np.where(np.sign(y[:-1]) * np.sign(y[1:]) < 0)[0]:
        a, b = np.log10(w[i]), np.log10(w[i+1])
        for _ in range(60):
            m = (a+b)/2
            if np.sign(f(10**a)-target) == np.sign(f(10**m)-target): a = m
            else: b = m
        res.append(10**((a+b)/2))
    return res


def margins(H, wmin=1e-3, wmax=1e4):
    wc = crossings(H.gain, 0, wmin, wmax)
    w180 = crossings(H.phase, -180, wmin, wmax)
    Mphi = [180+H.phase(x) for x in wc]
    MG = [-H.gain(x) for x in w180]
    return wc, Mphi, w180, MG


def step(H, tmax, N=4000):
    """Réponse indicielle de la BF à retour unitaire (pas de retard)."""
    num, den = H.polys()
    dcl = np.polyadd(den, num)
    ncl = num
    a = dcl/dcl[0]; b = np.concatenate([np.zeros(len(a)-len(ncl)), ncl])/dcl[0]
    n = len(a)-1
    A = np.zeros((n, n)); A[:-1, 1:] = np.eye(n-1); A[-1, :] = -a[1:][::-1]
    B = np.zeros(n); B[-1] = 1
    # sortie y = sum (b_i - b0 a_i) x
    b0 = b[0]; C = (b[1:]-b0*a[1:])[::-1]
    dt = tmax/N; x = np.zeros(n); t = np.linspace(0, tmax, N+1); y = [b0]
    f = lambda x: A@x+B
    for _ in range(N):
        k1 = f(x); k2 = f(x+dt/2*k1); k3 = f(x+dt/2*k2); k4 = f(x+dt*k3)
        x = x+dt/6*(k1+2*k2+2*k3+k4); y.append(C@x+b0)
    return t, np.array(y)



def sim_cl(H, tmax, N=20000):
    """Réponse indicielle BF (retour unitaire), retard éventuel, intégration RK4 à entrée bloquée."""
    num, den = H.polys()
    a = den/den[0]; b = np.concatenate([np.zeros(len(a)-len(num)), num])/den[0]
    n = len(a)-1
    A = np.zeros((n, n)); A[:-1, 1:] = np.eye(n-1); A[-1, :] = -a[1:][::-1]
    B = np.zeros(n); B[-1] = 1
    b0 = b[0]; C = (b[1:]-b0*a[1:])[::-1]
    dt = tmax/N; nd = int(round(H.T/dt)); t = np.linspace(0, tmax, N+1)
    x = np.zeros(n); y = np.zeros(N+1); ebuf = [0.0]*(nd+1) if nd > 0 else None
    for i in range(N):
        e = 1-y[i]
        if nd > 0: ebuf.append(e); u = ebuf.pop(0)
        else: u = e
        f = lambda x: A@x+B*u
        k1 = f(x); k2 = f(x+dt/2*k1); k3 = f(x+dt/2*k2); k4 = f(x+dt*k3)
        x = x+dt/6*(k1+2*k2+2*k3+k4); y[i+1] = C@x+b0*u
    return t, y


def t5(t, y):
    yf = y[-1]; out = np.where(np.abs(y-yf) > 0.05*abs(yf))[0]
    return t[out[-1]+1] if len(out) else 0.0


def fr(x, d=1):
    s = f"{x:.{d}f}"
    return s.replace('.', '{,}')


def sig(x):
    """2 à 3 chiffres significatifs, format français."""
    if x >= 100: return fr(x, 0)
    if x >= 10: return fr(x, 1) if x < 20 else fr(x, 0)
    if x >= 1: return fr(x, 1) if x >= 2 else fr(x, 2)
    return fr(x, 2)


# ------------------------------------------------------------------ cas
CASES = [
 # id, FTBO, (wmin,wmax), (gmin,gmax,gstep), (phmin,phmax), black, asym
 ('g1',  FTBO(10, 0, poles=[0.1]),                      (0.1, 1e4), (-60, 40, 20), (-180, 0),   False, True),
 ('g2',  FTBO(10, 1, poles=[0.1]),                      (0.1, 1e3), (-60, 40, 20), (-180, -90), False, True),
 ('g3',  FTBO(20, 0, poles=[1, 0.1, 0.02]),             (0.1, 1e3), (-80, 40, 20), (-270, 0),   False, True),
 ('g4',  FTBO(4, 1, poles=[0.5, 0.05]),                 (0.1, 1e3), (-100, 40, 20),(-270, -90), False, True),
 ('g5',  FTBO(5, 0, so=[(10, 0.2)]),                    (0.1, 1e3), (-60, 40, 20), (-180, 0),   True,  True),
 ('g6',  FTBO(10, 1, zeros=[0.2], poles=[0.5]),         (0.1, 1e3), (-40, 60, 20), (-180, -45), False, False),
 ('g7',  FTBO(10, 1, zeros=[1], poles=[1, 0.1, 0.02]),  (0.1, 1e3), (-80, 40, 20), (-270, -90), True,  False),
 ('g8',  FTBO(100, 1, zeros=[0.1], poles=[1, 0.1, 0.02]),(0.1, 1e3),(-80, 60, 20), (-270, -90), False, False),
 ('g9',  FTBO(10, 2, zeros=[0.5], poles=[0.02]),        (0.1, 1e3), (-60, 60, 20), (-225, -90), True,  True),
 ('g10', FTBO(50, 1, poles=[0.1, 0.05]),                (0.5, 200), (-40, 40, 10), (-270, -90), 'seul', False),
 ('g11', FTBO(5, 0, poles=[0.5], T=0.1),                (0.1, 100), (-40, 20, 10), (-360, 0),   False, False),
 ('g12', FTBO(10, 2, zeros=[0.02], poles=[0.1]),        (0.1, 1e3), (-80, 60, 20), (-270, -135),False, False),
]
TMAX = {'g1': 0.1, 'g2': 2, 'g3': 3, 'g4': 6, 'g5': 3, 'g6': 3, 'g7': 2, 'g8': 4, 'g9': 3, 'g10': 3, 'g11': 4, 'g12': 4}
BLACKX = {'g5': (-225, 0), 'g7': (-270, -90), 'g9': (-225, -90), 'g10': (-270, -90)}
ROMAN = {f'g{i}': str(i) for i in range(1, 13)}


def write_dat(name, cols, header):
    with open(os.path.join(D, name), 'w') as f:
        f.write(header+'\n')
        for row in zip(*cols): f.write(' '.join(f'{v:.5g}' for v in row)+'\n')


def nichols_contours():
    for MdB in [1, 2.3, 6, 12]:
        M = 10**(MdB/20)
        th = np.linspace(-np.pi+1e-4, np.pi-1e-4, 1500)
        T = M*np.exp(1j*th); L = T/(1-T)
        ph = np.degrees(np.angle(L)); ph = np.where(ph > 0, ph-360, ph)
        g = 20*np.log10(np.abs(L))
        o = np.argsort(th)
        # ordonner selon la phase pour un tracé continu (courbe fermée)
        write_dat(f'nichols_{str(MdB).replace(".", "p")}.dat', [ph[o], g[o]], 'p g')


RES = {}
for cid, H, (w0, w1), (gm, gM, gs), (pm, pM), black, asym in CASES:
    w = np.logspace(np.log10(w0), np.log10(w1), 600)
    wc, Mp, w180, MG = margins(H, w0/100, w1*100)
    g, p = H.gain(w), H.phase(w)
    write_dat(f'{cid}.dat', [w, g, p], 'w g p')
    if asym:
        wa = np.array(sorted(set([w0, w1]+[b for b in H.breaks() if w0 < b < w1])))
        write_dat(f'{cid}_asym.dat', [wa, H.asym(wa)], 'w g')
    stable = (all(m > 0 for m in Mp) and all(x > 0 for x in MG))
    r = dict(wc=wc, Mp=Mp, w180=w180, MG=MG, stable=stable, H=H)
    if stable:
        t, y = sim_cl(H, TMAX[cid]); r['t5'] = t5(t, y); r['yf'] = y[-1]
        r['D1'] = max(0, (y.max()-y[-1])/y[-1])
        write_dat(f'{cid}_step.dat', [t[::20], y[::20]], 't y')
        wbf = np.logspace(np.log10(w0), np.log10(w1*10), 4000)
        L = 10**(H.gain(wbf)/20)*np.exp(1j*np.radians(H.phase(wbf)))
        Tm = np.abs(L/(1+L)); Ts = Tm/Tm[0]
        r['Qbf'] = 20*np.log10(Tm.max()/Tm[0])
        r['wbp'] = wbf[np.where(Ts >= 10**(-3/20))[0][-1]]
        r['wbp0'] = wbf[np.where(Tm >= 10**(-3/20))[0][-1]] if Tm.max() > 10**(-3/20) else None
    RES[cid] = r

    # ---------------------------------------------------------- figure Bode
    fig = [f'% {cid} -- généré par gen_gamme.py, ne pas éditer à la main']
    if black != 'seul':
        fig += [r'\begin{tikzpicture}',
                rf'\begin{{axis}}[bodeG,xmode=log,xmin={w0},xmax={w1},ymin={gm},ymax={gM},ytick distance={gs},name=g]',
                rf'  \addplot[courbe] table[x=w,y=g]{{data/{cid}.dat}};']
        cor = []
        if asym: cor.append(rf'  \addplot[cor,dashed] table[x=w,y=g]{{data/{cid}_asym.dat}};')
        for x in wc:
            cor.append(rf'  \draw[cor,densely dotted] (axis cs:{x:.4g},{gm})--(axis cs:{x:.4g},0); \node[pt] at (axis cs:{x:.4g},0){{}};')
            cor.append(rf'  \node[corlab,anchor=south west] at (axis cs:{x:.4g},0){{$\omega_{{c0}}\approx{sig(x)}$}};')
        for x, m in zip(w180, MG):
            gx = float(H.gain(x))
            side = 'left' if (wc and x < wc[0]) else 'right'
            cor.append(rf'  \draw[corarr] (axis cs:{x:.4g},0)--(axis cs:{x:.4g},{gx:.3f}) node[corlab,midway,{side}]{{$M_G\approx{fr(m)}$ dB}};')
        fig += [r'\ifcorrige'] + cor + [r'\fi', r'\end{axis}',
                rf'\begin{{axis}}[bodeP,xmode=log,xmin={w0},xmax={w1},ymin={pm},ymax={pM},at={{(g.south west)}},anchor=north west,yshift=-2mm]',
                rf'  \addplot[courbe] table[x=w,y=p]{{data/{cid}.dat}};',
                rf'  \draw[ref] (axis cs:{w0},-180)--(axis cs:{w1},-180);']
        cor = []
        for x, m in zip(wc, Mp):
            px = float(H.phase(x))
            cor.append(rf'  \draw[cor,densely dotted] (axis cs:{x:.4g},{pM})--(axis cs:{x:.4g},{max(px, -180)+0:.2f});')
            cor.append(rf'  \draw[corarr] (axis cs:{x:.4g},-180)--(axis cs:{x:.4g},{px:.2f}) node[corlab,midway,right]{{$M_\varphi\approx{fr(m, 0)}$°}};')
        for x in w180:
            cor.append(rf'  \draw[cor,densely dotted] (axis cs:{x:.4g},-180)--(axis cs:{x:.4g},{pM}); \node[pt] at (axis cs:{x:.4g},-180){{}};')
            anc = 'north east' if (wc and x < wc[0]) else 'north west'
            cor.append(rf'  \node[corlab,anchor={anc}] at (axis cs:{x:.4g},-180){{$\omega_{{-180°}}\approx{sig(x)}$}};')
        fig += [r'\ifcorrige'] + cor + [r'\fi', r'\end{axis}', r'\end{tikzpicture}']
    with open(os.path.join(F, f'{cid}_bode.tex'), 'w') as f: f.write('\n'.join(fig)+'\n')

    # ---------------------------------------------------------- figure Black
    if black:
        wb = np.logspace(np.log10(w0), np.log10(w1), 600)
        write_dat(f'{cid}_black.dat', [H.phase(wb), H.gain(wb)], 'p g')
        bx0, bx1 = BLACKX.get(cid, (pm, pM))
        fig = [f'% {cid} Black -- généré par gen_gamme.py', r'\begin{tikzpicture}',
               rf'\begin{{axis}}[blackS,xmin={bx0},xmax={bx1},ymin={gm},ymax={gM},ytick distance={gs}]']
        for nm, lab in [('1', '1'), ('2p3', '2,3'), ('6', '6'), ('12', '12')]:
            fig.append(rf'  \addplot[iso] table[x=p,y=g]{{data/nichols_{nm}.dat}};')
        fig += [rf'  \addplot[courbe] table[x=p,y=g]{{data/{cid}_black.dat}};',
                rf'  \draw[ref] (axis cs:-180,{gm})--(axis cs:-180,{gM}); \draw[ref] (axis cs:{bx0},0)--(axis cs:{bx1},0);']
        # marqueurs de pulsation
        marks = [x for x in [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500] if w0 <= x <= w1]
        for x in marks:
            px, gx = float(H.phase(x)), float(H.gain(x))
            if bx0 <= px <= bx1 and gm <= gx <= gM:
                fig.append(rf'  \node[ptw] at (axis cs:{px:.2f},{gx:.2f}){{}}; \node[wlab] at (axis cs:{px:.2f},{gx:.2f}){{{fr(x, 0) if x >= 1 else fr(x, 1)}}};')
        cor = []
        for x, m in zip(wc, Mp):
            px = float(H.phase(x))
            pos = 'above' if m > 0 else 'below left'
            cor.append(rf'  \draw[corarr] (axis cs:-180,0)--(axis cs:{px:.2f},0) node[corlab,midway,{pos}]{{$M_\varphi\approx{fr(m, 0)}$°}};')
        for x, m in zip(w180, MG):
            gx = float(H.gain(x))
            pos = 'left' if m > 0 else 'right'
            cor.append(rf'  \draw[corarr] (axis cs:-180,{gx:.2f})--(axis cs:-180,0) node[corlab,midway,{pos}]{{$M_G\approx{fr(m)}$ dB}};')
        fig += [r'\ifcorrige'] + cor + [r'\fi', r'\end{axis}', r'\end{tikzpicture}']
        with open(os.path.join(F, f'{cid}_black.tex'), 'w') as f: f.write('\n'.join(fig)+'\n')

nichols_contours()

# ------------------------------------------------------------- tableau réponses
def classe_ordre(H):
    num, den = H.polys()
    return H.n, (len(den)-1 if H.T == 0 else '$\\infty$')

rows = []
BONUS = {'g1', 'g2', 'g3', 'g4', 'g5', 'g7', 'g11'}
ORDRE = {'g7': '4 (3)'}
def num(x, d):
    t = fr(x, d) if d is not None else sig(x)
    return f'${t}$'.replace('$-', '$-') if x < 0 else t
for cid, H, *_ in CASES:
    r = RES[cid]; n, o = classe_ordre(H); o = ORDRE.get(cid, o)
    wc = ' ; '.join(sig(x) for x in r['wc']) or '--'
    Mp = ' ; '.join(num(m, 0)+'°' for m in r['Mp']) or '--'
    w180 = ' ; '.join(sig(x) for x in r['w180']) or 'aucune'
    MG = ' ; '.join(num(m, 1)+' dB' for m in r['MG']) or ('non définie' if not r['stable'] else '$+\\infty$')
    st = 'oui' if r['stable'] else '\\textbf{non}'
    if cid in BONUS:
        m = r['Mp'][0]; x = r['wc'][0]
        est = 3/x if m >= 60 else 6/(x*np.tan(np.radians(m)))
        t5s = rf"\rp{{{sig(est)} s ({sig(r['t5'])} s)}}"
    else:
        t5s = r'{\color{gray}--}'
    rows.append(rf'G{ROMAN[cid]}\rule[-3mm]{{0pt}}{{9mm}} & \rp{{{n}}} & \rp{{{o}}} & \rp{{{wc}}} & \rp{{{Mp}}} & \rp{{{w180}}} & \rp{{{MG}}} & \rp{{{st}}} & {t5s}\\\hline')
HEAD = r'''\noindent\begin{tabular}{|>{\centering}m{0.9cm}|>{\centering}m{1.0cm}|>{\centering}m{1.0cm}|>{\centering}m{1.6cm}|>{\centering}m{1.5cm}|>{\centering}m{1.6cm}|>{\centering}m{1.9cm}|>{\centering}m{1.2cm}|>{\centering\arraybackslash}m{3.3cm}|}
\hline
\rowcolor{bleuSI!12}\textbf{Diag.} & \textbf{Classe} & \textbf{Ordre} & $\boldsymbol{\omega_{c0}}$ \textbf{(rad/s)} &
$\boldsymbol{M_\varphi}$ & $\boldsymbol{\omega_{-180°}}$ \textbf{(rad/s)} & $\boldsymbol{M_G}$ & \textbf{Stable ?} &
\textbf{$\boldsymbol{t_{5\%}}$ estimé}\ifcorrige{} \textbf{(simulé)}\fi\\\hline'''
with open(os.path.join(OUT, 'tab_reponses.tex'), 'w') as f: f.write(HEAD+'\n'+'\n'.join(rows)+'\n\\end{tabular}\n')

# ------------------------------------------------------------- appariement
MATCH = [('g3', 'a'), ('g1', 'b'), ('g5', 'c'), ('g2', 'd')]
for cid, lab in MATCH:
    t, y = sim_cl(RES[cid]['H'], 2.0, 20000)
    write_dat(f'app_{lab}.dat', [t[::20], y[::20]], 't y')

for cid, r in RES.items():
    s = f"{cid}: wc={[round(x,3) for x in r['wc']]} Mp={[round(x,1) for x in r['Mp']]} w180={[round(x,3) for x in r['w180']]} MG={[round(x,2) for x in r['MG']]} stable={r['stable']}"
    if r['stable']: s += f" t5={r['t5']:.3f} yf={r['yf']:.3f} D1={r['D1']*100:.1f}% Qbf={r['Qbf']:.2f}dB wbp={r['wbp']:.2f} wbp0={r['wbp0']}"
    print(s)
