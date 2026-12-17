# Données du TD ball on beam : servo à gain pur (Ks = 1) puis servo du 1er ordre (tau)
# Usage : python3 gen_data.py [dossier_sortie]
import numpy as np, scipy.signal as s, sys, os
out = sys.argv[1] if len(sys.argv) > 1 else "data"
os.makedirs(out, exist_ok=True)
k, tau = 7.0, 0.02
Kk = 4.0            # correcteur P : Kp k = 4 s^-2
Td = 1.0            # PD
a, T = 9.0, 1/9     # avance de phase
Kck = 3.0           # Kc k = 3  (Kc = 3/7)
w = np.logspace(-1, 3, 400); jw = 1j*w
t = np.linspace(0, 4, 801)

def bode(H, name):
    G = 20*np.log10(abs(H)); P = np.unwrap(np.angle(H))*180/np.pi
    P -= 360*np.round((P[0]+180)/360)
    np.savetxt(os.path.join(out, name), np.c_[w, G, P], header="w G P", comments="", fmt="%.5g")
    i = np.argmin(abs(G)); j = np.where(np.diff(np.sign(P+180)))[0]
    return w[i], 180+P[i], (w[j], -G[j]) if len(j) else None

def step(num, den, name, tt=t):
    tt, y = s.step(s.TransferFunction(num, np.polyadd(den, num)), T=tt)
    np.savetxt(os.path.join(out, name), np.c_[tt, y][::2], header="t x", comments="", fmt="%.5g")
    ok = np.where(abs(y-1) > .05)[0]
    return dict(D1=y.max()-1, tpic=tt[y.argmax()], t5=tt[ok[-1]] if len(ok) else 0,
                poles=np.round(np.roots(np.polyadd(den, num)), 3))

serv = 1/(1+tau*jw)
cases = {
 "Ks_P":   (Kk/jw**2,                         [Kk], [1, 0, 0]),
 "Ks_PD":  (Kk*(1+Td*jw)/jw**2,               [Kk*Td, Kk], [1, 0, 0]),
 "Ks_AV":  (Kck*(1+a*T*jw)/(1+T*jw)/jw**2,    list(np.polymul([Kck], [a*T, 1])), [T, 1, 0, 0]),
 "tau_P":  (Kk*serv/jw**2,                    [Kk], [tau, 1, 0, 0]),
 "tau_PD": (Kk*(1+Td*jw)*serv/jw**2,          [Kk*Td, Kk], [tau, 1, 0, 0]),
 "tau_AV": (Kck*(1+a*T*jw)/(1+T*jw)*serv/jw**2, list(np.polymul([Kck], [a*T, 1])), list(np.polymul([T, 1], [tau, 1, 0, 0]))),
}
for n, (H, num, den) in cases.items():
    wc, MP, mg = bode(H, f"bode_{n}.dat")
    st = step(num, den, f"step_{n}.dat", np.linspace(0, 15, 1501) if n.endswith("_P") else t)
    print(n, "wc=%.2f MP=%.1f" % (wc, MP), "MG:", mg, st)

# réponse indicielle du servomoteur seul (identification de tau), échelon theta_c = 10°
ts = np.linspace(0, 0.12, 241)
np.savetxt(os.path.join(out, "servo_step.dat"), np.c_[ts*1000, 10*(1-np.exp(-ts/tau))], header="t th", comments="", fmt="%.5g")

# marge de phase de l'avance de phase en fonction de tau (Kc fixé)
for tt_ in [0.0, 0.02, 0.0476, 0.05, 0.1]:
    H = Kck*(1+a*T*jw)/(1+T*jw)/(1+tt_*jw)/jw**2
    G = 20*np.log10(abs(H)); P = np.angle(H, deg=True); P[P > 0] -= 360
    i = np.argmin(abs(G)); print("tau", tt_, "wc %.2f MP %.1f" % (w[i], 180+P[i]))
