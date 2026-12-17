# Génère les données des figures des 6 khôlles (Bode réels, réponses temporelles)
# Usage : python3 gen_data.py   (écrit dans Khole_k/data/)
import numpy as np, os
from scipy import signal as s
w = np.logspace(-1, 3, 500); jw = 1j*w

def save(k, name, cols, header):
    d = f"Khole_{k}/data"; os.makedirs(d, exist_ok=True)
    np.savetxt(f"{d}/{name}", np.c_[cols], header=header, comments="", fmt="%.5g")

def bode(k, name, H, ww=w):
    G = 20*np.log10(abs(H)); P = np.degrees(np.unwrap(np.angle(H))); P -= 360*np.round((P[0]+90)/360)
    save(k, name, (ww, G, P), "w G P")

def tf_step(num, den, t, u="step"):
    sys = s.TransferFunction(num, den)
    U = np.ones_like(t) if u == "step" else t
    _, y, _ = s.lsim(sys, U, t)
    return y

def cl(numO, denO):                      # FTBF retour unitaire
    return numO, np.polyadd(denO, numO)

# ---------- Khôlle 1 : axe MCC, ordre 2 classe 1, correcteur P ----------
bode(1, "bode_Kp1.dat", 10/(jw*(1+0.1*jw)))
t = np.linspace(0, 1.5, 601)
for Kp in (0.25, 1, 2):
    y = tf_step(*cl([10*Kp], [0.1, 1, 0]), t)
    save(1, f"step_Kp{Kp:g}.dat", (t, y), "t x")
t = np.linspace(0, 1.5, 601)
for Kp in (1, 2):
    y = tf_step(*cl([10*Kp], [0.1, 1, 0]), t, "ramp")
    save(1, f"ramp_Kp{Kp:g}.dat", (t, t, y), "t xc x")

# ---------- Khôlle 2 : chariot + perturbation, P puis PI ----------
bode(2, "bode_PI_Ti1.dat", (1+jw)/jw*10/(jw*(1+0.1*jw)))
bode(2, "bode_PI_Ti01.dat", (1+0.1*jw)/(0.1*jw)*10/(jw*(1+0.1*jw)))
t = np.linspace(0, 4, 801)
# perturbation F0 = 1 (équivalent tension) à t = 0, consigne nulle : X/F = -P/(1+CP)
# P : C = 1 ; PI : C = (1+p)/p
yP = tf_step([-10], np.polyadd([0.1, 1, 0], [10]), t)
yPI = tf_step([-10, 0], np.polyadd([0.1, 1, 0, 0], [10, 10]), t)
save(2, "pert.dat", (t, yP, yPI), "t xP xPI")

# ---------- Khôlle 3 : vérin hydraulique, intégrateur + 2e ordre résonant ----------
w0, xi = 20.0, 0.25
den2 = [1/w0**2, 2*xi/w0, 1, 0]
bode(3, "bode_K1.dat", 1/(jw*(1+2*xi*jw/w0+(jw/w0)**2)))
H = 20*(1+0.5*jw)/(1+2*jw)/(jw*(1+2*xi*jw/w0+(jw/w0)**2))
bode(3, "bode_ret.dat", H)
t = np.linspace(0, 3, 1201)
for KpK in (1, 5):
    y = tf_step(*cl([KpK], den2), t)
    save(3, f"step_K{KpK}.dat", (t, y), "t x")

# ---------- Khôlle 4 : MCC ordre 3, P puis avance de phase ----------
den4 = np.polymul([0.1, 1, 0], [0.01, 1])
bode(4, "bode_Kp1.dat", 10/(jw*(1+0.1*jw)*(1+0.01*jw)))
Kc = 2.3
bode(4, "bode_AV.dat", Kc*(1+0.1*jw)/(1+0.025*jw)*10/(jw*(1+0.1*jw)*(1+0.01*jw)))
t = np.linspace(0, 1.2, 1201)
y1 = tf_step(*cl([10], den4), t)
nAV = np.polymul([Kc*10], [0.1, 1]); dAV = np.polymul(den4, [0.025, 1])
y2 = tf_step(*cl(nAV, dAV), t)
save(4, "step.dat", (t, y1, y2), "t xP xAV")

# ---------- Khôlle 5 : tourelle de poursuite, P puis PI (classe 2) ----------
bode(5, "bode_P.dat", 5/(jw*(1+0.2*jw)))
bode(5, "bode_PI_Ti1.dat", (1+jw)/jw*5/(jw*(1+0.2*jw)))
t = np.linspace(0, 6, 1201)
yP = tf_step(*cl([5], [0.2, 1, 0]), t, "ramp")
yPI = tf_step(*cl([5, 5], [0.2, 1, 0, 0]), t, "ramp")
save(5, "ramp.dat", (t, t, yP, yPI), "t xc xP xPI")

# ---------- Khôlle 6 : enceinte thermique, tout ou rien ----------
K, tau, Pmax, amb, cons, hyst = 0.1, 600.0, 1000.0, 20.0, 70.0, 2.0
def sim(mode, Tr=0.0, Kp=90.0, Ti=600.0, tmax=3600, dt=0.5):
    n = int(tmax/dt); th = amb; on = True; I = 0.0
    hist = [th]*(int(Tr/dt)+1); T = []; TH = []; PW = []
    for i in range(n):
        meas = hist[0]
        if mode == "tor":
            if meas > cons+hyst: on = False
            if meas < cons-hyst: on = True
            P = Pmax if on else 0.0
        else:
            e = cons-meas
            P = Kp*e + (Kp/Ti*I if mode == "PI" else 0.0)
            Psat = min(max(P, 0.0), Pmax)
            if mode == "PI" and (P == Psat or (P > Pmax and e < 0) or (P < 0 and e > 0)): I += e*dt
            P = Psat
        th += dt*(K*P - (th-amb))/tau
        hist = hist[1:]+[th]
        if i % 4 == 0: T.append(i*dt); TH.append(th); PW.append(P)
    return np.array(T), np.array(TH), np.array(PW)
T, a, Pa = sim("tor"); _, b, Pb = sim("tor", Tr=10)
save(6, "tor.dat", (T, a, Pa, b, Pb), "t th P thR PR")
T, c, Pc = sim("P"); _, d, Pd = sim("PI")
save(6, "lin.dat", (T, c, Pc, d, Pd), "t thP PP thPI PPI")
print("K6 TOR sans retard max/min (fin):", a[-400:].max().round(2), a[-400:].min().round(2), " avec retard:", b[-400:].max().round(2), b[-400:].min().round(2))
print("K6 P final", c[-1].round(2), " PI final", d[-1].round(2))
# période TOR sans retard : temps entre deux commutations on
on = np.where(np.diff((Pa > 0).astype(int)) == 1)[0]; print("K6 période", np.diff(T[on])[-3:])
onb = np.where(np.diff((Pb > 0).astype(int)) == 1)[0]; print("K6 période retard", np.diff(T[onb])[-3:])
