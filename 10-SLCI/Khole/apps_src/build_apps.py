# Génère les applications HTML autonomes des khôlles 1 à 5 à partir de template.html
# Usage : python3 build_apps.py   (écrit Khole_k/Khole_k_explorateur.html)
import os
here = os.path.dirname(os.path.abspath(__file__))
tpl = open(os.path.join(here, "template.html")).read()
lib = open(os.path.join(here, "lib.js")).read()
css = open(os.path.join(here, "style.css.html")).read()

COMMON_CDC = {
  "mphi45": '{ label:"Marge de phase ≥ 45°", test:A => A.stable && A.m.Mphi >= 45 }',
  "es0":    '{ label:"Erreur statique nulle (échelon)", test:A => A.stable && A.se.cls >= 1 }',
}

CONFIGS = {
1: dict(title="Khôlle 1 : axe linéaire asservi en position",
        subtitle="H(p) = 10 / [p (1 + 0,1p)] : influence de K<sub>p</sub> sur la rapidité, le dépassement et le traînage",
        cfg="""{
  plant:{ K:10, nInt:1, pl:[0.1] },
  tfH:"H(p) = <b>10 / [p (1 + 0,1p)]</b><br>K = 10 s⁻¹, τ = 0,1 s, retour unitaire",
  note:"Positions en mm. Second ordre de classe 1 en boucle fermée avec un correcteur P : ω<sub>0</sub> = 10√K<sub>p</sub>, ξ = 1/(2√K<sub>p</sub>).",
  corrs:["P","PI"], init:{ Kp:1, Ti:1 },
  ranges:{ Kp:[0.05,20,0.05,2], Ti:[0.05,5,0.05,2] },
  inputs:[ { id:"step", label:"Échelon 10 mm", kind:"step", A:10, tmax:1.5, title:"Réponse à un échelon de 10 mm", ylabel:"x (mm)", unit:"mm" },
           { id:"ramp", label:"Rampe 10 mm/s", kind:"ramp", A:10, tmax:2, title:"Réponse à une rampe de 10 mm/s", ylabel:"x (mm)", errLabel:"ε (mm)", unit:"mm", showErr:false } ],
  tmaxMax:10, wmin:0.1, wmax:1000, gmin:-80, gmax:60, pmin:-200, pmax:0,
  buttons:[ { label:"Régler K<sub>p</sub> pour ξ = 0,7", corr:"P", run:s => { s.Kp = 1/(4*0.49); } },
            { label:"Régler K<sub>p</sub> pour M<sub>φ</sub> = 45°", corr:"P", run:s => { s.Kp = Math.SQRT2; } } ],
  presets:[ ["Q3 : K_p = 0,5 (ξ ≈ 0,7)", { corr:"P", Kp:0.5, input:"step" }],
            ["Q4 : K_p = 0,25", { corr:"P", Kp:0.25, input:"step" }],
            ["Q4 : K_p = 1", { corr:"P", Kp:1, input:"step" }],
            ["Q4 : K_p = 2", { corr:"P", Kp:2, input:"step" }],
            ["Q6 : rampe, K_p = 2", { corr:"P", Kp:2, input:"ramp" }],
            ["Q9 : M_φ = 45°", { corr:"P", Kp:1.41, input:"step" }],
            ["Q10 : piste PI", { corr:"PI", Kp:0.5, Ti:2, input:"ramp", tmax:6 }] ],
  cdc:[ %(es0)s,
        { label:"Traînage ≤ 0,5 mm (rampe 10 mm/s)", test:A => A.stable && A.se.eRamp*10 <= 0.5 + 1e-9 },
        %(mphi45)s,
        { label:"Dépassement ≤ 5 %%", test:A => A.r.inp.kind !== "step" ? null : A.stable && A.ind.D1 <= 0.05 },
        { label:"t5%% ≤ 0,5 s", test:A => A.r.inp.kind !== "step" ? null : A.stable && A.ind.t5 !== null && A.ind.t5 <= 0.5 } ],
  tips:[ (A,s) => s.corr === "P" ? `<span class="tag">Compromis</span>Ici ξ = ${fmt(1/(2*Math.sqrt(s.Kp)),2)} et ω<sub>0</sub> = ${fmt(10*Math.sqrt(s.Kp),1)} rad/s. Le traînage vaut 1/K<sub>p</sub> = ${fmt(1/s.Kp,2)} mm : le réduire impose un grand K<sub>p</sub>, donc un faible amortissement.` : "" ]
}"""),
2: dict(title="Khôlle 2 : chariot soumis à un effort résistant",
        subtitle="Rejet d'une perturbation : correcteur P ou PI",
        cfg="""{
  plant:{ K:10, nInt:1, pl:[0.1] },
  tfH:"H(p) = <b>10 / [p (1 + 0,1p)]</b><br>perturbation : k<sub>f</sub>·F<sub>r</sub> soustrait en entrée de H(p), k<sub>f</sub> = 0,01 V/N",
  note:"L'intégrateur de H(p) est placé après la perturbation : il ne la rejette pas. Celui du PI est placé avant.",
  corrs:["P","PI"], init:{ Kp:1, Ti:1 },
  ranges:{ Kp:[0.1,20,0.1,1], Ti:[0.02,5,0.01,2] },
  inputs:[ { id:"pert", label:"Effort F_r = 100 N", kind:"pert", A:100, kf:0.01, tmax:4, title:"Réponse à un échelon d'effort de 100 N (consigne nulle)", ylabel:"x (mm)", unit:"mm" },
           { id:"step", label:"Échelon 10 mm", kind:"step", A:10, tmax:2, title:"Réponse à un échelon de consigne de 10 mm", ylabel:"x (mm)", unit:"mm" } ],
  tmaxMax:20, wmin:0.01, wmax:1000, gmin:-80, gmax:100, pmin:-200, pmax:0,
  buttons:[ { label:"T<sub>i</sub> = 10/ω<sub>c0dB</sub> (règle pratique)", corr:"PI", run:s => { s.Ti = 10/(10*s.Kp*0.79); } } ],
  presets:[ ["Q2 : P, K_p = 1", { corr:"P", Kp:1, input:"pert" }],
            ["Q3 : P, K_p = 10", { corr:"P", Kp:10, input:"pert" }],
            ["Q4/Q5 : PI, T_i = 1 s", { corr:"PI", Kp:1, Ti:1, input:"pert" }],
            ["Q9 : PI, T_i = 0,1 s (limite)", { corr:"PI", Kp:1, Ti:0.1, input:"pert", tmax:4 }],
            ["PI, T_i = 0,3 s", { corr:"PI", Kp:1, Ti:0.3, input:"pert" }],
            ["PI, T_i = 3 s", { corr:"PI", Kp:1, Ti:3, input:"pert", tmax:12 }] ],
  cdc:[ %(es0)s,
        { label:"Écart final nul sous l'effort de 100 N", test:A => A.stable && A.se.pertFinal === 0 },
        %(mphi45)s ],
  tips:[ (A,s) => A.r.inp.kind === "pert" ? `<span class="tag">Perturbation</span>Écart final théorique : ` + (corrF(s).nInt ? "nul (intégrateur dans le correcteur, en amont de l'effort)." : `−k<sub>f</sub>F<sub>0</sub>/K<sub>p</sub> = ${fmt(-1/s.Kp,2)} mm.`) : "",
         (A,s) => s.corr === "PI" ? `<span class="tag">Stabilité</span>Condition a<sub>1</sub>a<sub>2</sub> > a<sub>0</sub>a<sub>3</sub> : T<sub>i</sub> > τ = 0,1 s. Ici T<sub>i</sub> = ${fmt(s.Ti,2)} s.` : "" ]
}"""),
3: dict(title="Khôlle 3 : vérin hydraulique asservi en position",
        subtitle="Ordre 3 avec mode résonant : correcteur P ou retard de phase",
        cfg="""{
  plant:{ K:1, nInt:1, pl:[], so2:[{ w0:20, xi:0.25 }] },
  tfH:"H(p) = <b>1 / [p (1 + 0,025p + p²/400)]</b><br>ω<sub>0</sub> = 20 rad/s, ξ = 0,25",
  note:"Condition de stabilité avec un P : K<sub>p</sub> < 2ξω<sub>0</sub> = 10. La résonance (+6 dB) fixe la marge de gain.",
  corrs:["P","RET"], init:{ Kp:1, Kr:20, b:4, Tr:0.5 },
  ranges:{ Kp:[0.2,12,0.1,1], Kr:[1,40,0.5,1], b:[1,10,0.5,1], Tr:[0.05,5,0.05,2] },
  inputs:[ { id:"step", label:"Échelon 10 mm", kind:"step", A:10, tmax:3, title:"Réponse à un échelon de 10 mm", ylabel:"x (mm)", unit:"mm" },
           { id:"ramp", label:"Rampe 50 mm/s", kind:"ramp", A:50, tmax:6, title:"Réponse à une rampe de 50 mm/s", ylabel:"x (mm)", errLabel:"ε (mm)", unit:"mm", showErr:true } ],
  tmaxMax:20, wmin:0.01, wmax:1000, gmin:-120, gmax:60, pmin:-280, pmax:0,
  buttons:[ { label:"K<sub>p</sub> pour M<sub>G</sub> = 6 dB", corr:"P", run:s => { s.Kp = 5; } } ],
  presets:[ ["Q3 : P, K_p = 1", { corr:"P", Kp:1, input:"step" }],
            ["Q5 : P, K_p = 5", { corr:"P", Kp:5, input:"step" }],
            ["Limite : K_p = 10", { corr:"P", Kp:10, input:"step", tmax:3 }],
            ["Q5 : traînage, K_p = 5", { corr:"P", Kp:5, input:"ramp" }],
            ["Q6/Q7 : retard de phase", { corr:"RET", Kr:20, b:4, Tr:0.5, input:"ramp" }],
            ["Retard : réponse indicielle", { corr:"RET", Kr:20, b:4, Tr:0.5, input:"step", tmax:6 }],
            ["Retard mal placé (T = 0,1 s)", { corr:"RET", Kr:20, b:4, Tr:0.1, input:"step", tmax:6 }] ],
  cdc:[ %(es0)s,
        { label:"Traînage ≤ 2,5 mm (rampe 50 mm/s)", test:A => A.stable && A.se.eRamp*50 <= 2.5 + 1e-9 },
        { label:"Marge de gain ≥ 5 dB", test:A => A.stable && A.m.MG >= 5 },
        %(mphi45)s,
        { label:"t5%% ≤ 1,5 s", test:A => A.r.inp.kind !== "step" ? null : A.stable && A.ind.t5 !== null && A.ind.t5 <= 1.5 } ],
  tips:[ (A,s) => `<span class="tag">Résonance</span>En ω<sub>0</sub>, le gain réel dépasse l'asymptote de 20 log(1/(2ξ)) = 6 dB et la phase vaut exactement −180° (avec un P) : la marge de gain se lit en ω<sub>0</sub>.` ]
}"""),
4: dict(title="Khôlle 4 : axe de robot cartésien",
        subtitle="Ordre 3 : correcteur P ou avance de phase",
        cfg="""{
  plant:{ K:10, nInt:1, pl:[0.1, 0.01] },
  tfH:"H(p) = <b>10 / [p (1 + 0,1p)(1 + 0,01p)]</b><br>τ<sub>m</sub> = 0,1 s, τ<sub>e</sub> = 0,01 s",
  note:"Stabilité avec un P : K<sub>p</sub> < 11 (a<sub>1</sub>a<sub>2</sub> > a<sub>0</sub>a<sub>3</sub>).",
  corrs:["P","AV"], init:{ Kp:1, Kc:2.3, a:4, T:0.025 },
  ranges:{ Kp:[0.1,12,0.1,1], Kc:[0.1,10,0.05,2], a:[1,20,0.5,1], T:[0.002,0.2,0.001,3] },
  inputs:[ { id:"step", label:"Échelon 10 mm", kind:"step", A:10, tmax:1.2, title:"Réponse à un échelon de 10 mm", ylabel:"x (mm)", unit:"mm" } ],
  tmaxMax:5, tmaxStep:0.05, wmin:0.1, wmax:1000, gmin:-100, gmax:60, pmin:-280, pmax:90,
  buttons:[ { label:"Régler K<sub>c</sub> pour ω<sub>c0dB</sub> = ω<sub>m</sub>", corr:"AV", run:s => {
      const wm = 1/(s.T*Math.sqrt(s.a)); const H = mulF({ K:1, nInt:0, z:[s.a*s.T], pl:[s.T], so2:[] }, plant()); s.Kc = Math.pow(10, -freq(H, wm)[0]/20); } },
            { label:"Compenser τ<sub>m</sub> : aT = 0,1 s", corr:"AV", run:s => { s.T = 0.1/s.a; } } ],
  presets:[ ["Q3/Q4 : P, K_p = 1", { corr:"P", Kp:1 }],
            ["P, K_p = 3", { corr:"P", Kp:3 }],
            ["P, K_p = 11 (limite)", { corr:"P", Kp:11, tmax:2 }],
            ["Q6 : avance, K_c = 1", { corr:"AV", Kc:1, a:4, T:0.025 }],
            ["Q8 : avance, K_c = 2,3", { corr:"AV", Kc:2.3, a:4, T:0.025 }],
            ["Avance trop poussée (a = 16)", { corr:"AV", Kc:4.6, a:16, T:0.00625 }] ],
  cdc:[ %(es0)s,
        %(mphi45)s,
        { label:"Marge de gain ≥ 10 dB", test:A => A.stable && A.m.MG >= 10 },
        { label:"Dépassement ≤ 20 %%", test:A => A.stable && A.ind.D1 <= 0.20 },
        { label:"t5%% ≤ 0,25 s", test:A => A.stable && A.ind.t5 !== null && A.ind.t5 <= 0.25 } ],
  tips:[ (A,s) => s.corr === "AV" ? `<span class="tag">Prix à payer</span>Gain hautes fréquences du correcteur : aK<sub>c</sub> = ${fmt(s.a*s.Kc,1)} (${fmt(20*Math.log10(s.a*s.Kc),1)} dB). Le bruit de mesure est amplifié d'autant.` : "" ]
}"""),
5: dict(title="Khôlle 5 : tourelle de caméra de poursuite",
        subtitle="Consigne en rampe : traînage avec un P, classe 2 avec un PI",
        cfg="""{
  plant:{ K:5, nInt:1, pl:[0.2] },
  tfH:"H(p) = <b>5 / [p (1 + 0,2p)]</b><br>K = 5 s⁻¹, τ = 0,2 s",
  note:"Angles en rad. Avec un PI, la FTBO est de classe 2 : erreur de traînage nulle. Stabilité : T<sub>i</sub> > 0,2 s.",
  corrs:["P","PI"], init:{ Kp:1, Ti:1 },
  ranges:{ Kp:[0.1,25,0.1,1], Ti:[0.1,6,0.05,2] },
  inputs:[ { id:"ramp", label:"Rampe 1 rad/s", kind:"ramp", A:1, tmax:6, tol:0.01, title:"Poursuite d'une cible à 1 rad/s", ylabel:"θ (rad)", errLabel:"ε = θc − θ (rad)", unit:"rad", showErr:true },
           { id:"step", label:"Échelon 0,1 rad", kind:"step", A:0.1, tmax:4, title:"Réponse à un échelon de 0,1 rad", ylabel:"θ (rad)", unit:"rad" } ],
  tmaxMax:30, wmin:0.01, wmax:1000, gmin:-100, gmax:100, pmin:-200, pmax:0,
  buttons:[ { label:"T<sub>i</sub> pour M<sub>φ</sub> = 45°", corr:"PI", run:s => {
      let lo = 0.21, hi = 50; for (let i = 0; i < 60; i++) { const mid = Math.sqrt(lo*hi); s.Ti = mid; const m = margins(ftbo(s)); if (m.Mphi >= 45) hi = mid; else lo = mid; } s.Ti = Math.round(hi*100)/100; } } ],
  presets:[ ["Q1/Q2 : P, K_p = 1", { corr:"P", Kp:1, input:"ramp" }],
            ["Q2 : P, K_p = 20", { corr:"P", Kp:20, input:"ramp" }],
            ["Q5/Q7 : PI, T_i = 1 s", { corr:"PI", Kp:1, Ti:1, input:"ramp" }],
            ["Q6 : PI, T_i = 2 s", { corr:"PI", Kp:1, Ti:2, input:"ramp", tmax:10 }],
            ["PI, T_i = 0,2 s (limite)", { corr:"PI", Kp:1, Ti:0.2, input:"ramp", tmax:6 }],
            ["PI : réponse indicielle", { corr:"PI", Kp:1, Ti:2, input:"step", tmax:10 }] ],
  cdc:[ { label:"Traînage ≤ 0,01 rad (1 rad/s)", test:A => A.stable && A.se.eRamp <= 0.01 + 1e-12 },
        %(mphi45)s,
        { label:"|ε| ≤ 0,01 rad en moins de 3 s", test:A => A.r.inp.kind !== "ramp" ? null : A.stable && A.ind.tTol !== null && A.ind.tTol <= 3 } ],
  tips:[ (A,s) => s.corr === "PI" ? `<span class="tag">Compromis</span>Grand T<sub>i</sub> : bonne marge de phase mais pôle lent (≈ −1/T<sub>i</sub>) qui ralentit la fin de la convergence de l'erreur.` : "" ]
}"""),
}

for k, c in CONFIGS.items():
    cfg = c["cfg"] % COMMON_CDC
    html = (tpl.replace("__CSS__", css).replace("__LIB__", lib).replace("__CONFIG__", cfg)
               .replace("__TITLE__", c["title"]).replace("__SUBTITLE__", c["subtitle"]))
    out = os.path.join(here, "..", f"Khole_{k}", f"Khole_{k}_explorateur.html")
    open(out, "w").write(html)
    print("écrit", out, len(html))

# Khôlle 6 : application tout ou rien
t6 = open(os.path.join(here, "template_tor.html")).read().replace("__CSS__", css).replace("__LIB__", lib)
out = os.path.join(here, "..", "Khole_6", "Khole_6_explorateur.html"); open(out, "w").write(t6); print("écrit", out, len(t6))
