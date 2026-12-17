# Khôlles SLCI : performances des systèmes asservis (1 h)

| Dossier | Système | Thème | Correcteurs |
|---|---|---|---|
| Khole_1 | Axe linéaire (MCC + vis à billes), ordre 2 classe 1 | rapidité / dépassement / traînage, abaque | P (piste PI) |
| Khole_2 | Chariot soumis à un effort résistant | rejet de perturbation, stabilité a1a2 > a0a3 | P, PI |
| Khole_3 | Vérin hydraulique, ordre 3 avec résonance | marge de gain, traînage | P, retard de phase |
| Khole_4 | Axe de robot cartésien (MCC, ordre 3) | marges, rapidité | P, avance de phase |
| Khole_5 | Tourelle de caméra de poursuite | consigne en rampe, classe 2 | P, PI |
| Khole_6 | Enceinte thermique | tout ou rien à hystérésis, retard, comparaison P/PI | TOR, P, PI |

Chaque dossier contient :
- `Khole_k_sujet.pdf` et `Khole_k_corrige.pdf` (sources `Khole_k_sujet.tex` / `Khole_k_corrige.tex`, corps commun `kholle_corps.tex`) ;
- `Khole_k_explorateur.html` : application autonome (sans internet) à ouvrir dans un navigateur. Les boutons « Scénarios » rechargent les cas des questions ;
- `data/` : données des figures, générées par `gen_data.py` (dossier parent).

Compilation : `pdflatex Khole_k_sujet.tex` (deux passes), idem pour le corrigé.
Les applications sont générées par `apps_src/build_apps.py` à partir de `apps_src/template.html` et `apps_src/template_tor.html`.
