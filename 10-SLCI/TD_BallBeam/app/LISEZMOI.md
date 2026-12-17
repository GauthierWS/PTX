# Explorateur ball on beam

Deux versions de la même application, avec les modèles et les réglages du TD :

- **ballbeam_explorer.html** : il suffit d'ouvrir le fichier dans un navigateur, même sans connexion internet.
  Il convient pour la vidéoprojection et pour les élèves.
- **ballbeam_explorer.py** : version Python (numpy + matplotlib). Lancement : `python3 ballbeam_explorer.py`
  (installation si besoin : `pip install numpy matplotlib`).

Fonctions :
- choix du modèle du servomoteur (gain pur ou premier ordre, avec τ réglable) ;
- choix du correcteur (P, PD, avance de phase) avec curseurs ;
- Bode réel et asymptotique de la FTBO, avec en option le Bode du correcteur seul ;
- marges de phase et de gain tracées sur les courbes ;
- réponse à un échelon de 10 cm, avec D₁ et t₅% ;
- pôles de la boucle fermée et vérification du cahier des charges du TD ;
- superposition des deux modèles pour un même correcteur ;
- boutons de réglage : T_d pour ξ = 1, et K_c pour ω_c0dB = ω_m ;
- scénarios prêts à l'emploi, qui correspondent aux questions du TD.
