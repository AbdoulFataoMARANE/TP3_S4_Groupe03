# TP03 MN2 : Différences finies (Scilab)

## Membres et contributions
| Membre | Programmation | Vérification | Analyse |
|---|---|---|---|
| MARANE Abdoul Fatao | Exécution du script sous Scilab 2027.0.0 et génération des résultats (CSV, figures) |
| SYLLA Charifatou | - |Vérification des résultats (comparaison avec le cours) | - |
| NTUMBA Lukunga Joseph | - | - |Rédaction de l'analyse de convergence et de la conclusion  |

## Exécution
- Version de Scilab utilisée par le groupe : Scilab 2027.0.0 (64 bits)
- Commande (depuis le dossier du script) : `exec("TP_03_Differences_finies_complet.sce",-1)`
- Sans interface graphique : définir `GRAPHIQUES=%f;` avant l'exécution.
- Les CSV et figures sont écrits dans `resultats_TP03/`.

## Aide reçue
- Script adapté du squelette et des codes de référence du CM03 (Dr B. LEYE).
- IA (Claude) : complétion et adaptation du script, rédaction du README et du projet de conclusion.
- Adaptations : un seul script autonome, tests de transfert, impulsion centrée en 0,4, export des résultats et des six figures.

## Vérifications faites par le groupe
Q6 refait à la main : centre 0,36 après deux pas avec mise à jour simultanée,
  comparé au script.
- Figures et tableaux relus : ordre ≈ 2, instabilité observée pour r ≈ 0,6 et ν ≈ 1,08.
