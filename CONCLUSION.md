# Conclusion (TP03)

**Tests.** Le solveur de Poisson retrouve les solutions affine et quadratique avec des bords non nuls. Pour le problème transféré u = 1 + 2x + sin(2πx), l'erreur maximale passe de 8,3·10⁻³ (N = 20) à 2,1·10⁻³ (N = 40) puis 5,1·10⁻⁴ (N = 80). En diffusion et pour les ondes, les valeurs témoins au centre après les premiers pas sont retrouvées.

**Ordres observés.** Ils sont proches de 2 pour Poisson (2,001 ; 2,000), la diffusion à r = 0,4 (2,004 ; 2,001) et les ondes à ν = 0,8 (2,002 ; 2,000). En diffusion, Δt = r h² : diviser h par 2 divise Δt par 4. Le résidu de Poisson (10⁻¹³ à 10⁻¹²) mesure la résolution du système linéaire, pas l'erreur de discrétisation.

**Instabilité.** Avec une perturbation haute fréquence de 10⁻⁶ :
- diffusion, r ≈ 0,597 : |G₁₉| ≈ 1,37 > 1 et la norme finale atteint 1,7·10³, contre 0,37 pour r = 0,4 ;
- ondes, ν ≈ 1,08 : |G₃₉| ≈ 2,22 > 1 et la norme finale atteint 3,1·10⁶, contre 1,0 pour ν = 0,8.

Cette croissance est numérique et non physique.

**Choix du maillage.** N = 80 donne les plus petites erreurs parmi les maillages testés (1,3·10⁻⁴ pour Poisson, 6,6·10⁻⁵ pour la diffusion, 2,8·10⁻⁵ pour les ondes), pour un coût qui reste faible ici. On garde r ≤ 1/2 et ν ≤ 1.

**Limites.** L'étude est en 1D, à coefficients constants, avec des solutions régulières et des bords de Dirichlet. L'ordre mesuré ne se généralise pas sans précaution à des données peu régulières. La comparaison avec d'Alembert n'est faite qu'avant les réflexions (t ≤ 0,28 pour l'impulsion centrée en 0,4).
