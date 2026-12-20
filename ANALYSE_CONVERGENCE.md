# Analyse de convergence et de sensibilité au maillage

Erreur maximale par rapport à la solution exacte. Ordre : p = log(E_N / E_2N) / log 2, affiché sur la ligne du maillage N.

## Poisson
| N | h | Einf | E2h | p |
|---|---|---|---|---|
| 20 | 0.0500 | 2.059e-03 | 1.456e-03 | 2.001 |
| 40 | 0.0250 | 5.142e-04 | 3.636e-04 | 2.000 |
| 80 | 0.0125 | 1.285e-04 | 9.088e-05 | - |

## Diffusion (FTCS, r = 0,4, T = 0,1)
| N | r | dt | Einf | p |
|---|---|---|---|---|
| 20 | 0.400 | 1.000e-03 | 1.063e-03 | 2.004 |
| 40 | 0.400 | 2.500e-04 | 2.649e-04 | 2.001 |
| 80 | 0.400 | 6.250e-05 | 6.620e-05 | - |

## Ondes (nu = 0,8, T = 0,4)
| N | h | dt | nu | Einf | p |
|---|---|---|---|---|---|
| 20 | 0.0500 | 4.000e-02 | 0.800 | 4.429e-04 | 2.002 |
| 40 | 0.0250 | 2.000e-02 | 0.800 | 1.106e-04 | 2.000 |
| 80 | 0.0125 | 1.000e-02 | 0.800 | 2.765e-05 | - |

## Lecture
Doubler N divise l'erreur par environ 4 dans les trois cas, ce qui correspond à l'ordre 2. En diffusion et pour les ondes, h et dt varient ensemble (r ou nu fixé) : l'ordre mesuré est celui du raffinement conjoint.
