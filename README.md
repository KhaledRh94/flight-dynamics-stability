# Stabilité dynamique et qualités de vol d'un avion

![MATLAB](https://img.shields.io/badge/MATLAB-calcul-0076A8) ![Python](https://img.shields.io/badge/Python-NumPy%20%7C%20SciPy-3776AB?logo=python&logoColor=white) ![IPSA](https://img.shields.io/badge/IPSA-M%C3%A9canique%20du%20vol-0b3d91)

Analyse des **modes propres longitudinaux et latéraux** d'un avion de 5 t en croisière (6 096 m, Mach 0,4), à partir de ses dérivées de stabilité. Le projet comprend :
- l'évaluation des qualités de vol selon la norme **MIL-F-8785C** ;
- la conception d'un **amortisseur de lacet (SAS)** par placement de pôles.

> Devoir du cours *Mécanique du vol : qualités de vol*, IPSA, par Khaled Rahmani. Calculs réalisés sous MATLAB (code en annexe du rapport) et reproduits ici en Python.

## Démarche

1. **Linéarisation en petites perturbations.** Les équations du mouvement sont découplées en deux modèles d'état :
   - longitudinal, avec x = (u, w, q, θ) ;
   - latéral, avec x = (v, p, r, φ).
2. **Passage aux dérivées dimensionnelles** (Xu, Zw, Mq, Lp, Nr…), puis construction des matrices A et B.
3. **Calcul des valeurs propres et vecteurs propres**, et identification des cinq modes.
4. **Comparaison aux critères de qualités de vol** (avion de classe I, catégories de vol A, B et C).
5. **Fonctions de transfert** vers les gouvernes (profondeur, ailerons, direction).
6. **Amortisseur de lacet :** retour d'état sur la gouverne de direction pour amener le roulis hollandais à ζ = 0,4.

## Résultats

<p align="center"><img src="figures/poles.png" width="65%" alt="Carte des pôles"></p>

| Mode | Caractéristiques | Niveau MIL-F-8785C (cat. A / B / C) |
|---|---|---|
| Oscillation d'incidence | ωn = 5,04 rad/s · ζ = 0,48 | 1 / 1 / 1 |
| Phugoïde | ωn = 0,094 rad/s · ζ = 0,070 · période de 67 s | 1 / 1 / 1 |
| Roulis pur | τ = 0,35 s | 1 / 1 / 1 |
| Spirale | stable, τ = 40 s | 1 / 1 / 1 |
| Roulis hollandais | ωn = 1,98 rad/s · ζ = 0,14 · ζωn = 0,28 | **2** / 1 / 1 |

<p align="center"><img src="figures/modes_longitudinaux.png" width="90%" alt="Modes longitudinaux"></p>

Deux constats :
- l'**oscillation d'incidence** est rapide et agit surtout sur w (donc sur l'incidence) ;
- la **phugoïde** est un échange lent d'énergie cinétique et potentielle, visible presque uniquement sur la vitesse u.

### Amortisseur de lacet

Le roulis hollandais est trop peu amorti pour atteindre le niveau 1 en catégorie A (vol de manœuvre précise) : la norme demande ζ ≥ 0,19 et ζωn ≥ 0,35. On place donc les pôles du roulis hollandais à **ζ = 0,4**, à pulsation inchangée, sans modifier les modes de roulis pur et de spirale. Le calcul donne :

| Gain | K_v | K_p | K_r | K_φ |
|---|---|---|---|---|
| Valeur | −0,0109 | 0,0880 | **−38,42** | 2,739 |

Le gain dominant porte sur la vitesse de lacet r : c'est bien un amortisseur de lacet.

<p align="center"><img src="figures/roulis_hollandais_sas.png" width="90%" alt="Roulis hollandais avec et sans SAS"></p>

## Contenu du dépôt
```
├── src/stabilite_dynamique.py   # modèle complet : matrices, modes, qualités de vol, SAS, figures
├── figures/                     # figures générées par le script
└── rapport/                     # rapport complet (PDF, en anglais) avec le code MATLAB en annexe
```

```bash
pip install -r requirements.txt
python src/stabilite_dynamique.py
```

**Outils :** MATLAB (Control System Toolbox, Symbolic Math Toolbox) · Python (NumPy, SciPy, Matplotlib)
