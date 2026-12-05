"""Stabilité dynamique et qualités de vol d'un avion (petites perturbations).

Le script :
  1. construit les matrices d'état longitudinale (u, w, q, θ) et latérale (v, p, r, φ)
     à partir des dérivées de stabilité adimensionnelles ;
  2. calcule les valeurs propres et identifie les modes : oscillation d'incidence,
     phugoïde, roulis pur, spirale et roulis hollandais ;
  3. évalue les niveaux de qualités de vol selon la MIL-F-8785C (avion de classe I) ;
  4. trace les réponses modales ;
  5. dimensionne un amortisseur de lacet (SAS) par placement de pôles sur la gouverne
     de direction.

Usage : python src/stabilite_dynamique.py
"""
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm
from scipy.signal import place_poles

FIG = Path(__file__).resolve().parents[1] / "figures"
FIG.mkdir(exist_ok=True)

# ---------------------------------------------------------------------------
# 1. Données de l'avion et condition de vol (h = 6096 m, Mach 0,4)
# ---------------------------------------------------------------------------
S, c, b, AR, e = 26.01, 1.98, 14.02, 7.56, 0.94       # géométrie
U0, rho, g = 137.2, 0.654, 9.81                         # vol
m, Ixx, Iyy, Izz = 4994.0, 20602.0, 27467.0, 46308.0   # masse et inerties
CL0, CD0 = 0.3, 0.0298
q_bar = 6150.0               # pression dynamique de l'énoncé (Pa), modèle longitudinal
q_bar_lat = 0.5 * rho * U0**2  # recalculée à partir de ρ et U0 pour le modèle latéral

# Dérivées longitudinales
CDu, CDa, CLu, CLa, CLq = 0.0, 0.131, 0.02, 5.48, 8.1
Cmu, Cma, Cmad, Cmq = 0.0, -1.89, -9.1, -34.0
CLde, CDde, Cmde = 0.6, 0.0, -2.0
# Dérivées latérales
Clb, Clp, Clr = -0.13, -0.5, 0.14
Cnb, Cnp, Cnr = 0.08, 0.019, -0.197
CYb, CYp, CYr = -0.59, -0.19, 0.39
Clda, Cnda = 0.156, -0.0012
CYdr, Cldr, Cndr = 0.144, 0.0106, -0.0758

# ---------------------------------------------------------------------------
# 2. Modèle longitudinal
# ---------------------------------------------------------------------------
k = q_bar * S / (m * U0)
Xu = -k * (2 * CD0 + CDu)
Xw = k * CL0 * (1 - 2 * CLa / (np.pi * e * AR))
Zu = -k * (2 * CL0 + CLu)
Zw = -k * (CD0 + CLa)
Mu = q_bar * S * c / (Iyy * U0) * Cmu
Mw = q_bar * S * c / (Iyy * U0) * Cma
Mwd = q_bar * S * c**2 / (2 * Iyy * U0**2) * Cmad
Mq = q_bar * S * c**2 / (2 * Iyy * U0) * Cmq

A_long = np.array([
    [Xu,            Xw,            0.0,            -g],
    [Zu,            Zw,            U0,            0.0],
    [Mu + Mwd * Zu, Mw + Mwd * Zw, Mq + Mwd * U0, 0.0],
    [0.0,           0.0,           1.0,           0.0],
])
B_long = np.array([[k * CDde], [k * CLde], [q_bar * S * c / (Iyy * U0) * Cmde], [0.0]])

# ---------------------------------------------------------------------------
# 3. Modèle latéral
# ---------------------------------------------------------------------------
ky = q_bar_lat * S / (m * U0)
kl = q_bar_lat * S * b / (Ixx * U0)
kn = q_bar_lat * S * b / (Izz * U0)
A_lat = np.array([
    [ky * CYb, ky * b / 2 * CYp, ky * b / 2 * CYr - U0, g],
    [kl * Clb, kl * b / 2 * Clp, kl * b / 2 * Clr,      0.0],
    [kn * Cnb, kn * b / 2 * Cnp, kn * b / 2 * Cnr,      0.0],
    [0.0,      1.0,              0.0,                   0.0],
])
B_rudder = np.array([[ky * CYdr], [kl * Cldr], [kn * Cndr], [0.0]])


def omega_zeta(lam):
    wn = abs(lam)
    return wn, -lam.real / wn


# ---------------------------------------------------------------------------
# 4. Identification des modes
# ---------------------------------------------------------------------------
lam_long, V_long = np.linalg.eig(A_long)
cplx = lam_long[lam_long.imag > 0]
lam_sp, lam_ph = sorted(cplx, key=abs, reverse=True)
wn_sp, z_sp = omega_zeta(lam_sp)
wn_ph, z_ph = omega_zeta(lam_ph)

lam_lat, V_lat = np.linalg.eig(A_lat)
reels = np.sort(lam_lat[np.abs(lam_lat.imag) < 1e-9].real)
lam_roll, lam_spiral = reels[0], reels[-1]
lam_dr = lam_lat[lam_lat.imag > 1e-9][0]
wn_dr, z_dr = omega_zeta(lam_dr)
T_roll = 1 / abs(lam_roll)
T_spiral = 1 / abs(lam_spiral)

print("=== Modes longitudinaux ===")
print(f"Oscillation d'incidence : ωn = {wn_sp:.4f} rad/s, ζ = {z_sp:.4f}")
print(f"Phugoïde                : ωn = {wn_ph:.4f} rad/s, ζ = {z_ph:.4f}, "
      f"période = {2 * np.pi / lam_ph.imag:.1f} s")
print("\n=== Modes latéraux ===")
print(f"Roulis pur        : τ = {T_roll:.4f} s")
print(f"Spirale           : τ = {T_spiral:.2f} s, {'stable' if lam_spiral < 0 else 'instable'}")
print(f"Roulis hollandais : ωn = {wn_dr:.4f} rad/s, ζ = {z_dr:.4f}, ζωn = {z_dr * wn_dr:.4f}")

# ---------------------------------------------------------------------------
# 5. Qualités de vol MIL-F-8785C (classe I)
# ---------------------------------------------------------------------------
def niveau_incidence(z, cat):
    bornes = {"A": [(0.35, 1.30), (0.25, 2.00)], "B": [(0.30, 2.00), (0.20, 2.00)],
              "C": [(0.35, 1.30), (0.25, 2.00)]}[cat]
    for niv, (lo, hi) in enumerate(bornes, start=1):
        if lo <= z <= hi:
            return niv
    return 3 if z >= 0.15 else "hors norme"


def niveau_phugoide(z):
    return 1 if z >= 0.04 else 2 if z >= 0 else 3


def niveau_roulis(tau, cat):
    lim = {"A": (1.0, 1.4), "B": (1.4, 3.0), "C": (1.0, 1.4)}[cat]
    return 1 if tau <= lim[0] else 2 if tau <= lim[1] else 3


def niveau_hollandais(z, wn, cat):
    l1 = {"A": (0.19, 0.35, 1.0), "B": (0.08, 0.15, 0.4), "C": (0.08, 0.15, 1.0)}[cat]
    if z >= l1[0] and z * wn >= l1[1] and wn >= l1[2]:
        return 1
    if z >= 0.02 and z * wn >= 0.05 and wn >= 0.4:
        return 2
    return 3


print("\n=== Niveaux de qualités de vol (MIL-F-8785C, classe I) ===")
print(f"{'Mode':<22}{'Cat. A':>8}{'Cat. B':>8}{'Cat. C':>8}")
lignes = {
    "Oscillation incidence": [niveau_incidence(z_sp, c_) for c_ in "ABC"],
    "Phugoïde": [niveau_phugoide(z_ph)] * 3,
    "Roulis pur": [niveau_roulis(T_roll, c_) for c_ in "ABC"],
    "Spirale (stable)": [1] * 3 if lam_spiral < 0 else ["?"] * 3,
    "Roulis hollandais": [niveau_hollandais(z_dr, wn_dr, c_) for c_ in "ABC"],
}
for nom, niv in lignes.items():
    print(f"{nom:<22}" + "".join(f"{n:>8}" for n in niv))

# ---------------------------------------------------------------------------
# 6. Amortisseur de lacet (SAS) : ζ_dr = 0,4 à ωn inchangée
# ---------------------------------------------------------------------------
Z_CIBLE = 0.4
sigma = Z_CIBLE * wn_dr
wd = wn_dr * np.sqrt(1 - Z_CIBLE**2)
poles_cibles = [lam_roll, lam_spiral, -sigma + 1j * wd, -sigma - 1j * wd]
K = place_poles(A_lat, B_rudder, poles_cibles).gain_matrix
A_sas = A_lat - B_rudder @ K
wn_sas, z_sas = omega_zeta(np.linalg.eigvals(A_sas)[np.linalg.eigvals(A_sas).imag > 1e-9][0])
print("\n=== Amortisseur de lacet ===")
print("Gains K (δr = -K·[v, p, r, φ]) :", np.array2string(K.ravel(), precision=4))
print(f"Roulis hollandais avec SAS : ωn = {wn_sas:.4f} rad/s, ζ = {z_sas:.4f} -> niveau "
      f"{niveau_hollandais(z_sas, wn_sas, 'A')} en catégorie A")

# ---------------------------------------------------------------------------
# 7. Figures
# ---------------------------------------------------------------------------
plt.rcParams.update({"axes.grid": True, "grid.alpha": 0.3})
COUL = ["#1f5fa8", "#e07b00", "#2a9d8f", "#9b2226"]


def reponse_modale(V, lam, idx, t):
    """Réponse libre lorsque seul le mode idx (et son conjugué) est excité."""
    x = np.zeros((len(t), V.shape[0]))
    for i in idx:
        x += np.real(np.outer(np.exp(lam[i] * t), V[:, i]))
    return x / np.max(np.abs(x))


# Carte des pôles
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(lam_long.real, lam_long.imag, "o", color=COUL[0], ms=8, label="Longitudinal")
ax.plot(lam_lat.real, lam_lat.imag, "s", color=COUL[1], ms=8, label="Latéral")
ax.plot(np.linalg.eigvals(A_sas).real, np.linalg.eigvals(A_sas).imag, "x", color=COUL[3],
        ms=9, mew=2, label="Latéral avec SAS")
ax.axvline(0, color="k", lw=0.8)
for lam, nom, dxy in [(lam_sp, "Incidence", (6, 6)), (lam_ph, "Phugoïde", (-60, 10)),
                      (lam_dr, "Roulis holl.", (6, 6)), (lam_roll, "Roulis pur", (6, 6)),
                      (lam_spiral, "Spirale", (-50, -18))]:
    ax.annotate(nom, (lam.real, lam.imag), textcoords="offset points", xytext=dxy, fontsize=9)
ax.set_xlabel("Partie réelle (1/s)")
ax.set_ylabel("Partie imaginaire (rad/s)")
ax.set_title("Pôles de l'avion : tous à partie réelle négative, donc stables")
ax.legend()
fig.tight_layout()
fig.savefig(FIG / "poles.png", dpi=150)

# Modes longitudinaux
i_sp = [i for i, l in enumerate(lam_long) if abs(abs(l) - wn_sp) < 1e-6]
i_ph = [i for i, l in enumerate(lam_long) if abs(abs(l) - wn_ph) < 1e-6]
noms_long = ["u", "w", "q", "θ"]
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for ax, idx, t, titre in [(axes[0], i_sp, np.linspace(0, 4, 400), "Oscillation d'incidence"),
                          (axes[1], i_ph, np.linspace(0, 400, 800), "Phugoïde")]:
    x = reponse_modale(V_long, lam_long, idx, t)
    for j in range(4):
        ax.plot(t, x[:, j], color=COUL[j], label=noms_long[j])
    ax.set_title(titre)
    ax.set_xlabel("Temps (s)")
    ax.set_ylabel("Amplitude normalisée")
    ax.legend()
fig.tight_layout()
fig.savefig(FIG / "modes_longitudinaux.png", dpi=150)

# Roulis hollandais avec et sans SAS (perturbation initiale en dérapage v = 1 m/s)
t = np.linspace(0, 20, 1000)
x0 = np.array([1.0, 0, 0, 0])
fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
for ax, A, titre in [(axes[0], A_lat, f"Sans SAS (ζ = {z_dr:.2f})"),
                     (axes[1], A_sas, f"Avec amortisseur de lacet (ζ = {z_sas:.2f})")]:
    x = np.array([expm(A * ti) @ x0 for ti in t])
    ax.plot(t, x[:, 0], color=COUL[0], label="v (m/s)")
    ax.plot(t, np.degrees(x[:, 2]) * 10, color=COUL[1], label="r (°/s) ×10")
    ax.plot(t, np.degrees(x[:, 3]) * 10, color=COUL[2], label="φ (°) ×10")
    ax.set_title(titre)
    ax.set_xlabel("Temps (s)")
    ax.legend()
fig.suptitle("Réponse latérale à une rafale de dérapage")
fig.tight_layout()
fig.savefig(FIG / "roulis_hollandais_sas.png", dpi=150)
print(f"\nFigures enregistrées dans {FIG}")
