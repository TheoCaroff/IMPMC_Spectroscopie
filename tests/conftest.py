# -*- coding: utf-8 -*-
"""Fixtures partagées pour les tests pytest de Nettoyage_spectre_OAS.

Points importants :
- Les tests tournent dans un répertoire temporaire (fixture tmp_cwd) car
  Nettoyage_spectre_OAS et ses helpers écrivent des fichiers/dossiers RELATIFS
  au répertoire courant (./Data_corr, ./parametre_fit_gauss.csv, etc.) et
  suppriment Position_min.csv à la racine.
- input() est mocké pour renvoyer '' : dans tout le code, les prompts sont de
  la forme `int(input(...) or default)`, donc '' => valeur par défaut => toutes
  les boucles interactives (sauts PERKIN, lissage, fit_OMCT, spectro portable)
  acceptent leurs défauts et se terminent. Un compteur de sécurité lève une
  erreur si un prompt boucle (fit non convergent par ex.).
- show_interactif_loop est neutralisé (backend Agg, pas d'affichage).
"""
import builtins
import os
import sys
import types
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "Module"
for _p in (str(MODULE), str(ROOT)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

try:
    import tkinter  # noqa: F401
except ImportError:
    _tk = types.ModuleType("tkinter")
    _fd = types.ModuleType("tkinter.filedialog")
    _fd.askdirectory = lambda *a, **k: "."
    _fd.askopenfilename = lambda *a, **k: ""
    _tk.filedialog = _fd
    _sd = types.ModuleType("tkinter.simpledialog")
    _sd.askstring = lambda *a, **k: ""
    _tk.simpledialog = _sd
    sys.modules.setdefault("tkinter", _tk)
    sys.modules.setdefault("tkinter.filedialog", _fd)
    sys.modules.setdefault("tkinter.simpledialog", _sd)

try:
    import IPython  # noqa: F401
except ImportError:
    _ip = types.ModuleType("IPython")
    _disp = types.ModuleType("IPython.display")
    _disp.clear_output = lambda *a, **k: None
    _disp.display = lambda *a, **k: None
    _ip.display = _disp
    _ip.get_ipython = lambda: None
    _ip.version_info = (8, 24, 0)
    sys.modules.setdefault("IPython", _ip)
    sys.modules.setdefault("IPython.display", _disp)

from Lecture_input import Readspectre  # noqa: E402
from Nettoyage_spectre import Nettoyage_spectre_OAS  # noqa: E402

# numpy >= 2 a supprimé np.trapz (renommé trapezoid) : le fallback de
# normalise_spectre (mode 'area' sans rampy) l'utilise encore. Shim documenté
# dans tests/COMPORTEMENTS_PROBLEMES.md — à corriger dans le code source.
if not hasattr(np, "trapz"):
    np.trapz = np.trapezoid

__all__ = [
    "Nettoyage_spectre_OAS",
    "Readspectre",
    "NM",
    "transmission",
    "write_spectrum",
    "tmp_cwd",
    "spectre_simple",
]


NM = 300.5 + np.arange(0, 2200, 1.0)


def transmission(nm, fond=70.0, pics=((500.0, 40.0, 15.0),)):
    T = np.full_like(np.asarray(nm, dtype=float), fond)
    for centre, largeur, prof in pics:
        T = T - prof * np.exp(-((np.asarray(nm, dtype=float) - centre) ** 2) / (2 * largeur**2))
    return T


def write_spectrum(path, nm, T, sep=";", n_header=2, entetes=("ligne 1", "ligne 2")):
    lines = list(entetes[:n_header])
    for x, y in zip(np.asarray(nm, dtype=float), np.asarray(T, dtype=float)):
        lines.append(f"{x}{sep}{y}")
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


@pytest.fixture(autouse=True)
def _isolated_interactions(monkeypatch):
    Compteur = {"n": 0}
    MAX_PROMPTS = 800

    def fake_input(prompt=""):
        Compteur["n"] += 1
        if Compteur["n"] > MAX_PROMPTS:
            raise AssertionError("Boucle interactive infinie (plus de {} prompts)".format(MAX_PROMPTS))
        if "Rentrez 0 si non" in prompt:
            return "1"
        return ""

    monkeypatch.setattr(builtins, "input", fake_input)
    import Nettoyage_spectre as NS

    monkeypatch.setattr(NS, "show_interactif_loop", lambda inline=False: None)
    yield


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


@pytest.fixture
def tmp_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.fixture
def spectre_simple(tmp_cwd):
    """Echantillon + référence I100 (T=95 constant) sur la grille NM.

    Returns (chemin_ech, chemin_ref, nm, T).
    """
    nm = NM.copy()
    T = transmission(nm)
    chemin_ech = write_spectrum("ech.csv", nm, T)
    chemin_ref = write_spectrum("ref.csv", nm, np.full_like(nm, 95.0))
    return chemin_ech, chemin_ref, nm, T
