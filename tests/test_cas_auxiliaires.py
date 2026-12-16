# -*- coding: utf-8 -*-
"""Cas auxiliaires : paramètres d'appel, effets de bord figés, erreurs.

Plusieurs tests figent des comportements douteux du code actuel (effet de bord
sur Dossier, comparaison nm/cm-1, divisions par zero...) : ce sont des tests de
non-régression, pas des comportements souhaitables.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import NM, transmission, write_spectrum
from attendus import attendu_cor1

from Lecture_input import Readspectre
from Nettoyage_spectre import Nettoyage_spectre_OAS


def lire(chemin):
    X, Y = Readspectre(chemin)
    return np.asarray(X), np.asarray(Y)


def test_addition_tr_tableau(spectre_simple):
    chemin_ech, chemin_ref, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [chemin_ref], [1], Addition_Tr=[3.0]
    )
    X, Y = lire(out[0])
    attendu = attendu_cor1(T, np.full_like(nm, 95.0), addition=3.0)
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-9)


def test_valeurnorm_scalaire_zero_est_casse(spectre_simple):
    """Figé : valeurnorm scalaire (0 par défaut) => valeurnorm[i] lève TypeError."""
    chemin_ech, _, nm, T = spectre_simple
    with pytest.raises(TypeError):
        Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [41])


def test_dossier_custom(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [""], [41], Dossier="sortie_test", valeurnorm=[1.0]
    )
    assert out == ["sortie_test" + os.sep + "ech_norm_ep.csv"]
    assert os.path.isfile(out[0])


def test_effet_de_bord_dossier_reutilise(spectre_simple):
    """Figé : quand Dossier='', la valeur trouvée pour le 1er fichier est
    réutilisée pour les fichiers suivants, quelle que soit leur correction."""
    chemin_ech, chemin_ref, nm, T = spectre_simple
    ech2 = write_spectrum("ech2.csv", nm, T)
    out = Nettoyage_spectre_OAS(
        [chemin_ech, ech2], ["ech", "ech2"], ["", chemin_ref], [4, 1]
    )
    assert out[0] == "./Data_sans_inf_nan" + os.sep + "echcorr_NAN_INF.csv"
    # le second fichier (correction 1) finit dans le dossier du premier
    assert out[1] == "./Data_sans_inf_nan" + os.sep + "ech2_cor_I100.csv"
    assert os.path.isfile(out[1])


def test_dataexcel(spectre_simple, tmp_path):
    pytest.importorskip("openpyxl")
    chemin_ech, chemin_ref, nm, T = spectre_simple
    df = pd.DataFrame({"nm": nm, "T": T})
    df.to_excel("ech_excel.xlsx", index=False)
    out = Nettoyage_spectre_OAS(
        ["ech_excel.xlsx"], ["excel"], [chemin_ref], [1], DataExcel=True
    )
    # nomfichier[:-4] garde le point de .xlsx (figé)
    assert out == ["./Data_corr" + os.sep + "ech_excel._cor_I100.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    attendu = attendu_cor1(T, np.full_like(nm, 95.0))
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-6)


def test_correction_inconnue_leve_valueerror(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    with pytest.raises(ValueError, match="pas implémentée"):
        Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [99])


def test_correction_26_sans_fichier_parametres(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    with pytest.raises(OSError):
        Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [26])


def test_correction_26_avec_parametres(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    # deux lignes minimum : genfromtxt ne rend un tableau 2D qu'avec >= 2 lignes
    # (une seule ligne => Data[i, 0] lève IndexError, comportement figé testé à part)
    entete = "Nom;A1;p1;s1;b1;A2;p2;s2;b2\n"
    donnees = "ech;0.3;15000.0;1000.0;0.0;0.2;25000.0;800.0;0.1\n"
    donnees += "autre;0.0;0.0;1.0;0.0;0.0;0.0;1.0;0.0\n"
    with open("parametre_fit_gauss.csv", "w", encoding="utf-8") as f:
        f.write(entete + donnees)

    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [26])
    assert out == ["./Data_corr" + os.sep + "ech_sous_fit_gauss.csv"]
    X = 1.0 / (nm * 1e-7)
    Y = -np.log10(T)

    def G(xx, a, p, s, b):
        return a * np.exp(-((xx - p) ** 2) / (2 * s**2)) + b

    Y_corr = Y - G(X, 0.3, 15000.0, 1000.0, 0.0) - G(X, 0.2, 25000.0, 800.0, 0.1)
    Xout, Yout = lire(out[0])
    assert Yout == pytest.approx(10.0 ** (-Y_corr), rel=1e-9)


def test_position_min_supprime(tmp_cwd, spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    with open("Position_min.csv", "w") as f:
        f.write("x\n")
    Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [23])
    assert not os.path.exists("Position_min.csv")


def test_correction_26_une_seule_ligne_parametres(spectre_simple):
    """Figé : avec une seule ligne, genfromtxt rend 1D et Data[i, j] casse."""
    chemin_ech, _, nm, T = spectre_simple
    with open("parametre_fit_gauss.csv", "w", encoding="utf-8") as f:
        f.write("Nom;A1;p1;s1;b1;A2;p2;s2;b2\n")
        f.write("ech;0.3;15000.0;1000.0;0.0;0.2;25000.0;800.0;0.1\n")
    with pytest.raises(IndexError):
        Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [26])


def test_fichier_absent_leve_file_not_found(tmp_cwd):
    with pytest.raises((FileNotFoundError, OSError)):
        Nettoyage_spectre_OAS(["inexistant.csv"], ["nimportequoi"], [""], [1])
