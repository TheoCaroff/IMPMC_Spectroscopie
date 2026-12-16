# -*- coding: utf-8 -*-
"""Tests des corrections non interactives de Nettoyage_spectre_OAS.

Chaque test vérifie : la liste retournée (chemin exact du fichier de sortie),
l'existence du fichier, et les valeurs recalculées indépendamment.
"""
import os

import numpy as np
import pytest

from conftest import NM, transmission, write_spectrum
from attendus import (
    attendu_baseline_linear,
    attendu_cor1,
    attendu_cor10,
    attendu_cor25,
    attendu_reflexion,
)

from Lecture_input import Readspectre, normYminmax
from Nettoyage_spectre import (
    Nettoyage_spectre_OAS,
    Soustraction_norm,
    Sub_baseline,
    baseline_Rubberband,
)


def lire(chemin):
    X, Y = Readspectre(chemin)
    return np.asarray(X), np.asarray(Y)


def test_cor_0_ne_rien_fait(tmp_cwd):
    chemin = write_spectrum("ech.csv", NM, transmission(NM))
    out = Nettoyage_spectre_OAS([chemin], ["ech"], [""], [0])
    assert out == [chemin]
    assert sorted(p.name for p in tmp_cwd.iterdir()) == ["ech.csv"]


def test_cor_1_soustraction_reference(spectre_simple):
    chemin_ech, chemin_ref, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [chemin_ref], [1])
    assert out == ["./Data_corr" + os.sep + "ech_cor_I100.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    attendu = attendu_cor1(T, np.full_like(nm, 95.0))
    ordre = np.argsort(X)
    assert X[ordre] == pytest.approx(nm)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-9, abs=1e-12)


def test_cor_1_fichier_virgule_en_fallback(tmp_cwd):
    nm = NM.copy()
    T = transmission(nm)
    write_spectrum("ech.csv", nm, T)
    ref = write_spectrum("ref.csv", nm, np.full_like(nm, 95.0))
    # Fichier à virgules : la lecture ';' échoue (IndexError) puis retente avec ','
    virgule = write_spectrum("ech_virgule.csv", nm, T, sep=",")
    out = Nettoyage_spectre_OAS([virgule], ["ech_virgule"], [ref], [1])
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    assert len(X) == len(nm)


def test_cor_10_noir_et_blanc(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    noir = write_spectrum("noir.csv", nm, np.full_like(nm, 1.0))
    blanc = write_spectrum("blanc.csv", nm, np.full_like(nm, 98.0))
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [blanc], [10], Liste_refN=[noir]
    )
    assert out == ["./Data_corr" + os.sep + "ech_cor_I100_I0.csv"]
    X, Y = lire(out[0])
    attendu = attendu_cor10(T, np.full_like(nm, 98.0), np.full_like(nm, 1.0))
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-9, abs=1e-12)


def test_cor_2_soustraction_interpolee(tmp_cwd):
    # Grilles nm décroissantes => cm-1 croissant => interp1d valide.
    # Référence à absorbance constante nulle => la différence doit restituer Y.
    nm_ech = NM[::-1].copy()
    nm_ref = np.linspace(200.0, 3000.0, 2801)[::-1]
    T_ech = transmission(nm_ech)
    ech = write_spectrum("ech.csv", nm_ech, T_ech)
    ref = write_spectrum("ref.csv", nm_ref, np.full_like(nm_ref, 100.0))

    out = Nettoyage_spectre_OAS([ech], ["malegende"], [ref], [2])

    assert out == ["./Data_corr" + os.sep + "malegende_diff.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    # REF = -log10(100) = -2 ; Y_corr = -log10(T) + 2 => 10**(-Y_corr) = T / 100
    ordre = np.argsort(X)
    assert X[ordre] == pytest.approx(np.sort(nm_ech), rel=1e-9)
    assert Y[ordre] == pytest.approx(T_ech[np.argsort(nm_ech)] / 100.0, rel=1e-9)


def test_cor_21_soustraction_normalisee(spectre_simple):
    chemin_ech, chemin_ref, nm, T = spectre_simple
    # référence non constante : une référence constante annule max-min dans
    # normYminmax et produit des NaN (comportement figé)
    chemin_ref = write_spectrum("ref_var.csv", nm, 90.0 + 4.0 * np.sin(nm / 60.0))
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [chemin_ref], [21])

    assert out == ["./Data_corr" + os.sep + "ech_soustrait_norm.csv"]
    assert os.path.isfile(out[0])

    borne_defaut = np.array([1.0 / (2500.0 * 1e-7), 1.0 / (330.0 * 1e-7)])
    T_ref = 90.0 + 4.0 * np.sin(nm / 60.0)
    X = 1.0 / (nm * 1e-7)
    XREF = 1.0 / (nm * 1e-7)
    YREF = -np.log10(T_ref)
    Y = -np.log10(T)
    _, attendu = Soustraction_norm(XREF, YREF, X, Y, COUPUREminmax=borne_defaut)

    Xout, Yout = lire(out[0])
    assert Yout == pytest.approx(10.0 ** (-attendu), rel=1e-9, abs=1e-12)


def test_cor_22_fit_gaussienne_uv(tmp_cwd):
    # Absorbance exactement gaussienne : A = Gauss(X, 10, 34000, 1500, 1),
    # paramètres initiaux identiques dans fit_OMCT => convergence immédiate.
    nm = NM.copy()
    X = 1.0 / (nm * 1e-7)
    A = 10.0 * np.exp(-((X - 34000.0) ** 2) / (2 * 1500.0**2)) + 1.0
    ech = write_spectrum("ech.csv", nm, 10.0 ** (-A))

    out = Nettoyage_spectre_OAS([ech], ["ech"], [""], [22])

    assert out == ["./Data_corr" + os.sep + "ech_sous_UV.csv"]
    assert os.path.isfile(out[0])
    assert os.path.isfile("parametre_fit_gauss.csv")
    Xout, Yout = lire(out[0])
    assert np.allclose(Yout, 10.0 ** (-1.0), atol=1e-6)


def test_cor_23_soustraction_baseline(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [23])

    assert out == ["./Data_corr_convexhull" + os.sep + "ech_sous_baseline.csv"]
    assert os.path.isfile(out[0])

    X = 1.0 / (nm * 1e-7)
    Y = -np.log10(T)
    attendu = 10.0 ** (-Sub_baseline(X, Y, "ech", np.array([4000.0, 30303.0303]))[1])
    Xout, Yout = lire(out[0])
    assert np.sort(Xout) == pytest.approx(np.sort(nm[(nm < 2500.0) & (nm > 330.0)]), rel=1e-6)
    assert np.sort(Yout) == pytest.approx(np.sort(attendu), rel=1e-9)


def test_cor_231_extraction_baseline(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [231])
    assert out == ["./Baseline" + os.sep + "ech_baseline.csv"]
    assert os.path.isfile(out[0])
    X, Ybase = lire(out[0])
    assert np.all((Ybase > 0) & (Ybase < 1000.0))


def test_cor_2341_baseline_puis_norm_ep(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [""], [2341], valeurnorm=[2.0]
    )
    assert out == ["./Data_convexhull_normep" + os.sep + "ech_sous_baseline_norm_ep.csv"]
    assert os.path.isfile(out[0])
    X, Ybase = lire(out[0])
    assert np.all(Ybase > 0)


def test_cor_24_reflexion(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [24])
    assert out == ["./Data_corr" + os.sep + "ech_sous_reflexion.csv"]
    X, Y = lire(out[0])
    attendu = attendu_reflexion(1.0 / (nm * 1e-7), -np.log10(T))
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(10.0 ** (-attendu), rel=1e-9)


def test_cor_25_sous_min_norm_ep(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [""], [25], valeurnorm=[2.0]
    )
    assert out == ["./Data_sousmin_norm_ep" + os.sep + "ech_sousmin_norm_ep.csv"]
    X, Y = lire(out[0])
    attendu = attendu_cor25(-np.log10(T), 2.0)
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(10.0 ** (-attendu), rel=1e-9)


def test_cor_4_suppression_inf_nan(tmp_cwd):
    nm = NM.copy()
    T = transmission(nm)
    ech = write_spectrum("ech.csv", nm, T)
    # injection manuelle : un champ vide (nan) et un T=0 (inf)
    lignes = Path_lines(ech)
    lignes[100] = lignes[100].split(";")[0] + ";"
    lignes[200] = lignes[200].split(";")[0] + ";0"
    with open(ech, "w", encoding="utf-8") as f:
        f.write("\n".join(lignes) + "\n")

    out = Nettoyage_spectre_OAS([ech], ["ech"], [""], [4])
    assert out == ["./Data_sans_inf_nan" + os.sep + "echcorr_NAN_INF.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    assert len(X) == len(nm) - 2
    assert np.all(np.isfinite(Y))


def Path_lines(chemin):
    with open(chemin, encoding="utf-8") as f:
        return f.read().splitlines()


def test_cor_41_norm_epaisseur(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [""], [41], valeurnorm=[0.2]
    )
    assert out == ["./Data_norm_ep" + os.sep + "ech_norm_ep.csv"]
    X, Y = lire(out[0])
    attendu = 10.0 ** ((np.log10(T)) / 0.2)
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-9)


def test_cor_5_abs_vers_tr(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [5])
    assert out == ["./Data_traite" + os.sep + "ech.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    attendu = 10.0 ** (-T)  # figé : sauvegarde 10**(-Ytr) telle quelle
    ordre = np.argsort(X)
    assert Y[ordre] == pytest.approx(attendu, rel=1e-9)


def test_cor_51_cm1_vers_nm(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [51])
    assert out == ["./Data_traite" + os.sep + "ech.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    # figé : X sauvegardé en cm-1 (malgré l'entête nm), Y = 100 * T
    assert np.sort(X) == pytest.approx(np.sort(1.0 / (nm * 1e-7)), rel=1e-9)
    assert np.sort(Y) == pytest.approx(np.sort(T * 100.0), rel=1e-9)


def test_cor_7_addition_DO(tmp_cwd):
    nm = NM.copy()
    T = transmission(nm)
    ech = write_spectrum("ech.csv", nm, T)
    ref = write_spectrum("ref.csv", np.linspace(200.0, 3000.0, 2801), np.full(2801, 100.0))

    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [7])

    assert out == ["./Data_corr" + os.sep + "ech_corr_DO.csv"]
    X, Y = lire(out[0])
    # REF = -log10(100) = -2 ajouté => 10**(-Y_corr) = 100 * T
    ordre = np.argsort(X)
    assert X[ordre] == pytest.approx(np.sort(nm), rel=1e-9)
    assert Y[ordre] == pytest.approx(100.0 * T, rel=1e-9)


def test_cor_9_extraction_baseline_borne_custom(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS(
        [chemin_ech], ["ech"], [""], [9], Borne=[4000.0, 400.0]
    )
    assert out == ["./baseline" + os.sep + "ech_baseline.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    # figé : INDEXUV = nm > Borne[1] (400), baseline rubberband sur X en cm-1
    index = nm > 400.0
    Xsub, Ysub = baseline_Rubberband(1.0 / (nm[index] * 1e-7), -np.log10(T[index]))
    assert X == pytest.approx(1.0 / (Xsub * 1e-7), rel=1e-9)
    assert Y == pytest.approx(10.0 ** (-Ysub), rel=1e-9)


def test_cor_27_baseline_lineaire(tmp_cwd):
    # baseline_linear suppose X (cm-1) croissant => fichier écrit en nm décroissant ;
    # fond légèrement pentu pour que min1/min2 soient uniques (un plateau
    # constant rend np.where(Y==min) multiple et casse le calcul)
    nm = NM[::-1].copy()
    T = 72.0 - 0.004 * (nm - 300.0) - 15.0 * np.exp(-((nm - 420.0) ** 2) / (2 * 25.0**2))
    chemin_ech = write_spectrum("ech.csv", nm, T)
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [27])
    assert out == ["./Data_corr" + os.sep + "ech_lin_baseline.csv"]
    X, Y = lire(out[0])
    attendu = 10.0 ** (-attendu_baseline_linear(1.0 / (nm * 1e-7), -np.log10(T)))
    ordre = np.argsort(X)
    assert X[ordre] == pytest.approx(np.sort(nm), rel=1e-9)
    # attendu est calculé dans l'ordre du fichier (nm décroissant) : on inverse
    assert Y[ordre] == pytest.approx(attendu[::-1], rel=1e-9)
