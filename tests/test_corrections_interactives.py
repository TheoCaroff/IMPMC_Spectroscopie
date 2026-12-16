# -*- coding: utf-8 -*-
"""Tests des corrections interactives de Nettoyage_spectre_OAS.

input() renvoie toujours '' (fixture auto) : chaque boucle accepte ses valeurs
par défaut. On vérifie l'existence/le nom du fichier de sortie, la longueur du
spectre reconstruit (calculée indépendamment depuis les masques de découpe) et
la finitude des valeurs.
"""
import os

import numpy as np
import pytest

from conftest import NM, transmission, write_spectrum

from Lecture_input import Readspectre
from Nettoyage_spectre import Nettoyage_spectre_OAS, lissage

from scipy.signal import savgol_filter


def lire(chemin):
    X, Y = Readspectre(chemin)
    return np.asarray(X), np.asarray(Y)


@pytest.fixture
def ech_et_ref(tmp_cwd):
    nm = NM.copy()
    T = transmission(nm)
    ech = write_spectrum("ech.csv", nm, T)
    ref = write_spectrum("ref.csv", nm, np.full_like(nm, 95.0))
    return ech, ref, nm, T


def test_cor_3_lissage_savgol_defaut(spectre_simple):
    chemin_ech, _, nm, T = spectre_simple
    out = Nettoyage_spectre_OAS([chemin_ech], ["ech"], [""], [3])
    assert out == ["./Data_corr" + os.sep + "ech_lisse.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    attendu = savgol_filter(-np.log10(T), 31, 3)
    attendu_save = 10.0 ** (-attendu)
    # Xsave remonte en nm croissant, même ordre que attendu_save
    assert X == pytest.approx(nm, rel=1e-9)
    assert Y == pytest.approx(attendu_save, rel=1e-9)


def test_lissage_direct_gaussien(tmp_cwd):
    nm = NM.copy()
    X = 1.0 / (nm * 1e-7)
    Y = -np.log10(transmission(nm))
    Xfit, Yfit = lissage(X, Y, "test", sigma=5.0, selectmethode=2)
    # input '' => accepté tel quel => savgol par défaut (31, 3)
    assert np.allclose(Yfit, savgol_filter(Y, 31, 3))


def test_cor_11_saut_std(ech_et_ref):
    ech, ref, nm, T = ech_et_ref
    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [11])
    assert out == ["./Data_corr" + os.sep + "ech_cor_saut_std.csv"]
    assert os.path.isfile(out[0])
    X = 1.0 / (nm * 1e-7)
    attendu_len = int(np.sum(X < 11615.0) + np.sum(X > 11615.0))
    _, Y = lire(out[0])
    assert len(Y) == attendu_len
    assert np.all(np.isfinite(Y))


def test_cor_12_saut_micro(ech_et_ref):
    ech, ref, nm, T = ech_et_ref
    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [12])
    assert out == ["./Data_corr" + os.sep + "ech_cor_saut_micro.csv"]
    assert os.path.isfile(out[0])
    X = 1.0 / (nm * 1e-7)
    n_inter = int(np.sum((X > 11500.0) & (X < 12500.0)))
    attendu_len = int(np.sum(X < 11500.0)) + n_inter + int(np.sum(X > 12500.0))
    _, Y = lire(out[0])
    assert len(Y) == attendu_len
    assert np.all(np.isfinite(Y))


def test_cor_13_saut_lampe(ech_et_ref):
    ech, ref, nm, T = ech_et_ref
    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [13])
    assert out == ["./Data_corr" + os.sep + "ech_cor_saut_lampe.csv"]
    assert os.path.isfile(out[0])
    X = 1.0 / (nm * 1e-7)
    n_inter = int(np.sum((X > 26453.0) & (X < 26470.0)))
    attendu_len = int(np.sum(X < 26453.0)) + n_inter + int(np.sum(X > 26470.0))
    _, Y = lire(out[0])
    assert len(Y) == attendu_len
    assert np.all(np.isfinite(Y))


def test_cor_14_saut_filtre_319(ech_et_ref):
    ech, ref, nm, T = ech_et_ref
    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [14])
    assert out == ["./Data_corr" + os.sep + "ech_cor_saut_filtre_319.csv"]
    assert os.path.isfile(out[0])
    X = 1.0 / (nm * 1e-7)
    n_inter = int(np.sum((X > 31280.0) & (X < 31620.0)))
    attendu_len = int(np.sum(X < 31280.0)) + n_inter + int(np.sum(X > 31620.0))
    _, Y = lire(out[0])
    assert len(Y) == attendu_len
    assert np.all(np.isfinite(Y))


@pytest.mark.parametrize(
    "code,dossier,nom_sortie",
    [
        (113, "./Data_corr_I0_detect_lampe", "ech_cor_I00_detectstd_lampe.csv"),
        (123, "./Data_corr", "ech_cor_I00_detect_lampe.csv"),
        (1134, "./Data_corr", "ech_cor_detecstd_lampe_filtre319.csv"),
        (1234, "./Data_corr", "ech_cor_detectmicro_lampe_filtre319.csv"),
    ],
)
def test_cor_combinations_sauts(ech_et_ref, code, dossier, nom_sortie):
    ech, ref, nm, T = ech_et_ref
    out = Nettoyage_spectre_OAS([ech], ["ech"], [ref], [code])
    assert out == [dossier + os.sep + nom_sortie]
    assert os.path.isfile(out[0])
    _, Y = lire(out[0])
    assert np.all(np.isfinite(Y))
