# -*- coding: utf-8 -*-
"""Tests des corrections 6 / -6 / 66 (spectro portable) de Nettoyage_spectre_OAS.

input() renvoie '' : toutes les étapes (limites jonction, méthode de remontée,
validation) prennent leurs valeurs par défaut.
"""
import os

import numpy as np
import pytest

from conftest import transmission, write_spectrum

from Lecture_input import Readspectre
from Nettoyage_spectre import Nettoyage_spectre_OAS


def lire(chemin):
    X, Y = Readspectre(chemin)
    return np.asarray(X), np.asarray(Y)


@pytest.fixture
def fichiers_portable(tmp_cwd):
    nm_ir = np.arange(900.0, 2500.0, 2.0)
    nm_vis = np.arange(300.0, 1500.0, 1.0)
    nm_uv = np.arange(250.0, 500.0, 0.5)
    vis = write_spectrum("vis.csv", nm_vis, transmission(nm_vis))
    nir = write_spectrum("nir.csv", nm_ir, transmission(nm_ir))
    uv = write_spectrum("uv.csv", nm_uv, transmission(nm_uv))
    return vis, nir, uv


def test_cor_6_jonction_nir(fichiers_portable):
    vis, nir, _ = fichiers_portable
    out = Nettoyage_spectre_OAS([vis], ["portable"], [nir], [6])
    assert out == ["./Data_joint" + os.sep + "vis_jointNIR.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    assert np.all(np.isfinite(Y))
    # figé : X ressort en nm décroissant (1/cm-1 sans inversion), avec
    # recouvrements/doublons possible à la jonction
    assert np.all(np.diff(X) <= 1e-9)


def test_cor_moins6_vis_sur_nir(fichiers_portable):
    vis, nir, _ = fichiers_portable
    out = Nettoyage_spectre_OAS([vis], ["portable"], [nir], [-6])
    assert out == ["./Data_joint" + os.sep + "vis_jointNIR.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    assert np.all(np.isfinite(Y))
    # figé : X ressort en nm décroissant (1/cm-1 sans inversion), avec
    # recouvrements/doublons possible à la jonction
    assert np.all(np.diff(X) <= 1e-9)


def test_cor_66_rajout_uv_apres_6(fichiers_portable):
    vis, nir, uv = fichiers_portable
    Nettoyage_spectre_OAS([vis], ["portable"], [nir], [6])
    out = Nettoyage_spectre_OAS([vis], ["portable"], [""], [66], Liste_refN=[uv])
    assert out == ["./Data_joint" + os.sep + "vis_jointNIR_jointUV.csv"]
    assert os.path.isfile(out[0])
    X, Y = lire(out[0])
    assert np.all(np.isfinite(Y))
    # figé : X ressort en nm décroissant (1/cm-1 sans inversion), avec
    # recouvrements/doublons possible à la jonction
    assert np.all(np.diff(X) <= 1e-9)


def test_cor_66_sans_correction_6_prealable(fichiers_portable):
    vis, nir, uv = fichiers_portable
    with pytest.raises(ValueError, match="correction 6"):
        Nettoyage_spectre_OAS([vis], ["portable"], [""], [66], Liste_refN=[uv])
