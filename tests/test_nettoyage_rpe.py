# -*- coding: utf-8 -*-
"""Tests de Nettoyage_spectre_RPE (codes 0, 1, 2, 31, 32, 4, 5).

Format des fichiers : 3 lignes d'entête puis X (champ, Gauss) ; Y, tabulation.
Attention : Facteur_g relit tous les fichiers en début de fonction, même pour
la correction 0. Les corrections 31/32 (sélection de zones à la souris) sont
testées en CÂBLAGE : remove_polynomiale_baseline / remove_spline sont mockés.
"""
import builtins
import os

import numpy as np
import pytest

from conftest import write_spectrum

import Nettoyage_spectre as NS
from Lecture_input import Corr2Str_RPE, Readspectre
from Nettoyage_spectre import Facteur_g, Nettoyage_spectre_RPE


X_RPE = np.arange(100.0, 3200.0, 1.0)


def signal_rpe(x):
    x = np.asarray(x, dtype=float)
    pic = 300.0 * np.exp(-((x - 1700.0) ** 2) / (2 * 60.0**2))
    creux = -200.0 * np.exp(-((x - 1850.0) ** 2) / (2 * 60.0**2))
    return pic + creux + 500.0


def ecrire_rpe(nom, x=None, y=None):
    x = X_RPE if x is None else x
    y = signal_rpe(x) if y is None else y
    return write_spectrum(nom, x, y, sep="\t", n_header=3, entetes=("h1", "h2", "h3"))


def lire(chemin):
    X, Y = Readspectre(chemin, delimiter="\t")
    return np.asarray(X), np.asarray(Y)


@pytest.fixture
def spectre_rpe(tmp_cwd):
    chemin = ecrire_rpe("rpe.asc")
    return chemin, X_RPE, signal_rpe(X_RPE)


@pytest.fixture
def mock_gui_baseline(monkeypatch):
    """Mocke les corrections RPE interactives à la souris (31/32) :
    - remove_polynomiale_baseline => (x, 0.5*y)
    - remove_spline => (x, y - 0.1)
    renvoye mémorise ce que la fonction mockée a reçu (vérifie le câblage)."""
    renvoye = {}

    def fake_poly(x, y, integrate=True):
        renvoye["poly"] = (x, y)
        return x, 0.5 * y

    def fake_spline(x, y, legend="", gradient=False):
        renvoye["spline"] = (x, y)
        return x, y - 0.1

    monkeypatch.setattr(NS, "remove_polynomiale_baseline", fake_poly)
    monkeypatch.setattr(NS, "remove_spline", fake_spline)
    return renvoye


# ---------------------------------------------------------------- helpers


@pytest.mark.parametrize(
    "code,nom",
    [
        (1, "_sous_cavite.asc"),
        (2, "_normalise.asc"),
        (3, "_sub_baseline.asc"),
        (31, "_sub_baseline_IntPoly6.asc"),
        (32, "_sub_baseline_cubicspline.asc"),
        (4, "_lisse.asc"),
        (5, "_calibre.asc"),
    ],
)
def test_corr2str_rpe(code, nom):
    assert Corr2Str_RPE(code) == nom


def test_corr2str_rpe_inconnu():
    with pytest.raises(ValueError):
        Corr2Str_RPE(9)


def test_facteur_g(tmp_cwd):
    # g = h.f / (mu_B . B) ; pic à 3350 G pour f = 9.4 GHz => g ~ 2.005
    x = np.array([3000.0, 3350.0, 3600.0])
    y = np.array([0.0, 1.0, 0.0])
    chemin = write_spectrum("g.asc", x, y, sep="\t", n_header=3, entetes=("a", "b", "c"))
    g = Facteur_g([chemin], ["g"], Frequence=9.4e9)[0]
    g_attendu = (6.626e-34 * 9.4e9) / (9.274e-24 * 3350.0 * 1e-4)
    assert g == pytest.approx(g_attendu, rel=1e-9)


# ---------------------------------------------------------------- corrections


def test_rpe_cor_0_ne_rien_fait(spectre_rpe):
    chemin, _, _ = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [0])
    assert out == [chemin]


def test_rpe_cor_1_soustraction_cavite(spectre_rpe, tmp_cwd):
    chemin, X, Y = spectre_rpe
    os.mkdir("Data_trait")
    ecrire_rpe(os.path.join("Data_trait", "cavite_vide_4.asc"),
               y=np.full_like(X_RPE, 31700.0))
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [1])
    assert out == ["./Data_corr" + os.sep + "rpe_sous_cavite.asc"]
    Xout, Yout = lire(out[0])
    attendu = signal_rpe(X) - (31700.0 / 3.17e4) * 1.002374e4
    assert Xout == pytest.approx(X, rel=1e-9)
    assert Yout == pytest.approx(attendu, rel=1e-9)


def test_rpe_cor_1_cavite_absente(spectre_rpe):
    chemin, _, _ = spectre_rpe
    with pytest.raises((FileNotFoundError, OSError)):
        Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [1])


def test_rpe_cor_2_normalisation_parametres(spectre_rpe):
    chemin, X, Y = spectre_rpe
    out = Nettoyage_spectre_RPE(
        [chemin], ["rpe"], [""], [2], Frequence=9.4e9, valeurnorm=np.array([2.0])
    )
    assert out == ["./Data_corr" + os.sep + "rpe_normalise.asc"]
    Xout, Yout = lire(out[0])
    g = (6.626e-34 * 9.4e9) / (9.274e-24 * X[np.argmax(Y)] * 1e-4)
    assert Yout == pytest.approx(Y / (2.0 * g), rel=1e-9)


def test_rpe_cor_2_valeurnorm_zero_sort_non_fini(spectre_rpe):
    """Figué : valeurnorm=0 (défaut) => division par zéro, sortie inf/nan."""
    chemin, _, _ = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [2], Frequence=9.4e9)
    _, Yout = lire(out[0])
    assert np.all(~np.isfinite(Yout))


def test_rpe_cor_4_lissage_defaut(spectre_rpe):
    chemin, X, Y = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [4])
    assert out == ["./Data_corr" + os.sep + "rpe_lisse.asc"]
    Xout, Yout = lire(out[0])
    from scipy.signal import savgol_filter

    assert Yout == pytest.approx(savgol_filter(Y, 31, 3), rel=1e-9)


def test_rpe_cor_5_calibration_dpph(spectre_rpe, tmp_cwd):
    chemin, X, Y = spectre_rpe
    os.mkdir("Data_trait")
    # dérivée lorentzienne centrée 3400 G : max à ~3390, min à ~3410
    Xd = np.arange(3300.0, 3500.0, 0.5)
    Yd = 100.0 * np.exp(-((Xd - 3390.0) ** 2) / (2 * 8.0**2)) - 100.0 * np.exp(
        -((Xd - 3410.0) ** 2) / (2 * 8.0**2)
    )
    ecrire_rpe(os.path.join("Data_trait", "DPPH.asc"), x=Xd, y=Yd)
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [5])
    assert out == ["./Data_corr" + os.sep + "rpe_calibre.asc"]
    Xout, Yout = lire(out[0])
    i_max, i_min = np.argmax(Yd), np.argmin(Yd)
    res = (Xd[i_max] + Xd[i_min]) / 2.0
    decalage = res - 3518.10925
    assert Xout == pytest.approx(X - decalage, rel=1e-9)
    assert Yout == pytest.approx(Y, rel=1e-9)


def test_rpe_cor_31_cablage(mock_gui_baseline, spectre_rpe):
    chemin, X, Y = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [31])
    assert out == ["./Data_corr" + os.sep + "rpe_sub_baseline_IntPoly6.asc"]
    Xout, Yout = lire(out[0])
    assert Xout == pytest.approx(X, rel=1e-9)
    assert Yout == pytest.approx(0.5 * Y, rel=1e-9)


def test_rpe_cor_32_cablage(mock_gui_baseline, spectre_rpe):
    chemin, X, Y = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [32])
    assert out == ["./Data_corr" + os.sep + "rpe_sub_baseline_cubicspline.asc"]
    Xout, Yout = lire(out[0])
    norm1 = np.max(Y)
    Xint_attendu = X[:-1]
    Yint_attendu = np.cumsum((Y / norm1)[:-1] * np.diff(X))
    Xrecu, Yrecu = mock_gui_baseline["spline"]
    assert len(Xrecu) == len(X) - 1
    assert Yrecu == pytest.approx(Yint_attendu, rel=1e-9)
    assert Xout == pytest.approx(Xint_attendu, rel=1e-9)
    assert Yout == pytest.approx((Yint_attendu - 0.1) * norm1, rel=1e-9)


def test_rpe_cor_3_spline_necessite_rampy(spectre_rpe):
    pytest.importorskip("rampy", reason="correction 3 : unispline via rampy")
    chemin, _, _ = spectre_rpe
    out = Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [3])
    assert os.path.isfile(out[0])


def test_rpe_correction_inconnue(spectre_rpe):
    chemin, _, _ = spectre_rpe
    with pytest.raises(ValueError):
        Nettoyage_spectre_RPE([chemin], ["rpe"], [""], [7])
