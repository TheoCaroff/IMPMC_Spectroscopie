# -*- coding: utf-8 -*-
"""Tests de Nettoyage_spectre_Raman (codes 0, 1, 11, 2, 3, 31, 6, 66, 99).

Fichiers : 2 lignes d'entete puis X (shift Raman, cm-1) ; I, separes par
tabulation (',' pour les corrections 6 et 66). input() est mocke par conftest
('' => defauts) ; le prompt de seuil despiking est surcharge localement
(float(input()) sans defaut).

Comportements figes (voir COMPORTEMENTS_PROBLEMES.md) :
- corrections 1 et 11 : plantent (normalise_spectra renvoie 3 valeurs) ;
- chemin de sortie prefixe '././' ;
- grille de donnees exigee > 1701 cm-1 (points d'accroche codés en dur).
"""
import builtins
import os

import numpy as np
import pytest
from scipy.interpolate import interp1d

import Nettoyage_spectre as NS_Raman
from conftest import write_spectrum
from Lecture_input import Corr2folder_RAMAN, Corr2Str_RAMAN, Readspectre
from Nettoyage_spectre import (
    Nettoyage_spectre_Raman,
    suppression_spikes,
    traitement_Raman_portable_polyline,
)

X_RAM = np.arange(80.0, 1760.0, 1.0)


def intensite(x, fond=100.0):
    x = np.asarray(x, dtype=float)
    return (
        fond
        + 60.0 * np.exp(-((x - 500.0) ** 2) / (2 * 40.0**2))
        + 90.0 * np.exp(-((x - 980.0) ** 2) / (2 * 30.0**2))
        + 20.0 * np.exp(-((x - 1300.0) ** 2) / (2 * 60.0**2))
    )


def lire(chemin):
    X, Y = Readspectre(chemin, delimiter="\t")
    return np.asarray(X), np.asarray(Y)


@pytest.fixture
def spectre_raman(tmp_cwd):
    chemin = write_spectrum("ram.csv", X_RAM, intensite(X_RAM), sep="\t")
    return chemin, X_RAM, intensite(X_RAM)


@pytest.fixture(autouse=True)
def no_saving_figures(monkeypatch):
    """Sav_fig ne sait pas creer les dossiers imbriques ./Graph/... (bug fige) :
    sauvegarde de figures neutralisee, orthogonal aux calculs testes."""
    monkeypatch.setattr(NS_Raman, "Sav_fig", lambda *a, **k: None)


@pytest.fixture
def input_seuil_despike(monkeypatch):
    def fake(prompt=""):
        if "seuil" in prompt.lower():
            return "3"
        if "Rentrez 0 si non" in prompt:
            return "1"
        return ""

    monkeypatch.setattr(builtins, "input", fake)


# ---------------------------------------------------------------- helpers


@pytest.mark.parametrize(
    "code,nom",
    [
        (0, ""),
        (1, "_baseline_polyline_normalise_area.csv"),
        (11, "_baseline_alteration_polyline_normalise_area.csv"),
        (2, "_baseline_gcvspline_normalise_area.csv"),
        (3, "_baseline_rubber_normalise_area.csv"),
        (31, "_baseline_rubber_alt_normalise_area.csv"),
        (6, "_despiked.csv"),
        (66, "_traitement_IMPMC.csv"),
        (99, "_averaged.csv"),
    ],
)
def test_corr2str_raman(code, nom):
    assert Corr2Str_RAMAN(code) == nom


def test_corr2str_raman_inconnu():
    with pytest.raises(ValueError):
        Corr2Str_RAMAN(7)


@pytest.mark.parametrize(
    "code,dossier",
    [
        (1, "./Data_corr_baseline"),
        (2, "./Data_corr_baseline"),
        (3, "./Data_corr_baseline"),
        (6, "./Data_corr"),
        (66, "./Data_corr"),
    ],
)
def test_corr2folder_raman(code, dossier):
    assert Corr2folder_RAMAN(code) == dossier


# ---------------------------------------------------------------- corrections


def test_raman_cor_0_ne_rien_fait(spectre_raman):
    chemin, _, _ = spectre_raman
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [""], [0])
    assert out == [chemin]


def test_raman_cor_1_plante_depaquetage_normalise(spectre_raman):
    """Figé : normalise_spectra renvoie (X, Ysave, type) mais la correction 1
    dépaquette 2 valeurs => ValueError. Helper polyline testé à part."""
    chemin, _, _ = spectre_raman
    with pytest.raises(ValueError, match="too many values"):
        Nettoyage_spectre_Raman([chemin], ["ram"], [""], [1])


def test_raman_cor_11_plante_depaquetage_normalise(spectre_raman):
    """Figé : idem correction 1 (même dépaquetage erroné)."""
    chemin, _, _ = spectre_raman
    with pytest.raises(ValueError, match="too many values"):
        Nettoyage_spectre_Raman([chemin], ["ram"], [""], [11])


def test_raman_helper_polyline_valeurs_exactes(spectre_raman):
    """Valeurs exactes du helper polyline (utilisé par les corrections 1/11),
    en attendant la correction du dépaquetage."""
    chemin, X, Y = spectre_raman
    Xcorr, Ycorr = traitement_Raman_portable_polyline(X, Y, "ram")
    X_attendu = np.arange(80.0, 1700.0, 0.5)
    pt = np.array([80, 100, 200, 300, 736, 843, 1302, 1387, 1616, 1701])
    baseline = interp1d(pt, interp1d(X, Y)(pt), kind="linear")(X_attendu)
    attendu = np.interp(X_attendu, X, Y) - baseline
    assert Xcorr == pytest.approx(X_attendu, rel=1e-9)
    assert Ycorr == pytest.approx(attendu, rel=1e-9)


def test_raman_cor_3_rubberband_normalise_aire(spectre_raman):
    chemin, X, Y = spectre_raman
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [""], [3])
    assert out == [
        "././Data_corr_baseline" + os.sep + "ram_baseline_rubber_normalise_area.csv"
    ]
    Xout, Yout = lire(out[0])
    assert Xout.min() > 500 and Xout.max() < 1200
    assert np.trapz(Yout, Xout) == pytest.approx(1.0, rel=1e-6)
    assert Yout.min() == pytest.approx(0.0, abs=1e-5)


def test_raman_cor_31_rubberband_alteration(spectre_raman):
    chemin, X, Y = spectre_raman
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [""], [31])
    assert out == [
        "././Data_corr_baseline" + os.sep + "ram_baseline_rubber_alt_normalise_area.csv"
    ]
    Xout, Yout = lire(out[0])
    assert Xout.min() > 500 and Xout.max() < 1600
    assert np.trapz(Yout, Xout) == pytest.approx(1.0, rel=1e-6)


def test_raman_cor_6_despiking_sans_spike(tmp_cwd, input_seuil_despike):
    X = X_RAM.copy()
    Y = 50.0 * np.sin(X / 50.0)
    chemin = write_spectrum("ram.csv", X, Y, sep=",", n_header=1, entetes=("h",))
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [""], [6])
    assert out == ["././Data_corr_baseline" + os.sep + "ram_despiked.csv"]
    Xout, Yout = lire(out[0])
    assert Yout == pytest.approx(Y, rel=1e-9)


def test_raman_cor_6_despiking_retire_spike(tmp_cwd, input_seuil_despike):
    X = X_RAM.copy()
    Y = 50.0 * np.sin(X / 50.0)
    Y_propre = Y.copy()
    Y[800] += 200.0
    chemin = write_spectrum("ram.csv", X, Y, sep=",", n_header=1, entetes=("h",))
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [""], [6])
    Xout, Yout = lire(out[0])
    assert abs(Yout[800] - Y_propre[800]) < 10.0
    hors_spike = np.ones(len(X), dtype=bool)
    hors_spike[795:806] = False
    assert Yout[hors_spike] == pytest.approx(Y_propre[hors_spike], rel=1e-9)


def test_raman_suppression_spikes_sans_seuil_casse(tmp_cwd):
    """Figé : seuil vide => float('') ValueError attrapé par le except nu,
    puis Y_out jamais défini => UnboundLocalError."""
    X = X_RAM.copy()
    Y = 50.0 * np.sin(X / 50.0)
    with pytest.raises(UnboundLocalError):
        suppression_spikes(X, Y, "ram")


def test_raman_cor_66_traitement_impmc(spectre_raman, tmp_cwd):
    chemin, X, Y = spectre_raman
    chemin_virgule = write_spectrum(
        "ram66.csv", X, Y, sep=",", n_header=2, entetes=("h1", "h2")
    )
    out = Nettoyage_spectre_Raman([chemin_virgule], ["ram"], [""], [66])
    assert out == [
        "././Data_corr_baseline" + os.sep + "ram66_traitement_IMPMC.csv"
    ]
    assert os.path.isfile(out[0])
    Xout, Yout = lire(out[0])
    assert np.trapz(Yout, Xout) == pytest.approx(1.0, rel=1e-6)
    assert os.path.isfile(
        "Extraction_baseline" + os.sep + "baseline_rubberband_extraite_de_ram"
    )


def test_raman_cor_99_moyenne_deux_spots(spectre_raman, tmp_cwd):
    chemin, X, Y = spectre_raman
    ref = write_spectrum("ref2.tsv", X, intensite(X, fond=120.0), sep="\t")
    out = Nettoyage_spectre_Raman([chemin], ["ram"], [ref], [99], Liste_refN=[""])
    assert out == ["././Data_corr_baseline" + os.sep + "ram_averaged.csv"]
    Xout, Yout = lire(out[0])
    attendu = (intensite(X) + intensite(X, fond=120.0)) / 2.0
    assert Yout == pytest.approx(attendu, rel=1e-9)


def test_raman_cor_99_moyenne_trois_spots(spectre_raman, tmp_cwd):
    chemin, X, Y = spectre_raman
    ref = write_spectrum("ref2.tsv", X, intensite(X, fond=120.0), sep="\t")
    ref3 = write_spectrum("ref3.tsv", X, intensite(X, fond=140.0), sep="\t")
    out = Nettoyage_spectre_Raman(
        [chemin], ["ram"], [ref], [99], Liste_refN=[ref3]
    )
    Xout, Yout = lire(out[0])
    attendu = (
        intensite(X) + intensite(X, fond=120.0) + intensite(X, fond=140.0)
    ) / 3.0
    assert Yout == pytest.approx(attendu, rel=1e-9)


def test_raman_indice_polymerisation(spectre_raman, tmp_cwd):
    chemin, X, Y = spectre_raman
    out = Nettoyage_spectre_Raman(
        [chemin], ["ram"], [""], [3], Indice_polym=True
    )
    assert os.path.isfile("Indice_polymerisation.csv")
    with open("Indice_polymerisation.csv", encoding="utf-8") as f:
        lignes = f.read().splitlines()
    assert len(lignes) == 2
    colonnes = lignes[1].split(";")
    assert colonnes[0] == "ram"
    Ip = float(colonnes[3])
    assert 0.0 < Ip < np.inf


def test_raman_correction_inconnue(spectre_raman):
    chemin, _, _ = spectre_raman
    with pytest.raises(ValueError):
        Nettoyage_spectre_Raman([chemin], ["ram"], [""], [42])
