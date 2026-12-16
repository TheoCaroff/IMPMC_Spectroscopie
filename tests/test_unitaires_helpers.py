# -*- coding: utf-8 -*-
"""Tests unitaires des helpers de Lecture_input utilisés par Nettoyage_spectre_OAS."""
import numpy as np
import pytest

from Lecture_input import (
    Corr2Str_OAS,
    Corr2folder_OAS,
    Gauss,
    Readspectre,
    mono2tab,
    nm2cm1,
    normYminmax,
    removeInfNan,
)

from conftest import write_spectrum


@pytest.fixture
def tmp_cwd(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_nm2cm1():
    assert nm2cm1(500.0) == pytest.approx(20000.0)
    assert nm2cm1(np.array([250.0, 500.0, 1000.0])) == pytest.approx(
        np.array([40000.0, 20000.0, 10000.0])
    )


def test_nm2cm1_involutive():
    x = np.array([300.0, 500.0, 2500.0])
    assert nm2cm1(nm2cm1(x)) == pytest.approx(x)


def test_gauss():
    x = np.array([0.0, 1.0, 2.0])
    attendu = 3.0 * np.exp(-(x - 1.0) ** 2 / (2 * 0.5**2)) + 0.7
    assert Gauss(x, 3.0, 1.0, 0.5, 0.7) == pytest.approx(attendu)


def test_removeInfNan():
    X = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    Y = np.array([1.0, np.nan, np.inf, -np.inf, 5.0])
    Xc, Yc = removeInfNan(X, Y)
    assert np.allclose(Xc, [1.0, 5.0])
    assert np.allclose(Yc, [1.0, 5.0])


def test_normYminmax():
    X = np.array([1.0, 2.0, 3.0, 4.0])
    Y = np.array([10.0, 20.0, 30.0, 40.0])
    Yn = normYminmax(X, Y, [1.5, 3.5])
    assert Yn[1] == pytest.approx(0.0)
    assert Yn[2] == pytest.approx(1.0)
    assert Yn[0] < 0 and Yn[3] > 1


def test_mono2tab():
    assert mono2tab(5, 3) == [5, 5, 5]
    assert mono2tab([1, 2], 2) == [1, 2]


def test_readspectre_point_virgule(tmp_cwd):
    write_spectrum("a.csv", [300.0, 400.0], [50.0, 60.0])
    X, Y = Readspectre("a.csv")
    assert X == pytest.approx([300.0, 400.0])
    assert Y == pytest.approx([50.0, 60.0])


def test_readspectre_virgule(tmp_cwd):
    nm, T = np.array([300.0, 400.0]), np.array([50.0, 60.0])
    write_spectrum("b.csv", nm, T, sep=",")
    X, Y = Readspectre("b.csv", delimiter=",")
    assert X == pytest.approx(nm) and Y == pytest.approx(T)


def test_readspectre_fichier_absent(tmp_cwd):
    with pytest.raises(OSError):
        Readspectre("inexistant.csv")


@pytest.mark.parametrize(
    "code,nom",
    [
        (1, "_cor_I100.csv"),
        (10, "_cor_I100_I0.csv"),
        (11, "_cor_saut_std.csv"),
        (12, "_cor_saut_micro.csv"),
        (13, "_cor_saut_lampe.csv"),
        (14, "_cor_saut_filtre_319.csv"),
        (113, "_cor_I00_detectstd_lampe.csv"),
        (123, "_cor_I00_detect_lampe.csv"),
        (1134, "_cor_detecstd_lampe_filtre319.csv"),
        (1234, "_cor_detectmicro_lampe_filtre319.csv"),
        (2, "_soustrait.csv"),
        (21, "_soustrait_norm.csv"),
        (22, "_sous_UV.csv"),
        (23, "_sous_baseline.csv"),
        (231, "_baseline.csv"),
        (2341, "_sous_baseline_norm_ep.csv"),
        (24, "_sous_reflexion.csv"),
        (25, "_sousmin_norm_ep.csv"),
        (26, "_sous_fit_gauss.csv"),
        (27, "_lin_baseline.csv"),
        (3, "_lisse.csv"),
        (4, "corr_NAN_INF.csv"),
        (41, "_norm_ep.csv"),
        (5, ".csv"),
        (51, ".csv"),
        (6, "_jointNIR.csv"),
        (-6, "_jointNIR.csv"),
        (66, "_jointNIR_jointUV.csv"),
        (7, "_corr_DO.csv"),
        (9, "_baseline.csv"),
        (0, ""),
    ],
)
def test_corr2str_oas(code, nom):
    assert Corr2Str_OAS(code) == nom


def test_corr2str_oas_inconnu():
    with pytest.raises(ValueError):
        Corr2Str_OAS(99)


@pytest.mark.parametrize(
    "code,dossier",
    [
        (6, "./Data_joint"),
        (-6, "./Data_joint"),
        (66, "./Data_joint"),
        (113, "./Data_corr_I0_detect_lampe"),
        (4, "./Data_sans_inf_nan"),
        (41, "./Data_norm_ep"),
        (25, "./Data_sousmin_norm_ep"),
        (231, "./Baseline"),
        (2341, "./Data_convexhull_normep"),
        (23, "./Data_corr_convexhull"),
        (5, "./Data_traite"),
        (51, "./Data_traite"),
        (9, "./baseline"),
        (77, "./removespline"),
        (1, "./Data_corr"),
        (2, "./Data_corr"),
        (7, "./Data_corr"),
    ],
)
def test_corr2folder_oas(code, dossier):
    assert Corr2folder_OAS(code) == dossier
