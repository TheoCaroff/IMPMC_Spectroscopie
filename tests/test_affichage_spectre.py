# -*- coding: utf-8 -*-
"""Tests de l'affichage du main OAS (recoupe RPE/Raman) : ReadData_spectrotype,
ModeX_select, ModeY_select, NormMode_select, Affichage_spectre, CIE/Lab.
SHOW=False partout sauf test explicite de sauvegarde de figure."""
import os

import numpy as np
import pytest

import Affichage_spectre as AS
from Affichage_spectre import Affichage_spectre, AffichageCIE1931, Affichage_Lab2D
from Affichage_spectre import Affichage_Lab3D, ModeX_select, ModeY_select
from Affichage_spectre import NormMode_select, ReadData_spectrotype
from conftest import NM, transmission, write_spectrum
from Lecture_input import eV2nm, nm2cm1


@pytest.fixture
def spectre_oas(tmp_cwd):
    chemin = write_spectrum("spec.csv", NM, transmission(NM))
    return chemin, NM, transmission(NM)


def axes_test():
    _, ax = AS.plt.subplots()
    return ax


def test_readdata_oas_cm_abs(spectre_oas):
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS")
    assert X == pytest.approx(nm2cm1(nm), rel=1e-9)
    assert Y == pytest.approx(-np.log10(T), rel=1e-9)


@pytest.mark.parametrize("sep", [";", "\t", ","])
def test_readdata_oas_fallbacks_delimiters(tmp_cwd, sep):
    chemin = write_spectrum("spec.csv", NM, transmission(NM), sep=sep)
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS")
    assert X == pytest.approx(nm2cm1(NM), rel=1e-9)


@pytest.mark.parametrize("sep", [";", "\t", ","])
def test_readdata_oas_delimiters(tmp_cwd, sep):
    chemin = write_spectrum("spec.csv", NM, transmission(NM), sep=sep)
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS")
    assert X == pytest.approx(nm2cm1(NM), rel=1e-9)
    assert Y == pytest.approx(-np.log10(transmission(NM)), rel=1e-9)


def test_readdata_oas_limite_filtre_en_nm(spectre_oas):
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS", Limite=np.array([2500.0, 400.0]))
    attendu = nm[(nm < 2500.0) & (nm > 400.0)]
    assert X == pytest.approx(nm2cm1(attendu), rel=1e-9)


def test_readdata_oas_limite_en_nm_convertie(spectre_oas):
    """Fige : pour OAS, Limite est TOUJOURS interpretee en nm (convertie en cm-1 en interne) : une Limite deja en cm-1 est reconvertie et ne filtre rien."""
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS", Limite=np.array([4000.0, 25000.0]))
    assert len(X) == len(NM)


def test_readdata_oas_mode_ev(spectre_oas):
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="eV", ModeY="ABS")
    assert X == pytest.approx(eV2nm(nm), rel=1e-9)


def test_readdata_oas_addition_y(spectre_oas):
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY="ABS", AdditionY=5.0)
    assert Y == pytest.approx(-np.log10(T + 5.0), rel=1e-9)


def test_readdata_rpe_mt(tmp_cwd):
    X = np.arange(100.0, 3000.0, 1.0)
    Y = np.sin(X / 100.0)
    chemin = write_spectrum("rpe.asc", X, Y, sep="\t", n_header=3, entetes=("a", "b", "c"))
    Xm, Ym = ReadData_spectrotype(chemin, spectromode="RPE", ModeX="mT", ModeY="Int RPE")
    assert Xm == pytest.approx(X / 10.0, rel=1e-9)
    assert Ym == pytest.approx(Y, rel=1e-9)


def test_readdata_raman(tmp_cwd):
    X = np.arange(80.0, 1700.0, 1.0)
    Y = 100.0 + 50.0 * np.exp(-((X - 980.0) ** 2) / (2 * 30.0**2))
    chemin = write_spectrum("ram.txt", X, Y, sep="\t")
    Xr, Yr = ReadData_spectrotype(chemin, spectromode="RAMAN", ModeY="Tr")
    assert Xr == pytest.approx(X, rel=1e-9) and Yr == pytest.approx(Y, rel=1e-9)
    Xa, Ya = ReadData_spectrotype(chemin, spectromode="RAMAN", ModeY="ABS")
    assert Ya == pytest.approx(-np.log10(Y), rel=1e-9)


@pytest.mark.parametrize("mode,xlabel", [("cm", "Nombre d'onde ($cm^{-1}$)"), ("nm", "Longueur d'onde ($nm$)"), ("eV", "Energie ($eV$)"), ("mT", "Champs magétique (mT)"), ("Zzz", "Zzz")])
def test_modex_labels(mode, xlabel):
    ax = axes_test()
    Xout, RAJOUT = ModeX_select(np.array([1.0]), mode, ax, 9.4e9, Langue="français")
    assert ax.get_xlabel() == xlabel
    attendu = {"cm": "_cm", "nm": "_nm", "mT": "_champ"}.get(mode, "")
    assert RAJOUT == attendu


def test_modex_g_convertit():
    ax = axes_test()
    X = np.array([10000.0, 20000.0])
    Xout, RAJOUT = ModeX_select(X, "g", ax, 9.4e9)
    attendu = (6.626e-34 * 9.4e9 * 1e9) / (9.274e-24 * X * 1e-4)
    assert Xout == pytest.approx(attendu, rel=1e-9) and RAJOUT == "_g"


def pipeline(spectre_oas, modey, valeurnorm="1", coupure=(4000.0, 25000.0)):
    chemin, nm, T = spectre_oas
    X, Y = ReadData_spectrotype(chemin, spectromode="OAS", ModeX="cm", ModeY=modey)
    ax = axes_test()
    X, Y, RAJOUT = ModeY_select(X, Y, modey, ax, "français", valeurnorm, "", list(coupure), True)
    return X, Y, RAJOUT, ax


def test_modey_abs(spectre_oas):
    _, nm, T = spectre_oas
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "ABS")
    assert Y == pytest.approx(-np.log10(T), rel=1e-9)
    assert RAJOUT == "_ABS" and ax.get_ylabel() == "Absorbance"


def test_modey_tr(spectre_oas):
    _, nm, T = spectre_oas
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Tr")
    assert Y == pytest.approx(T * 100.0, rel=1e-9)
    assert RAJOUT == "_Tr" and ax.get_ylabel() == "Transmittance (%)"


def test_modey_kubelka(spectre_oas):
    _, nm, T = spectre_oas
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Kubelka")
    attendu = (1 - T) ** 2 / (2 * T)
    assert Y == pytest.approx(attendu, rel=1e-9)
    assert RAJOUT == "_Reflexion"


def test_modey_normep_et_epsilon(spectre_oas):
    _, nm, T = spectre_oas
    A = -np.log10(T)
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "ABSnormep", valeurnorm=np.array([0.2]))
    assert Y == pytest.approx(A / 0.2, rel=1e-9) and RAJOUT == "_norm_ep"
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Epsilon", valeurnorm=np.array([2.0]))
    assert Y == pytest.approx(A / 2.0, rel=1e-9) and RAJOUT == "_Epsilon"


def test_modey_gradient_et_double(spectre_oas):
    _, nm, T = spectre_oas
    A = -np.log10(T)
    Xc = nm2cm1(nm)
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Gradient")
    assert Y == pytest.approx(np.gradient(A, Xc), rel=1e-9) and RAJOUT == "_gradient"
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "DoubleGradient")
    G = np.gradient(np.gradient(A, Xc), Xc)
    assert Y == pytest.approx(G, rel=1e-9) and RAJOUT == "_doublegradient"


def test_modey_integrate(spectre_oas):
    _, nm, T = spectre_oas
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Integrate")
    A = -np.log10(T)
    attendu = np.cumsum(A[:-1] * np.diff(nm2cm1(nm)))
    assert len(X) == len(nm) - 1
    assert Y == pytest.approx(attendu, rel=1e-9) and RAJOUT == "_integrate"


def test_modey_inconnu_fallback(spectre_oas):
    _, nm, T = spectre_oas
    X, Y, RAJOUT, ax = pipeline(spectre_oas, "Zzz")
    assert ax.get_ylabel() == "Zzz"


def appel_main_oas(spectre_oas, show=False, **surcharge):
    AS.plt.close("all")
    chemin, nm, T = spectre_oas
    params = dict( Autoaxe=False, Xlim=[4000.0, 25000.0], Ylim=None, TITRE="test", ModeX="cm", ModeY="ABS", normmode="", spectromode="OAS", modecouleurs="manuel", optionplot=["-", "-"], colormap="plasma", GRAPHOUT=5, legendin=True, newgraph=True, SHOW=show, SAVE_HTML=False, markevery=1, COUPURENORMminmax=[4000.0, 25000.0], SecondAxe=True, SpectreVIS=True, LWARN=True, legncol=1, LimiteAff=None, CHECKBUTTON=True, valeurnorm=np.array([1.0, 1.0]), )
    params.update(surcharge)
    return Affichage_spectre([chemin, chemin], ["verre A", "verre B"], **params)


def test_affichage_main_oas_defaut(spectre_oas):
    fig, ax1, TITRE, otherpara = appel_main_oas(spectre_oas)
    assert TITRE == "test_cm_ABS"
    assert len(otherpara["line_liste"]) == 2
    assert otherpara["checkbox"] is not None
    courbe = otherpara["line_liste"][0]
    Xl, Yl = courbe.get_data()
    assert Yl == pytest.approx(-np.log10(transmission(NM)), rel=1e-9)
    assert len(ax1.get_yticklabels()) > 0


def test_affichage_normmode(spectre_oas):
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, normmode="min_max", TITRE="nm")
    assert TITRE == "nm_cm_ABS_normminmax"
    courbe = op["line_liste"][0]
    Xl, Yl = courbe.get_data()
    fen = (nm2cm1(NM) > 4000) & (nm2cm1(NM) < 25000)
    assert np.min(Yl[fen]) == pytest.approx(0.0, abs=1e-9)
    assert np.max(Yl[fen]) == pytest.approx(1.0, rel=1e-9)
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, normmode="ep", valeurnorm=np.array([0.5, 0.5]))
    A = -np.log10(transmission(NM))
    assert op["line_liste"][0].get_ydata() == pytest.approx(A / 0.5, rel=1e-9)


def test_affichage_sousmin_etagage_lissage(spectre_oas):
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, Sousmin=True)
    assert "Soustraction minimum" in ax.get_title()
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, Lissage=True)
    assert "Lissage" in ax.get_title()
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, etagage=True)
    Y1 = op["line_liste"][0].get_ydata()
    Y2 = op["line_liste"][1].get_ydata()
    # figé : etage = max(Y[window])*1.2 ; sur des donnees %T>1 l'absorbance est
    # negative donc l'etage est NEGATIF et la 2e courbe descend
    assert np.min(Y2) < np.min(Y1)


def test_affichage_modecouleurs_bigdata(spectre_oas):
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, modecouleurs="bigdata")
    assert len(op["line_liste"]) == 2


def test_affichage_legende_vide_sans_label(spectre_oas):
    chemin, nm, T = spectre_oas
    fig, ax, TITRE, op = Affichage_spectre( [chemin], [""], Autoaxe=False, Xlim=[4000.0, 25000.0], Ylim=None, ModeX="cm", ModeY="ABS", spectromode="OAS", SHOW=False, newgraph=True, optionplot=["-"], modecouleurs="auto", LimiteAff=None, )
    assert op["line_liste"][0].get_label().startswith("_child")


def test_affichage_sauvegarde_figure(spectre_oas):
    fig, ax, TITRE, op = appel_main_oas(spectre_oas, show=True, TITRE="sauvtest")
    assert os.path.isfile(os.path.join("Graph", "sauvtest_cm_ABS.png"))


# ------------------------------------------------- CIE / Lab (main OAS aussi)


def test_cie1931_coordonnees(spectre_oas):
    pytest.importorskip("colour")
    chemin, nm, T = spectre_oas
    x, y = AffichageCIE1931([chemin], ["verre"], "cie_test", show=False)
    assert len(x) == 1 and len(y) == 1
    assert 0 <= x[0] <= 1 and 0 <= y[0] <= 1


def test_lab2d_et_3d(spectre_oas):
    pytest.importorskip("colour")
    chemin, nm, T = spectre_oas
    Data = Affichage_Lab2D([chemin], ["verre"], "lab2d_test", SHOW=False)
    assert Data is not None
    Data2 = Affichage_Lab3D([chemin], ["verre"], "lab3d_test", SHOW=False)
    assert Data2 is not None
