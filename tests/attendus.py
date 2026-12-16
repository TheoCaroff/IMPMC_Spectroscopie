# -*- coding: utf-8 -*-
"""Valeurs attendues, recalculées indépendamment, pour les tests.

Les helpers reproduisent les formules du code source (comportement figé),
sans appeler les fonctions testées, sauf mention contraire (tests de
"câblage" où l'attendu est obtenu par un appel direct du helper pour figer
la combinaison faite par Nettoyage_spectre_OAS).
"""
import numpy as np


def gauss(x, a, pos, sigma, b):
    return a * np.exp(-(np.asarray(x, dtype=float) - pos) ** 2 / (2 * sigma**2)) + b


def attendu_cor1(T_ech, T_ref, addition=0.0):
    """cor 1 : Y_corr = -log10(T_ech+add) - (-log10(T_ref)) ; sauvegarde en 10**(-Y_corr)."""
    Y = -np.log10(np.asarray(T_ech, dtype=float) + addition)
    I100 = -np.log10(np.asarray(T_ref, dtype=float))
    return 10.0 ** (-(Y - I100))


def attendu_cor10(T_ech, T_blanc, T_noir, addition=0.0):
    """cor 10 : (T-tnoir)/(tblanc-tnoir) puis -log10 ; sauvegarde 10**(-Y_corr)."""
    Tn = np.asarray(T_noir, dtype=float)
    Tc = (np.asarray(T_ech, dtype=float) - Tn) / (np.asarray(T_blanc, dtype=float) - Tn)
    Y = -np.log10(Tc + addition)
    return 10.0 ** (-Y)


def attendu_reflexion(X_cm1, Y):
    """cor 24 : réplique exacte de Reflexion (nm2cm1 involutive => Xnm = nm d'origine)."""
    Xnm = 1.0 / (np.asarray(X_cm1, dtype=float) * 1e-7)
    n = 1.517 + 6200e-14 / (Xnm**2) + 1000000e-28 / (Xnm**4)
    R = ((1 - n) / (1 + n)) ** 2
    A_ref = -2 * np.log10(1 - R)
    return np.asarray(Y, dtype=float) - A_ref


def attendu_cor25(Y, valeurnorm):
    Y = np.asarray(Y, dtype=float)
    return (Y - Y.min()) / valeurnorm


def attendu_baseline_linear(X, Y):
    """cor 27 : réplique de baseline_linear (seuils codés en dur 5000/14500/20000 cm-1)."""
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    p_1 = np.absolute(5000 - X).argmin()
    p_2 = np.absolute(14500 - X).argmin()
    p_3 = np.absolute(20000 - X).argmin()
    min1 = np.min(Y[0:p_1])
    min2 = np.min(Y[p_2:p_3])
    i_1 = np.where(Y == min1)
    i_2 = np.where(Y == min2)
    Y_base = Y[i_1] + (X - X[i_1]) * ((Y[i_2] - Y[i_1]) / (X[i_2] - X[i_1]))
    return Y - Y_base
