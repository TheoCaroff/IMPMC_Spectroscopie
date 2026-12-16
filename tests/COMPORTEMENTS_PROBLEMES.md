# Comportements problématiques figés par les tests

Les tests de `tests/` décrivent le comportement **actuel** du code, y compris
les points douteux listés ci-dessous. Ils servent de filet de sécurité de
non-régression : tant qu'ils passent, ces comportements ne changent pas à
l'insu de tous. Pour corriger l'un d'eux : modifier `Module/Nettoyage_spectre.py`
(ou `Lecture_input.py`) **puis** transformer le test « figé » en test du
comportement corrigé.

| # | Où (code) | Symptôme | Test qui le fige | Piste de correction |
|---|---|---|---|---|
| 1 | `Nettoyage_spectre.py:1462` | `Dossier=''` est réassigné au 1er tour de boucle puis réutilisé pour **tous** les fichiers suivants, même avec des corrections différentes (ex. correction 1 sauvegardée dans `Data_sans_inf_nan`) | `test_cas_auxiliaires.py::test_effet_de_bord_dossier_reutilise` | Initialiser `dossier_tour = Dossier if Dossier else Corr2folder_OAS(correction[i])` en variable locale par itération |
| 2 | `Nettoyage_spectre.py:1701` (correction 9) | `INDEXUV = Xnm > Borne[1]` compare des **nm** à une borne en **cm-1** : avec la Borne par défaut (~30303 cm-1) tout est sélectionné | `test_corrections_non_interactives.py::test_cor_9_extraction_baseline_borne_custom` | Comparer `X` (cm-1) : `INDEXUV = X > Borne[1]`, ou convertir la borne en nm |
| 3 | `Nettoyage_spectre.py:1613` (correction 26) | Lit `./parametre_fit_gauss.csv` relatif au CWD ; plante `FileNotFoundError` si absent ; `IndexError` si le CSV n'a qu'une ligne de données (genfromtxt rend alors 1D) ; `NameError` sur `Y1`/`Y2` si `Data[i,0]` absent de `Legende` | `test_cas_auxiliaires.py::test_correction_26_sans_fichier_parametres`, `::test_correction_26_une_seule_ligne_parametres`, `::test_correction_26_avec_parametres` | Chemin paramétrable + `else: raise ValueError explicite` + gestion 1D |
| 4 | `Nettoyage_spectre.py:1595,1608,1640` (corrections 2341/25/41) | `valeurnorm[i]` avec `valeurnorm` scalaire (défaut `0`) → `TypeError` ; et division par 0 si tableau de zéros | `test_cas_auxiliaires.py::test_valeurnorm_scalaire_zero_est_casse` | Défaut `valeurnorm=1` ou `np.ones_like` + validation > 0 |
| 5 | `Nettoyage_spectre.py:1652-1653` (correction 51) | Sauvegarde X en **cm-1** sous entête « X en nm », et `Y = -log10(T×100)` suppose T fractionnaire alors que tout le reste attend %T | `test_corrections_non_interactives.py::test_cor_51_cm1_vers_nm` | Clarifier l'unité d'entrée attendue ; corriger entête et conversion |
| 6 | `Nettoyage_spectre.py:1650` (correction 5) | Sauvegarde `10**(-T_brut)` : applique la conversion absorbance→transmission à une valeur qui est déjà une transmission | `test_corrections_non_interactives.py::test_cor_5_abs_vers_tr` | Sauvegarder `Ytr` directement |
| 7 | `Nettoyage_spectre.py:1152` (`Traitement_spectro_portable`) + `:1716` | Le spectre joint ressort en **nm décroissant** (inversion 1/cm⁻¹ sans `[::-1]`), et sauvegardé tel quel | `test_spectro_portable.py::test_cor_6_jonction_nir` (et -6/66) | Inverser avant sauvegarde |
| 8 | `Nettoyage_spectre.py:134` (`fit_OMCT`, correction 22) | Boucle `while True` sur `input()` : `curve_fit` non convergent + réponse vide ⇒ boucle **infinie** silencieuse (le `int(input(...))` de validation, sans valeur par défaut, lève `ValueError` traité comme « fit mauvais ») | couvert indirectement par `test_cor_22_fit_gaussienne_uv` + garde-fou 800 prompts de `conftest.py` | Sortir de boucle après N échecs ; donner un défaut à la validation |
| 9 | `Lecture_input.py` (`Soustraction_interpolation` appelée par corrections 2/21) | `interp1d` (resp. `normYminmax`) suppose X **croissant** ; avec des fichiers nm croissants (X cm-1 décroissant) l'interpolation est silencieusement fausse — les tests contournent en écrivant les fichiers nm décroissants ; une référence à spectre constant ⇒ 0/0 ⇒ NaN | `test_corrections_non_interactives.py::test_cor_2_soustraction_interpolee`, `::test_cor_21_soustraction_normalisee` | Trier X avant interpolation (`np.argsort`) dans `Soustraction_interpolation` et `normYminmax` |
| 10 | `Nettoyage_spectre.py:27` (`baseline_linear`, correction 27) | Seuils codés en dur (5000/14500/20000 cm-1) ; suppose X croissant ; casse (`ValueError` broadcasting) si un minimum de zone est atteint plusieurs fois (plateau) | `test_corrections_non_interactives.py::test_cor_27_baseline_lineaire` | `argmin` → premiers indices + tri de X + seuils en paramètres |
| 11 | `Nettoyage_spectre.py:1698-1700` + `1716` | Les corrections saut (113/123/1134/1234) rappellent `correction_saut_detect` avec le **X d'origine** mais un `Y_corr` dont la longueur a changé au tour précédent → `IndexError` dès qu'un point tombe dans la zone découpée (alignement grilles évité de justesse dans les tests via grille sans point dans les fenêtres de coupe) | couvert indirectement par `test_cor_combinations_sauts` | Propager le X réellement utilisé / recalculer X après chaque étape |

## Remarques générales

- Les corrections interactives sont vérifiées **structurellement** (fichier
  produit, longueur attendue depuis les masques de découpe, valeurs finies),
  pas numériquement point à point : la chaîne fit/remontée/interpolation
  dépend trop des données réelles pour un attendu analytique fiable.
- Tout tourne sur des spectres synthétiques propres (300–2500 nm, sans bruit).
  Des données réelles bruitées peuvent révéler d'autres comportements.
