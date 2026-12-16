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

## Comportements problématiques Raman / RPE (ajouts 2e vague)

| # | Où (code) | Symptôme | Test qui le fige | Piste de correction |
|---|---|---|---|---|
| 12 | `Nettoyage_spectre.py:2255,2261,2266` (Raman 1/11) | `normalise_spectra` renvoie 3 valeurs `(X, Ysave, type)` mais les corrections 1 et 11 dépaquettent 2 => **ValueError systématique** : ces corrections ne peuvent pas fonctionner telles quelles | `test_nettoyage_raman.py::test_raman_cor_1_plante_depaquetage_normalise`, `::test_raman_cor_11_...` | `Xsave, Ysave, _ = normalise_spectra(...)` |
| 13 | `Nettoyage_spectre.py:2296` (`'./' + Dossier + '/'`) | Chemin de sortie `././Data_corr_baseline/...` quand `Dossier` contient déjà `./` (Raman/RPE) ; fonctionne mais chemins incohérents avec `readinput_*` | `test_nettoyage_raman.py` (tous les asserts de chemin) | `os.path.join(Dossier, Fichier_corr)` sans re-préfixer |
| 14 | `Nettoyage_spectre.py:1805` (`pt` défaut polyline) | Points d'accroche codés en dur jusqu'à **1701 cm-1** : `interp1d` lève `ValueError` si les données s'arrêtent avant (ex. shift max 1700) => les corrections 1/11 exigent des données > 1701 cm-1 | contourné dans `test_nettoyage_raman.py` (grille jusqu'à 1760), voir `::test_raman_helper_polyline_valeurs_exactes` | Couper `pt` au max des données, ou `bounds_error=False` |
| 15 | `Lecture_input.py::Sav_fig` (os.mkdir simple) | `Sav_fig('x', './Graph/Despiked')` : `os.mkdir` un seul niveau => `FileNotFoundError` au `savefig` si `./Graph` n'existe pas (despiking, baselines Raman) | `test_nettoyage_raman.py::no_saving_figures` (mock, motif documenté) | `os.makedirs(Repertoire, exist_ok=True)` |
| 16 | `Nettoyage_spectre.py:1952-1976` (`fixer`/`suppression_spikes`) | Seuil vide => `float('')` `ValueError` avalé par `except` nu, puis `Y_out` jamais assigné => `UnboundLocalError` ; par ailleurs `modified_z_score` centre sur la médiane de **Y** (pas des deltas) => faux positifs massifs si médiane(Y) loin de 0 | `test_nettoyage_raman.py::test_raman_suppression_spikes_sans_seuil_casse`, tests despiking (données centrées ~0 en contournement) | Gérer l'entrée du seuil + centrer sur `median(delta_int)` |
| 17 | `Nettoyage_spectre.py:2052` (`normalise_spectra` fallback) | Sans `rampy`, fallback `np.trapz` : **supprimé en numpy >= 2** => `AttributeError` ; la normalisation aire est cassée sans rampy sur numpy récent | shim `np.trapz = np.trapezoid` dans `tests/conftest.py` (documenté) | `np.trapezoid` (ou try/except AttributeError) |
| 18 | `Nettoyage_spectre.py:2393` (`Correction==2` RPE) | `Y/(valeurnorm*g)` avec `valeurnorm` liste => `TypeError` (sequence * float) ; doit être scalaire ou numpy array ; défaut 0 => division par 0 (sortie inf/nan) | `test_nettoyage_rpe.py::test_rpe_cor_2_normalisation_parametres`, `::test_rpe_cor_2_valeurnorm_zero_sort_non_fini` | Convertir `valeurnorm = np.asarray(valeurnorm, float)` + valider > 0 |
| 19 | `Nettoyage_spectre.py:2437-2443` (`Facteur_g` appelé en tête de `Nettoyage_spectre_RPE`) | Relit **tous** les fichiers dès l'entrée de fonction, même pour `Correction=0` ou des corrections sans besoin de g => lecture/échec superflu | implicite (tous les tests RPE) | Calculer `g` à la demande dans la branche 2 |
| 20 | `Nettoyage_spectre.py:2371,2420` (RPE 1 et 5) | Chemins codés en dur `./Data_trait/cavite_vide_4.asc` et `./Data_trait/DPPH.asc` relatifs au CWD | `test_nettoyage_rpe.py::test_rpe_cor_1_soustraction_cavite`, `::test_rpe_cor_5_calibration_dpph` (créent ces fichiers) | Paramètres optionnels de la fonction |
| 21 | `Nettoyage_spectre.py:2100-2110` (`mean_spectra`) | Dans la branche 3 spots, trace « spot 3 » avec `Ytr_ref` (doublon du spot 2, copier-coller) — cosmétique | n/a (affichage uniquement) | utiliser `Ytr_refN` |
| 22 | `Nettoyage_spectre.py:2502` (`traitement_RPE_spline`) et Raman 2 | Corrections spline (RPE 3, Raman 2) exigent `rampy` (+`gcvspline`) : `NameError` silencieux sinon (import optionnel) | `pytest.importorskip("rampy")` dans `test_nettoyage_raman.py::test_raman_cor_2_...` et `test_nettoyage_rpe.py::test_rpe_cor_3_...` | Message d'erreur explicite si module absent |

## Comportements problématiques Affichage (ajout 3e vague — main OAS, recoupé RPE/Raman)

| # | Où (code) | Symptôme | Test qui le fige | Piste de correction |
|---|---|---|---|---|
| 23 | `Affichage_spectre.py:758` (`ReadData_spectrotype`) | `Limite` en liste Python => `AttributeError` (`'float' object has no attribute 'min'`) ; et pour OAS la Limite est **reconvertie nm→cm-1** même si déjà en cm-1 (double conversion => aucun filtrage si on passe des cm-1) | `test_affichage_spectre.py::test_readdata_oas_limite_filtre_en_nm`, `::test_readdata_oas_limite_en_nm_convertie` | `Limite = np.asarray(Limite, float)` + documenter l'unité (nm pour OAS) |
| 24 | `Affichage_spectre.py:699` (`ReadData_spectrotype`) | ModeY 'Kubelka' exclut la conversion ABS => la formule `(1-Y)^2/(2Y)` s'applique à la **transmittance brute** (%T>1 => résultat négatif/étrange), contrairement à ABS/Tr semantics | `::test_modey_kubelka` | Clarifier : appliquer Kubelka sur Reflectance 0-1, convertir avant |
| 25 | `Affichage_spectre.py:957` (`Affichage_spectre`, etagage) | `etage = max(Y[window])*1.2` : avec l'absorbance négative (%T>1), l'étage est **négatif** => les courbes « empilées » descendent au lieu de monter | `::test_affichage_sousmin_etagage_lissage` | `etage = (max - min + marge)` positif |
| 26 | `Affichage_spectre.py:423` (`Add_checkbutton`/`set_graph`) | La figure porte le `num='Choix affichage'` : deux appels successifs sans fermeture => `ValueError: Figure already exists` (burin dans les boucles du main si on ne ferme pas) | contourné par `plt.close('all')` dans les tests | `plt.close(num)` ou numéro unique par appel |
| 27 | `Affichage_spectre.py:967-970` (label de courbe) | Légende vide `''` => label converti en `_childN` par matplotlib (masqué en légende) : le test fige l'absence de label visible | `::test_affichage_legende_vide_sans_label` | ok en pratique ; juste documented |
