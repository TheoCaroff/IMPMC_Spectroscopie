# Tests pytest — Nettoyage_spectre_OAS

## Lancer

```bash
pip install numpy pandas scipy matplotlib pytest openpyxl
python -m pytest            # depuis la racine du dépôt (config dans pytest.ini)
python -m pytest tests/test_corrections_non_interactiques.py -v   # un seul fichier
# dependencies optionnelles : colour-science (tests CIE/Lab), rampy+gcvspline (splines)
```

## Organisation

- `conftest.py` : `input()` mocké (les prompts interactifs prennent leurs valeurs
  par défaut, `1` pour les validations « Rentrez 0 si non »), matplotlib en
  backend `Agg`, chaque test tourne dans un répertoire temporaire (le code
  sauvegarde en relatif : `./Data_corr`, `parametre_fit_gauss.csv`...).
- `attendus.py` : valeurs attendues recalculées indépendamment des fonctions testées.
- `test_unitaires_helpers.py` : helpers de `Lecture_input` (Readspectre, nm2cm1,
  Gauss, normYminmax, removeInfNan, Cor2Str/folder OAS...).
- `test_corrections_non_interactives.py` : corrections 0, 1, 2, 21, 22, 23, 231,
  2341, 24, 25, 26, 27, 3, 4, 41, 5, 51, 7, 9.
- `test_corrections_interactives.py` : corrections 3, 11–14 et combinaisons
  113/123/1134/1234 (sauts détecteurs PERKIN).
- `test_spectro_portable.py` : corrections 6, -6, 66.
- `test_cas_auxiliaires.py` : paramètres d'appel (Addition_Tr, valeurnorm,
  Dossier, DataExcel) et erreurs.
- `test_nettoyage_raman.py` : Nettoyage_spectre_Raman (0, 1, 11, 2, 3, 31, 6,
  66, 99, indice de polymérisation).
- `test_nettoyage_rpe.py` : Nettoyage_spectre_RPE (0, 1, 2, 31, 32 en câblage,
  4, 5, Facteur_g).
- `test_affichage_spectre.py` : Affichage_spectre + ReadData_spectrotype +
  ModeX/ModeY/NormMode_select + CIE1931/Lab (main OAS, recoupé RPE/Raman).
- `tests/COMPORTEMENTS_PROBLEMS.md` => voir COMPORTEMENTS_PROBLEMES.md

## Comportements douteux FIGÉS par les tests (non corrigés, à discuter)

Voir **[COMPORTEMENTS_PROBLEMES.md](COMPORTEMENTS_PROBLEMES.md)** pour le
tableau détaillé avec localisations exactes dans le code, tests associés et
pistes de correction. En résumé :

- `Dossier=''` : le dossier trouvé pour le 1er fichier est réutilisé pour tous
  les suivants, quelle que soit leur correction.
- correction 9 : `INDEXUV = Xnm > Borne[1]` compare des nm à une borne en cm-1.
- correction 24 : `nm2cm1` appliqué deux fois (involutive, marche par accident).
- correction 26 : `NameError`/`IndexError` selon le contenu de
  `parametre_fit_gauss.csv` ; le fichier est lu en relatif au CWD.
- correction 41/25 : `valeurnorm` scalaire (défaut 0) => `TypeError`.
- correction 51 : sauvegarde le X en cm-1 sous entête « nm », et multiplie T par 100.
- correction 5 : sauvegarde `10**(-T_brut)` (physiquement douteux).
- spectro portable : X sauvegardé en nm décroissant (1/cm-1 sans inversion).
