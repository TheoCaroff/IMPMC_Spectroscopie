# IMPMC_Spectroscopie
Code Python pour le traitements et l'affichage des données spectroscopiques des différents appareils de l'IMPMC (UV-VIS, Raman, RPE, ...).

Pour la spectroscopie portable un mode d'emploi est disponible à l'adresse suivante :
https://hal.science/view/index/docid/5910110


# Utilisation
Les fichiers python dans le répertoire module doit être inclus dans le PATH python.
Les codes sont pensés pour être exécutés dans des cellules spyder, mais des utilisations avec des notebook Jupyter ont déja été réalisés.

L'idée général est de créer un fichier texte, avec des séparateur ";", qui contient le chemin vers les fichiers ainsi que les options d'affichage et de correction souhaitées.
Pour cela utiliser le mode create_input des main_spectroscopie.

Ensuite lisez le fichier via le mode "input" et exécutez les cellules pour visualiser ou appliquer des corrections.

# Contribution
Le code principale a été créé par Théo Caroff et amélioré ensuite par de nombreuse personne (voir contributeur).

# Usage de l'IA
Ces différents codes ont initialement été développés sans utilisation d'outils d'IA, des corrections ont ensuite pu être apporté par l'IA, sans être bien tracé.
L'ensemble des tests fonctionnant avec pytest est généré par le modèle GLM 5.3 flash sur l'infrastructure de Mistral.


# Licence
Ce code est utilisable sans garantie sous la licence GPL-3.0.

N'hésitez pas à me signaler tous les bugs que vous trouverez et vos suggestion d'amélioration.
