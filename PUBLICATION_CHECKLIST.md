# Publication checklist (French)

- Confirmer les auteurs, affiliations, contributions et droits sur le code et les tableaux dérivés.
- Choisir une licence (MIT proposée, non attribuée). Vérifier les conditions ERA5 et les droits des références numérisées.
- Créer un dépôt GitHub vide, d'abord privé pour relecture, puis public après accord.
- Depuis ce dossier : `git init -b main`, `git add .`, `git commit -m "Prepare ZhangDryDep v1.0.0"`, `git remote add origin https://github.com/VOTRE_COMPTE/ZhangDryDep.git`, `git push -u origin main`.
- Après validation, rendre public, créer le tag `git tag -a v1.0.0 -m "Research release"`, puis `git push origin v1.0.0` et créer la Release GitHub.
- Connecter le dépôt à Zenodo si souhaité, archiver la release et ajouter le DOI réellement attribué au manuscrit et au fichier CITATION.cff.
- Ne jamais publier les identifiants CDS. Vérifier les références provisoires avant soumission.
