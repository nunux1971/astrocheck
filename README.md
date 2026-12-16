<p align="center"><img src="astrocheck.png" width="128" alt="Icône d'AstroCheck"></p>

# AstroCheck

**Tri et analyse des brutes d'astrophotographie avant l'empilement.**

AstroCheck affiche vos images FITS, CR2 et vidéos SER, mesure chaque brute (FWHM, rondeur des étoiles, nombre d'étoiles, fond de ciel), les classe de la meilleure à la plus mauvaise et écarte d'office celles qui gâcheraient l'empilement. Il prépare ensuite un dossier prêt pour **PixInsight** (WBPP) ou **Siril**.

Pensé pour l'ASIAIR et le **Dwarf 3**, il fonctionne avec tout logiciel d'acquisition qui écrit des FITS.

## Ce qu'il fait

- **Affichage rapide** des FITS, CR2 et SER, avec étirement automatique, débayérisation et lecture vidéo.
- **Analyse et classement** : score de qualité, présélection automatique des images floues, voilées ou filées, avec des seuils relatifs à la série.
- **Graphique de la nuit** : FWHM, excentricité, étoiles, fond, rotation et hauteur de l'objet au fil des heures, sur une ou plusieurs nuits.
- **Vue des coins** : inclinaison du capteur, courbure de champ, coma.
- **Rotation de champ** (monture alt-azimutale) : angle de chaque image, vitesse, filé dans les coins, pose maximale conseillée.
- **Zone utile après empilement** : ce qui restera après recadrage, et les images qui la réduisent.
- **Choix de la référence** : meilleur score, image de votre choix, ou première image comme le Dwarf 3.
- **Contrôle des darks et des flats** : pose, gain, température, lumière parasite, saturation, motif.
- **Bilan de la séance** : coût du tri en signal/bruit, comparaison des nuits, dérive de la mise au point avec la température, traînées de satellites.
- **Aperçu d'empilement rapide** : les brutes gardées alignées et empilées en quelques secondes, comparées à une image seule et à l'empilement avec les rejetées, avec **résolution astrométrique** (ASTAP ou Siril) et grille RA/DEC.
- **Empilement complet avec drizzle** : toutes les brutes gardées, en pleine résolution, sur une grille ×1 à ×3 ; drizzle bayer (sans débayérisation) pour les capteurs couleur, rejet des traînées et des pixels chauds, pondération par le bruit, calibration par les darks, flats et offsets de la liste, puis FITS 32 bits pour Siril ou PixInsight.
- **Gestionnaire de cadrages** : préparer un cadrage sur une vraie image du ciel (DSS2), pour le Dwarf 3, les setups ASIAIR et le Canon ; mosaïques avec recouvrement et suivi des panneaux faits ; coordonnées à saisir dans l'ASIAIR ou l'application du Dwarf ; comparaison d'une nouvelle séance au cadrage enregistré (décalage, rotation, recouvrement) pour le refaire à l'identique.
- **Journal pour AstroPlan**, envoyé automatiquement sur le serveur si vous le souhaitez.
- **Séries** : caméras TELE et WIDE du Dwarf 3, filtres, poses et gains traités séparément.
- **Empilement des vidéos de la Lune, du Soleil et des planètes** (MP4 du Dwarf 3, SER) : tri des images par netteté, alignement au sous-pixel, moyenne des meilleures, accentuation par ondelettes réglable, puis publication sur le site en un clic.
- **Export** vers Siril ou PixInsight, avec script de prétraitement Siril, score en mot-clé FITS (`ACWEIGHT`) pour ImageIntegration, et compositions HOO / SHO synthétique pour les filtres bi-bande.

Vos fichiers ne sont jamais modifiés : les rejets se font dans la liste, et rien ne bouge sur le disque sans votre accord.

## Installation (Linux)

Dépendances, à installer une seule fois :

```bash
# Debian 12, Ubuntu 22.04, Linux Mint 21 ou plus récents
sudo apt install python3-pyqt6 python3-numpy python3-astropy
# Fedora : sudo dnf install python3-pyqt6 python3-numpy python3-astropy
# Arch   : sudo pacman -S python-pyqt6 python-numpy python-astropy
```

Puis, dans le dossier du dépôt :

```bash
sh installer_astrocheck.sh
```

AstroCheck apparaît dans le menu des applications. Pour lire les CR2, installez aussi `dcraw` (ou le module Python `rawpy`) ; pour empiler les vidéos MP4, `ffmpeg`.

Sans installation, vous pouvez aussi le lancer directement :

```bash
python3 astrocheck.py ~/Astro/NGC7380
```

## Utilisation en bref

1. Glissez-déposez le dossier de la séance (brutes, darks, flats…).
2. **Ctrl+R** : analyser et classer. Les images écartées apparaissent en orange.
3. Parcourez-les avec ↑ ↓, **Espace** pour garder ou rejeter.
4. **Ctrl+B** : bilan de la séance, **Ctrl+U** : rotation et zone utile.
5. **Ctrl+Maj+D** : empiler les brutes avec drizzle, ou **Ctrl+Maj+S** : exporter vers PixInsight ou Siril.
6. **Ctrl+Maj+V**, ou glisser un MP4 sur la fenêtre : empiler une vidéo de la Lune, du Soleil ou d'une planète.

La notice complète est dans [NOTICE.md](NOTICE.md).

## Publier une image sur ericastro.fr

**Analyse ▸ Publier une image sur le site…** (Ctrl+Maj+P) envoie l'image finale traitée
(JPEG, PNG ou TIFF 8 bits) avec ses textes, ses filtres, ses instruments et les nuits de pose
tirées du journal. L'image est d'abord résolue par ASTAP : le site affiche alors la grille
RA/DEC et les noms des objets du champ, exactement placés. Sans case « Mettre en ligne tout
de suite », la photo arrive en brouillon à relire dans l'administration du site.

Le jeton demandé est la valeur `ERICASTRO_JETON_API` du fichier `/etc/ericastro/env` sur le
serveur ; AstroCheck le garde dans `~/.config/astrocheck/astrocheck.conf`.

## Version

La version utilisée s'affiche dans la barre de titre et dans **Aide ▸ À propos d'AstroCheck…** (ou `python3 astrocheck.py --version`).

## Licence

AstroCheck est un logiciel libre, distribué sous licence [GPL-2.0](LICENSE).
