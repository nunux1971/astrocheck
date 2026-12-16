#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
AstroCheck — contrôle et tri des nuits d'astrophotographie
(anciennement fitsview).

- Glisser-déposer de fichiers FITS, de vidéos SER, de RAW Canon (CR2)
  ou de dossiers
- Liste des images ; une vidéo SER y apparaît image par image
- Auto-ajustement de l'histogramme (type STF de PixInsight)
- Débayerisation rapide (super-pixel) si la matrice de Bayer est connue
- Lecture de la liste comme une vidéo (SER ou série de FITS)
- Mesure de chaque image (FWHM, étoiles, excentricité, fond, netteté),
  classement de la meilleure (référence) à la plus mauvaise
- Présélection automatique des mauvaises images, critères réglables
- Marquage des images à rejeter (Espace, Suppr ou X)
- Graphique des mesures au fil de la nuit, vue des coins (inclinaison,
  courbure de champ)
- Reconnaissance des darks, flats et offsets, vérification de leur cohérence
  avec les brutes, export en structure Siril avec script de prétraitement
- Gestionnaire de cadrages : préparation sur l'image du ciel DSS2, mosaïques,
  comparaison des séances au cadrage enregistré (ASTAP)
- Empilement complet des brutes gardées avec drizzle (bayer ou mono),
  rejet des pixels aberrants et calibration par les darks et flats
- Rangement des fichiers rejetés dans « rejetes » (ou suppression)
- Export des images choisies en vidéo SER, ou vers un dossier de
  traitement pour Siril ou PixInsight (copies ou liens)

Dépendances : python3, PyQt6, numpy, astropy
Pour les CR2 : le module Python rawpy, ou à défaut le programme dcraw
"""

import os
import sys
import shutil
import csv
import json
import re
import struct
import unicodedata
import subprocess
import shlex
import time
import functools
import threading
import urllib.error
import urllib.parse
import urllib.request
import uuid
from collections import OrderedDict
from datetime import datetime, timedelta, timezone

import numpy as np
from astropy.io import fits

from PyQt6.QtCore import (Qt, QObject, QRunnable, QThread, QThreadPool, QTimer,
                          QUrl, QPointF, QRectF, QSettings, QProcess,
                          pyqtSignal)
from PyQt6.QtGui import (QImage, QPixmap, QColor, QFont, QPainter, QKeySequence,
                         QIcon, QDesktopServices, QCursor, QPen, QPalette,
                         QPolygonF, QPainterPath, QAction)
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QSplitter,
    QGraphicsView, QGraphicsScene, QGraphicsPixmapItem, QFileDialog,
    QMessageBox, QPlainTextEdit, QWidget, QVBoxLayout, QLabel, QComboBox,
    QCheckBox, QAbstractItemView, QProgressDialog, QSpinBox,
    QTreeWidget, QTreeWidgetItem, QHeaderView, QDialog, QDialogButtonBox,
    QFormLayout, QDoubleSpinBox, QRadioButton, QLineEdit, QPushButton,
    QGroupBox, QHBoxLayout, QDockWidget, QToolTip, QTabBar, QMenu, QSlider, QProgressBar,
    QTableWidget, QTableWidgetItem, QTabWidget,
)

APP_NAME = "AstroCheck"
APP_ID = "astrocheck"           # fichiers, icône, réglages
# Version : à augmenter à chaque modification publiée (1.N : N-ième
# modification du dépôt), avec la date. Affichée par Aide ▸ À propos, par
# « astrocheck.py --version », dans le résumé de la nuit et le script Siril.
APP_VERSION = "1.41"
APP_DATE = "2026-12-16"
APP_URL = "https://github.com/nunux1971/astrocheck"
FITS_EXT = (".fit", ".fits", ".fts", ".fit.gz", ".fits.gz")
SER_EXT = (".ser",)
RAW_EXT = (".cr2",)
REJECT_DIR = "rejetes"
SUMMARY_NAME = "astrocheck_resume.txt"
CACHE_MAX = 12

# Chaque image de la liste est désignée par une « source » :
#   (chemin, -1) pour un fichier FITS, (chemin, n) pour l'image n d'un SER
USER_ROLE = Qt.ItemDataRole.UserRole.value
FOREGROUND_ROLE = Qt.ItemDataRole.ForegroundRole.value
ROLE_SRC = USER_ROLE
ROLE_REJ = USER_ROLE + 1
ROLE_AUTO = USER_ROLE + 2     # rejet décidé par la présélection
ROLE_MANUAL = USER_ROLE + 3   # l'utilisateur a tranché à la main
ROLE_SORT = USER_ROLE + 4     # valeur numérique de tri d'une colonne
ROLE_REASONS = USER_ROLE + 5  # raisons de la présélection
ROLE_META = USER_ROLE + 6     # type, pose, gain, température, date…
ALIGN_RIGHT = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


def set_align(item, col, flag):
    """Alignement d'une cellule (les anciens PyQt6 veulent un entier)."""
    args = (flag,) if col is None else (col, flag)
    try:
        item.setTextAlignment(*args)
    except TypeError:
        item.setTextAlignment(*args[:-1], int(flag.value))

COLUMNS = ["Image", "N°", "Type", "Temp.", "Haut.", "Score", "FWHM",
           "Excent.", "Rot.", "Étoiles", "Fond", "Netteté", "Raison"]
(COL_NAME, COL_NUM, COL_TYPE, COL_TEMP, COL_ALT, COL_SCORE, COL_FWHM,
 COL_ECC, COL_ROT, COL_STARS, COL_BG, COL_SHARP, COL_REASON) = \
    range(len(COLUMNS))
LEFT_COLUMNS = (COL_NAME, COL_TYPE, COL_REASON)

# libellés courts de la colonne Raison
REASON_SHORT = {"dark": "dark non conforme", "flatbad": "flat non conforme", "fwhm": "flou", "ecc": "étoiles allongées",
                "stars": "peu d'étoiles", "bg": "fond élevé",
                "none": "aucune étoile", "sharp": "netteté",
                "glow": "lumière parasite"}

# nom affiché -> (type, paramètre a, paramètre b)
#   stf : a = écrêtage des ombres (en MAD), b = fond de ciel cible
#   pct : a, b = percentiles bas / haut
STRETCH_MODES = OrderedDict([
    ("Auto-stretch (STF)", ("stf", -2.8, 0.25)),
    ("Auto-stretch doux", ("stf", -3.5, 0.15)),
    ("Auto-stretch fort", ("stf", -2.0, 0.40)),
    ("Percentiles 0,5 – 99,8 %", ("pct", 0.5, 99.8)),
    ("Linéaire min – max", ("lin", None, None)),
])

BAYER_PATTERNS = ("RGGB", "BGGR", "GRBG", "GBRG")


class Cancelled(Exception):
    pass


MOIS = ("janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août",
        "septembre", "octobre", "novembre", "décembre")


def fr_date(iso):
    """« 2026-12-16 » → « 16 décembre 2026 »."""
    try:
        y, m, d = (int(x) for x in str(iso).split("-")[:3])
        return f"{d} {MOIS[m - 1]} {y}"
    except (ValueError, IndexError):
        return str(iso)


def html_escape(text):
    import html
    return html.escape(str(text))


def is_fits(path):
    return path.lower().endswith(FITS_EXT)


def is_ser(path):
    return path.lower().endswith(SER_EXT)


def is_raw(path):
    return path.lower().endswith(RAW_EXT)


def is_supported(path):
    return is_fits(path) or is_ser(path) or is_raw(path)


def natural_key(name):
    """Clé de tri « naturelle » : img_2 avant img_10."""
    return [int(t) if t.isdigit() else t.lower()
            for t in re.split(r"(\d+)", name)]


def src_name(src):
    path, frame = src
    name = os.path.basename(path)
    return name if frame < 0 else f"{name}  #{frame + 1}"


def to_ascii(text, n=68):
    return str(text).encode("ascii", "replace").decode("ascii")[:n]


def unique_path(path):
    if not os.path.exists(path) and not os.path.islink(path):
        return path
    stem, ext = split_ext(os.path.basename(path))
    base = os.path.join(os.path.dirname(path), stem)
    i = 1
    while os.path.exists(f"{base}_{i}{ext}") or os.path.islink(f"{base}_{i}{ext}"):
        i += 1
    return f"{base}_{i}{ext}"


# ----------------------------------------------------------------------------
# Lecture FITS
# ----------------------------------------------------------------------------

def read_fits(path):
    """Renvoie (données float32 2D ou HxWx3, header, BITPIX d'origine)
    du premier HDU contenant une image."""
    with fits.open(path, memmap=False) as hdul:
        for hdu in hdul:
            if hdu.header.get("NAXIS", 0) < 2:
                continue
            header = hdu.header.copy()          # avant mise à l'échelle
            bitpix = int(header.get("BITPIX", 16))
            raw = hdu.data
            if raw is None or raw.ndim < 2:
                continue
            data = np.asarray(raw, dtype=np.float32)
            break
        else:
            raise ValueError("aucune image trouvée dans ce fichier")

    if data.ndim == 3:
        if data.shape[0] in (3, 4):          # cube (3, H, W)
            data = np.moveaxis(data[:3], 0, -1)
        elif data.shape[-1] in (3, 4):       # (H, W, 3)
            data = data[..., :3]
        else:                                # cube quelconque : 1er plan
            data = data[0]
    elif data.ndim > 3:
        data = data.reshape(-1, *data.shape[-2:])[0]

    data = np.nan_to_num(data, nan=0.0, posinf=0.0, neginf=0.0)
    return np.ascontiguousarray(data), header, bitpix


# ----------------------------------------------------------------------------
# Lecture SER
# ----------------------------------------------------------------------------

SER_HEADER = struct.Struct("<14s7i40s40s40s2q")      # 178 octets
SER_BAYER = {8: "RGGB", 9: "GRBG", 10: "GBRG", 11: "BGGR"}
SER_COLOR_IDS = {"MONO": 0, "RGGB": 8, "GRBG": 9, "GBRG": 10, "BGGR": 11,
                 "RGB": 100}
TICKS_EPOCH = datetime(1, 1, 1)


def _ser_text(b):
    return b.split(b"\0", 1)[0].decode("latin-1", "replace").strip()


def ticks_to_datetime(t):
    return TICKS_EPOCH + timedelta(microseconds=int(t) // 10)


def to_ticks(dt):
    """Format de date SER : intervalles de 100 ns depuis le 01/01/0001."""
    td = dt - TICKS_EPOCH
    return (td.days * 86400 + td.seconds) * 10_000_000 + td.microseconds * 10


class SerFile:
    """Accès en lecture aux images d'une vidéo SER (sans tout charger)."""

    def __init__(self, path):
        self.path = path
        size = os.path.getsize(path)
        with open(path, "rb") as f:
            raw = f.read(SER_HEADER.size)
        if len(raw) < SER_HEADER.size:
            raise ValueError("fichier SER trop court")
        (fid, _lu, color_id, big_endian, w, h, depth, count,
         observer, instrument, telescope, _local, utc) = SER_HEADER.unpack(raw)
        if not fid.startswith(b"LUCAM-RECORDER"):
            raise ValueError("ce n'est pas un fichier SER")
        if w <= 0 or h <= 0 or depth <= 0:
            raise ValueError("en-tête SER invalide")

        self.width, self.height, self.depth = w, h, depth
        self.color_id = color_id
        self.planes = 3 if color_id in (100, 101) else 1
        self.bpp = 1 if depth <= 8 else 2
        # Le drapeau « LittleEndian » est utilisé à l'envers par presque tous
        # les logiciels (Siril, PIPP…) : 0 = petit-boutiste, 1 = gros-boutiste
        self.dtype = np.dtype(np.uint8 if self.bpp == 1
                              else (">u2" if big_endian else "<u2"))
        self.frame_size = w * h * self.planes * self.bpp
        available = max(0, (size - SER_HEADER.size) // self.frame_size)
        self.count = min(count, available) if count > 0 else available
        if self.count == 0:
            raise ValueError("aucune image dans ce fichier SER")

        self.timestamps = None
        trailer = SER_HEADER.size + count * self.frame_size
        if count == self.count and size >= trailer + 8 * count:
            ts = np.fromfile(path, dtype="<i8", count=count, offset=trailer)
            if (ts > 0).all():
                self.timestamps = ts
        self.utc = utc
        self.observer = _ser_text(observer)
        self.instrument = _ser_text(instrument)
        self.telescope = _ser_text(telescope)

    def read_frame(self, i):
        n = self.width * self.height * self.planes
        a = np.fromfile(self.path, dtype=self.dtype, count=n,
                        offset=SER_HEADER.size + i * self.frame_size)
        if a.size != n:
            raise ValueError(f"image {i + 1} incomplète")
        if self.planes == 3:
            a = a.reshape(self.height, self.width, 3)
            if self.color_id == 101:                 # BGR -> RGB
                a = a[..., ::-1]
        else:
            a = a.reshape(self.height, self.width)
        return a

    def header(self, i):
        h = fits.Header()
        h["ROWORDER"] = ("TOP-DOWN", "Order of the rows in the image")
        bayer = SER_BAYER.get(self.color_id)
        if bayer:
            h["BAYERPAT"] = (bayer, "Bayer color pattern")
        if self.timestamps is not None:
            dt = ticks_to_datetime(self.timestamps[i])
            h["DATE-OBS"] = (dt.isoformat(timespec="microseconds"),
                             "UTC, from SER trailer")
        for key, val in (("INSTRUME", self.instrument),
                         ("TELESCOP", self.telescope),
                         ("OBSERVER", self.observer)):
            if val:
                h[key] = to_ascii(val)
        h["SERFILE"] = (to_ascii(os.path.basename(self.path)), "Source SER")
        h["SERFRAME"] = (i + 1, "Frame number in the SER file")
        h["SERCOUNT"] = (self.count, "Number of frames in the SER file")
        h["SERDEPTH"] = (self.depth, "Bits per pixel in the SER file")
        return h


@functools.lru_cache(maxsize=16)
def open_ser(path):
    return SerFile(path)


# ----------------------------------------------------------------------------
# Lecture RAW (Canon CR2)
# ----------------------------------------------------------------------------

def read_tiff_exif(path, limit=2 * 1024 * 1024):
    """Lit quelques champs EXIF d'un fichier RAW au format TIFF (CR2…).
    Renvoie un dict, éventuellement vide ; ne lève pas d'exception."""
    out = {}
    try:
        with open(path, "rb") as f:
            buf = f.read(limit)
        e = {b"II": "<", b"MM": ">"}.get(buf[:2])
        if e is None or struct.unpack_from(e + "H", buf, 2)[0] != 42:
            return out
        sizes = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 7: 1, 9: 4, 10: 8}

        def entries(off):
            n = struct.unpack_from(e + "H", buf, off)[0]
            res = {}
            for k in range(min(n, 500)):
                tag, typ, cnt, raw = struct.unpack_from(e + "HHI4s", buf,
                                                        off + 2 + 12 * k)
                res[tag] = (typ, cnt, raw)
            return res

        def value(entry):
            typ, cnt, raw = entry
            size = sizes.get(typ, 1) * cnt
            if size > 4:
                pos = struct.unpack(e + "I", raw)[0]
                raw = buf[pos:pos + size]
                if len(raw) < size:
                    return None
            if typ == 2:
                return raw[:cnt].split(b"\0", 1)[0].decode("latin-1").strip()
            if typ == 3:
                return struct.unpack_from(e + "H", raw)[0]
            if typ == 4:
                return struct.unpack_from(e + "I", raw)[0]
            if typ in (5, 10):
                num, den = struct.unpack_from(e + ("II" if typ == 5 else "ii"),
                                              raw)
                return num / den if den else None
            return None

        ifd0 = entries(struct.unpack_from(e + "I", buf, 4)[0])
        for tag, key in ((0x010F, "make"), (0x0110, "model"),
                         (0x0132, "datetime")):
            if tag in ifd0:
                out[key] = value(ifd0[tag])
        if 0x8769 in ifd0:
            exif = entries(value(ifd0[0x8769]))
            for tag, key in ((0x829A, "exptime"), (0x8827, "iso"),
                             (0x9003, "datetime"), (0x920A, "focal")):
                if tag in exif:
                    v = value(exif[tag])
                    if v is not None:
                        out[key] = v
    except (OSError, struct.error, ValueError, TypeError):
        pass
    return out


def parse_pnm(buf):
    """Décode une image PGM/PPM binaire (sortie de dcraw)."""
    if buf[:2] not in (b"P5", b"P6"):
        raise ValueError("sortie de dcraw inattendue")
    vals, i = [], 2
    while len(vals) < 3:
        while buf[i:i + 1].isspace():
            i += 1
        if buf[i:i + 1] == b"#":
            i = buf.index(b"\n", i) + 1
            continue
        j = i
        while not buf[j:j + 1].isspace():
            j += 1
        vals.append(int(buf[i:j]))
        i = j
    i += 1
    w, h, maxval = vals
    planes = 3 if buf[:2] == b"P6" else 1
    dtype = np.dtype(">u2") if maxval > 255 else np.dtype(np.uint8)
    a = np.frombuffer(buf, dtype=dtype, count=w * h * planes, offset=i)
    a = a.reshape((h, w, 3) if planes == 3 else (h, w))
    return a.astype(np.uint16)


def decode_raw(path):
    """Données brutes du capteur (uint16, sans dématriçage) et matrice
    de Bayer de la zone visible. Utilise rawpy, sinon dcraw."""
    try:
        import rawpy
    except ImportError:
        rawpy = None

    if rawpy is not None:
        with rawpy.imread(path) as raw:
            data = np.array(raw.raw_image_visible, dtype=np.uint16)
            pattern = None
            rp = np.asarray(raw.raw_pattern)
            if rp.shape == (2, 2):
                desc = raw.color_desc.decode("ascii", "replace")
                p = "".join(desc[i] for i in rp.flatten())
                pattern = p if p in BAYER_PATTERNS else None
        return data, pattern

    exe = shutil.which("dcraw")
    if exe is None:
        raise ValueError("pour lire les fichiers CR2, installez le programme "
                         "dcraw (par ex. sudo apt install dcraw) ou le module "
                         "Python rawpy")
    env = dict(os.environ, LC_ALL="C")
    run = subprocess.run([exe, "-D", "-4", "-t", "0", "-c", path],
                         capture_output=True, env=env, timeout=180)
    if run.returncode != 0 or not run.stdout:
        msg = run.stderr.decode("utf-8", "replace").strip()
        raise ValueError(msg or "dcraw n'a pas pu lire ce fichier")
    data = parse_pnm(run.stdout)
    if data.ndim != 2:
        raise ValueError("ce RAW n'a pas de matrice de Bayer")

    pattern = None
    info = subprocess.run([exe, "-i", "-v", path], capture_output=True,
                          env=env, timeout=60)
    for line in info.stdout.decode("latin-1").splitlines():
        if line.startswith("Filter pattern:"):
            p = line.split(":", 1)[1].strip().replace("/", "")[:4].upper()
            pattern = p if p in BAYER_PATTERNS else None
    return data, pattern


def read_raw(path):
    data, pattern = decode_raw(path)
    meta = read_tiff_exif(path)

    h = fits.Header()
    h["ROWORDER"] = ("TOP-DOWN", "Order of the rows in the image")
    if pattern:
        h["BAYERPAT"] = (pattern, "Bayer color pattern")
    if isinstance(meta.get("exptime"), float):
        h["EXPTIME"] = (round(meta["exptime"], 6), "[s] Exposure time (EXIF)")
    if meta.get("iso"):
        h["ISOSPEED"] = (int(meta["iso"]), "ISO speed (EXIF)")
    if isinstance(meta.get("focal"), float) and meta["focal"] > 0:
        h["FOCALLEN"] = (round(meta["focal"], 1), "[mm] Focal length (EXIF)")
    model = meta.get("model") or ""
    make = meta.get("make") or ""
    camera = model if model.startswith(make) else f"{make} {model}".strip()
    if camera:
        h["INSTRUME"] = to_ascii(camera)
    try:
        dt = datetime.strptime(meta.get("datetime", ""), "%Y:%m:%d %H:%M:%S")
        h["DATE-OBS"] = (dt.isoformat(), "Camera clock (EXIF), time zone unknown")
    except ValueError:
        pass
    h["RAWFILE"] = (to_ascii(os.path.basename(path)), "Source RAW file")
    return data.astype(np.float32), h, 16


def read_source(src):
    """(données float32, header, BITPIX) pour un FITS ou une image de SER."""
    path, frame = src
    if frame < 0:
        return read_raw(path) if is_raw(path) else read_fits(path)
    ser = open_ser(path)
    raw = ser.read_frame(frame)
    return (raw.astype(np.float32), ser.header(frame),
            8 if ser.bpp == 1 else 16)


# ----------------------------------------------------------------------------
# Affichage (exécuté dans des threads de fond)
# ----------------------------------------------------------------------------

def subsample(a, target=500_000):
    step = max(1, int(np.sqrt(a.shape[0] * a.shape[1] / target)))
    return a[::step, ::step]


def debayer_superpixel(img, pattern):
    """Débayerisation super-pixel : rapide, image de moitié de taille."""
    h, w = img.shape
    img = img[: h - h % 2, : w - w % 2]
    quads = [img[0::2, 0::2], img[0::2, 1::2], img[1::2, 0::2], img[1::2, 1::2]]
    chans = {"R": [], "G": [], "B": []}
    for color, q in zip(pattern, quads):
        chans[color].append(q)
    r = chans["R"][0]
    g = (chans["G"][0] + chans["G"][1]) * 0.5
    b = chans["B"][0]
    return np.dstack([r, g, b])


def mtf(m, x):
    """Midtones Transfer Function (x dans [0,1], m dans ]0,1[)."""
    return ((m - 1.0) * x) / ((2.0 * m - 1.0) * x - m)


def mtf_scalar(m, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    return float(mtf(m, x))


def stretch(ch, params):
    """Étire un canal 2D, renvoie du float32 dans [0,1]."""
    kind, a, b = params
    sample = subsample(ch)

    if kind == "pct":
        lo, hi = (float(v) for v in np.percentile(sample, [a, b]))
    else:
        lo, hi = float(ch.min()), float(ch.max())
    if hi <= lo:
        return np.zeros(ch.shape, dtype=np.float32)

    scale = 1.0 / (hi - lo)
    x = (ch - lo) * scale
    np.clip(x, 0.0, 1.0, out=x)
    if kind != "stf":
        return x

    s = (sample - lo) * scale
    med = float(np.median(s))
    mad = float(np.median(np.abs(s - med))) * 1.4826
    c0 = min(max(med + a * mad, 0.0), 0.99)
    bg = (med - c0) / (1.0 - c0)
    # mb tel que mtf(mb, fond) = fond cible ; 0,5 = identité
    mb = mtf_scalar(b, bg) if bg > 0 else 0.5

    x = (x - c0) * (1.0 / (1.0 - c0))
    np.clip(x, 0.0, 1.0, out=x)
    return mtf(mb, x)


def header_summary(h):
    fields = [
        ("OBJECT", "Objet", ""), ("IMAGETYP", "Type", ""),
        ("FILTER", "Filtre", ""), ("EXPTIME", "Pose", " s"),
        ("EXPOSURE", "Pose", " s"), ("GAIN", "Gain", ""),
        ("ISOSPEED", "ISO", ""),
        ("CCD-TEMP", "Temp.", " °C"), ("DATE-OBS", "Date", ""),
    ]
    parts, seen = [], set()
    for key, label, unit in fields:
        if key in h and label not in seen:
            val = h[key]
            if isinstance(val, float):
                val = f"{val:g}"
            parts.append(f"{label} {str(val).strip()}{unit}")
            seen.add(label)
    return "   ".join(parts)


def process_source(src, params, debayer):
    data, header, _ = read_source(src)

    mono = data if data.ndim == 2 else data.mean(axis=2)
    s = subsample(mono)
    med = float(np.median(s))
    noise = float(np.median(np.abs(s - med))) * 1.4826

    bayer = str(header.get("BAYERPAT", "") or "").strip().upper()
    color = data.ndim == 3
    if debayer and not color and bayer in BAYER_PATTERNS:
        data = debayer_superpixel(data, bayer)
        color = True

    if color:
        out = np.dstack([stretch(data[..., c], params) for c in range(3)])
    else:
        out = stretch(data, params)

    img8 = (out * 255.0 + 0.5).astype(np.uint8)

    # Convention FITS : 1re ligne en bas, sauf si ROWORDER = TOP-DOWN
    if str(header.get("ROWORDER", "")).strip().upper() != "TOP-DOWN":
        img8 = img8[::-1]
    img8 = np.ascontiguousarray(img8)

    h0, w0 = mono.shape
    info = (f"{src_name(src)}   |   {w0}×{h0}"
            f"{'  couleur' if color else ''}   |   "
            f"médiane {med:.1f}   bruit {noise:.1f}   |   "
            f"{header_summary(header)}")
    return {
        "image": img8,
        "header": header.tostring(sep="\n", endcard=False, padding=False),
        "info": info,
    }


def numpy_to_qimage(a):
    h, w = a.shape[:2]
    if a.ndim == 2:
        img = QImage(a.tobytes(), w, h, w, QImage.Format.Format_Grayscale8)
    else:
        img = QImage(a.tobytes(), w, h, 3 * w, QImage.Format.Format_RGB888)
    return img.copy()   # détache des données numpy


# ----------------------------------------------------------------------------
# Mesure de la qualité (étoiles, FWHM, excentricité, fond, netteté)
# ----------------------------------------------------------------------------

MAX_MEASURED = 400            # étoiles mesurées au plus par image
STAR_R = 7                    # demi-taille de la fenêtre de mesure

# Critères de présélection par défaut
# Les critères étoiles, excentricité et fond sont exprimés en « écarts » :
# une image est écartée si elle s'éloigne de la médiane de la série de plus
# de k fois la dispersion normale de la série (écart-type robuste).
PRESELECT_DEFAULTS = OrderedDict([
    ("fwhm", 1.30),     # FWHM max, en multiple de la médiane de la série
    ("stars", 3.0),     # étoiles : écart maximal sous la médiane (× dispersion)
    ("ecc", 3.0),       # excentricité : écart maximal au-dessus (× dispersion)
    ("bg", 3.0),        # fond : écart maximal au-dessus (× dispersion)
    ("glow", 3.0),      # lumière parasite : écart maximal au-dessus (× dispersion)
    ("sharp", 70.0),    # netteté min (planétaire), en % de la médiane
])
ECC_ALWAYS_OK = 0.50    # en dessous, les étoiles sont jugées assez rondes


def bin2(a):
    h, w = a.shape
    a = a[: h - h % 2, : w - w % 2]
    return (a[0::2, 0::2] + a[0::2, 1::2] + a[1::2, 0::2] + a[1::2, 1::2]) * 0.25


def box3(a):
    """Lissage 3 × 3 (moyenne)."""
    h, w = a.shape
    p = np.pad(a, 1, mode="edge")
    out = np.zeros_like(a)
    for dy in range(3):
        for dx in range(3):
            out += p[dy:dy + h, dx:dx + w]
    out *= 1.0 / 9.0
    return out


def local_maxima(a):
    h, w = a.shape
    p = np.pad(a, 1, mode="edge")
    m = np.ones(a.shape, dtype=bool)
    for dy in range(3):
        for dx in range(3):
            if dy == 1 and dx == 1:
                continue
            nb = p[dy:dy + h, dx:dx + w]
            # égalité tranchée d'un seul côté : un plateau donne un maximum
            m &= (a > nb) if (dy, dx) < (1, 1) else (a >= nb)
    return m


def background_map(img, block=64):
    """Carte du fond de ciel : médiane par blocs (suit les gradients)."""
    h, w = img.shape
    block = max(8, min(block, h, w))
    hb, wb = h // block, w // block
    core = img[: hb * block, : wb * block].reshape(hb, block, wb, block)
    med = np.median(core.transpose(0, 2, 1, 3).reshape(hb, wb, -1), axis=2)
    # interpolation bilinéaire entre les centres des blocs
    def extend(c, size, vals):
        """Ajoute les bords, extrapolés linéairement, aux points de grille."""
        if len(c) < 2:
            return np.array([0.0, size - 1.0]), np.repeat(vals[..., :1], 2, -1)
        a = vals[..., :1] - (vals[..., 1:2] - vals[..., :1]) * c[0] / (c[1] - c[0])
        b = vals[..., -1:] + (vals[..., -1:] - vals[..., -2:-1]) * (
            (size - 1 - c[-1]) / (c[-1] - c[-2]))
        return (np.concatenate([[0.0], c, [size - 1.0]]),
                np.concatenate([a, vals, b], axis=-1))

    cy = (np.arange(hb) + 0.5) * block
    cx = (np.arange(wb) + 0.5) * block
    cx_e, med_x = extend(cx, w, med)
    cy_e, _ = extend(cy, h, med[:, 0])
    rows = np.empty((len(cy_e), w), dtype=np.float64)
    for i in range(hb):
        rows[i + 1] = np.interp(np.arange(w), cx_e, med_x[i])
    if hb >= 2:
        rows[0] = rows[1] - (rows[2] - rows[1]) * cy[0] / (cy[1] - cy[0])
        rows[-1] = rows[-2] + (rows[-2] - rows[-3]) * (
            (h - 1 - cy[-1]) / (cy[-1] - cy[-2]))
    else:
        rows[0] = rows[-1] = rows[1]
    cy = cy_e
    out = np.empty((h, w), dtype=np.float32)
    ys = np.arange(h)
    for j in range(0, w, 256):
        sl = rows[:, j:j + 256]
        for k in range(sl.shape[1]):
            out[:, j + k] = np.interp(ys, cy, sl[:, k])
    return out


def _dilate(m):
    p = np.pad(m, 1)
    return (p[1:-1, 1:-1] | p[:-2, 1:-1] | p[2:, 1:-1]
            | p[1:-1, :-2] | p[1:-1, 2:])


def _region(win, level, r):
    """Région connexe au-dessus de level, partant du pic central."""
    mask = win > level
    c = win[r - 1:r + 2, r - 1:r + 2]
    cy, cx = np.unravel_index(np.argmax(c), (3, 3))
    comp = np.zeros_like(mask)
    comp[r - 1 + cy, r - 1 + cx] = True
    for _ in range(r):
        grown = _dilate(comp) & mask
        if (grown == comp).all():
            break
        comp = grown
    edge = (comp[0].any() or comp[-1].any()
            or comp[:, 0].any() or comp[:, -1].any())
    return comp, edge


def measure_star(win, noise):
    """FWHM (aire à mi-hauteur) et excentricité (moments) d'une étoile
    centrée dans la fenêtre win (fond déjà soustrait). None si douteuse."""
    r = win.shape[0] // 2
    peak = float(win[r - 1:r + 2, r - 1:r + 2].max())
    if peak < 10.0 * noise:
        return None
    half, edge = _region(win, peak * 0.5, r)
    if edge or half.sum() < 2:               # trop grosse, ou pixel chaud
        return None
    # FWHM par l'aire à mi-hauteur, affinée en comptant la fraction de
    # chaque pixel de bord qui dépasse la mi-hauteur
    ring = _dilate(half) & ~half
    v = win[ring]
    inside = win[half]
    frac_out = np.clip((v - 0.5 * peak) / (0.5 * peak) + 0.5, 0, 1).sum()
    frac_in = np.clip((inside - 0.5 * peak) / (0.5 * peak) + 0.5, 0, 1)
    area = float(half.sum() - (1 - frac_in).sum() * 0.5 + frac_out * 0.5)
    # excentricité par les moments sur une région plus large (20 %)
    comp, edge = _region(win, max(peak * 0.2, 3.0 * noise), r)
    if edge:
        comp = half
    yy, xx = np.nonzero(comp)
    wgt = win[yy, xx]
    s = float(wgt.sum())
    my, mx = (yy * wgt).sum() / s, (xx * wgt).sum() / s
    dy, dx = yy - my, xx - mx
    myy = float((wgt * dy * dy).sum() / s) + 1.0 / 12.0
    mxx = float((wgt * dx * dx).sum() / s) + 1.0 / 12.0
    mxy = float((wgt * dx * dy).sum() / s)
    tr, det = mxx + myy, mxx * myy - mxy * mxy
    disc = max(0.0, tr * tr / 4.0 - det)
    l1, l2 = tr / 2.0 + disc ** 0.5, max(tr / 2.0 - disc ** 0.5, 1e-9)
    ecc = (max(0.0, 1.0 - l2 / l1)) ** 0.5
    fwhm = 2.0 * (max(area, 1.0) / np.pi) ** 0.5
    return fwhm, ecc, my, mx


def iq_mean(values):
    """Moyenne des valeurs comprises entre les quartiles (robuste et
    plus fine qu'une médiane de valeurs mesurées au pixel près)."""
    v = np.sort(np.asarray(values, dtype=np.float64))
    n = len(v)
    lo, hi = n // 4, n - n // 4
    return float(v[lo:hi].mean()) if hi > lo else float(v.mean())


def pixel_scale(header):
    """Échantillonnage en secondes d'arc par pixel, si l'en-tête le permet."""
    try:
        pix = float(header.get("XPIXSZ") or header.get("PIXSIZE1") or 0)
        foc = float(header.get("FOCALLEN") or 0)
    except (TypeError, ValueError):
        return None
    if pix <= 0 or foc <= 0:
        return None
    return 206.265 * pix / foc      # XPIXSZ inclut déjà le binning (norme)


def box_mean(a, k):
    """Moyenne glissante k × k (k impair), bords compris."""
    r = k // 2
    p = np.pad(a, r, mode="edge").astype(np.float64)
    c = p.cumsum(0).cumsum(1)
    c = np.pad(c, ((1, 0), (1, 0)))
    s = c[k:, k:] - c[:-k, k:] - c[k:, :-k] + c[:-k, :-k]
    return (s / (k * k)).astype(np.float32)


def detect_trail(resid, noise):
    """Cherche une traînée rectiligne (satellite, avion, météore).
    resid : image moins le fond ; noise : bruit par pixel.
    Renvoie {"angle", "length", "line": (x0, y0, x1, y1)} en pixels de
    resid, ou None."""
    h, w = resid.shape
    f = max(1, int(np.ceil(max(h, w) / 900.0)))
    hh, ww = h // f, w // f
    d = resid[:hh * f, :ww * f].reshape(hh, f, ww, f).mean(axis=(1, 3))
    sig = noise / f
    hp = d - box_mean(d, 15)                 # retire nébuleuses et halos
    mask = hp > 3.0 * sig
    # les étoiles : petits amas très brillants, on les efface largement
    bright = hp > 25.0 * sig
    if bright.any():
        grow = box_mean(bright.astype(np.float32), 7) > 0
        mask &= ~grow
    ys, xs = np.nonzero(mask)
    if len(ys) < 30:
        return None
    rng = np.random.default_rng(0)
    if len(ys) > 40000:
        pick = rng.choice(len(ys), 40000, replace=False)
        ys, xs = ys[pick], xs[pick]
    thetas = np.radians(np.arange(0, 180, 1.0))
    diag = int(np.hypot(hh, ww)) + 2
    nr = diag  # 2 px par case de rho, de -diag à +diag
    ct, st = np.cos(thetas), np.sin(thetas)
    rho = (xs[:, None] * ct[None, :] + ys[:, None] * st[None, :])
    ri = np.round((rho + diag) / 2.0).astype(np.int64)
    idx = ri + np.arange(len(thetas))[None, :] * (nr + 1)
    acc = np.bincount(idx.ravel(), minlength=len(thetas) * (nr + 1))
    acc = acc.reshape(len(thetas), nr + 1)
    best = None
    min_len = max(40.0, 0.2 * min(hh, ww))
    flat = np.argsort(acc.ravel())[::-1][:12]
    for k in flat:
        ti, rj = divmod(int(k), nr + 1)
        if acc[ti, rj] < min_len * 0.5:
            break
        th = thetas[ti]
        r0 = rj * 2.0 - diag
        c, s_ = np.cos(th), np.sin(th)
        # affinage : droite des moindres carrés sur les points proches
        for tol in (4.0, 2.0, 1.5):
            dist = xs * c + ys * s_ - r0
            near = np.abs(dist) < tol
            if near.sum() < 10:
                break
            px0, py0 = xs[near].mean(), ys[near].mean()
            cov = np.cov(np.vstack([xs[near] - px0, ys[near] - py0]))
            evals, evecs = np.linalg.eigh(cov)
            nx, ny = evecs[:, 0]             # normale = plus petit axe
            c, s_ = nx, ny
            r0 = px0 * c + py0 * s_
        x_c, y_c = r0 * c, r0 * s_
        dx, dy = -s_, c
        t = np.arange(-diag, diag, 1.0)
        px_, py_ = x_c + t * dx, y_c + t * dy
        inside = (px_ >= 4) & (px_ < ww - 4) & (py_ >= 4) & (py_ < hh - 4)
        if inside.sum() < min_len:
            continue
        t, px_, py_ = t[inside], px_[inside], py_[inside]
        on = np.max([hp[np.round(py_ + o * s_).astype(int).clip(0, hh - 1),
                        np.round(px_ + o * c).astype(int).clip(0, ww - 1)]
                     for o in (-1, 0, 1)], axis=0)
        # contraste avec deux bandes parallèles à 4 px de part et d'autre
        offs = []
        for o in (-4, 4):
            qx = np.round(px_ + o * c).astype(int).clip(0, ww - 1)
            qy = np.round(py_ + o * s_).astype(int).clip(0, hh - 1)
            offs.append(hp[qy, qx])
        side = np.maximum(offs[0], offs[1])
        lit = (on > 2.5 * sig) & (on - side > 2.0 * sig)
        # plus long tronçon allumé, trous de 3 px tolérés
        run, best_run, gap, start, best_span = 0, 0, 0, 0, (0, 0)
        for i, v in enumerate(lit):
            if v:
                if run == 0:
                    start = i
                run, gap = i - start + 1, 0
                if run > best_run:
                    best_run, best_span = run, (start, i)
            elif run:
                gap += 1
                if gap > 3:
                    run, gap = 0, 0
        if best_run < min_len:
            continue
        a, b = best_span
        frac = lit[a:b + 1].mean()
        if frac < 0.6:
            continue
        # aigrette de diffraction : la ligne passe par le cœur d'une étoile
        # brillante situé vers son milieu
        core = np.zeros(len(px_), bool)
        for o in (-2, -1, 0, 1, 2):
            core |= bright[np.round(py_ + o * s_).astype(int).clip(0, hh - 1),
                           np.round(px_ + o * c).astype(int).clip(0, ww - 1)]
        margin = int(0.05 * (b - a)) + 3
        lo_, hi_ = max(0, a - margin), min(len(core) - 1, b + margin)
        hits = np.nonzero(core[lo_:hi_ + 1])[0] + lo_
        spike = False
        if len(hits):
            # un groupe de points brillants consécutifs = une étoile
            groups = np.split(hits, np.nonzero(np.diff(hits) > 2)[0] + 1)
            idx_ = np.arange(a, b + 1)
            seg = on[a:b + 1]
            for g in groups:
                dist = np.abs(idx_ - g.mean())
                dmax = max(dist.max(), 1)
                near_ = seg[dist <= 0.2 * dmax]
                far_ = seg[dist >= 0.6 * dmax]
                if len(near_) and len(far_) and \
                        np.median(near_) > 2.0 * max(np.median(far_), sig):
                    spike = True         # s'éteint en s'éloignant du cœur
                    break
        if spike:
            continue
        if best is None or best_run > best[0]:
            best = (best_run, (px_[a] * f, py_[a] * f, px_[b] * f, py_[b] * f))
    if best is None:
        return None
    x0, y0, x1, y1 = best[1]
    ang = float(np.degrees(np.arctan2(y1 - y0, x1 - x0)) % 180.0)
    return {"angle": ang, "length": float(np.hypot(x1 - x0, y1 - y0)),
            "line": (float(x0), float(y0), float(x1), float(y1))}


def bg_cells(bgmap, ny=6):
    """Carte du fond réduite à une grille d'environ 6 × 11 cases (moyennes)."""
    h, w = bgmap.shape
    nx = max(6, int(round(ny * w / float(h))))
    ch, cw = h // ny, w // nx
    if ch < 1 or cw < 1:
        return None
    return bgmap[:ch * ny, :cw * nx].reshape(ny, ch, nx, cw).mean(axis=(1, 3))


GLOW_Q = 30          # ciel habituel : 30e centile de la série, case par case
GLOW_QOFF = 15       # niveau du ciel d'une pose : 15e centile de ses cases
GLOW_NOISE = 0.6     # écart minimal d'une case, en bruit de pixel (× 3)
GLOW_OBJECT = 0.5    # tolérance là où l'objet est brillant (moitié de son éclat)


def series_glow(measures):
    """Lumière parasite de chaque image d'une série (lumière en trop, ramenée
    au champ entier), écrite dans m["glow"] et m["glow_zone"].

    Chaque image est comparée, case par case, au ciel habituel de la série :
    le 30e centile de toutes les images pour chaque case, qui contient le
    gradient de pollution lumineuse et l'objet, mais pas une lueur passagère,
    même présente sur la majorité des poses. Le niveau d'ensemble de chaque
    image (transparence) est retiré sur sa partie la plus sombre. Une case ne
    compte qu'au-delà de trois fois la dispersion de la partie sombre (au
    moins 0,6 fois le bruit), et, là où l'objet est brillant, au-delà de la
    moitié de son éclat : une nébuleuse lumineuse, un peu déplacée ou plus
    ou moins nette, ne fait pas écarter une bonne image."""
    groups = {}
    for m in measures:
        m["glow"], m["glow_zone"] = None, None
        g = m.get("bggrid")
        if g is not None:
            groups.setdefault(np.shape(g), []).append(m)
    for shape, ms in groups.items():
        if len(ms) < 4 or len(shape) != 2:
            continue
        G = np.array([m["bggrid"] for m in ms], dtype=np.float64)
        N = G - np.percentile(G.reshape(len(G), -1), GLOW_QOFF, axis=1)[:, None, None]
        R = np.percentile(N, GLOW_Q, axis=0)
        obj = np.clip(R - np.median(R), 0, None)
        ny, nx = shape
        rr, cc = np.mgrid[0:ny, 0:nx]
        for m, g in zip(ms, G):
            res = g - R
            res = res - np.percentile(res, GLOW_QOFF)
            low = res[res <= np.percentile(res, 50)]
            sig = max(1.4826 * float(np.median(np.abs(low - np.median(low)))),
                      GLOW_NOISE * float(m.get("noise") or 1.0))
            over = np.clip(res - 3.0 * sig - GLOW_OBJECT * obj, 0, None)
            m["glow"] = float(over.sum() / over.size)
            if m["glow"] > 0:
                r = float((over * (rr + 0.5)).sum() / over.sum())
                c = float((over * (cc + 0.5)).sum() / over.sum())
                if m.get("rowflip"):
                    r = ny - r
                m["glow_zone"] = ZONE_NAMES[min(2, int(3 * r / ny))][min(2, int(3 * c / nx))]


def measure_data(data, header):
    """Mesure une image (float32 2D ou HxWx3). Renvoie un dict."""
    scale = 1
    if data.ndim == 3:
        img = data.mean(axis=2)
    else:
        bayer = str(header.get("BAYERPAT", "") or "").strip().upper()
        if bayer in BAYER_PATTERNS:          # super-pixel : supprime la trame
            img, scale = bin2(data), 2
        else:
            img = data
    while img.shape[0] * img.shape[1] > 8_000_000:
        img, scale = bin2(img), scale * 2
    img = np.ascontiguousarray(img, dtype=np.float32)
    h, w = img.shape

    bgmap = background_map(img)
    resid_full = img - bgmap
    s = subsample(resid_full)
    noise = float(np.median(np.abs(s - np.median(s)))) * 1.4826
    noise = max(noise, 1e-3)
    bg = float(np.median(subsample(img)))
    bgcells = bg_cells(bgmap)

    sm = box3(resid_full)
    sm_noise = noise / 3.0
    R = STAR_R
    cand = local_maxima(sm) & (sm > 5.0 * sm_noise)
    cand[:R + 1] = cand[-R - 1:] = False
    cand[:, :R + 1] = cand[:, -R - 1:] = False
    ys, xs = np.nonzero(cand)

    # écarte les pixels chauds : une étoile a des voisins lumineux
    if len(ys):
        center = resid_full[ys, xs]
        nb = (resid_full[ys - 1, xs] + resid_full[ys + 1, xs]
              + resid_full[ys, xs - 1] + resid_full[ys, xs + 1]) * 0.25
        keep = nb > 0.15 * np.maximum(center, 1e-6)
        ys, xs = ys[keep], xs[keep]
    n_stars = int(len(ys))

    fwhms, eccs, cells, stars_xy = [], [], set(), []
    zones = [[[] for _ in range(3)] for _ in range(3)]   # champ en 3 × 3
    if n_stars:
        order = np.argsort(-sm[ys, xs])
        sat = float(img.max()) * 0.97
        for k in order:
            y, x = int(ys[k]), int(xs[k])
            if img[y - 1:y + 2, x - 1:x + 2].max() >= sat:
                continue                     # étoile saturée
            m = measure_star(resid_full[y - R:y + R + 1, x - R:x + R + 1],
                             noise)
            if m is not None:
                cells.add((4 * y // h, 4 * x // w))
                zones[3 * y // h][3 * x // w].append(m)
                if len(stars_xy) < 80:       # positions pour l'alignement
                    stars_xy.append(((x - R + m[3] + 0.5) * scale - 0.5,
                                     (y - R + m[2] + 0.5) * scale - 0.5))
                fwhms.append(m[0])
                eccs.append(m[1])
                if len(fwhms) >= MAX_MEASURED:
                    break

    # netteté (utile en planétaire) : énergie du laplacien, normalisée
    lap = (4.0 * sm[1:-1, 1:-1] - sm[:-2, 1:-1] - sm[2:, 1:-1]
           - sm[1:-1, :-2] - sm[1:-1, 2:])
    signal = float(np.percentile(subsample(sm), 99.5))
    sharp = float(np.mean(lap * lap)) / max(signal, noise) ** 2

    try:
        trail = detect_trail(resid_full, noise)
    except Exception:   # noqa: BLE001  (la mesure principale reste valable)
        trail = None
    if trail:
        x0, y0, x1, y1 = trail["line"]
        trail = {"angle": trail["angle"], "length": trail["length"] * scale,
                 "line": tuple(v * scale for v in (x0, y0, x1, y1))}

    enough = len(fwhms) >= 3
    grid = [[(iq_mean([z[0] for z in zone]) * scale,
              iq_mean([z[1] for z in zone]), len(zone))
             if len(zone) >= 3 else None for zone in row] for row in zones]
    return {
        "grid": grid,                       # (FWHM, excentricité, n) par zone
        "trail": trail,                     # traînée de satellite ou d'avion
        # étoiles les plus brillantes (x, y) en pixels du fichier
        "stars_xy": np.array(stars_xy, dtype=np.float32).reshape(-1, 2),
        "shape": (int(data.shape[1]), int(data.shape[0])),     # (w, h)
        "fwhm": iq_mean(fwhms) * scale if enough else None,
        "ecc": iq_mean(eccs) if enough else None,
        "stars": n_stars,
        "measured": len(fwhms),
        "coverage": len(cells) / 16.0,      # étoiles réparties dans le champ
        "bg": bg,
        # fond par cases, pour la lumière parasite (jugée sur toute la série)
        "bggrid": np.round(bgcells, 1) if bgcells is not None else None,
        "noise": noise,
        "sharp": sharp,
        "arcsec": pixel_scale(header),
        # sens d'affichage : convention FITS (1re ligne en bas) sauf TOP-DOWN
        "rowflip": str(header.get("ROWORDER", "")).strip().upper()
                   != "TOP-DOWN",
    }


def measure_source(src):
    data, header, _ = read_source(src)
    return measure_data(data, header)


def _median(values):
    v = [x for x in values if x is not None]
    return float(np.median(v)) if v else None


def series_mode(measures):
    """'stars' (ciel profond) ou 'planet' selon que les images contiennent
    assez d'étoiles mesurables."""
    ms = [m for m in measures.values() if m]
    if not ms:
        return "stars"
    stellar = sum(1 for m in ms if m["fwhm"] and m["measured"] >= 10
                  and m.get("coverage", 1.0) >= 0.5)
    return "stars" if stellar >= len(ms) / 2.0 else "planet"


def compute_scores(measures, kept=None):
    """Score de 0 à 100 pour chaque image (100 = meilleure image gardée, qui
    sert de référence). kept : sources gardées ; une image rejetée peut
    dépasser 100 si elle n'a été écartée que pour un défaut que le score
    ignore."""
    ms = {k: m for k, m in measures.items() if m}
    if not ms:
        return {}
    raw = {}
    if series_mode(ms) == "stars":
        med_f = _median(m["fwhm"] for m in ms.values())
        med_s = max(1.0, _median(m["stars"] for m in ms.values()))
        med_e = min(0.95, _median(m["ecc"] for m in ms.values()))
        med_n = _median(m["noise"] for m in ms.values())
        # fond : excès au-dessus du fond le plus bas de la série (le niveau
        # absolu contient l'offset de la caméra), à quelques fois le bruit près
        bgs = sorted(m["bg"] for m in ms.values() if m.get("bg") is not None)
        floor = bgs[len(bgs) // 20] if bgs else 0.0
        med_x = _median(max(0.0, m["bg"] - floor) for m in ms.values()
                        if m.get("bg") is not None) or 0.0
        for k, m in ms.items():
            if not m["fwhm"]:
                raw[k] = 0.0
                continue
            eps = 3.0 * (m.get("noise") or 1.0)
            bgf = ((med_x + eps) / (max(0.0, m["bg"] - floor) + eps)
                   if m.get("bg") is not None else 1.0)
            raw[k] = (0.40 * min(2.0, (med_f / m["fwhm"]) ** 2)
                      + 0.20 * min(1.5, m["stars"] / med_s)
                      + 0.15 * min(2.0, (1.0 - m["ecc"]) / (1.0 - med_e))
                      + 0.10 * min(2.0, med_n / m["noise"])
                      + 0.15 * min(1.5, bgf))
    else:
        med_sh = _median(m["sharp"] for m in ms.values()) or 1.0
        for k, m in ms.items():
            raw[k] = m["sharp"] / med_sh
    pool = [raw[k] for k in raw if kept is None or k in kept] or list(raw.values())
    best = max(pool)
    return {k: (100.0 * v / best if best > 0 else 0.0) for k, v in raw.items()}


def pct(x, sign=False):
    """Pourcentage à la française : 25 %, +3 %."""
    v = round(100 * x)
    return (f"{v:+d}" if sign else f"{v:d}") + "\u202f%"


def fr(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",")


def reason_kind(reason):
    """Catégorie d'une raison de présélection (pour le résumé)."""
    if reason.startswith("FWHM"):
        return "fwhm"
    if "allongées" in reason:
        return "ecc"
    if reason.startswith("fond"):
        return "bg"
    if reason.startswith("lumière"):
        return "glow"
    if reason.startswith("aucune"):
        return "none"
    if reason.startswith("netteté"):
        return "sharp"
    if reason.startswith("dark"):
        return "dark"
    if reason.startswith("flat :"):
        return "flatbad"
    return "stars"


def glow_limit(values, k, noise):
    """Seuil de lumière parasite. Deux références : toute la série, et sa
    moitié la plus propre, qui reste juste même quand la lueur touche la
    majorité des poses ; le seuil le plus bas des deux est retenu. Une lueur
    doit aussi dépasser 0,3 fois le bruit : une série très régulière n'écarte
    pas une infime tache. Renvoie (seuil, médiane de la série)."""
    v = np.sort(np.array([x for x in values if x is not None], dtype=float))
    if len(v) < 4:
        return None, (float(np.median(v)) if len(v) else None)
    # l'excès est une moyenne sur tout le champ : une tache sur 5 % du champ,
    # plus claire de six fois le bruit, vaut 0,3 × bruit
    floor = max(0.3 * noise, 1e-6)

    def lim(sub):
        med = float(np.median(sub))
        sd = max(1.4826 * float(np.median(np.abs(sub - med))), 0.15 * noise)
        return max(med + k * sd, med + floor)
    return min(lim(v), lim(v[: (len(v) + 1) // 2])), float(np.median(v))


def preselect_limits(measures, crit):
    """Médianes et seuils de la présélection pour une série.
    Renvoie {"mode": ..., mesure: (médiane, seuil, sens)} ; sens = +1 si
    l'image est écartée au-dessus du seuil, -1 en dessous."""
    ms = [m for m in measures.values() if m]
    if not ms:
        return {}

    def spread(values, floor):
        v = np.array([x for x in values if x is not None], dtype=float)
        if not len(v):
            return None, floor
        med = float(np.median(v))
        return med, max(1.4826 * float(np.median(np.abs(v - med))), floor)

    if series_mode(measures) == "stars":
        med_f = _median(m["fwhm"] for m in ms)
        med_n = _median(m["noise"] for m in ms) or 1.0
        med_s, sd_s = spread((m["stars"] for m in ms), 0)
        sd_s = max(sd_s, 0.03 * med_s)
        med_e, sd_e = spread((m["ecc"] for m in ms), 0.03)
        med_b, sd_b = spread((m["bg"] for m in ms), 0.5 * med_n)
        series_glow(ms)
        lim_g, med_g = glow_limit([m.get("glow") for m in ms], crit.get("glow", 3.0), med_n)
        return {
            "mode": "stars",
            "fwhm": (med_f, crit["fwhm"] * med_f if med_f else None, +1),
            "ecc": (med_e, max(ECC_ALWAYS_OK, med_e + crit["ecc"] * sd_e)
                    if med_e is not None else None, +1),
            "stars": (med_s, med_s - crit["stars"] * sd_s, -1),
            "bg": (med_b, med_b + crit["bg"] * sd_b, +1),
            "glow": (med_g, lim_g, +1),
        }
    med_sh = _median(m["sharp"] for m in ms) or 1.0
    med_b, sd_b = spread((m["bg"] for m in ms), 1e-6)
    return {
        "mode": "planet",
        "sharp": (med_sh, crit["sharp"] / 100.0 * med_sh, -1),
        "bg": (med_b, None, +1),
    }


def preselect(measures, crit):
    """Renvoie {source: [raisons]} pour les images jugées mauvaises."""
    ms = {k: m for k, m in measures.items() if m}
    out = {}
    if not ms:
        return out

    def add(k, reason):
        out.setdefault(k, []).append(reason)

    lim = preselect_limits(ms, crit)
    if lim["mode"] == "stars":
        med_f = lim["fwhm"][0]
        med_e, lim_e = lim["ecc"][0], (lim["ecc"][1] or 1.0)
        med_s, lim_s = lim["stars"][:2]
        med_b, lim_b = lim["bg"][:2]
        for k, m in ms.items():
            if not m["fwhm"]:
                add(k, "aucune étoile mesurable")
            else:
                if m["fwhm"] > crit["fwhm"] * med_f:
                    add(k, f"FWHM {fr(m['fwhm'])} px (médiane {fr(med_f)})")
                if m["ecc"] > lim_e:
                    add(k, f"étoiles allongées : excentricité "
                           f"{fr(m['ecc'], 2)} (médiane {fr(med_e, 2)})")
            if m["stars"] < lim_s:
                add(k, f"{m['stars']} étoiles (médiane {int(med_s)})")
            if m["bg"] > lim_b:
                add(k, f"fond élevé : {fr(m['bg'], 0)} (médiane {fr(med_b, 0)})")
            med_g, lim_g = lim["glow"][:2]
            if lim_g is not None and m.get("glow") is not None and m["glow"] > lim_g:
                add(k, f"lumière parasite ({m.get('glow_zone') or 'champ'}) : excès "
                       f"{fr(m['glow'], 1)} (médiane {fr(med_g, 1)}, seuil {fr(lim_g, 1)})")
    else:
        med_sh = _median(m["sharp"] for m in ms.values()) or 1.0
        for k, m in ms.items():
            pct = 100.0 * m["sharp"] / med_sh
            if pct < crit["sharp"]:
                add(k, f"netteté {fr(pct, 0)} % de la médiane")
    return out


# ----------------------------------------------------------------------------
# Inspection du champ (coins, inclinaison du capteur, courbure)
# ----------------------------------------------------------------------------

ZONE_NAMES = [["haut gauche", "haut", "haut droit"],
              ["gauche", "centre", "droite"],
              ["bas gauche", "bas", "bas droit"]]


def orient_grid(grid, flip_rows):
    """Remet la grille dans le sens de l'affichage."""
    if grid is None:
        return None
    return grid[::-1] if flip_rows else grid


def median_grid(grids):
    """Grille médiane d'une série (plus fiable qu'une seule image)."""
    grids = [g for g in grids if g]
    if not grids:
        return None
    out = []
    for r in range(3):
        row = []
        for c in range(3):
            cells = [g[r][c] for g in grids if g[r][c]]
            if len(cells) * 2 < len(grids) or not cells:
                row.append(None)
            else:
                row.append((float(np.median([x[0] for x in cells])),
                            float(np.median([x[1] for x in cells])),
                            int(np.median([x[2] for x in cells]))))
        out.append(row)
    return out


def field_summary(grid):
    """Diagnostic du champ à partir de la grille 3 × 3 (orientée comme
    l'affichage). Renvoie (phrase courte, détail)."""
    if not grid or not grid[1][1]:
        return "", ""
    center = grid[1][1][0]
    corners = {ZONE_NAMES[r][c]: grid[r][c] for r, c in
               ((0, 0), (0, 2), (2, 0), (2, 2)) if grid[r][c]}
    if len(corners) < 3:
        return "pas assez d'étoiles dans les coins", ""
    cf = {k: v[0] for k, v in corners.items()}
    worst = max(cf, key=cf.get)
    best = min(cf, key=cf.get)
    spread = (cf[worst] - cf[best]) / cf[best]
    mean_c = sum(cf.values()) / len(cf)
    edge = (mean_c - center) / center
    ecc_c = sum(v[1] for v in corners.values()) / len(corners)
    detail = (f"FWHM centre {fr(center, 2)} px ; coins : " + ", ".join(
        f"{k} {fr(v, 2)}" for k, v in cf.items()) +
        f" ; écart entre coins {spread * 100:.0f} %")
    if spread > 0.15:
        msg = (f"inclinaison probable : coin {worst} {spread * 100:.0f} % "
               f"plus flou que le coin {best}")
    elif edge > 0.15 and ecc_c > grid[1][1][1] + 0.1:
        msg = (f"coma ou mauvais tirage : coins {edge * 100:.0f} % plus "
               "flous et étoiles allongées")
    elif edge > 0.15:
        msg = f"courbure de champ : coins {edge * 100:.0f} % plus flous"
    else:
        msg = "champ homogène"
    return msg, detail


def corner_mosaic(img, gap=6):
    """Mosaïque 3 × 3 : coins, bords et centre de l'image, à 100 %.
    Renvoie (mosaïque, taille d'une vignette)."""
    h, w = img.shape[:2]
    c = max(32, min(h, w) // 4)
    c = min(c, h, w)
    ys = [0, (h - c) // 2, h - c]
    xs = [0, (w - c) // 2, w - c]
    shape = (3 * c + 2 * gap, 3 * c + 2 * gap) + img.shape[2:]
    out = np.full(shape, 40, dtype=np.uint8)
    for r, y in enumerate(ys):
        for k, x in enumerate(xs):
            oy, ox = r * (c + gap), k * (c + gap)
            out[oy:oy + c, ox:ox + c] = img[y:y + c, x:x + c]
    return np.ascontiguousarray(out), c


# ----------------------------------------------------------------------------
# Types d'images et fichiers de calibration
# ----------------------------------------------------------------------------

FRAME_TYPES = OrderedDict([("light", "Brute"), ("dark", "Dark"),
                           ("flat", "Flat"), ("darkflat", "Dark de flat"),
                           ("bias", "Offset"), ("master", "Résultat")])
SIRIL_DIRS = {"light": "lights", "dark": "darks", "flat": "flats",
              "darkflat": "darkflats", "bias": "biases", "master": "resultats"}
SKIP_DIRS = {"rejetes", "traitement", "process", "masters", "@eadir"}


def type_from_text(text):
    t = re.sub(r"[^a-z]", " ", str(text).lower())
    words = t.split()
    joined = "".join(words)
    if any(w in ("bias", "biases", "offset", "offsets", "zero")
           for w in words) or "bias" in joined or "offset" in joined:
        return "bias"
    if "darkflat" in joined or "flatdark" in joined or "dflat" in words:
        return "darkflat"
    if "flat" in joined:
        return "flat"
    if "dark" in joined:
        return "dark"
    if any(w in ("light", "lights", "object", "science", "brute", "brutes")
           for w in words):
        return "light"
    return None


def detect_type(imagetyp, path):
    """Type d'image : d'après IMAGETYP, sinon le nom du fichier, puis celui
    des dossiers parents."""
    if imagetyp:
        t = type_from_text(imagetyp)
        if t:
            return t
    t = type_from_text(os.path.basename(path))
    if t:
        return t
    parent = os.path.dirname(path)
    for _ in range(2):
        t = type_from_text(os.path.basename(parent))
        if t:
            return t
        parent = os.path.dirname(parent)
    return "light"


# ----------------------------------------------------------------------------
# Position de l'objet dans le ciel
# ----------------------------------------------------------------------------

def parse_angle(v, hours=False):
    """Angle en degrés depuis un nombre ou une chaîne sexagésimale
    (« 22 47 21.5 », « +58:07:12 »). hours : la chaîne est en heures."""
    if v is None or v == "":
        return None
    if isinstance(v, (int, float)):
        return float(v)
    txt = str(v).strip()
    try:
        return float(txt)
    except ValueError:
        pass
    parts = re.findall(r"[-+]?\d+(?:\.\d+)?", txt.replace(",", "."))
    if not parts:
        return None
    sign = -1.0 if txt.lstrip().startswith("-") else 1.0
    vals = [abs(float(x)) for x in parts[:3]]
    deg = vals[0] + (vals[1] / 60 if len(vals) > 1 else 0) \
        + (vals[2] / 3600 if len(vals) > 2 else 0)
    return sign * deg * (15.0 if hours else 1.0)


def alt_az(ra, dec, lat, lon, utc):
    """Hauteur et azimut (degrés, azimut compté du nord vers l'est) d'un
    objet (ra, dec en degrés) vu depuis (lat, lon est positive) à la date
    UTC donnée."""
    jd = (utc - datetime(2000, 1, 1, 12)).total_seconds() / 86400.0
    gmst = (280.46061837 + 360.98564736629 * jd) % 360.0
    ha = np.radians((gmst + lon - ra) % 360.0)
    d, f = np.radians(dec), np.radians(lat)
    sin_alt = np.sin(f) * np.sin(d) + np.cos(f) * np.cos(d) * np.cos(ha)
    alt = np.arcsin(np.clip(sin_alt, -1, 1))
    az = np.arctan2(-np.sin(ha) * np.cos(d),
                    np.cos(f) * np.sin(d) - np.sin(f) * np.cos(d) * np.cos(ha))
    return float(np.degrees(alt)), float(np.degrees(az) % 360.0)


SIDEREAL_DEG_H = 15.041           # rotation de la Terre, degrés par heure


def rotation_rate_theory(lat, alt, az):
    """Vitesse de rotation du champ (°/h) pour une monture alt-azimutale."""
    ca = np.cos(np.radians(alt))
    if ca < 0.02:
        return None                        # au zénith : indéfinie
    return float(SIDEREAL_DEG_H * np.cos(np.radians(lat))
                 * np.cos(np.radians(az)) / ca)



# ----------------------------------------------------------------------------
# Bilan de la séance
# ----------------------------------------------------------------------------

def hm(seconds):
    """Durée lisible : 2 h 05 min, 12 min, 45 s."""
    seconds = int(round(seconds or 0))
    if seconds < 60:
        return f"{seconds} s"
    h, mn = divmod(seconds // 60, 60)
    return f"{h} h {mn:02d} min" if h else f"{mn} min"


# ----------------------------------------------------------------------------
# Journal des cibles (lu par AstroPlan)
# ----------------------------------------------------------------------------

def journal_path():
    base = os.environ.get("XDG_CONFIG_HOME") or os.path.expanduser("~/.config")
    return os.path.join(base, APP_ID, "journal.json")


def target_name(meta, path):
    """Nom de la cible : mot-clé OBJECT, sinon nom du dossier ou du fichier
    (Dwarf : DWARF_RAW_<cible>_EXP_… ; ASIAIR : Light_<cible>_300.0s_…)."""
    obj = (meta or {}).get("object") or ""
    if obj.strip():
        return obj.strip()
    folder = os.path.basename(os.path.dirname(path))
    m = re.match(r"DWARF_RAW_(?:TELE_|WIDE_)?(.+?)_EXP_", folder, re.I)
    if m:
        return m.group(1).strip()
    m = re.match(r"Light_(.+?)_\d+(?:\.\d+)?s", os.path.basename(path), re.I)
    if m:
        return m.group(1).strip()
    return folder


def journal_entries(rows):
    """Une entrée par cible, nuit et série. rows : dicts avec object, date,
    camera, filter, exptime, gain, focal, kept, fwhm."""
    groups = OrderedDict()
    for r in rows:
        night = night_of(r.get("date"))
        if not r.get("object") or night is None:
            continue
        key = (r["object"], night.isoformat(), r.get("camera") or "",
               r.get("filter") or "", r.get("exptime"), r.get("gain"))
        groups.setdefault(key, []).append(r)
    out = []
    for (obj, night, cam, filt, exp, gain), rs in groups.items():
        kept = [r for r in rs if r["kept"]]
        out.append({
            "object": obj, "night": night, "camera": cam, "filter": filt,
            "exptime": exp, "gain": gain,
            "focal": next((r["focal"] for r in rs if r.get("focal")), None),
            "n": len(rs), "kept": len(kept),
            "exp_kept": round(sum(r.get("exptime") or 0 for r in kept), 1),
            "fwhm": _median([r.get("fwhm") for r in kept]),
            "updated": datetime.now().isoformat(timespec="seconds")})
    return out


UPLOAD_EXAMPLE = ("scp -o BatchMode=yes -o ConnectTimeout=15 {fichier} "
                  "cioeri@astroplan.ericcioli.fr:/var/www/astroplan/site/journal.json")


def upload_command(template, path):
    """Commande d'envoi du journal : {fichier} (ou {file}) est remplacé par
    le chemin du journal ; sans marque, le chemin est ajouté à la fin."""
    args = shlex.split(template or "")
    if not args:
        return None
    if any("{fichier}" in a or "{file}" in a for a in args):
        return [a.replace("{fichier}", path).replace("{file}", path) for a in args]
    return args + [path]


def merge_journal(path, entries):
    """Ajoute ou remplace les entrées dans le journal ; renvoie leur nombre."""
    def key(e):
        return (e.get("object"), e.get("night"), e.get("camera"),
                e.get("filter"), e.get("exptime"), e.get("gain"))
    old = []
    try:
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        old = data.get("entries", []) if isinstance(data, dict) else data
    except (OSError, ValueError):
        pass
    merged = OrderedDict((key(e), e) for e in old if isinstance(e, dict))
    for e in entries:
        merged[key(e)] = e
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump({"app": APP_NAME, "version": 1,
                   "entries": list(merged.values())}, f, ensure_ascii=False,
                  indent=1)
    os.replace(tmp, path)
    return len(entries)


# ----------------------------------------------------------------------------
# Publication sur le site (ericastro.fr) : API à jeton, voir le README du site
# ----------------------------------------------------------------------------

SITE_DEFAUT = "https://ericastro.fr"
SITE_COTE_MAX = 4096          # côté le plus long de l'image envoyée


def norm_name(s):
    """Clé de comparaison des noms de cible (comme AstroPlan) : « Messier 031 » = « M31 »."""
    s = unicodedata.normalize("NFD", str(s or "").upper())
    s = "".join(c for c in s if unicodedata.category(c) != "Mn")
    s = re.sub(r"^MESSIER", "M", s)
    s = re.sub(r"^SH\s*2\s*[- ]?\s*", "SH2-", s)
    s = re.sub(r"[\s_]+", "", s)
    return re.sub(r"^(NGC|IC|M|C|SH2-)0+(\d)", r"\1\2", s)


def rig_of(e):
    """Code AstroPlan de l'instrument d'une série, d'après la caméra et la focale."""
    cam = str(e.get("camera") or "").upper()
    try:
        f = float(e.get("focal") or 0)
    except (TypeError, ValueError):
        f = 0
    if cam == "TELE" or "TELE" in cam.split():
        return "dtele"
    if cam == "WIDE" or "WIDE" in cam.split():
        return "dwide"
    canon = bool(re.search(r"CANON|EOS|1100D", cam))
    if f > 650:
        return "n200"
    if f > 440:
        return "o85c" if canon else "o85"
    if f > 300:
        return "a60c" if canon else "a60z"
    return None


# focale (mm), capteur (petit côté, grand côté, en mm) et pixel (µm) des instruments d'AstroPlan
RIG_OPTICS = {"n200": (800, 13.07, 19.19, 4.63), "o85": (469, 13.07, 19.19, 4.63), "a60z": (408, 13.07, 19.19, 4.63),
              "a60c": (408, 14.81, 22.21, 5.2), "o85c": (469, 14.81, 22.21, 5.2), "dtele": (150, 4.32, 7.68, 2.0)}


def fov_candidates(codes, height, shape):
    """Hauteurs de champ (°) à essayer pour une image finale de « height » pixels :
    image recadrée à l'échelle d'origine (le cas le plus courant), image entière,
    puis image agrandie ×2 (drizzle)."""
    out = []
    for c in codes:
        if c in RIG_OPTICS:
            focal, short, long_, pix = RIG_OPTICS[c]
            native = np.degrees(pix / 1000.0 / focal) * height          # même échelle que les brutes
            full = rig_fov([c], shape)
            for f in (native, full, native / 2):
                if f and all(abs(f - g) / g > 0.08 for g in out):
                    out.append(float(f))
            break
    return out


def rig_fov(codes, shape):
    """Hauteur du champ (°) de l'image finale d'après le premier instrument connu ;
    None si aucun (le Dwarf WIDE est trop grand champ pour la base D50)."""
    for c in codes:
        if c in RIG_OPTICS:
            focal, short, long_, _pix = RIG_OPTICS[c]
            side = long_ if shape[0] > shape[1] else short        # image en portrait : grand côté
            return np.degrees(side / focal)
    return None


def seances_for(entries, names):
    """Séances du journal pour une cible (plusieurs noms possibles), en séances du site."""
    keys = {norm_name(n) for n in names if n}
    out = []
    for e in entries:
        if not isinstance(e, dict) or norm_name(e.get("object")) not in keys or not e.get("night"):
            continue
        out.append({"nuit": e["night"], "instrument": rig_of(e), "camera": e.get("camera") or "",
                    "filtre": e.get("filter") or "", "pose_s": e.get("exptime"), "gain": e.get("gain"),
                    "n_gardees": e.get("kept"), "n_total": e.get("n"), "fwhm": e.get("fwhm")})
    # une même série peut venir du journal et de la liste en cours : on garde la dernière
    uniq = OrderedDict()
    for x in out:
        uniq[(x["nuit"], x["camera"], x["filtre"], x["pose_s"], x["gain"])] = x
    return sorted(uniq.values(), key=lambda x: x["nuit"])


def read_journal(path=None):
    try:
        with open(path or journal_path(), encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, ValueError):
        return []
    return data.get("entries", []) if isinstance(data, dict) else (data or [])


def multipart_body(fields, files):
    """Corps multipart/form-data. files : {nom: (nom de fichier, octets, type)}."""
    limite = "----astrocheck" + uuid.uuid4().hex
    parts = []
    for k, v in fields.items():
        parts.append(f'--{limite}\r\nContent-Disposition: form-data; name="{k}"\r\n\r\n'.encode()
                     + str(v).encode("utf-8") + b"\r\n")
    for k, (nom, data, ctype) in files.items():
        parts.append(f'--{limite}\r\nContent-Disposition: form-data; name="{k}"; filename="{nom}"\r\n'
                     f"Content-Type: {ctype}\r\n\r\n".encode() + data + b"\r\n")
    parts.append(f"--{limite}--\r\n".encode())
    return b"".join(parts), f"multipart/form-data; boundary={limite}"


def site_request(base, token, path, fields=None, files=None, timeout=30):
    """Appel de l'API du site. Renvoie (code HTTP, réponse JSON) ; code 0 si injoignable."""
    url = base.rstrip("/") + path
    headers = {"Authorization": f"Bearer {token}", "User-Agent": f"{APP_NAME}"}
    data = None
    if fields is not None or files:
        data, ctype = multipart_body(fields or {}, files or {})
        headers["Content-Type"] = ctype
    req = urllib.request.Request(url, data=data, headers=headers, method="POST" if data else "GET")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, json.loads(r.read().decode("utf-8") or "{}")
    except urllib.error.HTTPError as e:
        try:
            body = json.loads(e.read().decode("utf-8") or "{}")
        except ValueError:
            body = {}
        return e.code, body if isinstance(body, dict) else {}
    except (urllib.error.URLError, OSError, ValueError) as e:
        return 0, {"erreur": str(getattr(e, "reason", e))}


def site_error(code, body):
    """Message clair pour une réponse d'erreur de l'API."""
    if code == 0:
        return f"Site injoignable : {body.get('erreur', '')}"
    if code == 401:
        return "Jeton refusé : recopiez-le depuis /etc/ericastro/env sur le serveur."
    if code == 404 and not body:
        return "Le site ne connaît pas cette adresse : est-il à jour (mettre_a_jour.sh) ?"
    if code == 413:
        return "Image trop lourde pour le serveur."
    return body.get("erreur") or f"Réponse inattendue du site (code {code})."


def wcs_payload(w, shape):
    """Solution à envoyer au site. Le FITS a été écrit ligne du haut en premier :
    le y des pixels FITS descend comme à l'écran (y_inverse faux)."""
    cd = np.asarray(w["cd"], dtype=float)
    return {"crval": [float(w["crval"][0]), float(w["crval"][1])],
            "crpix": [float(w["crpix"][0]), float(w["crpix"][1])],
            "cd": [[float(cd[0, 0]), float(cd[0, 1])], [float(cd[1, 0]), float(cd[1, 1])]],
            "largeur": int(shape[1]), "hauteur": int(shape[0]), "y_inverse": False}


def qimage_gray(img):
    """QImage → tableau numpy 2D (niveaux de gris, ligne du haut en premier)."""
    g = img.convertToFormat(QImage.Format.Format_Grayscale8)
    w, h, bpl = g.width(), g.height(), g.bytesPerLine()
    ptr = g.constBits()
    ptr.setsize(h * bpl)
    return np.frombuffer(ptr, np.uint8).reshape(h, bpl)[:, :w].astype(np.float32)


def night_of(date):
    """Nuit d'observation : une image de 2 h du matin appartient à la nuit
    commencée la veille."""
    return (date - timedelta(hours=12)).date() if date else None


def rejection_cost(rows):
    """Ce que coûte le tri : temps de pose perdu, perte de rapport
    signal/bruit et gain en finesse. rows : dicts avec exp, fwhm, kept."""
    tot = sum(r.get("exp") or 0 for r in rows)
    kept = sum(r.get("exp") or 0 for r in rows if r["kept"])
    n, nk = len(rows), sum(1 for r in rows if r["kept"])
    out = {"n": n, "kept": nk, "exp_total": tot, "exp_kept": kept}
    if tot > 0:
        out["time_lost"] = 1.0 - kept / tot
        out["snr_loss"] = 1.0 - float(np.sqrt(kept / tot))
    elif n:
        out["time_lost"] = 1.0 - nk / n
        out["snr_loss"] = 1.0 - float(np.sqrt(nk / n))
    f_all = _median([r.get("fwhm") for r in rows])
    f_kept = _median([r.get("fwhm") for r in rows if r["kept"]])
    if f_all and f_kept:
        out["fwhm_all"], out["fwhm_kept"] = f_all, f_kept
        out["fwhm_gain"] = 1.0 - f_kept / f_all
    return out


def focus_drift(rows):
    """Lien entre la FWHM et la température du capteur (dérive de mise au
    point), corrigé de la hauteur de l'objet quand on la connaît.
    Renvoie None si les données ne suffisent pas."""
    pts = [r for r in rows if r["kept"] and r.get("fwhm")
           and r.get("temp") is not None]
    if len(pts) < 10:
        return None
    t = np.array([r["temp"] for r in pts], float)
    f = np.array([r["fwhm"] for r in pts], float)
    if t.max() - t.min() < 1.5:
        return {"range": float(t.max() - t.min()), "n": len(pts),
                "enough": False}
    cols = [np.ones_like(t), t]
    use_alt = all(r.get("alt") and r["alt"] > 5 for r in pts)
    if use_alt:
        airmass = np.array([1.0 / np.sin(np.radians(r["alt"])) for r in pts])
        if airmass.max() - airmass.min() > 0.05:
            cols.append(airmass)
        else:
            use_alt = False
    A = np.vstack(cols).T
    coef, *_ = np.linalg.lstsq(A, f, rcond=None)
    pred = A @ coef
    ss_res = float(((f - pred) ** 2).sum())
    ss_tot = float(((f - f.mean()) ** 2).sum()) or 1e-12
    r_t = float(np.corrcoef(t, f)[0, 1]) if t.std() > 0 and f.std() > 0 \
        else 0.0
    med = float(np.median(f))
    slope = float(coef[1]) / med           # fraction de FWHM par °C
    out = {"n": len(pts), "enough": True, "range": float(t.max() - t.min()),
           "t_min": float(t.min()), "t_max": float(t.max()),
           "slope": slope, "r": r_t, "r2": 1.0 - ss_res / ss_tot,
           "with_alt": use_alt}
    # significatif : corrélation nette et effet de plus de 1 % par degré
    out["significant"] = abs(r_t) >= 0.5 and abs(slope) >= 0.01
    if out["significant"] and slope < 0:
        out["refocus_every"] = 0.05 / -slope   # °C pour perdre 5 % de FWHM
    return out


def nights_summary(rows):
    """Statistiques par nuit."""
    by = OrderedDict()
    for r in sorted(rows, key=lambda r: (r.get("date") is None,
                                         r.get("date") or datetime.min)):
        by.setdefault(night_of(r.get("date")), []).append(r)
    out = []
    for night, rs in by.items():
        kept = [r for r in rs if r["kept"]]
        temps = [r["temp"] for r in rs if r.get("temp") is not None]
        alts = [r["alt"] for r in rs if r.get("alt") is not None]
        dates = [r["date"] for r in rs if r.get("date")]
        out.append({
            "night": night, "n": len(rs), "kept": len(kept),
            "exp_kept": sum(r.get("exp") or 0 for r in kept),
            "fwhm": _median([r.get("fwhm") for r in kept]),
            "bg": _median([r.get("bg") for r in kept]),
            "temps": (min(temps), max(temps)) if temps else None,
            "alts": (min(alts), max(alts)) if alts else None,
            "span": (min(dates), max(dates)) if dates else None,
            "trails": sum(1 for r in rs if r.get("trail"))})
    return out


def slow_exposure_windows(rows, lat, fwhm, halfdiag, exptime):
    """Moments où la rotation théorique allonge les étoiles des coins de
    plus d'une demi-FWHM pendant une pose. Renvoie [(début, fin, max °/h)]."""
    if not (fwhm and halfdiag and exptime):
        return []
    bad = []
    for r in sorted((r for r in rows if r.get("alt") is not None
                     and r.get("date")), key=lambda r: r["date"]):
        rate = rotation_rate_theory(lat, r["alt"], r["az"])
        if rate is None:
            continue
        trail = np.radians(abs(rate)) / 3600.0 * exptime * halfdiag
        bad.append((r["date"], trail > 0.5 * fwhm, abs(rate)))
    out, cur = [], None
    for date, flag, rate in bad:
        if flag:
            cur = [date, date, rate] if cur is None else \
                [cur[0], date, max(cur[2], rate)]
        elif cur is not None:
            out.append(tuple(cur))
            cur = None
    if cur is not None:
        out.append(tuple(cur))
    return out


def utc_to_local(dt):
    """Date UTC (sans fuseau) -> heure locale de l'ordinateur."""
    if dt is None:
        return None
    try:
        return dt.replace(tzinfo=timezone.utc).astimezone().replace(tzinfo=None)
    except (OverflowError, OSError, ValueError):
        return dt


def _num(h, *keys):
    for k in keys:
        v = h.get(k)
        if v not in (None, ""):
            try:
                return float(v)
            except (TypeError, ValueError):
                pass
    return None


def read_meta(path):
    """Informations utiles d'un fichier FITS ou CR2, lues rapidement."""
    meta = {"type": "light", "exptime": None, "gain": None, "temp": None,
            "binning": None, "filter": "", "size": None, "bayer": "",
            "date": None}
    try:
        if is_raw(path):
            ex = read_tiff_exif(path)
            meta["exptime"] = ex.get("exptime")
            meta["gain"] = float(ex["iso"]) if ex.get("iso") else None
            meta["bayer"] = "CR2"
            try:
                meta["date"] = datetime.strptime(ex.get("datetime", ""),
                                                 "%Y:%m:%d %H:%M:%S")
            except ValueError:
                pass
            meta["type"] = detect_type("", path)
            return meta
        h = fits.getheader(path, 0)
        if int(h.get("NAXIS", 0) or 0) < 2:
            try:
                h1 = fits.getheader(path, 1)
                h1.update({k: v for k, v in h.items()
                           if k not in h1 and k not in ("SIMPLE", "EXTEND")})
                h = h1
            except (OSError, IndexError):
                pass
        meta["type"] = detect_type(h.get("IMAGETYP") or h.get("FRAME") or
                                   h.get("FRAMETYP") or "", path)
        if (_num(h, "STACKCNT") or 0) > 1 or (_num(h, "NCOMBINE") or 0) > 1:
            meta["type"] = "master"          # image déjà empilée
        meta["exptime"] = _num(h, "EXPTIME", "EXPOSURE")
        meta["gain"] = _num(h, "GAIN", "ISOSPEED", "ISO")
        meta["temp"] = _num(h, *TEMP_KEYS)
        meta["eqmode"] = _num(h, "EQMODE")
        xb, yb = _num(h, "XBINNING"), _num(h, "YBINNING")
        meta["binning"] = f"{int(xb or 1)}x{int(yb or xb or 1)}"
        meta["filter"] = str(h.get("FILTER", "") or "").strip()
        n1, n2 = h.get("NAXIS1"), h.get("NAXIS2")
        if n1 and n2:
            meta["size"] = (int(n1), int(n2))
        meta["bayer"] = str(h.get("BAYERPAT", "") or "").strip().upper()
        utc = parse_date_obs(h)
        meta["date_utc"] = utc
        meta["date"] = utc_to_local(utc)                  # DATE-OBS est en UTC
        meta["camera"] = str(h.get("CAMERA", "") or "").strip()
        meta["focal"] = _num(h, "FOCALLEN")
        meta["instrument"] = str(h.get("INSTRUME", "") or "").strip()
        meta["object"] = str(h.get("OBJECT", "") or "").strip()
        meta["ra"] = parse_angle(h.get("RA"))
        if meta["ra"] is None:
            meta["ra"] = parse_angle(h.get("OBJCTRA"), hours=True)
        meta["dec"] = parse_angle(h.get("DEC"))
        if meta["dec"] is None:
            meta["dec"] = parse_angle(h.get("OBJCTDEC"))
        meta["site_lat"] = parse_angle(h.get("SITELAT") or h.get("OBSLAT")
                                       or h.get("LAT-OBS"))
        meta["site_lon"] = parse_angle(h.get("SITELONG") or h.get("OBSLONG")
                                       or h.get("LONG-OBS"))
    except Exception:   # noqa: BLE001  (fichier abîmé : on garde le défaut)
        meta["type"] = detect_type("", path)
    # ce que l'en-tête ne dit pas, le nom du fichier ou du dossier le dit
    # parfois (Dwarf : dark_exp_15.000000_gain_60_bin_1_38C, DWARF_RAW_…_EXP_15
    # _GAIN_60_…, NGC 7380_15s120_…)
    hint = name_hints(path)
    for key in ("temp", "exptime", "gain"):
        if meta.get(key) is None and hint.get(key) is not None:
            meta[key] = hint[key]
    return meta


TEMP_KEYS = ("CCD-TEMP", "CCD_TEMP", "DET-TEMP", "SENSOR-TEMP", "SENSTEMP",
             "TEMPERAT", "CAMTEMP", "SET-TEMP")


def name_hints(path):
    """Température, pose et gain lus dans le nom du fichier ou du dossier."""
    out = {}
    name = os.path.basename(path)
    parent = os.path.basename(os.path.dirname(path))
    m = re.search(r"_(-?\d{1,2}(?:\.\d+)?)C(?=[_.\s]|$)", name)
    if m:
        out["temp"] = float(m.group(1))
    for text in (name, parent):
        if "exptime" not in out:
            m = (re.search(r"exp_(\d+(?:\.\d+)?)", text, re.I)
                 or re.search(r"_(\d+(?:\.\d+)?)s(\d+)_", text))
            if m:
                out["exptime"] = float(m.group(1))
        if "gain" not in out:
            m = (re.search(r"gain_(\d+)", text, re.I)
                 or re.search(r"_\d+(?:\.\d+)?s(\d+)_", text))
            if m:
                out["gain"] = float(m.group(1))
    return out


def type_count(t, n):
    """« 3 darks », « 1 offset », « 2 darks de flat »."""
    words = FRAME_TYPES[t].lower().split(" ", 1)
    if n > 1:
        words[0] += "s"
    return f"{n} " + " ".join(words)


def _vals(metas, key):
    return [m[key] for m in metas if m.get(key) not in (None, "")]


def check_calibration(metas, temp_tol=2.0):
    """Vérifie la cohérence entre brutes et calibrations.
    metas : liste de dicts read_meta (images gardées). Renvoie (résumé,
    [(niveau, texte)]) avec niveau « ok », « info » ou « attention »."""
    by = {t: [m for m in metas if m["type"] == t] for t in FRAME_TYPES}
    summary = ", ".join(type_count(t, len(v)) for t, v in by.items() if v)
    out = []
    lights = by["light"]
    if not lights:
        return summary, [("attention", "aucune image brute parmi les images "
                                       "gardées")]

    def uniq(ms, key):
        return sorted(set(_vals(ms, key)), key=str)

    def same(a, b, tol=0.0):
        return abs(a - b) <= tol * max(abs(a), abs(b), 1e-9) + 1e-9

    le, lg = uniq(lights, "exptime"), uniq(lights, "gain")
    lb, ls, lf = uniq(lights, "binning"), uniq(lights, "size"), \
        uniq(lights, "filter")
    lt = _vals(lights, "temp")
    if len(le) > 1:
        out.append(("info", "brutes de plusieurs temps de pose : " +
                    ", ".join(f"{fr(x, 0)} s" for x in le)))
    if len(lf) > 1:
        out.append(("attention", "brutes prises avec plusieurs filtres (" +
                    ", ".join(lf) + ") : à traiter séparément"))
    if len(ls) > 1 or len(lb) > 1:
        out.append(("attention", "brutes de tailles ou binnings différents"))

    def check_geometry(name, ms):
        if lb and uniq(ms, "binning") and uniq(ms, "binning") != lb:
            out.append(("attention", f"{name} : binning "
                        f"{', '.join(uniq(ms, 'binning'))} au lieu de "
                        f"{', '.join(lb)}"))
        if ls and uniq(ms, "size") and uniq(ms, "size") != ls:
            out.append(("attention", f"{name} : taille différente des brutes"))

    darks = by["dark"]
    if darks:
        check_geometry("darks", darks)
        de = uniq(darks, "exptime")
        if le and de and not any(same(d, l, 0.02) for d in de for l in le):
            out.append(("attention", "darks de " + ", ".join(
                f"{fr(x, 0)} s" for x in de) + " pour des brutes de " +
                ", ".join(f"{fr(x, 0)} s" for x in le)))
        dg = uniq(darks, "gain")
        if lg and dg and set(dg) != set(lg):
            out.append(("attention", f"gain des darks ({', '.join(fr(x, 0) for x in dg)}) "
                        f"différent des brutes ({', '.join(fr(x, 0) for x in lg)})"))
        dt = _vals(darks, "temp")
        if lt and dt:
            diff = abs(float(np.median(dt)) - float(np.median(lt)))
            if diff > temp_tol:
                out.append(("attention", f"darks à {fr(float(np.median(dt)), 1)} °C, "
                            f"brutes à {fr(float(np.median(lt)), 1)} °C "
                            f"(écart {fr(diff, 1)} °C)"))
        if not any(o[0] == "attention" and o[1].startswith(("darks", "gain des darks"))
                   for o in out):
            out.append(("ok", f"darks cohérents avec les brutes ({len(darks)})"))
    else:
        out.append(("info", "pas de darks : le signal thermique et les "
                            "pixels chauds ne seront pas retirés"))

    flats = by["flat"]
    if flats:
        check_geometry("flats", flats)
        ff = uniq(flats, "filter")
        if lf and ff and not set(lf) <= set(ff):
            out.append(("attention", f"flats pris avec le filtre {', '.join(ff)}, "
                        f"brutes avec {', '.join(lf)}"))
        if not by["bias"] and not by["darkflat"]:
            out.append(("info", "flats sans offsets ni darks de flat : leur "
                                "calibration sera approximative"))
        out.append(("ok", f"{len(flats)} flats"))
    else:
        out.append(("info", "pas de flats : vignetage et poussières ne seront "
                            "pas corrigés"))

    dfl = by["darkflat"]
    if dfl and flats:
        fe, de = uniq(flats, "exptime"), uniq(dfl, "exptime")
        if fe and de and not any(same(a, b, 0.05) for a in fe for b in de):
            out.append(("attention", "les darks de flat n'ont pas le même "
                                     "temps de pose que les flats"))

    biases = by["bias"]
    if biases:
        check_geometry("offsets", biases)
        bg = uniq(biases, "gain")
        if lg and bg and set(bg) != set(lg):
            out.append(("attention", "gain des offsets différent des brutes"))
        be = uniq(biases, "exptime")
        if be and max(be) > 1.0:
            out.append(("attention", f"offsets de {fr(max(be), 1)} s : un offset "
                                     "doit être une pose la plus courte possible"))
    return summary, out


DARK_MIN_COUNT = 15         # en dessous, le bruit du master dark se voit


def _fs(x):
    """Temps de pose lisible : 15 s, 0,5 s."""
    if x is None:
        return "?"
    return fr(x, 0) if abs(x - round(x)) < 1e-6 else fr(x, 2).rstrip("0")


def dark_stats(data):
    """Médiane et bruit (écart robuste) d'un dark."""
    a = subsample(np.asarray(data, dtype=np.float32), 400_000)
    med = float(np.median(a))
    noise = float(1.4826 * np.median(np.abs(a - med)))
    return med, noise


def _same(a, b, rel=0.02):
    if a is None or b is None:
        return True              # information absente : on ne juge pas
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-9) + 1e-9


FLAT_MIN_COUNT = 20


def flat_stats(data, bitpix):
    """Niveau, saturation, vignetage et motif réduit d'un flat."""
    a = np.asarray(data, dtype=np.float32)
    if a.ndim == 3:
        a = a.mean(axis=0 if a.shape[0] == 3 else 2)
    full = 255.0 if bitpix == 8 else 65535.0
    s = subsample(a, 400_000)
    med = float(np.median(s))
    sat = float(np.mean(s >= 0.98 * full))
    h, w = a.shape
    # motif réduit 24 × 36 (moyennes de blocs), normalisé
    bh, bw = max(1, h // 24), max(1, w // 36)
    small = a[:bh * 24, :bw * 36].reshape(24, bh, 36, bw).mean(axis=(1, 3))
    norm = small / max(float(np.median(small)), 1e-6)
    centre = float(norm[9:15, 14:22].mean())
    corners = float(np.mean([norm[:3, :3].mean(), norm[:3, -3:].mean(),
                             norm[-3:, :3].mean(), norm[-3:, -3:].mean()]))
    return {"median": med, "level": med / full, "sat": sat,
            "vignetting": 1.0 - corners / max(centre, 1e-6), "pattern": norm}


def flat_control(flats, stats, lights=()):
    """Verdict pour chaque flat. flats : [(source, meta)] ;
    stats : {source: flat_stats} ; lights : [(source, meta)] des brutes.
    Renvoie (verdicts {source: (niveau, texte)}, conseils)."""
    verdicts, advice = {}, []
    measured = [s for s, _ in flats if s in stats]
    # motif de référence : médiane des flats de même taille
    shapes = {}
    for s in measured:
        shapes.setdefault(stats[s]["pattern"].shape, []).append(s)
    odd = {}
    for srcs in shapes.values():
        if len(srcs) < 3:
            continue
        ref = np.median([stats[s]["pattern"] for s in srcs], axis=0)
        diffs = {s: float(np.sqrt(np.mean((stats[s]["pattern"] - ref) ** 2)))
                 for s in srcs}
        med_d = float(np.median(list(diffs.values())))
        spread = float(1.4826 * np.median([abs(d - med_d)
                                           for d in diffs.values()]))
        lim = max(med_d + 6 * spread, 0.01)
        for s, d in diffs.items():
            if d > lim:
                odd[s] = d
    levels = [stats[s]["median"] for s in measured]
    med_level = float(np.median(levels)) if levels else None
    lf = {m.get("filter") for _, m in lights if m.get("filter")}
    for s, m in flats:
        st = stats.get(s)
        if st is None:
            verdicts[s] = ("info", "non mesuré")
            continue
        if lf and m.get("filter") and m["filter"] not in lf:
            verdicts[s] = ("bad", f"filtre {m['filter']} (brutes : "
                                  f"{', '.join(sorted(lf))})")
        elif st["sat"] > 0.005:
            verdicts[s] = ("bad", f"saturé ({fr(100 * st['sat'], 1)} % des "
                                  f"pixels)")
        elif st["level"] > 0.85:
            verdicts[s] = ("bad", f"trop clair ({pct(st['level'])} de la "
                                  f"dynamique)")
        elif st["level"] < 0.08:
            verdicts[s] = ("bad", f"trop sombre ({pct(st['level'])} de la "
                                  f"dynamique)")
        elif s in odd:
            verdicts[s] = ("bad", "motif différent des autres flats "
                                  "(filtre, poussière déplacée, caméra "
                                  "tournée ?)")
        elif med_level and abs(st["median"] - med_level) > 0.3 * med_level:
            verdicts[s] = ("warn", f"niveau {st['median']:.0f} très différent"
                                   f" des autres ({med_level:.0f})")
        elif st["level"] < 0.2 or st["level"] > 0.7:
            verdicts[s] = ("warn", f"niveau {pct(st['level'])} : visez 30 à "
                                   f"60 % de la dynamique")
        else:
            verdicts[s] = ("ok", "conforme")
    n_ok = sum(1 for v in verdicts.values() if v[0] in ("ok", "warn"))
    if flats and n_ok < FLAT_MIN_COUNT:
        advice.append(f"{n_ok} flat(s) utilisables : visez "
                      f"{FLAT_MIN_COUNT} à 30 flats pour un master propre.")
    if any(v[0] == "bad" for v in verdicts.values()):
        advice.append("Les flats non conformes peuvent être rejetés : ils "
                      "fausseraient la correction du vignetage et des "
                      "poussières.")
    vig = [stats[s]["vignetting"] for s in measured]
    if vig:
        advice.append(f"Vignetage mesuré : les coins reçoivent "
                      f"{pct(float(np.median(vig)))} de lumière en moins que "
                      f"le centre.")
    return verdicts, advice


def dark_control(lights, darks, tol=2.0, stats=None):
    """Contrôle des darks face aux brutes.
    lights, darks : [(source, meta)] ; stats : {source: (médiane, bruit)}.
    Renvoie (groupes, verdicts des darks, conseils)."""
    stats = stats or {}
    # 1. verdict de chaque dark
    verdicts = {}
    for src, d in darks:
        same_exp = [m for _, m in lights if _same(d.get("exptime"),
                                                  m.get("exptime"))]
        same_gain = [m for m in same_exp if _same(d.get("gain"),
                                                  m.get("gain"), 0.0)]
        same_geo = [m for m in same_gain
                    if (not d.get("binning") or not m.get("binning")
                        or d["binning"] == m["binning"])
                    and (not d.get("size") or not m.get("size")
                         or d["size"] == m["size"])]
        if not lights:
            v = ("info", "pas de brutes à comparer")
        elif not same_exp:
            v = ("bad", f"pose différente ({_fs(d.get('exptime'))} s)")
        elif not same_gain:
            v = ("bad", f"gain différent ({fr(d.get('gain'), 0)})")
        elif not same_geo:
            v = ("bad", "taille ou binning différent")
        else:
            lt = _vals(same_geo, "temp")
            t = d.get("temp")
            if t is not None and lt and not (min(lt) - tol <= t
                                             <= max(lt) + tol):
                v = ("bad", f"température hors plage ({fr(t, 1)} °C pour "
                            f"des brutes de {fr(min(lt), 1)} à "
                            f"{fr(max(lt), 1)} °C)")
            else:
                v = ("ok", "conforme")
        verdicts[src] = v
    # 2. dark anormalement clair (fuite de lumière, capot oublié…)
    groups_d = {}
    for src, d in darks:
        if src in stats:
            groups_d.setdefault((d.get("exptime"), d.get("gain")),
                                []).append(src)
    for srcs in groups_d.values():
        if len(srcs) < 3:
            continue
        meds = np.array([stats[s][0] for s in srcs])
        ref = float(np.median(meds))
        spread = float(1.4826 * np.median(np.abs(meds - ref)))
        noise = float(np.median([stats[s][1] for s in srcs]))
        lim = max(5 * spread, 0.5 * noise, 0.01 * abs(ref), 1.0)
        for s, m in zip(srcs, meds):
            if m - ref > lim and verdicts[s][0] != "bad":
                verdicts[s] = ("bad", f"anormalement clair (médiane "
                                      f"{m:.0f} au lieu de {ref:.0f} : "
                                      f"lumière parasite ?)")
    # 3. couverture de chaque groupe de brutes
    keys = {}
    for src, m in lights:
        keys.setdefault((m.get("exptime"), m.get("gain"),
                         m.get("binning") or ""), []).append(m)
    groups = []
    good = [d for s, d in darks if verdicts.get(s, ("",))[0] == "ok"]
    for (exp, gain, binning), ms in sorted(keys.items(), key=str):
        comp = [d for d in good if _same(d.get("exptime"), exp)
                and _same(d.get("gain"), gain, 0.0)
                and (not d.get("binning") or not binning
                     or d["binning"] == binning)]
        lt, dt = _vals(ms, "temp"), _vals(comp, "temp")
        if lt and dt:
            covered = sum(1 for t in lt if any(abs(t - x) <= tol
                                               for x in dt))
            cover = covered / len(lt)
        else:
            cover = None
        if not comp:
            verdict = ("bad", "aucun dark compatible")
        elif cover is not None and cover < 0.999:
            verdict = ("warn", f"températures couvertes à {pct(cover)}")
        elif len(comp) < DARK_MIN_COUNT:
            verdict = ("warn", f"peu de darks ({len(comp)}) : visez "
                               f"{DARK_MIN_COUNT} à 20 ou plus")
        else:
            verdict = ("ok", "couvert")
        groups.append({"exptime": exp, "gain": gain, "binning": binning,
                       "n": len(ms), "temps": (min(lt), max(lt)) if lt
                       else None, "darks": len(comp),
                       "dark_temps": (min(dt), max(dt)) if dt else None,
                       "cover": cover, "verdict": verdict})
    # 4. conseils
    advice = []
    for g in groups:
        if g["verdict"][0] == "ok":
            continue
        what = (f"Brutes de {_fs(g['exptime'])} s, gain "
                f"{fr(g['gain'], 0)}")
        todo = ("ajoutez des darks" if g["darks"] else "faites des darks")
        if g["temps"]:
            lo, hi = g["temps"]
            rng = (f"{fr(lo, 1)} °C" if hi - lo < 0.05 else
                   f"de {fr(lo, 1)} à {fr(hi, 1)} °C")
            advice.append(f"{what} : {todo} de même pose et même gain, "
                          f"capteur entre {fr(lo - tol, 1)} et "
                          f"{fr(hi + tol, 1)} °C (brutes {rng}) ; "
                          f"visez {DARK_MIN_COUNT} à 20 darks ou plus.")
        else:
            advice.append(f"{what} : {todo} de même pose et même gain, à la "
                          f"même température que les brutes ; visez "
                          f"{DARK_MIN_COUNT} à 20 darks ou plus.")
    if any(v[0] == "bad" for v in verdicts.values()):
        advice.append("Les darks non conformes peuvent être rejetés : ils "
                      "dégraderaient le master dark.")
    return groups, verdicts, advice


def is_cfa(metas):
    return any(m["type"] == "light" and m.get("bayer") for m in metas)


# Réglages de l'empilement Siril (fenêtre « Réglages de l'empilement Siril »)
SIRIL_REJECTIONS = OrderedDict([          # lettre Siril -> (nom, bas, haut)
    ("w", ("Winsorized Sigma Clipping", 3.0, 3.0)),
    ("s", ("Sigma Clipping", 3.0, 3.0)),
    ("m", ("Sigma Clipping médian", 3.0, 3.0)),
    ("a", ("MAD Clipping", 3.0, 3.0)),
    ("l", ("Linear Fit Clipping", 3.0, 3.0)),
    ("g", ("ESD généralisé (GESD)", 0.3, 0.05)),
    ("p", ("Percentile Clipping", 0.2, 0.1)),
    ("n", ("Aucun rejet (moyenne simple)", None, None)),
])
SIRIL_NORMS = OrderedDict([
    ("addscale", "Additive avec mise à l'échelle"),
    ("add", "Additive"),
    ("mulscale", "Multiplicative avec mise à l'échelle"),
    ("mul", "Multiplicative"),
    ("none", "Aucune"),
])
SIRIL_WEIGHTS = OrderedDict([
    ("noise", "Bruit de fond"),
    ("wfwhm", "wFWHM (finesse pondérée par le nombre d'étoiles)"),
    ("nbstars", "Nombre d'étoiles"),
    ("none", "Aucune"),
])
SIRIL_FRAMINGS = OrderedDict([
    ("ref", "Celui de l'image de référence"),
    ("min", "Zone commune à toutes les images (recadrée)"),
    ("max", "Toutes les images (champ agrandi)"),
    ("cog", "Centré sur l'ensemble des images"),
])
SIRIL_STACK_DEFAULTS = {"rej": "w", "lo": 3.0, "hi": 3.0, "norm": "addscale",
                        "weight": "noise", "framing": "ref", "drizzle": False,
                        "scale": 1.0, "pixfrac": 1.0, "rgb_equal": True, "bits": "auto"}


def siril_stack_options():
    """Réglages de l'empilement Siril mémorisés (valeurs par défaut sinon)."""
    o = dict(SIRIL_STACK_DEFAULTS)
    st = settings()
    for k, d in SIRIL_STACK_DEFAULTS.items():
        v = st.value(f"siril/{k}", None)
        if v is None:
            continue
        try:
            if isinstance(d, bool):
                o[k] = v in (True, "true", "1", 1)
            elif isinstance(d, float):
                o[k] = float(v)
            else:
                o[k] = str(v)
        except (TypeError, ValueError):
            pass
    if o["rej"] not in SIRIL_REJECTIONS:
        o["rej"], o["lo"], o["hi"] = "w", 3.0, 3.0
    if o["norm"] not in SIRIL_NORMS:
        o["norm"] = "addscale"
    if o["weight"] not in SIRIL_WEIGHTS:
        o["weight"] = "noise"
    if o["framing"] not in SIRIL_FRAMINGS:
        o["framing"] = "ref"
    if o["bits"] not in ("auto", "32", "16"):
        o["bits"] = "auto"
    return o


def save_siril_stack_options(o):
    st = settings()
    for k in SIRIL_STACK_DEFAULTS:
        st.setValue(f"siril/{k}", o[k])


def siril_stack_summary(o):
    """Résumé des réglages, en une phrase."""
    rej = SIRIL_REJECTIONS[o["rej"]][0]
    if o["rej"] != "n":
        rej += f" ({fr(o['lo'], 2)} / {fr(o['hi'], 2)})"
    parts = [rej, "normalisation " + SIRIL_NORMS[o["norm"]].lower(),
             "pondération : " + SIRIL_WEIGHTS[o["weight"]].split(" (")[0].lower()]
    if o["drizzle"]:
        parts.append(f"drizzle × {fr(o['scale'], 1)}, pixfrac {fr(o['pixfrac'], 2)}")
    else:
        parts.append("sans drizzle")
    if o["framing"] != "ref" and not o["drizzle"]:
        parts.append("cadrage : " + SIRIL_FRAMINGS[o["framing"]].lower())
    return ", ".join(parts)


def siril_calibrates(types, cfa):
    """Le script Siril calibre-t-il les brutes (fichiers pp_light écrits) ?"""
    return cfa or bool({"dark", "bias", "flat"} & set(types))


def siril_disk_need(n_lights, shape, cfa, types, n_flats=0, bits=32, opts=None):
    """Place disque (octets) que le script Siril écrira dans le dossier
    process : brutes calibrées (pp_light, en couleur après dématriçage),
    brutes alignées (r_…), flats calibrés et résultat. Les conversions de
    FITS sont des liens symboliques et ne comptent pas. shape : (l, h)."""
    o = opts or SIRIL_STACK_DEFAULTS
    w, h = shape
    px = float(w) * float(h)
    b = bits // 8
    ch = 3 if cfa else 1
    drz = bool(o.get("drizzle"))
    need = 0.0
    if siril_calibrates(types, cfa):
        need += n_lights * px * (1 if (drz and cfa) else ch) * b   # pp_light
    if drz:                                       # images agrandies, et leurs poids
        need += n_lights * px * ch * b * float(o.get("scale", 1.0)) ** 2 * 1.4
    else:
        need += n_lights * px * ch * b                    # r_ (alignement)
    if "flat" in types and ({"bias", "darkflat"} & set(types)):
        need += n_flats * px * b                          # pp_flat
    need += px * ch * 4 * 2                               # masters et résultat
    return need * 1.05


def siril_script(types, cfa, version=None, bits=32, opts=None):
    """Script de prétraitement Siril adapté aux calibrations disponibles.
    types : ensemble des types présents ; cfa : capteur couleur ;
    version : version de Siril installée (tuple), ou None (syntaxe 1.4).

    Empilement des brutes : moyenne avec rejet Winsorized Sigma Clipping
    (3 σ / 3 σ), normalisation additive avec mise à l'échelle, pondération
    par le bruit de fond, sans drizzle. L'option de pondération a changé de
    nom : -weight_from_noise jusqu'à Siril 1.2, -weight=noise ensuite.
    bits : 16 pour écrire les images intermédiaires en 16 bits quand la place
    manque (deux fois moins de disque) ; le résultat reste en 32 bits."""
    has = types.__contains__
    old = version is not None and tuple(version[:2]) < (1, 3)
    o = dict(SIRIL_STACK_DEFAULTS, **(opts or {}))
    drz = bool(o["drizzle"])
    # Siril 1.4 n'exécute rien si le script contient des caractères non
    # ASCII (accents) : tout le texte reste en ASCII, comme les scripts
    # officiels.
    L = ["############################################",
         f"# Script de pretraitement genere par AstroCheck {APP_VERSION}",
         "# Lancer dans Siril avec ce dossier comme",
         "# repertoire de travail (voir la notice).",
         "############################################",
         "",
         "requires 1.2.0 1.3.0" if old else "requires 1.3.0",
         ""]
    if bits == 16:
        L += ["# Images intermediaires en 16 bits : deux fois moins de place",
              "# disque (le resultat final reste en 32 bits)",
              "set16bits", ""]
    if has("bias"):
        L += ["# Offset maitre", "cd biases", "convert bias -out=../process",
              "cd ../process", "stack bias rej 3 3 -nonorm", "cd ..", ""]
    if has("darkflat") and has("flat"):
        L += ["# Dark de flat maitre", "cd darkflats",
              "convert darkflat -out=../process", "cd ../process",
              "stack darkflat rej 3 3 -nonorm", "cd ..", ""]
    if has("flat"):
        L += ["# Flat maitre", "cd flats", "convert flat -out=../process",
              "cd ../process"]
        if has("darkflat"):
            L += ["calibrate flat -bias=darkflat_stacked",
                  "stack pp_flat rej 3 3 -norm=mul"]
        elif has("bias"):
            L += ["calibrate flat -bias=bias_stacked",
                  "stack pp_flat rej 3 3 -norm=mul"]
        else:
            L += ["stack flat rej 3 3 -norm=mul -out=pp_flat_stacked"]
        L += ["cd ..", ""]
    if has("dark"):
        L += ["# Dark maitre", "cd darks", "convert dark -out=../process",
              "cd ../process", "stack dark rej 3 3 -nonorm", "cd ..", ""]

    opts = []
    if has("dark"):
        opts += ["-dark=dark_stacked", "-cc=dark"]
    elif has("bias"):
        opts.append("-bias=bias_stacked")
    if has("flat"):
        opts.append("-flat=pp_flat_stacked")
    if cfa and drz:                   # drizzle bayer : les brutes restent en matrice
        if opts:
            opts += ["-cfa", "-equalize_cfa"]
    elif cfa:
        opts += ["-cfa", "-equalize_cfa", "-debayer"] if opts else ["-debayer"]
    L += ["# Brutes : calibration", "cd lights",
          "convert light -out=../process", "cd ../process"]
    if opts:
        L += ["calibrate light " + " ".join(opts)]
        seq = "pp_light"
    else:
        seq = "light"
    if drz:
        reg = [f"register {seq} -drizzle -scale={o['scale']:g} -pixfrac={o['pixfrac']:g} "
               "-kernel=square" + (" -flat=pp_flat_stacked" if has("flat") else "")]
    elif o["framing"] != "ref":
        reg = [f"register {seq} -2pass", f"seqapplyreg {seq} -framing={o['framing']}"]
    else:
        reg = [f"register {seq}"]
    rej = "rej n" if o["rej"] == "n" else f"rej {o['rej']} {o['lo']:g} {o['hi']:g}"
    norm = "-nonorm" if o["norm"] == "none" else f"-norm={o['norm']} -output_norm"
    if o["weight"] == "none":
        weight = ""
    else:
        weight = f" -weight_from_{o['weight']}" if old else f" -weight={o['weight']}"
    rgb = " -rgb_equal" if (cfa and o["rgb_equal"]) else ""
    L += ["",
          "# Alignement : la reference est la premiere image",
          "# (light_00001 si vous avez numerote a l'export)"]
    L += reg
    L += ["",
          "# Empilement : " + siril_stack_summary(o).replace("×", "x")]
    L += (["set32bits"] if bits == 16 else [])
    L += [f"stack r_{seq} {rej} {norm}{weight}{rgb} -out=resultat",
          "",
          "load resultat",
          "mirrorx -bottomup",
          "save ../resultat_$STACKCNT:%d$x$EXPTIME:%d$s",
          "cd ..",
          "close",
          ""]
    text = "\n".join(L)
    # garde-fou : aucun caractère non ASCII ne doit subsister
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore")
    return text.decode("ascii")


# ----------------------------------------------------------------------------
# Rotation de champ et zone utile après empilement
# ----------------------------------------------------------------------------

MATCH_STARS = 60              # étoiles les plus brillantes comparées


def _pairs(xy):
    """Distances et angles (modulo 180°) de toutes les paires d'étoiles."""
    n = len(xy)
    i, j = np.triu_indices(n, 1)
    d = xy[j] - xy[i]
    dist = np.hypot(d[:, 0], d[:, 1])
    ang = np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 180.0
    return dist, ang


def _rot(xy, deg):
    a = np.radians(deg)
    c, s = np.cos(a), np.sin(a)
    return xy @ np.array([[c, s], [-s, c]])


def match_transform(ref_xy, img_xy, tol=1.5, n_ref=MATCH_STARS, n_img=MATCH_STARS):
    """Rotation et décalage qui amènent les étoiles de l'image sur celles de
    la référence : p_ref = R(angle) · p_img + (dx, dy).
    Renvoie {"angle", "dx", "dy", "n"} ou None si le motif n'est pas trouvé.
    Indépendant du sens de rotation et du décalage, robuste aux étoiles
    manquantes ou en plus."""
    ref = np.asarray(ref_xy, dtype=np.float64)[:n_ref]
    img = np.asarray(img_xy, dtype=np.float64)[:n_img]
    if len(ref) < 6 or len(img) < 6:
        return None
    dr, ar = _pairs(ref)
    di, ai = _pairs(img)
    # paires de longueur égale (la rotation conserve les distances)
    keep_r = dr > 20 * tol
    dr, ar = dr[keep_r], ar[keep_r]
    order = np.argsort(dr)
    dr, ar = dr[order], ar[order]
    lo = np.searchsorted(dr, di - tol)
    hi = np.searchsorted(dr, di + tol)
    diffs = []
    for k in np.nonzero(hi > lo)[0]:
        diffs.append((ar[lo[k]:hi[k]] - ai[k]) % 180.0)
    if not diffs:
        return None
    diffs = np.concatenate(diffs)
    hist, edges = np.histogram(diffs, bins=360, range=(0, 180))
    hist = hist + np.roll(hist, 1) + np.roll(hist, -1)      # lissage circulaire
    peak = int(np.argmax(hist))
    centre = (edges[peak] + edges[peak + 1]) / 2.0
    # moyenne circulaire (sur 180°) des valeurs proches du pic
    near = ((diffs - centre + 90.0) % 180.0 - 90.0)
    near = diffs[np.abs(near) < 1.0]
    dbl = np.radians(2.0 * near)
    phi0 = (np.degrees(np.arctan2(np.sin(dbl).mean(), np.cos(dbl).mean()))
            / 2.0) % 180.0

    best = None
    for phi in (phi0, phi0 + 180.0):
        rot = _rot(img, phi)
        vec = (ref[:, None, :] - rot[None, :, :]).reshape(-1, 2)
        # regroupement des décalages candidats
        q = np.round(vec / (4 * tol)).astype(np.int64)
        keys, counts = np.unique(q, axis=0, return_counts=True)
        top = keys[np.argmax(counts)]
        sel = np.all(np.abs(q - top) <= 1, axis=1)
        t = np.median(vec[sel], axis=0)
        score = int(sel.sum())
        if best is None or score > best[0]:
            best = (score, phi, t)
    _score, phi, t = best

    # affinage : moindres carrés sur les étoiles appariées
    for radius in (8 * tol, 4 * tol, 2 * tol, 2 * tol):
        rot = _rot(img, phi) + t
        d = np.hypot(*(ref[:, None, :] - rot[None, :, :]).transpose(2, 0, 1))
        j = np.argmin(d, axis=1)
        ok = d[np.arange(len(ref)), j] < radius
        if ok.sum() < 6:
            return None
        a, b = img[j[ok]], ref[ok]
        ac, bc = a - a.mean(0), b - b.mean(0)
        cross = (ac[:, 0] * bc[:, 1] - ac[:, 1] * bc[:, 0]).sum()
        dot = (ac * bc).sum()
        phi = float(np.degrees(np.arctan2(cross, dot)))
        t = b.mean(0) - _rot(a.mean(0)[None, :], phi)[0]
    angle = (phi + 180.0) % 360.0 - 180.0
    return {"angle": angle, "dx": float(t[0]), "dy": float(t[1]),
            "n": int(ok.sum())}


def find_stars(gray, n=150, k_sigma=5.0):
    """Étoiles d'une image (2D) : positions (x, y) en pixels, les plus nettes d'abord.
    Les maxima étendus (filaments de nébuleuse) sont écartés : une étoile se détache
    nettement de l'anneau qui l'entoure."""
    a = np.asarray(gray, dtype=np.float32)
    h, w = a.shape
    b = 32
    hb, wb = max(1, h // b), max(1, w // b)
    blocks = a[:hb * b, :wb * b].reshape(hb, b, wb, b).transpose(0, 2, 1, 3).reshape(hb, wb, -1)
    bg = np.median(blocks, axis=2)
    bgf = np.repeat(np.repeat(bg, b, 0), b, 1)
    bgf = np.pad(bgf, ((0, h - bgf.shape[0]), (0, w - bgf.shape[1])), mode="edge")
    r = box3(a - bgf)                     # lissage : pixels chauds et bruit ne font plus d'étoiles
    sub = subsample(r)
    sigma = 1.4826 * float(np.median(np.abs(sub - np.median(sub)))) or 1e-6
    R = 4
    c = r[R:h - R, R:w - R]
    m = c > k_sigma * sigma
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx:
                m &= c >= r[R + dy:h - R + dy, R + dx:w - R + dx]
    ys, xs = np.nonzero(m)
    if not len(ys):
        return np.zeros((0, 2))
    ys, xs = ys + R, xs + R
    ring = np.zeros(len(ys), dtype=np.float32)
    for dy, dx in ((-R, 0), (R, 0), (0, -R), (0, R), (-3, -3), (-3, 3), (3, -3), (3, 3)):
        ring += r[ys + dy, xs + dx]
    ring /= 8
    peak = r[ys, xs]
    contrast = peak - ring
    keep = contrast > 0.5 * peak                    # ponctuelle : l'anneau est sombre
    ys, xs, contrast = ys[keep], xs[keep], contrast[keep]
    order = np.argsort(-contrast)                   # les plus brillantes (lissées) d'abord
    out = []
    for i in order:
        y, x = int(ys[i]), int(xs[i])
        win = r[y - 1:y + 2, x - 1:x + 2]
        wsum = float(np.clip(win, 0, None).sum()) or 1.0
        gy, gx = np.mgrid[-1:2, -1:2]
        px = x + float((np.clip(win, 0, None) * gx).sum()) / wsum
        py = y + float((np.clip(win, 0, None) * gy).sum()) / wsum
        if all((px - q[0]) ** 2 + (py - q[1]) ** 2 > 16 for q in out[-200:]):
            out.append((px, py))
        if len(out) >= n:
            break
    return np.array(out, dtype=np.float64).reshape(-1, 2)


def register_crop(final_gray, stack_gray):
    """Où l'image finale (recadrée, retournée ou tournée, à la même échelle) se place
    dans l'empilement. Renvoie (A, T, n) avec  pixel empilement = A · pixel final + T
    (pixels comptés depuis 0, ligne du haut d'abord), ou None."""
    k = max(1, int(np.ceil(stack_gray.shape[1] / 2000.0)))

    def red(a):
        a = np.asarray(a, dtype=np.float32)
        for _ in range(int(np.log2(k))):
            a = bin2(a)
        return a
    kk = 2 ** int(np.log2(k))                     # facteur réel (puissance de 2)
    st = red(stack_gray)
    fi = red(final_gray)
    ref = find_stars(st, 200)
    # même taille : image entière, seulement retournée ou tournée de 180° (cas le plus courant)
    if final_gray.shape == stack_gray.shape:
        many_ref = find_stars(st, 600)
        many = find_stars(fi, 600)
        hb, wb = fi.shape
        found = None
        for fx, fy in ((False, False), (False, True), (True, False), (True, True)):
            q = many.copy()
            if fx:
                q[:, 0] = wb - 1 - q[:, 0]
            if fy:
                q[:, 1] = hb - 1 - q[:, 1]
            if not len(q) or not len(many_ref):
                continue
            d = np.hypot(*(q[:, None, :] - many_ref[None, :, :]).transpose(2, 0, 1)).min(axis=1)
            n = int((d < 1.5).sum())
            if found is None or n > found[0]:
                found = (n, fx, fy)
        if found and found[0] >= max(8, 0.2 * min(len(many), len(many_ref))):
            _n, fx, fy = found
            H, W = final_gray.shape
            A = np.array([[-1.0 if fx else 1.0, 0.0], [0.0, -1.0 if fy else 1.0]])
            T = np.array([W - 1.0 if fx else 0.0, H - 1.0 if fy else 0.0])
            return A, T, found[0]
    best = None
    for flip in (False, True):
        img = fi[::-1] if flip else fi
        stars = find_stars(img, 150)
        tr = match_transform(ref, stars, tol=1.5, n_ref=200, n_img=150)
        if tr and (best is None or tr["n"] > best[1]["n"]):
            best = (flip, tr)
    if not best or best[1]["n"] < 8:
        return None
    flip, tr = best
    hb = fi.shape[0]

    def to_stack(p):                               # pixel final pleine résolution → empilement
        q = (np.asarray(p, float) + 0.5) / kk - 0.5           # réduit
        if flip:
            q = np.array([q[0], hb - 1 - q[1]])
        q = _rot(q[None, :], tr["angle"])[0] + (tr["dx"], tr["dy"])
        return (q + 0.5) * kk - 0.5
    T = to_stack((0.0, 0.0))
    A = np.column_stack([to_stack((1.0, 0.0)) - T, to_stack((0.0, 1.0)) - T])
    return A, T, best[1]["n"]


def transfer_wcs(w, A, T):
    """Solution de l'empilement → solution de l'image finale, avec
    pixel empilement = A · pixel final + T (pixels depuis 0 ; FITS = pixel + 1)."""
    A = np.asarray(A, float)
    crpix = np.asarray(w["crpix"], float)
    new_crpix = np.linalg.solve(A, crpix - 1.0 - np.asarray(T, float)) + 1.0
    return {"crval": tuple(w["crval"]), "crpix": tuple(new_crpix),
            "cd": np.asarray(w["cd"], float) @ A}


def frame_polygon(w, h, tr=None):
    """Contour d'une image (w × h) placé dans le repère de la référence."""
    pts = np.array([[0, 0], [w, 0], [w, h], [0, h]], dtype=np.float64)
    if tr:
        pts = _rot(pts, tr["angle"]) + [tr["dx"], tr["dy"]]
    return pts


def clip_convex(poly, clip):
    """Intersection de deux polygones convexes (Sutherland–Hodgman)."""
    def area2(p):
        return np.sum(p[:, 0] * np.roll(p[:, 1], -1)
                      - np.roll(p[:, 0], -1) * p[:, 1])
    if area2(clip) < 0:
        clip = clip[::-1]
    out = [tuple(p) for p in poly]
    for k in range(len(clip)):
        a, b = clip[k], clip[(k + 1) % len(clip)]
        inp, out = out, []
        if not inp:
            break

        def inside(p):
            return (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]) >= -1e-9

        def cut(p, q):
            x1, y1, x2, y2 = p[0], p[1], q[0], q[1]
            x3, y3, x4, y4 = a[0], a[1], b[0], b[1]
            den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
            if abs(den) < 1e-12:
                return q
            u = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
            return (x1 + u * (x2 - x1), y1 + u * (y2 - y1))
        prev = inp[-1]
        for cur in inp:
            if inside(cur):
                if not inside(prev):
                    out.append(cut(prev, cur))
                out.append(cur)
            elif inside(prev):
                out.append(cut(prev, cur))
            prev = cur
    return np.array(out, dtype=np.float64) if out else np.zeros((0, 2))


def polygon_area(p):
    if len(p) < 3:
        return 0.0
    return 0.5 * abs(np.sum(p[:, 0] * np.roll(p[:, 1], -1)
                            - np.roll(p[:, 0], -1) * p[:, 1]))


def largest_rectangle(poly, w, h, grid=480):
    """Plus grand rectangle aux bords droits contenu dans le polygone
    convexe (repère de la référence). Renvoie (x0, y0, x1, y1)."""
    if len(poly) < 3:
        return None
    step = max(w, h) / float(grid)
    nx, ny = int(np.ceil(w / step)), int(np.ceil(h / step))
    xs = (np.arange(nx) + 0.5) * step
    ys = (np.arange(ny) + 0.5) * step
    X, Y = np.meshgrid(xs, ys)
    inside = np.ones_like(X, dtype=bool)
    p = poly if (np.sum(poly[:, 0] * np.roll(poly[:, 1], -1)
                        - np.roll(poly[:, 0], -1) * poly[:, 1]) > 0) \
        else poly[::-1]
    for k in range(len(p)):
        a, b = p[k], p[(k + 1) % len(p)]
        inside &= ((b[0] - a[0]) * (Y - a[1]) - (b[1] - a[1]) * (X - a[0])) >= 0
    # plus grand rectangle dans une matrice binaire (histogrammes)
    heights = np.zeros(nx, dtype=np.int64)
    best = (0, None)
    for r in range(ny):
        heights = np.where(inside[r], heights + 1, 0)
        stack = []
        for c in range(nx + 1):
            hgt = heights[c] if c < nx else 0
            start = c
            while stack and stack[-1][1] >= hgt:
                s0, sh = stack.pop()
                area = sh * (c - s0)
                if area > best[0]:
                    best = (area, (s0, r - sh + 1, c, r + 1))
                start = s0
            stack.append((start, hgt))
    if best[1] is None:
        return None
    c0, r0, c1, r1 = best[1]
    return (c0 * step, r0 * step, min(c1 * step, w), min(r1 * step, h))


def usable_area(w, h, transforms):
    """Zone couverte par toutes les images une fois alignées sur la
    référence. transforms : {source: transformation ou None (référence)}.
    Renvoie (polygone commun, rectangle, fraction de surface)."""
    poly = frame_polygon(w, h)
    for tr in transforms.values():
        if tr:
            poly = clip_convex(poly, frame_polygon(w, h, tr))
            if len(poly) < 3:
                return poly, None, 0.0
    rect = largest_rectangle(poly, w, h)
    return poly, rect, polygon_area(poly) / float(w * h)


def rotation_rates(entries):
    """Vitesse de rotation (°/min) de chaque image, d'après ses voisines
    dans le temps. entries : [(source, date, angle)] triables par date."""
    pts = sorted((e for e in entries if e[1] is not None and e[2] is not None),
                 key=lambda e: e[1])
    rates = {}
    for k, (src, date, ang) in enumerate(pts):
        a, b = pts[max(0, k - 2)], pts[min(len(pts) - 1, k + 2)]
        dt = (b[1] - a[1]).total_seconds() / 60.0
        if dt > 0:
            rates[src] = (b[2] - a[2]) / dt
    return rates


def compose(a, b):
    """Transformation « b puis a » (b : image → intermédiaire,
    a : intermédiaire → référence)."""
    t = _rot(np.array([[b["dx"], b["dy"]]]), a["angle"])[0] + [a["dx"], a["dy"]]
    ang = (a["angle"] + b["angle"] + 180.0) % 360.0 - 180.0
    return {"angle": ang, "dx": float(t[0]), "dy": float(t[1]),
            "n": min(a["n"], b["n"])}


def align_series(stars, order, ref):
    """Transformation de chaque image vers la référence.
    stars : {source: positions des étoiles} ; order : sources dans l'ordre
    de prise de vue. Une image qui ne s'apparie pas directement avec la
    référence (forte rotation) est reliée par ses voisines dans le temps."""
    out = {ref: {"angle": 0.0, "dx": 0.0, "dy": 0.0, "n": len(stars[ref])}}
    order = [s for s in order if s in stars]
    if ref not in order:
        return out
    k0 = order.index(ref)
    for direction in (+1, -1):
        prev = ref
        k = k0 + direction
        while 0 <= k < len(order):
            src = order[k]
            tr = match_transform(stars[ref], stars[src])
            if tr is None and prev in out:
                step = match_transform(stars[prev], stars[src])
                if step is not None:
                    tr = compose(out[prev], step)
            if tr is not None:
                out[src] = tr
                prev = src
            k += direction
    return out


# ----------------------------------------------------------------------------
# Aperçu d'empilement rapide (réduit, aligné sur les étoiles, sigma-clipping)
# ----------------------------------------------------------------------------

QS_MAX_W = 1100      # largeur maximale de l'aperçu (pixels)
QS_MAX_N = 40        # nombre maximal d'images empilées (réparties dans la série)


def qs_prepare(data, header):
    """Image réduite (float32, H×W×C) et facteur d'échelle vers le fichier :
    super-pixel pour une image bayer, puis binning 2×2 jusqu'à QS_MAX_W."""
    bayer = str(header.get("BAYERPAT", "") or "").strip().upper()
    scale = 1
    if data.ndim == 2 and bayer in BAYER_PATTERNS:
        img, scale = debayer_superpixel(data.astype(np.float32), bayer), 2
    elif data.ndim == 2:
        img = data.astype(np.float32)[..., None]
    else:
        img = data.astype(np.float32)
    while img.shape[1] > QS_MAX_W:
        img = np.dstack([bin2(img[..., c]) for c in range(img.shape[2])])
        scale *= 2
    return np.ascontiguousarray(img), scale


def qs_warp(img, tr, scale, shape):
    """Rééchantillonne img (repère de son fichier, réduit d'un facteur scale)
    dans le repère réduit de la référence, par interpolation bilinéaire.
    tr : p_ref = R(angle) · p_img + (dx, dy), en pixels des fichiers.
    Les pixels hors de l'image valent NaN."""
    h, w = shape
    v, u = np.mgrid[0:h, 0:w].astype(np.float64)
    X, Y = (u + 0.5) * scale - 0.5, (v + 0.5) * scale - 0.5
    if tr:
        a = np.radians(tr["angle"])
        c, s_ = np.cos(a), np.sin(a)
        X, Y = X - tr["dx"], Y - tr["dy"]
        X, Y = X * c + Y * s_, -X * s_ + Y * c      # rotation de −angle
    x, y = (X + 0.5) / scale - 0.5, (Y + 0.5) / scale - 0.5
    hi, wi = img.shape[:2]
    ok = (x >= 0) & (y >= 0) & (x <= wi - 1) & (y <= hi - 1)
    x0 = np.clip(np.floor(x).astype(np.int64), 0, wi - 2)
    y0 = np.clip(np.floor(y).astype(np.int64), 0, hi - 2)
    fx, fy = (x - x0)[..., None], (y - y0)[..., None]
    out = (img[y0, x0] * (1 - fx) * (1 - fy) + img[y0, x0 + 1] * fx * (1 - fy)
           + img[y0 + 1, x0] * (1 - fx) * fy + img[y0 + 1, x0 + 1] * fx * fy)
    out[~ok] = np.nan
    return out.astype(np.float32)


def qs_combine(cube, kappa=3.0):
    """Moyenne avec rejet des pixels aberrants (sigma-clipping par rapport à
    la médiane), par bandes de lignes pour limiter la mémoire.
    cube : N×H×W×C (float16 ou float32, NaN hors champ).
    Renvoie (image, nombre d'images par pixel, nombre de pixels rejetés)."""
    import warnings
    n, h, w, c = cube.shape
    out = np.zeros((h, w, c), dtype=np.float32)
    count = np.zeros((h, w), dtype=np.int16)
    rejected = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for r0 in range(0, h, 48):
            blk = cube[:, r0:r0 + 48].astype(np.float32)
            med = np.nanmedian(blk, axis=0)
            if n >= 4:
                mad = np.nanmedian(np.abs(blk - med), axis=0) * 1.4826
                bad = np.abs(blk - med) > kappa * mad + 1e-6
                rejected += int(np.count_nonzero(bad & ~np.isnan(blk)))
                blk[bad] = np.nan
            out[r0:r0 + 48] = np.nan_to_num(np.nanmean(blk, axis=0))
            count[r0:r0 + 48] = np.sum(~np.isnan(blk[..., 0]), axis=0)
    return out, count, rejected


def qs_noise(img):
    """Bruit de fond robuste (MAD des différences entre pixels voisins)."""
    mono = img.mean(axis=2) if img.ndim == 3 else img
    d = (mono[:, 1:] - mono[:, :-1])[::2, ::2]
    d = d[np.isfinite(d)]
    if not d.size:
        return None
    return float(np.median(np.abs(d - np.median(d)))) * 1.4826 / np.sqrt(2.0)


def quick_stack(items, ref, progress=None):
    """Empile rapidement les images. items : [(source, transformation)] ;
    ref : source de référence (repère de sortie). Renvoie un dict avec
    l'image empilée, l'image de référence seule et des statistiques."""
    if not items:
        raise ValueError("aucune image à empiler")
    if len(items) > QS_MAX_N:                  # images réparties dans la série
        idx = np.linspace(0, len(items) - 1, QS_MAX_N).round().astype(int)
        items = [items[i] for i in sorted(set(idx))]
    rdata, rheader, _ = read_source(ref)
    rimg, scale = qs_prepare(rdata, rheader)
    shape = rimg.shape[:2]
    cube = np.empty((len(items),) + rimg.shape, dtype=np.float16)
    level = np.nanmedian(rimg.reshape(-1, rimg.shape[2]), axis=0)
    for i, (src, tr) in enumerate(items):
        if progress and not progress(i, src):
            raise Cancelled()
        data, header, _ = read_source(src)
        img, sc = qs_prepare(data, header)
        if img.shape[2] != rimg.shape[2]:
            raise ValueError(f"{src_name(src)} : couleur différente de la référence")
        warped = qs_warp(img, None if src == ref else tr, sc, shape)
        # même niveau de fond que la référence (le ciel change pendant la nuit)
        med = np.nanmedian(warped.reshape(-1, warped.shape[2]), axis=0)
        cube[i] = warped - med + level
    stack, count, rejected = qs_combine(cube)
    # rognage : zone couverte par au moins 90 % des images
    full = count >= max(1, int(0.9 * len(items)))
    rows, cols = np.nonzero(full.any(axis=1))[0], np.nonzero(full.any(axis=0))[0]
    crop = (slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1)) \
        if len(rows) and len(cols) else (slice(None), slice(None))
    stack, single = stack[crop], rimg[crop]
    # bruit d'une image seule après rééchantillonnage (l'interpolation lisse
    # un peu le bruit : on compare à des images traitées comme l'empilement)
    picks = [i for i, (src, _t) in enumerate(items) if src != ref][:6] or [0]
    n1 = _median([qs_noise(cube[i][crop].astype(np.float32)) for i in picks])
    ns = qs_noise(stack)
    return {"stack": stack, "single": single, "n": len(items), "scale": scale,
            "noise_single": n1, "noise_stack": ns,
            "gain": (n1 / ns) if n1 and ns else None,
            "rejected": rejected / float(stack.size * len(items)) if stack.size else 0.0,
            "exposure": None, "header": rheader}


# ----------------------------------------------------------------------------
# Empilement complet en pleine résolution, avec drizzle
# ----------------------------------------------------------------------------
#
# Chaque pixel d'une brute est une « goutte » carrée (taille pixfrac) posée,
# après alignement sur la référence, sur une grille de sortie plus fine
# (échelle s). Sa valeur est répartie sur les pixels de sortie qu'elle
# recouvre, au prorata de la surface. Avec une matrice de Bayer, chaque
# pixel ne nourrit que sa propre couleur (drizzle bayer) : pas de
# débayérisation, donc pas d'interpolation des couleurs.
# Les rotations restent petites d'une image à l'autre : la goutte tournée est
# remplacée par un carré droit de même surface (noyau « turbo » de Drizzle).

DZ_SCALES = (1.0, 1.5, 2.0, 3.0)
DZ_TILE = 384           # côté des tuiles d'entrée traitées d'un coup (pixels)
DZ_MIN_REJECT = 5       # rejet des pixels aberrants à partir de 5 brutes


def cfa_channels(pattern):
    """Canal (0 R, 1 V, 2 B) de chaque position de la matrice 2 × 2."""
    idx = {"R": 0, "G": 1, "B": 2}
    return np.array([[idx[pattern[0]], idx[pattern[1]]],
                     [idx[pattern[2]], idx[pattern[3]]]], dtype=np.int64)


def cfa_map(chan, shape):
    """Carte du canal de chaque pixel d'une image bayer."""
    h, w = shape
    return np.tile(chan, ((h + 1) // 2, (w + 1) // 2))[:h, :w]


def master_frame(srcs, shape, sub=None, tick=None, kappa=3.0):
    """Image maîtresse de calibration : moyenne avec rejet des pixels aberrants
    (deux lectures, sans garder toutes les images en mémoire). sub : image
    retirée à chacune (offset, dark de flat). Les images d'une autre taille
    sont ignorées. Renvoie (image float32 ou None, nombre d'images)."""
    s1 = np.zeros(shape, np.float64)
    s2 = np.zeros(shape, np.float64)
    good = []
    for src in srcs:
        if tick:
            tick(src)
        d = read_source(src)[0]
        if d.shape != tuple(shape):
            continue
        d = d.astype(np.float64)
        if sub is not None:
            d -= sub
        s1 += d
        s2 += d * d
        good.append(src)
    n = len(good)
    if not n:
        return None, 0
    mean = s1 / n
    if n < DZ_MIN_REJECT:
        return mean.astype(np.float32), n
    sig = np.sqrt(np.maximum(s2 / n - mean * mean, 0.0))
    del s1, s2
    acc = np.zeros(shape, np.float64)
    cnt = np.zeros(shape, np.float32)
    for src in good:
        if tick:
            tick(src)
        d = read_source(src)[0].astype(np.float64)
        if sub is not None:
            d -= sub
        ok = np.abs(d - mean) <= kappa * sig + 1e-6
        acc += np.where(ok, d, 0.0)
        cnt += ok
    out = np.where(cnt > 0, acc / np.maximum(cnt, 1), mean)
    return out.astype(np.float32), n


def calibration_reads(groups, light_exp):
    """Nombre de lectures de fichiers que demandera build_calibration."""
    def reads(n):
        return 2 * n if n >= DZ_MIN_REJECT else n
    darks = dz_matching_darks(groups.get("dark", []), light_exp)
    return sum(reads(len(groups.get(k, []))) for k in ("bias", "darkflat", "flat")) \
        + reads(len(darks))


def dz_matching_darks(darks, light_exp, tol=0.10):
    """Darks de même pose que les brutes (à 10 % près ; pose inconnue : gardés).
    darks : [(source, pose ou None)]."""
    if not light_exp:
        return list(darks)
    return [(s, e) for s, e in darks
            if not e or abs(e - light_exp) <= tol * light_exp]


def build_calibration(groups, shape, bayer, light_exp, tick=None):
    """Masters de calibration à partir des fichiers de la liste.
    groups : {"dark"|"flat"|"bias"|"darkflat": [(source, pose)]}.
    Renvoie {"dark": image à retirer ou None, "flat": flat normalisé ou None,
    "notes": [phrases]}."""
    notes = []
    srcs = lambda key: [s for s, _e in groups.get(key, [])]
    bias, nb = master_frame(srcs("bias"), shape, tick=tick) if groups.get("bias") else (None, 0)
    if nb:
        notes.append(f"offset maître : {nb} offset(s)")
    darks = dz_matching_darks(groups.get("dark", []), light_exp)
    dark, nd = (master_frame([s for s, _e in darks], shape, tick=tick)
                if darks else (None, 0))
    if nd:
        notes.append(f"dark maître : {nd} dark(s)")
    elif groups.get("dark"):
        notes.append("darks ignorés : pose différente de celle des brutes"
                     + (", offset retiré à la place" if bias is not None else ""))
    flat = None
    if groups.get("flat"):
        sub, ndf = (master_frame(srcs("darkflat"), shape, tick=tick)
                    if groups.get("darkflat") else (None, 0))
        if ndf:
            notes.append(f"dark de flat maître : {ndf} image(s)")
        elif bias is not None:
            sub = bias
        flat, nf = master_frame(srcs("flat"), shape, sub=sub, tick=tick)
        if flat is not None:
            # normalisation par canal de la matrice : les couleurs des brutes
            # ne changent pas, seul le vignetage et les poussières sont corrigés
            if bayer in BAYER_PATTERNS:
                for dy in (0, 1):
                    for dx in (0, 1):
                        q = flat[dy::2, dx::2]
                        med = float(np.median(subsample(q)))
                        q /= med if med > 0 else 1.0
            else:
                med = float(np.median(subsample(flat)))
                flat /= med if med > 0 else 1.0
            np.clip(flat, 0.05, None, out=flat)
            notes.append(f"flat maître : {nf} flat(s)")
        else:
            notes.append("flats ignorés : taille différente de celle des brutes")
    return {"dark": dark if dark is not None else bias, "flat": flat, "notes": notes}


def calibrate(data, calib):
    """Retire le dark (ou l'offset) et divise par le flat, si de même taille."""
    if not calib or data.ndim != 2:
        return data
    d = calib.get("dark")
    if d is not None and d.shape == data.shape:
        data = data - d
    f = calib.get("flat")
    if f is not None and f.shape == data.shape:
        data = data / f
    return data


def drizzle_frame(img, chan, tr, s, pixfrac, acc, wacc, acc2=None, ref=None,
                  fw=1.0, pitch=1, kappa=3.0, poll=None):
    """Dépose une brute sur la grille de sortie.

    img : H×W (mono ou bayer) ou H×W×C, fond déjà retiré ;
    chan : carte H×W des canaux d'une image bayer, ou None ;
    tr : p_ref = R(angle) · p_img + (dx, dy) en pixels des fichiers (None : référence) ;
    s : échelle de sortie ; pixfrac : côté de la goutte (fraction du pixel) ;
    acc, wacc : sommes Σ w·v et Σ w (Ho×Wo×C, float32) ; acc2 : Σ w·v² (1re passe) ;
    ref : (moyenne, écart-type) de la 1re passe, pour rejeter les valeurs aberrantes ;
    fw : poids de l'image ; pitch : taille d'un pixel de img en pixels du fichier
    (2 après une débayérisation super-pixel).
    Renvoie le nombre de valeurs rejetées."""
    Ho, Wo, C = acc.shape
    H, W = img.shape[:2]
    cin = img.shape[2] if img.ndim == 3 else 1
    if tr:
        a = np.radians(tr["angle"])
        ca, sa, dx, dy = np.cos(a), np.sin(a), tr["dx"], tr["dy"]
    else:
        ca, sa, dx, dy = 1.0, 0.0, 0.0, 0.0
    half = 0.5 * pixfrac * s * pitch
    K = int(np.ceil(2.0 * half)) + 1
    off = (pitch - 1) / 2.0

    def tile(r0, c0):
        r1, c1 = min(H, r0 + DZ_TILE), min(W, c0 + DZ_TILE)
        nrej = 0
        yy, xx = np.mgrid[r0:r1, c0:c1]
        fx, fy = xx * float(pitch) + off, yy * float(pitch) + off
        u = ((fx * ca - fy * sa + dx) + 0.5) * s
        v = ((fx * sa + fy * ca + dy) + 0.5) * s
        if (u.max() + half < 0 or u.min() - half > Wo
                or v.max() + half < 0 or v.min() - half > Ho):
            return None
        u, v = u.ravel(), v.ravel()
        vals = img[r0:r1, c0:c1].reshape(-1, cin).astype(np.float32)   # copie
        if chan is not None:
            chs = chan[r0:r1, c0:c1].ravel()
            plane = [chs]                       # un canal par pixel
        else:
            plane = [np.full(u.shape, c, np.int64) for c in range(cin)]
        if ref is not None:                    # 2e passe : rejet
            iu = np.floor(u).astype(np.int64)
            iv = np.floor(v).astype(np.int64)
            ins = (iu >= 0) & (iu < Wo) & (iv >= 0) & (iv < Ho)
            iu, iv = np.clip(iu, 0, Wo - 1), np.clip(iv, 0, Ho - 1)
            for k, ch in enumerate(plane):
                cs = ch if ref[0].shape[2] > 1 else 0
                m, sd = ref[0][iv, iu, cs], ref[1][iv, iu, cs]
                with np.errstate(invalid="ignore"):
                    bad = ins & (np.abs(vals[:, k] - m) > kappa * sd)
                nrej += int(np.count_nonzero(bad))
                vals[bad, k] = np.nan
        x0, y0 = u - half, v - half
        ix0 = np.floor(x0).astype(np.int64)
        iy0 = np.floor(y0).astype(np.int64)
        bx0, bx1 = max(0, int(ix0.min())), min(Wo, int(ix0.max()) + K)
        by0, by1 = max(0, int(iy0.min())), min(Ho, int(iy0.max()) + K)
        if bx1 <= bx0 or by1 <= by0:
            return None
        bw, bh = bx1 - bx0, by1 - by0
        size = bh * bw * C
        # recouvrement de la goutte avec chaque colonne et chaque ligne
        # touchées ; hors de la zone de sortie : poids nul
        cols_, rows_ = [], []
        for k in range(K):
            ix = ix0 + k
            ox = np.minimum(x0 + 2 * half, ix + 1) - np.maximum(x0, ix)
            ox[(ox < 0) | (ix < bx0) | (ix >= bx1)] = 0.0
            cols_.append((np.clip(ix - bx0, 0, bw - 1), ox))
            iy = iy0 + k
            oy = np.minimum(y0 + 2 * half, iy + 1) - np.maximum(y0, iy)
            oy[(oy < 0) | (iy < by0) | (iy >= by1)] = 0.0
            rows_.append((np.clip(iy - by0, 0, bh - 1) * bw, oy * fw))
        cx = np.stack([c for c, _w in cols_])                    # K × P
        wx = np.stack([w for _c, w in cols_])
        ry = np.stack([r for r, _w in rows_])
        wy = np.stack([w for _r, w in rows_])
        loc = (ry[:, None, :] + cx[None, :, :]).reshape(-1, len(u)) * C   # K² × P
        wgt = (wy[:, None, :] * wx[None, :, :]).reshape(-1, len(u))
        la = lw = l2 = None
        for k, ch in enumerate(plane):
            vv = vals[:, k]
            good = np.isfinite(vv)
            vv = np.where(good, vv, 0.0)
            idx = (loc + ch[None, :]).ravel()
            w = (wgt * good[None, :]).ravel()
            wv = w * np.broadcast_to(vv[None, :], wgt.shape).ravel()
            b_w = np.bincount(idx, w, minlength=size)
            b_a = np.bincount(idx, wv, minlength=size)
            la = b_a if la is None else la + b_a
            lw = b_w if lw is None else lw + b_w
            if acc2 is not None:
                b_2 = np.bincount(idx, wv * np.broadcast_to(vv[None, :], wgt.shape).ravel(),
                                  minlength=size)
                l2 = b_2 if l2 is None else l2 + b_2
        return by0, bx0, bh, bw, la, lw, l2, nrej

    tiles = [(r0, c0) for r0 in range(0, H, DZ_TILE) for c0 in range(0, W, DZ_TILE)]
    rejected = 0

    def add(res):
        nonlocal rejected
        if res is None:
            return
        by0, bx0, bh, bw, la, lw, l2, nrej = res
        rejected += nrej
        if la is None:
            return
        sl = (slice(by0, by0 + bh), slice(bx0, bx0 + bw))
        acc[sl] += la.reshape(bh, bw, C).astype(np.float32)
        wacc[sl] += lw.reshape(bh, bw, C).astype(np.float32)
        if acc2 is not None:
            acc2[sl] += l2.reshape(bh, bw, C).astype(np.float32)

    # tuiles calculées en parallèle (numpy libère le verrou de Python),
    # additionnées dans l'ordre par ce fil, quelques-unes en attente au plus
    workers = dz_workers()
    if workers <= 1:
        for t in tiles:
            add(tile(*t))
            if poll:
                poll()
        return rejected
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=workers) as ex:
        pending = []
        for t in tiles:
            pending.append(ex.submit(tile, *t))
            if len(pending) >= 2 * workers:
                add(pending.pop(0).result())
                if poll:
                    poll()
        for f in pending:
            add(f.result())
            if poll:
                poll()
    return rejected


def dz_workers():
    """Fils de calcul du drizzle : les cœurs du processeur, 8 au plus."""
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        n = os.cpu_count() or 1
    return max(1, min(8, n))


def fill_holes(img, have, passes=8):
    """Comble les pixels sans donnée (have faux) par la moyenne de leurs voisins
    qui en ont, de proche en proche. img, have : 2D. Renvoie le nombre comblé."""
    filled = 0
    have = have.copy()
    for _ in range(passes):
        if have.all():
            break
        m = have.astype(np.float32)
        num, den = box3(np.where(have, img, 0.0).astype(np.float32)), box3(m)
        new = (~have) & (den > 0)
        if not new.any():
            break
        img[new] = num[new] / den[new]
        have |= new
        filled += int(np.count_nonzero(new))
    return filled


def channel_levels(img, chan):
    """Niveau du fond (médiane) de chaque canal : 3 pour une image bayer ou
    couleur, 1 pour une image mono."""
    if chan is not None:
        out = np.zeros(3, np.float32)
        for c in range(3):
            q = [img[dy::2, dx::2] for dy in (0, 1) for dx in (0, 1)
                 if chan[dy, dx] == c]
            out[c] = float(np.median(np.concatenate([subsample(x).ravel() for x in q])))
        return out
    if img.ndim == 3:
        return np.array([float(np.median(subsample(img[..., c])))
                         for c in range(img.shape[2])], np.float32)
    return np.array([float(np.median(subsample(img)))], np.float32)


def remove_levels(img, chan, lev):
    if chan is not None:
        return img - lev[chan]
    return img - (lev if img.ndim == 3 else lev[0])


def dz_noise(img, bayer):
    """Bruit de fond d'une brute (sur l'image super-pixel si bayer)."""
    if img.ndim == 2 and bayer in BAYER_PATTERNS:
        img = debayer_superpixel(img, bayer)
    return qs_noise(img)


def dz_memory(shape, color, scale, reject):
    """Mémoire approximative (octets) d'un empilement drizzle."""
    h, w = shape
    n = int(round(h * scale)) * int(round(w * scale)) * (3 if color else 1) * 4
    return n * ((3 if reject else 2) + 2) + 600_000_000


def available_memory():
    """Mémoire disponible (octets) sous Linux, sinon None."""
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except OSError:
        pass
    return None


def drizzle_stack(items, ref, opts, calib=None, tick=None, poll=None):
    """Empilement pleine résolution avec drizzle.
    items : [(source, transformation)] ; ref : source de référence (grille de
    sortie) ; opts : {"scale", "pixfrac", "superpixel", "reject", "kappa",
    "weight"} ; calib : résultat de build_calibration ou None ;
    tick(src) avant chaque lecture de fichier, poll() pendant les calculs.
    Renvoie un dict compatible avec la fenêtre d'aperçu d'empilement."""
    if not items:
        raise ValueError("aucune image à empiler")
    s, pixfrac = float(opts.get("scale", 2.0)), float(opts.get("pixfrac", 1.0))
    kappa = float(opts.get("kappa", 3.0))
    reject = bool(opts.get("reject", True)) and len(items) >= DZ_MIN_REJECT
    rdata, rheader, _ = read_source(ref)
    H, W = rdata.shape[:2]
    bayer = str(rheader.get("BAYERPAT", "") or "").strip().upper()
    is_cfa = rdata.ndim == 2 and bayer in BAYER_PATTERNS
    superpixel = is_cfa and bool(opts.get("superpixel"))
    C = 3 if (is_cfa or rdata.ndim == 3) else 1
    Ho, Wo = int(round(H * s)), int(round(W * s))
    chan_full = cfa_map(cfa_channels(bayer), (H, W)) if is_cfa else None

    def prepare(data, header):
        """Brute calibrée, sans fond, et ses paramètres de dépôt."""
        if data.shape[:2] != (H, W) or (data.ndim == 3) != (rdata.ndim == 3):
            raise ValueError("taille ou couleur différente de la référence")
        data = calibrate(data.astype(np.float32), calib)
        noise = dz_noise(data, bayer if is_cfa else "")
        if superpixel:
            img, chan, pitch = debayer_superpixel(data, bayer), None, 2
        else:
            img, chan, pitch = data, chan_full, 1
        lev = channel_levels(img, chan)
        return remove_levels(img, chan, lev).astype(np.float32), chan, pitch, lev, noise

    _i, _c, _p, ref_lev, ref_noise = prepare(rdata, rheader)
    del _i
    acc = np.zeros((Ho, Wo, C), np.float32)
    wacc = np.zeros((Ho, Wo, C), np.float32)
    acc2 = np.zeros((Ho, Wo, C), np.float32) if reject else None
    noises, rejected, samples = {}, 0, 0

    def one_pass(acc2=None, stats=None):
        nonlocal rejected, samples
        for src, tr in items:
            if tick:
                tick(src)
            data, header, _ = read_source(src)
            try:
                img, chan, pitch, _lev, noise = prepare(data, header)
            except ValueError as e:
                raise ValueError(f"{src_name(src)} : {e}") from None
            del data
            noises[src] = noise
            fw = 1.0
            if opts.get("weight", True) and noise and ref_noise:
                fw = float(np.clip((ref_noise / noise) ** 2, 0.05, 20.0))
            r = drizzle_frame(img, chan, None if src == ref else tr, s, pixfrac,
                              acc, wacc, acc2=acc2, ref=stats, fw=fw, pitch=pitch,
                              kappa=kappa, poll=poll)
            if stats is not None:
                rejected += r
                samples += img.size

    one_pass(acc2=acc2)
    if reject:
        # moyenne et écart-type pondérés de chaque pixel de sortie. En bayer,
        # les trois couleurs sont réunies : un pixel rouge ou bleu ne reçoit
        # qu'environ une brute sur quatre, trop peu pour juger seul ; réunies,
        # toutes les brutes comptent, et un simple écart de couleur ne peut
        # dépasser √3 écarts-types, en deçà du seuil de rejet.
        if chan_full is not None and not superpixel:
            acc, acc2, wacc = (a_.sum(axis=2, keepdims=True) for a_ in (acc, acc2, wacc))
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = acc / wacc
            acc2 /= wacc                                  # Σw·v² / Σw
            np.multiply(mean, mean, out=acc)              # acc ← moyenne²
            acc2 -= acc
            np.maximum(acc2, 0.0, out=acc2)
            sigma = np.sqrt(acc2, out=acc2)
        sigma[~np.isfinite(mean)] = np.nan
        acc = np.zeros((Ho, Wo, C), np.float32)
        wacc = np.zeros((Ho, Wo, C), np.float32)
        one_pass(stats=(mean, sigma))
        del mean, sigma
    if poll:
        poll()
    with np.errstate(invalid="ignore", divide="ignore"):
        out = acc / wacc
    del acc
    have = wacc > 0
    # zone couverte par la plupart des brutes
    total = wacc.sum(axis=2)
    pos = total[total > 0]
    thr = 0.5 * float(np.percentile(pos, 90)) if pos.size else 0.0
    full = total >= max(thr, 1e-12)
    rows, cols = np.nonzero(full.any(axis=1))[0], np.nonzero(full.any(axis=0))[0]
    crop = (slice(rows[0], rows[-1] + 1), slice(cols[0], cols[-1] + 1)) \
        if len(rows) and len(cols) else (slice(None), slice(None))
    out, have, full = out[crop], have[crop], full[crop]
    holes = 0
    for c in range(C):
        holes = max(holes, int(np.count_nonzero(full & ~have[..., c])))
        plane = np.nan_to_num(out[..., c])
        fill_holes(plane, have[..., c] | ~full)
        out[..., c] = plane + ref_lev[c]
    out[~full] = 0.0
    out = np.ascontiguousarray(out, dtype=np.float32)
    # la référence seule, agrandie au pixel près sur la même grille, pour comparer
    rimg = calibrate(rdata.astype(np.float32), calib)
    if is_cfa:
        rimg, rp = debayer_superpixel(rimg, bayer), 2
    else:
        rp = 1
    if rimg.ndim == 2:
        rimg = rimg[..., None]
    roff = (rp - 1) / 2.0
    ys = np.arange(Ho)[crop[0]]
    xs = np.arange(Wo)[crop[1]]
    yi = np.clip(np.round(((ys + 0.5) / s - 0.5 - roff) / rp), 0, rimg.shape[0] - 1).astype(np.int64)
    xi = np.clip(np.round(((xs + 0.5) / s - 0.5 - roff) / rp), 0, rimg.shape[1] - 1).astype(np.int64)
    single = np.ascontiguousarray(rimg[yi][:, xi], dtype=np.float32)
    n = len(items)
    ns = [noises.get(src) for src, _t in items]
    return {"stack": out, "single": single, "n": n, "scale": 1.0 / s,
            "drizzle": {"scale": s, "pixfrac": pixfrac, "superpixel": superpixel,
                        "cfa": is_cfa, "reject": reject, "kappa": kappa,
                        "weight": bool(opts.get("weight", True)),
                        "holes": holes / float(max(1, np.count_nonzero(full))),
                        "noise_spread": (min(x for x in ns if x) / max(x for x in ns if x))
                        if any(ns) else None},
            "noise_single": None, "noise_stack": None, "gain": None,
            "rejected": rejected / float(samples) if samples else 0.0,
            "exposure": None, "header": rheader,
            "origin": (int(ys[0]) if len(ys) else 0, int(xs[0]) if len(xs) else 0),
            "calib_notes": (calib or {}).get("notes", [])}


# ----------------------------------------------------------------------------
# Résolution astrométrique de l'aperçu (ASTAP ou Siril, installés à part)
# ----------------------------------------------------------------------------

def find_astap():
    for name in ("astap_cli", "astap"):
        exe = shutil.which(name)
        if exe:
            return [exe]
    for path in ("/opt/astap/astap_cli", "/opt/astap/astap",
                 os.path.expanduser("~/astap/astap_cli")):
        if os.path.isfile(path) and os.access(path, os.X_OK):
            return [path]
    return None


def solve_hints(header, factor, shape):
    """Indications pour le solveur : centre (RA, DEC en degrés), échelle de
    l'aperçu (″/px) et hauteur du champ (°). Valeurs absentes : None."""
    ra = parse_angle(header.get("RA"))
    if ra is None:
        ra = parse_angle(header.get("OBJCTRA"), hours=True)
    dec = parse_angle(header.get("DEC"))
    if dec is None:
        dec = parse_angle(header.get("OBJCTDEC"))
    sc = pixel_scale(header)
    if sc is None:                       # Dwarf : FOCAL au lieu de FOCALLEN
        try:
            pix = float(header.get("XPIXSZ") or 0)
            foc = float(header.get("FOCAL") or 0)
            sc = 206.265 * pix / foc if pix > 0 and foc > 0 else None
        except (TypeError, ValueError):
            sc = None
    scale = sc * factor if sc else None
    return {"ra": ra, "dec": dec, "scale": scale,
            "fov_h": scale * shape[0] / 3600.0 if scale else None}


def wcs_from_header(h):
    """Solution WCS (projection TAN) d'un en-tête FITS ou d'un .ini d'ASTAP."""
    def f(k, d=None):
        v = h.get(k, d)
        try:
            return float(v) if v is not None else None
        except (TypeError, ValueError):
            return None
    c1, c2, p1, p2 = f("CRVAL1"), f("CRVAL2"), f("CRPIX1"), f("CRPIX2")
    if None in (c1, c2, p1, p2):
        return None
    cd = [[f("CD1_1"), f("CD1_2")], [f("CD2_1"), f("CD2_2")]]
    if None in cd[0] + cd[1]:
        d1, d2, rot = f("CDELT1"), f("CDELT2"), f("CROTA2", 0.0) or 0.0
        if not d1 or not d2:
            return None
        t = np.radians(rot)
        cd = [[d1 * np.cos(t), -d2 * np.sin(t)], [d1 * np.sin(t), d2 * np.cos(t)]]
    return {"crval": (c1, c2), "crpix": (p1, p2), "cd": np.array(cd, dtype=np.float64)}


def wcs_pix_to_world(w, x, y):
    """Pixel FITS (1 = premier pixel) -> (RA, DEC) en degrés."""
    dx, dy = np.asarray(x, float) - w["crpix"][0], np.asarray(y, float) - w["crpix"][1]
    xi = np.radians(w["cd"][0, 0] * dx + w["cd"][0, 1] * dy)
    eta = np.radians(w["cd"][1, 0] * dx + w["cd"][1, 1] * dy)
    a0, d0 = np.radians(w["crval"][0]), np.radians(w["crval"][1])
    den = np.cos(d0) - eta * np.sin(d0)
    ra = a0 + np.arctan2(xi, den)
    dec = np.arctan2(np.sin(d0) + eta * np.cos(d0), np.hypot(xi, den))
    return np.degrees(ra) % 360.0, np.degrees(dec)


def wcs_world_to_pix(w, ra, dec):
    """(RA, DEC) en degrés -> pixel FITS ; NaN derrière le plan tangent."""
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    a0, d0 = np.radians(w["crval"][0]), np.radians(w["crval"][1])
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = np.cos(d) * np.sin(a - a0) / cosc
        eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cosc
    inv = np.linalg.inv(w["cd"])
    xi, eta = np.degrees(xi), np.degrees(eta)
    x = inv[0, 0] * xi + inv[0, 1] * eta + w["crpix"][0]
    y = inv[1, 0] * xi + inv[1, 1] * eta + w["crpix"][1]
    bad = cosc <= 0
    return np.where(bad, np.nan, x), np.where(bad, np.nan, y)


def wcs_summary(w, shape, factor=1):
    """Centre, échelle, champ et orientation d'une solution (aperçu réduit
    d'un facteur factor par rapport aux fichiers)."""
    h, wid = shape
    ra, dec = wcs_pix_to_world(w, (wid + 1) / 2.0, (h + 1) / 2.0)
    cd = w["cd"]
    scale = float(np.sqrt(abs(np.linalg.det(cd)))) * 3600.0      # ″/px aperçu
    # angle de position du nord : direction du nord dans l'image, mesurée
    # depuis le haut du fichier vers l'est (convention CROTA2 d'ASTAP)
    angle = float(np.degrees(np.arctan2(-cd[0, 1], cd[1, 1])))
    return {"ra": float(ra), "dec": float(dec), "scale": scale,
            "scale_file": scale / factor, "fov": (scale * wid / 3600.0, scale * h / 3600.0),
            "angle": (angle + 180.0) % 360.0 - 180.0,
            "mirrored": bool(np.linalg.det(cd) > 0)}


def ra_text(ra):
    h = (ra / 15.0) % 24.0
    H = int(h); m = (h - H) * 60; M = int(m); S = int(round((m - M) * 60))
    if S == 60:
        S, M = 0, M + 1
    if M == 60:
        M, H = 0, (H + 1) % 24
    return f"{H}h {M:02d}m {S:02d}s"


def dec_text(dec):
    sg = "−" if dec < 0 else "+"
    a = abs(dec); D = int(a); m = int(round((a - D) * 60))
    if m == 60:
        D, m = D + 1, 0
    return f"{sg}{D}° {m:02d}′"


def grid_lines(w, shape):
    """Lignes de RA et de DEC traversant l'image : [(type, valeur, [(x, y)])]
    en pixels FITS ; pas choisi selon le champ."""
    h, wid = shape
    s = wcs_summary(w, shape)
    span = max(s["fov"])
    step = next((v for v in (0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10) if span / v <= 6), 15)
    cosd = max(0.15, np.cos(np.radians(s["dec"])))
    rstep = next((v for v in (0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 15, 30)
                  if v >= step / cosd * 0.8), 30)
    out = []
    reach = span * 0.9 + 0.1
    for k in np.arange(np.floor((s["dec"] - reach) / step), np.ceil((s["dec"] + reach) / step) + 1):
        d = k * step
        if abs(d) >= 90:
            continue
        ras = s["ra"] + np.linspace(-reach / cosd, reach / cosd, 80)
        x, y = wcs_world_to_pix(w, ras, np.full(80, d))
        out.append(("dec", d, list(zip(x, y))))
    for k in np.arange(np.floor((s["ra"] - reach / cosd) / rstep), np.ceil((s["ra"] + reach / cosd) / rstep) + 1):
        r = (k * rstep) % 360.0
        decs = np.clip(s["dec"] + np.linspace(-reach, reach, 80), -89.9, 89.9)
        x, y = wcs_world_to_pix(w, np.full(80, r), decs)
        out.append(("ra", r, list(zip(x, y))))
    return out


def solver_command(solver, path, hints):
    """Commande du solveur. solver : ("astap", cmd) ou ("siril", cmd)."""
    kind, cmd = solver
    if kind == "astap":
        args = cmd + ["-f", path, "-r", "30" if hints.get("ra") is not None else "180",
                      "-z", "0", "-wcs"]
        if hints.get("ra") is not None and hints.get("dec") is not None:
            args += ["-ra", f"{hints['ra'] / 15.0:.6f}", "-spd", f"{hints['dec'] + 90.0:.6f}"]
        if hints.get("fov_h"):
            args += ["-fov", f"{hints['fov_h']:.4f}"]
        return args, None
    # Siril : script qui charge, résout et enregistre l'image avec sa solution
    folder = os.path.dirname(path)
    name = os.path.splitext(os.path.basename(path))[0]
    opts = "-force"
    if hints.get("scale"):
        # focale fictive cohérente avec l'échelle de l'aperçu, pixels de 10 µm
        opts += f" -focal={206.265 * 10.0 / hints['scale']:.2f} -pixelsize=10"
    if hints.get("ra") is not None and hints.get("dec") is not None:
        opts = f"{hints['ra']:.5f},{hints['dec']:.5f} " + opts
    script = os.path.join(folder, name + "_solve.ssf")
    with open(script, "w", encoding="utf-8") as f:
        f.write(f"requires 1.2.0\ncd \"{folder}\"\nload \"{name}\"\n"
                f"platesolve {opts}\nsave \"{name}_solved\"\n")
    return cmd + ["-d", folder, "-s", script], os.path.join(folder, name + "_solved.fit")


def read_solution(kind, path, solved):
    """Lit la solution écrite par le solveur ; None si l'image n'est pas résolue."""
    if kind == "astap":
        ini = os.path.splitext(path)[0] + ".ini"
        try:
            vals = {}
            with open(ini, encoding="utf-8", errors="replace") as f:
                for line in f:
                    if "=" in line:
                        k, v = line.split("=", 1)
                        vals[k.strip().upper()] = v.strip()
        except OSError:
            return None
        if vals.get("PLTSOLVD", "F").upper() not in ("T", "TRUE", "1"):
            return None
        return wcs_from_header(vals)
    for cand in (solved, solved + "s", solved[:-4] + ".fits"):
        if cand and os.path.exists(cand):
            try:
                return wcs_from_header(fits.getheader(cand))
            except Exception:   # noqa: BLE001
                return None
    return None


# ----------------------------------------------------------------------------
# Cadrages : préparation, mosaïques, comparaison avec les séances
# ----------------------------------------------------------------------------
#
# Un cadrage est un champ d'instrument posé sur le ciel : centre (RA, DEC),
# angle de position (convention ASTAP, celle de l'aperçu d'empilement :
# direction du nord dans l'image, comptée depuis le haut vers l'est) et,
# s'il y a lieu, une mosaïque de panneaux qui se recouvrent. Les cadrages sont
# gardés dans ~/.config/astrocheck/cadrages.json, avec l'historique des séances
# comparées à chacun.

# code -> (nom, focale mm, largeur px, hauteur px, pixel µm)
FRAMING_RIGS = OrderedDict([
    ("dtele", ("Dwarf 3 TELE", 150.0, 3840, 2160, 2.0)),
    ("dwide", ("Dwarf 3 WIDE", 6.7, 1920, 1080, 2.9)),
    ("n200", ("TS 200/800 + ASI294", 800.0, 4144, 2822, 4.63)),
    ("o85", ("Omegon 85 + ASI294", 469.0, 4144, 2822, 4.63)),
    ("a60z", ("Askar 60F + ASI294", 408.0, 4144, 2822, 4.63)),
    ("a60c", ("Askar 60F + Canon", 408.0, 4272, 2848, 5.2)),
    ("o85c", ("Omegon 85 + Canon", 469.0, 4272, 2848, 5.2)),
])
SKY_SURVEY = "CDS/P/DSS2/color"
HIPS2FITS_URLS = ("https://alasky.cds.unistra.fr/hips-image-services/hips2fits",
                  "https://alaskybis.cds.unistra.fr/hips-image-services/hips2fits")
SESAME_URLS = ("https://cds.unistra.fr/cgi-bin/nph-sesame/-oI/A?",
               "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/A?")
SKY_MAX_PX = 1600          # côté maximal d'une image du ciel téléchargée
FRAMING_OK = 0.97          # recouvrement au-delà duquel le cadrage est retrouvé
FRAMING_NEAR = 0.85


def rig_instrument(code):
    """Instrument d'un code de FRAMING_RIGS, sous la forme gardée dans un cadrage."""
    nom, focale, w, h, pix = FRAMING_RIGS[code]
    return {"code": code, "nom": nom, "focale": focale, "pixel": pix,
            "largeur": w, "hauteur": h}


def instrument_scale(inst):
    """Échantillonnage (″/px) d'un instrument."""
    return 206.265 * float(inst["pixel"]) / float(inst["focale"])


def instrument_fov(inst):
    """Champ (largeur, hauteur) en degrés."""
    s = instrument_scale(inst) / 3600.0
    return s * int(inst["largeur"]), s * int(inst["hauteur"])


def framing_wcs(ra, dec, angle, scale, w, h):
    """Solution WCS (TAN, non miroir) d'un champ centré en (ra, dec), d'angle
    de position angle (°), d'échelle scale (″/px), de w × h pixels."""
    s = scale / 3600.0
    t = np.radians(angle)
    c, sn = np.cos(t), np.sin(t)
    return {"crval": (float(ra) % 360.0, float(dec)), "crpix": ((w + 1) / 2.0, (h + 1) / 2.0),
            "cd": np.array([[-c * s, -sn * s], [-sn * s, c * s]], dtype=np.float64)}


def north_angle(w, ra, dec):
    """Angle de position (°) au point (ra, dec) d'une solution : direction du
    nord dans l'image, depuis le haut vers l'est (convention ASTAP)."""
    eps = 1.0 / 60.0
    x0, y0 = wcs_world_to_pix(w, ra, dec)
    x1, y1 = wcs_world_to_pix(w, ra, min(89.999, dec + eps))
    if dec + eps > 89.999:
        x1, y1 = wcs_world_to_pix(w, ra, dec - eps)
        x1, y1 = 2 * x0 - x1, 2 * y0 - y1
    return float(np.degrees(np.arctan2(-(x1 - x0), y1 - y0)))


def norm_angle(a):
    """Angle ramené dans ]−180, 180]."""
    a = (float(a) + 180.0) % 360.0 - 180.0
    return 180.0 if a == -180.0 else a


def angular_sep(ra1, dec1, ra2, dec2):
    """Distance angulaire (°) entre deux points du ciel."""
    r1, d1, r2, d2 = (np.radians(v) for v in (ra1, dec1, ra2, dec2))
    a = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return float(np.degrees(2 * np.arcsin(min(1.0, np.sqrt(a)))))


def gnomonic(ra0, dec0, ra, dec):
    """Coordonnées (ξ vers l'est, η vers le nord), en degrés, sur le plan
    tangent au ciel en (ra0, dec0)."""
    a, d = np.radians(np.asarray(ra, float)), np.radians(np.asarray(dec, float))
    a0, d0 = np.radians(ra0), np.radians(dec0)
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cosc
    return np.degrees(xi), np.degrees(eta)


def field_corners(ra, dec, angle, inst):
    """Coins (RA, DEC) d'un champ : bas gauche, bas droite, haut droite, haut
    gauche (le haut de l'image est le côté 2 → 3)."""
    w, h = int(inst["largeur"]), int(inst["hauteur"])
    fw = framing_wcs(ra, dec, angle, instrument_scale(inst), w, h)
    xs = np.array([0.5, w + 0.5, w + 0.5, 0.5])
    ys = np.array([0.5, 0.5, h + 0.5, h + 0.5])
    r, d = wcs_pix_to_world(fw, xs, ys)
    return np.column_stack([r, d])


def wcs_corners(w, shape):
    """Coins (RA, DEC) d'une image résolue (shape : hauteur, largeur), même ordre."""
    h, wid = shape
    xs = np.array([0.5, wid + 0.5, wid + 0.5, 0.5])
    ys = np.array([0.5, 0.5, h + 0.5, h + 0.5])
    r, d = wcs_pix_to_world(w, xs, ys)
    return np.column_stack([r, d])


def panel_key(c, r):
    """Nom d'un panneau : rangée en lettre (A en haut), colonne en chiffre."""
    return f"{chr(ord('A') + r)}{c + 1}"


def mosaic_panels(fm):
    """Panneaux d'un cadrage : [{"cle", "c", "r", "ra", "dec", "angle"}], dans
    l'ordre de lecture. Un cadrage simple a un seul panneau, « A1 »."""
    inst = fm["instrument"]
    w, h = int(inst["largeur"]), int(inst["hauteur"])
    mos = fm.get("mosaique") or {}
    nc, nr = max(1, int(mos.get("colonnes", 1))), max(1, int(mos.get("lignes", 1)))
    ov = min(0.9, max(0.0, float(mos.get("recouvrement", 15)) / 100.0))
    fw = framing_wcs(fm["ra"], fm["dec"], fm.get("angle", 0.0), instrument_scale(inst), w, h)
    out = []
    for r in range(nr):
        for c in range(nc):
            dx = (c - (nc - 1) / 2.0) * w * (1.0 - ov)
            dy = ((nr - 1) / 2.0 - r) * h * (1.0 - ov)
            ra, dec = wcs_pix_to_world(fw, fw["crpix"][0] + dx, fw["crpix"][1] + dy)
            ra, dec = float(ra), float(dec)
            ang = north_angle(fw, ra, dec) if (nc > 1 or nr > 1) else float(fm.get("angle", 0.0))
            out.append({"cle": panel_key(c, r), "c": c, "r": r, "ra": ra, "dec": dec,
                        "angle": norm_angle(ang)})
    return out


def mosaic_size(fm):
    """Étendue totale (largeur, hauteur) en degrés d'un cadrage et de sa mosaïque."""
    fw, fh = instrument_fov(fm["instrument"])
    mos = fm.get("mosaique") or {}
    nc, nr = max(1, int(mos.get("colonnes", 1))), max(1, int(mos.get("lignes", 1)))
    ov = min(0.9, max(0.0, float(mos.get("recouvrement", 15)) / 100.0))
    return fw * (nc - (nc - 1) * ov), fh * (nr - (nr - 1) * ov)


def _ccw(p):
    a = np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
    return p if a >= 0 else p[::-1]


def overlap_fraction(poly_a, poly_b):
    """Part de la surface du champ A (coins RA, DEC) couverte par le champ B."""
    ra0, dec0 = float(np.mean(poly_a[:, 0])), float(np.mean(poly_a[:, 1]))
    if np.ptp(poly_a[:, 0]) > 180:                 # champ à cheval sur RA = 0
        ra0 = float(np.degrees(np.arctan2(np.mean(np.sin(np.radians(poly_a[:, 0]))),
                                          np.mean(np.cos(np.radians(poly_a[:, 0]))))) % 360.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        a = np.column_stack(gnomonic(ra0, dec0, poly_a[:, 0], poly_a[:, 1]))
        b = np.column_stack(gnomonic(ra0, dec0, poly_b[:, 0], poly_b[:, 1]))
    if not (np.isfinite(a).all() and np.isfinite(b).all()):
        return 0.0
    a, b = _ccw(a), _ccw(b)
    area = polygon_area(a)
    if area <= 0:
        return 0.0
    inter = clip_convex(a, b)
    return float(min(1.0, polygon_area(inter) / area)) if len(inter) >= 3 else 0.0


def compare_framing(fm, w, shape, factor=1.0):
    """Compare une image résolue (solution w, image de shape = (h, l) pixels,
    réduite d'un facteur factor par rapport aux brutes) à un cadrage : panneau
    le plus proche, décalage, rotation, recouvrement, échelle."""
    s = wcs_summary(w, shape, factor)
    panels = mosaic_panels(fm)
    best = min(panels, key=lambda p: angular_sep(p["ra"], p["dec"], s["ra"], s["dec"]))
    sep = angular_sep(best["ra"], best["dec"], s["ra"], s["dec"])
    xi, eta = gnomonic(best["ra"], best["dec"], s["ra"], s["dec"])
    rot = norm_angle(s["angle"] - best["angle"])
    rot180 = norm_angle(rot) if abs(rot) <= 90 else norm_angle(rot - 180.0)
    planned = field_corners(best["ra"], best["dec"], best["angle"], fm["instrument"])
    actual = wcs_corners(w, shape)
    pw, ph = instrument_fov(fm["instrument"])
    return {"panneau": best["cle"], "panel": best, "multi": len(panels) > 1,
            "ra": s["ra"], "dec": s["dec"], "angle": s["angle"], "fov": s["fov"],
            "miroir": s["mirrored"], "ech": s["scale_file"],
            "sep": sep * 60.0, "est": float(xi) * 60.0, "nord": float(eta) * 60.0,
            "rot": rot, "rot180": rot180, "retourne": abs(rot) > 90,
            "champ": sep / max(1e-9, min(pw, ph)),
            "recouvrement": overlap_fraction(planned, actual),
            "rapport_champ": (s["fov"][0] * s["fov"][1]) / max(1e-12, pw * ph),
            "coins": actual}


def fr_signed(x, nd=1):
    return ("+" if x > 0 else "−" if x < 0 else "") + fr(abs(x), nd)


def ra_hms(ra):
    """« 05h 35m 17,3s »."""
    t = round((ra % 360.0) / 15.0 * 36000.0) % 864000      # dixièmes de seconde
    h, rest = divmod(t, 36000)
    m, s = divmod(rest, 600)
    return f"{h:02d}h {m:02d}m {s / 10.0:04.1f}s".replace(".", ",")


def dec_dms(dec):
    """« −05° 23′ 28″ »."""
    t = int(round(abs(dec) * 3600.0))
    d, rest = divmod(t, 3600)
    m, s = divmod(rest, 60)
    return f"{'−' if dec < 0 else '+'}{d:02d}° {m:02d}′ {s:02d}″"


def parse_ra(text):
    """Ascension droite saisie : heures (« 5 35 17 », « 05h35m17s », « 5.588 »)
    ou degrés (« 83.82° », ou un nombre décimal supérieur à 24). None si illisible."""
    t = str(text or "").strip().replace(",", ".")
    if not t:
        return None
    if "°" in t or t.lower().endswith("d"):
        v = parse_angle(t.replace("°", " ").rstrip("dD"))
    else:
        nums = re.findall(r"\d+(?:\.\d+)?", t)
        if len(nums) == 1 and re.fullmatch(r"\s*\d+(?:\.\d+)?\s*", t):
            v = float(nums[0]) * (1.0 if float(nums[0]) > 24 else 15.0)   # degrés, ou heures
        else:
            v = parse_angle(t, hours=True)
    return None if v is None or not (0 <= v <= 360) else v % 360.0


def parse_dec(text):
    """Déclinaison saisie (« −5 23 28 », « -05:23:28 », « −5.39 »). None si illisible."""
    t = str(text or "").strip().replace("−", "-").replace("–", "-").replace(",", ".")
    v = parse_angle(t.replace("°", " ").replace("′", " ").replace("″", " ")
                    .replace("'", " ").replace('"', " ")) if t else None
    return None if v is None or abs(v) > 90 else v


def framing_title(fm):
    mos = fm.get("mosaique") or {}
    nc, nr = int(mos.get("colonnes", 1)), int(mos.get("lignes", 1))
    t = f"{fm.get('cible') or 'Sans nom'} · {fm['instrument'].get('nom', '?')}"
    return t + (f" · mosaïque {nc} × {nr}" if nc * nr > 1 else "")


def new_framing(cible, ra, dec, inst, angle=0.0, origine="plan"):
    now = datetime.now().isoformat(timespec="seconds")
    return {"id": uuid.uuid4().hex[:12], "cible": cible or "", "ra": float(ra) % 360.0,
            "dec": float(dec), "angle": norm_angle(angle), "instrument": dict(inst),
            "mosaique": {"colonnes": 1, "lignes": 1, "recouvrement": 15, "faits": []},
            "notes": "", "origine": origine, "cree": now, "modifie": now, "seances": []}


def framings_path():
    base = os.environ.get("XDG_CONFIG_HOME") or os.path.expanduser("~/.config")
    return os.path.join(base, APP_ID, "cadrages.json")


def load_framings(path=None):
    """Cadrages enregistrés ([] si aucun ou fichier illisible)."""
    try:
        with open(path or framings_path(), encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, ValueError):
        return []
    out = []
    for fr_ in data.get("cadrages", []) if isinstance(data, dict) else []:
        try:
            float(fr_["ra"]), float(fr_["dec"])
            inst = fr_["instrument"]
            float(inst["focale"]), float(inst["pixel"]), int(inst["largeur"]), int(inst["hauteur"])
        except (KeyError, TypeError, ValueError):
            continue
        fr_.setdefault("mosaique", {"colonnes": 1, "lignes": 1, "recouvrement": 15, "faits": []})
        fr_["mosaique"].setdefault("faits", [])
        fr_.setdefault("seances", [])
        fr_.setdefault("id", uuid.uuid4().hex[:12])
        out.append(fr_)
    return out


def save_framings(framings, path=None):
    """Enregistre les cadrages (écriture dans un fichier temporaire, puis
    remplacement : un arrêt brutal ne laisse pas un fichier à moitié écrit)."""
    path = path or framings_path()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump({"version": 1, "cadrages": framings}, f, ensure_ascii=False, indent=1)
    os.replace(tmp, path)


def framing_for_target(framings, name, ra=None, dec=None):
    """Cadrages triés du plus probable au moins probable pour une cible : même
    nom d'abord, puis du plus proche au plus lointain sur le ciel."""
    key = norm_name(name) if name else ""

    def rank(f):
        same = bool(key) and norm_name(f.get("cible")) == key
        dist = angular_sep(f["ra"], f["dec"], ra, dec) if ra is not None and dec is not None else 999.0
        return (0 if same else 1, dist)
    return sorted(framings, key=rank)


def framing_from_solution(w, shape, factor, header, cible):
    """Cadrage tiré d'une image résolue : centre, angle et champ réels."""
    s = wcs_summary(w, shape, factor)
    hgt, wid = int(round(shape[0] * factor)), int(round(shape[1] * factor))
    try:
        pix = float(header.get("XPIXSZ") or header.get("PIXSIZE1") or 0)
    except (TypeError, ValueError):
        pix = 0.0
    pix = pix if pix > 0 else 3.76
    code = rig_of({"camera": header.get("CAMERA") or header.get("INSTRUME") or "",
                   "focal": header.get("FOCALLEN") or header.get("FOCAL")})
    nom = FRAMING_RIGS[code][0] if code in FRAMING_RIGS else (
        str(header.get("TELESCOP") or header.get("INSTRUME") or "").strip() or "Instrument de la séance")
    inst = {"code": code or "", "nom": nom, "focale": round(206.265 * pix / s["scale_file"], 2),
            "pixel": pix, "largeur": wid, "hauteur": hgt}
    return new_framing(cible, s["ra"], s["dec"], inst, s["angle"], origine="séance")


def framing_report(fm, cmp):
    """Phrases qui expliquent l'écart entre une séance et son cadrage."""
    lines = []
    panel = f" (panneau {cmp['panneau']})" if cmp["multi"] else ""
    rec = cmp["recouvrement"]
    verdict = ("Cadrage retrouvé" if rec >= FRAMING_OK and abs(cmp["rot180"]) < 1.5
               else "Cadrage proche" if rec >= FRAMING_NEAR else "Cadrage à reprendre")
    lines.append(f"{verdict}{panel} : {fr(100 * rec, 0)} % du champ prévu est couvert.")
    if cmp["sep"] >= 0.05:
        dirs = []
        if abs(cmp["est"]) >= 0.05:
            dirs.append(f"{fr(abs(cmp['est']), 1)}′ vers {'l’est' if cmp['est'] > 0 else 'l’ouest'}")
        if abs(cmp["nord"]) >= 0.05:
            dirs.append(f"{fr(abs(cmp['nord']), 1)}′ vers le {'nord' if cmp['nord'] > 0 else 'sud'}")
        lines.append(f"Centre décalé de {fr(cmp['sep'], 1)}′ ({fr(100 * cmp['champ'], 0)} % du "
                     f"petit côté du champ) : " + " et ".join(dirs) + ".")
    else:
        lines.append("Centre au même endroit.")
    p = cmp["panel"]
    if cmp["retourne"] and abs(cmp["rot180"]) < 5:
        lines.append(f"Caméra retournée de 180° (angle {fr(cmp['angle'], 1)}° au lieu de "
                     f"{fr(p['angle'], 1)}°) : même champ, image à l'envers.")
    elif abs(cmp["rot"]) >= 0.2:
        lines.append(f"Rotation : angle de position {fr(cmp['angle'], 1)}° au lieu de "
                     f"{fr(p['angle'], 1)}° ({fr_signed(cmp['rot'], 1)}°).")
    else:
        lines.append("Même orientation.")
    if abs(cmp["rapport_champ"] - 1.0) > 0.1:
        lines.append(f"Champ {fr(cmp['rapport_champ'], 2)} fois celui du cadrage : "
                     "instrument, binning ou recadrage différents ?")
    lines.append(f"Pour revenir au cadrage : viser RA {ra_hms(p['ra'])}, DEC {dec_dms(p['dec'])}, "
                 f"angle {fr(p['angle'], 1)}° (convention ASTAP).")
    return lines


def session_record(cmp, night, folder):
    """Ligne d'historique d'un cadrage pour une séance comparée."""
    return {"nuit": night.isoformat() if hasattr(night, "isoformat") else (night or ""),
            "dossier": folder or "", "panneau": cmp["panneau"],
            "ra": round(cmp["ra"], 6), "dec": round(cmp["dec"], 6),
            "angle": round(cmp["angle"], 2), "decalage": round(cmp["sep"], 2),
            "rotation": round(cmp["rot"], 2), "recouvrement": round(cmp["recouvrement"], 4),
            "coins": np.round(np.asarray(cmp["coins"], float), 6).tolist(),
            "compare": datetime.now().isoformat(timespec="seconds")}


def framing_text(fm):
    """Coordonnées à saisir dans l'ASIAIR ou l'application du Dwarf."""
    inst = fm["instrument"]
    fw, fh = instrument_fov(inst)
    sw, sh = mosaic_size(fm)
    out = [framing_title(fm),
           f"Champ : {fr(fw, 2)}° × {fr(fh, 2)}° ({fr(instrument_scale(inst), 2)}″/px)"
           + (f", mosaïque {fr(sw, 2)}° × {fr(sh, 2)}°" if len(mosaic_panels(fm)) > 1 else ""),
           f"Centre : RA {ra_hms(fm['ra'])}  DEC {dec_dms(fm['dec'])}  "
           f"angle {fr(fm.get('angle', 0.0), 1)}° (convention ASTAP)"]
    panels = mosaic_panels(fm)
    if len(panels) > 1:
        done = set((fm.get("mosaique") or {}).get("faits", []))
        out.append(f"Recouvrement entre panneaux : {fr((fm.get('mosaique') or {}).get('recouvrement', 15), 0)} %")
        for p in panels:
            out.append(f"  {p['cle']} : RA {ra_hms(p['ra'])}  DEC {dec_dms(p['dec'])}  "
                       f"angle {fr(p['angle'], 1)}°" + ("  ✓ fait" if p["cle"] in done else ""))
    return "\n".join(out)


# --- services du CDS (Strasbourg) : nom → coordonnées, image du ciel ---------

def sesame_resolve(name, timeout=10):
    """Coordonnées J2000 (degrés) d'un objet par son nom (M 42, NGC 7380,
    Sh2-129…), par le service Sesame du CDS. Lève ValueError si le nom
    est inconnu, OSError sans connexion."""
    q = urllib.parse.quote(str(name).strip())
    last = None
    for base in SESAME_URLS:
        try:
            with urllib.request.urlopen(base + q, timeout=timeout) as r:
                txt = r.read().decode("utf-8", "replace")
        except (OSError, urllib.error.URLError) as e:
            last = e
            continue
        m = re.search(r"^%J\s+([\d.]+)\s+([+-]?[\d.]+)", txt, re.M)
        if m:
            return float(m.group(1)), float(m.group(2))
        raise ValueError(f"« {name} » inconnu du CDS")
    raise OSError(f"service de noms injoignable ({last})")


def sky_cache_dir():
    base = os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache")
    return os.path.join(base, APP_ID, "ciel")


def sky_key(ra, dec, fov, w, h):
    return f"{ra:.4f}_{dec:+.4f}_{fov:.4f}_{w}x{h}"


def sky_cutout(ra, dec, fov, w, h, timeout=40):
    """Image JPEG du relevé DSS2 couleur (hips2fits du CDS), projection TAN,
    nord en haut et est à gauche ; fov : largeur du champ en degrés. Gardée
    en cache : une vue déjà vue s'affiche sans connexion."""
    path = os.path.join(sky_cache_dir(), sky_key(ra, dec, fov, w, h) + ".jpg")
    try:
        with open(path, "rb") as f:
            return f.read()
    except OSError:
        pass
    q = urllib.parse.urlencode({"hips": SKY_SURVEY, "width": int(w), "height": int(h),
                                "fov": f"{fov:.6f}", "projection": "TAN", "coordsys": "icrs",
                                "ra": f"{ra:.6f}", "dec": f"{dec:.6f}", "rotation_angle": 0,
                                "format": "jpg"})
    last = None
    for base in HIPS2FITS_URLS:
        try:
            with urllib.request.urlopen(f"{base}?{q}", timeout=timeout) as r:
                data = r.read()
        except (OSError, urllib.error.URLError) as e:
            last = e
            continue
        if data[:2] != b"\xff\xd8":
            last = ValueError("réponse inattendue du service")
            continue
        try:
            os.makedirs(sky_cache_dir(), exist_ok=True)
            with open(path, "wb") as f:
                f.write(data)
        except OSError:
            pass
        return data
    raise OSError(f"image du ciel indisponible ({last})")


def sky_cached_near(ra, dec, fov):
    """Image en cache qui couvre le mieux une vue (hors connexion) :
    (octets, ra, dec, fov, w, h) ou None."""
    best = None
    try:
        names = os.listdir(sky_cache_dir())
    except OSError:
        return None
    for n in names:
        m = re.match(r"([\d.]+)_([+-][\d.]+)_([\d.]+)_(\d+)x(\d+)\.jpg$", n)
        if not m:
            continue
        r, d, f, w, h = float(m[1]), float(m[2]), float(m[3]), int(m[4]), int(m[5])
        sep = angular_sep(r, d, ra, dec)
        if sep > f / 2 or not (fov / 4 <= f <= fov * 4):
            continue
        score = sep / f + abs(np.log(f / fov))
        if best is None or score < best[0]:
            best = (score, n, r, d, f, w, h)
    if not best:
        return None
    try:
        with open(os.path.join(sky_cache_dir(), best[1]), "rb") as fh:
            return (fh.read(),) + best[2:]
    except OSError:
        return None


# ----------------------------------------------------------------------------
# Bande étroite : Ha et OIII à partir d'un empilement couleur
# ----------------------------------------------------------------------------

NARROW_MODES = OrderedDict([
    ("rgb", "Image couleur classique (RVB)"),
    ("hoo", "Filtre multibande : Ha, OIII et HOO"),
    ("sho", "Filtre multibande : Ha, OIII, HOO et SHO synthétique"),
])
STRUCT_KEYS = {"SIMPLE", "BITPIX", "NAXIS", "NAXIS1", "NAXIS2", "NAXIS3",
               "EXTEND", "BZERO", "BSCALE", "DATAMIN", "DATAMAX"}


def match_level(src, ref):
    """Ramène src au niveau de ref (même médiane et même dispersion),
    comme le fait le script officiel de Siril pour l'OIII."""
    s, r = subsample(src), subsample(ref)
    ms, mr = float(np.median(s)), float(np.median(r))
    ds = float(np.median(np.abs(s - ms))) or 1e-12
    dr = float(np.median(np.abs(r - mr)))
    return (src - ms) * (dr / ds) + mr


def narrowband_compose(path, palettes=("hoo",), green_ha=0.5):
    """Sépare Ha (canal rouge) et OIII (moyenne vert + bleu) d'un empilement
    couleur pris avec un filtre bi, tri ou quadri-bande, puis compose les
    palettes demandées. Les images restent linéaires. Renvoie les fichiers
    écrits."""
    data, header, _ = read_fits(path)
    if data.ndim != 3:
        raise ValueError("il faut une image couleur (3 canaux)")
    ha = data[..., 0].astype(np.float32)
    oiii = (0.5 * (data[..., 1] + data[..., 2])).astype(np.float32)
    oiii = np.maximum(match_level(oiii, ha), 0).astype(np.float32)

    h = fits.Header()
    for card in header.cards:
        if card.keyword not in STRUCT_KEYS and card.keyword:
            h.append(card)
    stem, _ext = split_ext(path)
    written = []

    def save(suffix, arr, history):
        hh = h.copy()
        hh["HISTORY"] = "AstroCheck : " + history
        out = unique_path(f"{stem}_{suffix}.fit")
        fits.PrimaryHDU(data=np.ascontiguousarray(arr, dtype=np.float32),
                        header=hh).writeto(out)
        written.append(out)

    save("Ha", ha, "Ha = canal rouge")
    save("OIII", oiii, "OIII = (vert + bleu) / 2, niveau aligne sur Ha")
    if "hoo" in palettes:
        save("HOO", np.stack([ha, oiii, oiii]), "HOO : R = Ha, V = B = OIII")
    if "sho" in palettes:
        g = green_ha * ha + (1.0 - green_ha) * oiii
        save("SHO_synthetique", np.stack([ha, g, oiii]),
             f"SHO synthetique : R = Ha, V = {green_ha:.2f} Ha + "
             f"{1 - green_ha:.2f} OIII, B = OIII")
    return written


# ----------------------------------------------------------------------------
# Export SER et FITS
# ----------------------------------------------------------------------------

def parse_date_obs(h):
    """DATE-OBS (UTC) -> datetime naïf, ou None."""
    s = str(h.get("DATE-OBS", "") or "").strip().rstrip("Z")
    if not s:
        return None
    if "T" not in s and "TIME-OBS" in h:
        s += "T" + str(h["TIME-OBS"]).strip()
    if "." in s:
        main, frac = s.split(".", 1)
        n = 0
        while n < len(frac) and frac[n].isdigit():
            n += 1
        digits, rest = frac[:n][:6], frac[n:]       # rest = fuseau éventuel
        s = f"{main}.{digits.ljust(6, '0')}{rest}" if digits else main + rest
    try:
        dt = datetime.fromisoformat(s)
    except ValueError:
        return None
    if dt.tzinfo is not None:
        dt = dt.astimezone(timezone.utc).replace(tzinfo=None)
    return dt


def to_ser_pixels(data, depth, bitpix):
    if depth == 8:
        return np.clip(np.rint(data), 0, 255).astype(np.uint8)
    if bitpix < 0 and data.max() <= 1.0:      # FITS flottant normalisé 0–1
        data = data * 65535.0
    return np.clip(np.rint(data), 0, 65535).astype("<u2")


def write_ser(out_path, srcs, progress=None):
    """Écrit une vidéo SER (v3) à partir d'images de même taille.

    Les pixels sont écrits tels qu'ils sont stockés (pas de débayerisation,
    pas de retournement) ; la matrice de Bayer est reprise de BAYERPAT.
    Renvoie (nombre d'images, taille en octets).
    """
    data, header, bitpix = read_source(srcs[0])
    shape = data.shape
    h, w = shape[:2]
    depth = 8 if bitpix == 8 else 16
    if data.ndim == 3:
        color_id = SER_COLOR_IDS["RGB"]
    else:
        bayer = str(header.get("BAYERPAT", "") or "").strip().upper()
        color_id = SER_COLOR_IDS.get(bayer, 0)

    def text40(key):
        val = str(header.get(key, "") or "").strip()
        return val.encode("latin-1", "replace")[:40].ljust(40, b"\0")

    tmp = out_path + ".part"
    dates = []
    try:
        with open(tmp, "wb") as f:
            f.write(b"\0" * SER_HEADER.size)      # en-tête écrit à la fin
            for i, src in enumerate(srcs):
                if progress and not progress(i, src):
                    raise Cancelled()
                if i > 0:
                    data, header_i, bitpix = read_source(src)
                else:
                    header_i = header
                if data.shape != shape:
                    raise ValueError(
                        f"{src_name(src)} : dimensions {data.shape} "
                        f"différentes de la 1re image {shape}")
                f.write(to_ser_pixels(data, depth, bitpix).tobytes())
                dates.append(parse_date_obs(header_i))

            utc = local = 0
            if dates and all(d is not None for d in dates):
                f.write(np.array([to_ticks(d) for d in dates],
                                 dtype="<i8").tobytes())
                utc = to_ticks(dates[0])
                local = to_ticks(dates[0].replace(tzinfo=timezone.utc)
                                 .astimezone().replace(tzinfo=None))

            # LittleEndian = 0 : données en petit-boutiste (convention de
            # fait suivie par Siril, PIPP, AutoStakkert, SER Player…)
            hdr = SER_HEADER.pack(
                b"LUCAM-RECORDER", 0, color_id, 0, w, h, depth, len(srcs),
                text40("OBSERVER"), text40("INSTRUME"), text40("TELESCOP"),
                local, utc)
            f.seek(0)
            f.write(hdr)
        os.replace(tmp, out_path)
    except BaseException:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    finally:
        open_ser.cache_clear()          # au cas où un SER aurait été remplacé
    return len(srcs), os.path.getsize(out_path)


def split_ext(name):
    """Sépare l'extension, en gardant les doubles extensions (.fits.gz)."""
    low = name.lower()
    for ext in (".fits.gz", ".fit.gz"):
        if low.endswith(ext):
            return name[:-len(ext)], name[-len(ext):]
    return os.path.splitext(name)


def export_order(srcs, ref=None, numbered=False):
    """Ordre d'export : chronologique (nom, puis numéro d'image) ; avec la
    numérotation, l'image de référence passe en premier (Siril aligne par
    défaut sur la première image de la séquence)."""
    order = sorted(srcs, key=lambda s: (os.path.basename(s[0]), s[0], s[1]))
    if numbered and ref in order:
        order.remove(ref)
        order.insert(0, ref)
    return order


def export_files(out_dir, srcs, progress=None, link=False, raw_to_fits=False,
                 numbered=False, prefix="light"):
    """Place les images dans out_dir pour Siril ou PixInsight.

    - FITS (et CR2 gardés tels quels) : copie, ou lien symbolique si link
    - CR2 avec raw_to_fits : converti en FITS 16 bits (mosaïque brute)
    - image d'un SER : écrite en FITS (pixels bruts, 8 ou 16 bits)
    Avec numbered, les fichiers sont renommés prefix_00001, prefix_00002…
    dans l'ordre de srcs. Renvoie la liste des fichiers créés.
    """
    os.makedirs(out_dir, exist_ok=True)
    digits = max(5, len(str(len(srcs))))
    created = []
    for i, src in enumerate(srcs):
        if progress and not progress(i, src):
            raise Cancelled()
        path, frame = src
        if frame >= 0:
            stem = os.path.splitext(os.path.basename(path))[0]
            stem = f"{stem}_{frame + 1:0{max(4, digits - 1)}d}"
            ext = ".fits"
        else:
            stem, ext = split_ext(os.path.basename(path))
            if is_raw(path) and raw_to_fits:
                ext = ".fits"
        if numbered:
            stem = f"{prefix}_{i + 1:0{digits}d}"
        dst = unique_path(os.path.join(out_dir, stem + ext))

        if frame < 0 and is_raw(path) and raw_to_fits:
            data, header, _ = read_raw(path)
            fits.PrimaryHDU(data=data.astype(np.uint16),
                            header=header).writeto(dst)
        elif frame < 0:
            if link:
                os.symlink(os.path.abspath(path), dst)
            else:
                shutil.copy2(path, dst)
        else:
            ser = open_ser(path)
            raw = ser.read_frame(frame)
            raw = raw.astype(np.uint8 if ser.bpp == 1 else np.uint16)
            if raw.ndim == 3:
                raw = np.moveaxis(raw, -1, 0)        # FITS : (3, H, W)
            fits.PrimaryHDU(data=np.ascontiguousarray(raw),
                            header=ser.header(frame)).writeto(dst)
        created.append(dst)
    return created


WEIGHT_KEY = "ACWEIGHT"


def write_weight(path, weight):
    """Écrit le poids AstroCheck (0 à 1) dans l'en-tête d'une COPIE FITS.
    Jamais dans un lien (cela modifierait l'original) ni un .gz."""
    if os.path.islink(path) or \
            not path.lower().endswith((".fit", ".fits", ".fts")):
        return False
    try:
        with fits.open(path, mode="update", memmap=False,
                       do_not_scale_image_data=True) as hdul:
            hdul[0].header[WEIGHT_KEY] = (round(float(weight), 4),
                                          "AstroCheck quality weight (0-1)")
        return True
    except Exception:   # noqa: BLE001
        return False


def export_size(srcs, link=False, raw_to_fits=False):
    """Estimation de la place disque nécessaire (octets)."""
    total = 0
    for path, frame in srcs:
        try:
            if frame >= 0:
                total += open_ser(path).frame_size + 5760
            elif link and not (is_raw(path) and raw_to_fits):
                continue
            elif is_raw(path) and raw_to_fits:
                total += os.path.getsize(path) * 4     # 16 bits non compressé
            else:
                total += os.path.getsize(path)
        except (OSError, ValueError):
            pass
    return total


# ----------------------------------------------------------------------------
# Vidéos de la Lune, du Soleil et des planètes (MP4 du Dwarf 3, SER) :
# empilement des meilleures images (« lucky imaging »)
# ----------------------------------------------------------------------------

VIDEO_EXT = (".mp4", ".mov", ".m4v", ".avi", ".mkv")


def is_video(path):
    return path.lower().endswith(VIDEO_EXT)


def find_ffmpeg():
    """(ffmpeg, ffprobe) ou (None, None) : ffmpeg décode les MP4."""
    a, b = shutil.which("ffmpeg"), shutil.which("ffprobe")
    return (a, b) if a and b else (None, None)


class VideoSource:
    """Images d'une vidéo, lues au fil de l'eau (jamais toute la vidéo en mémoire).
    MP4/MOV/AVI par ffmpeg ; SER directement. Images rendues en float32, RVB ou mono."""

    def __init__(self, path):
        self.path = path
        self.ser = None
        self.date = None
        if is_ser(path):
            self.ser = open_ser(path)
            self.width, self.height, self.count = self.ser.width, self.ser.height, self.ser.count
            self.bayer = SER_BAYER.get(self.ser.color_id)
            if self.bayer:
                self.width, self.height = self.width // 2, self.height // 2
            self.fps = None
            self.maxval = 255.0 if self.ser.bpp == 1 else float(2 ** self.ser.depth - 1)
            if self.ser.timestamps is not None:
                self.date = ticks_to_datetime(self.ser.timestamps[0])
            return
        ffmpeg, ffprobe = find_ffmpeg()
        if not ffmpeg:
            raise RuntimeError("ffmpeg n'est pas installé : sudo apt install ffmpeg")
        out = subprocess.run([ffprobe, "-v", "error", "-select_streams", "v:0", "-show_entries",
                              "stream=width,height,nb_frames,avg_frame_rate,duration:"
                              "format=duration:format_tags=creation_time",
                              "-of", "json", path], capture_output=True, text=True, timeout=60)
        if out.returncode:
            raise ValueError(out.stderr.strip() or "vidéo illisible")
        info = json.loads(out.stdout or "{}")
        st = (info.get("streams") or [{}])[0]
        self.width, self.height = int(st.get("width") or 0), int(st.get("height") or 0)
        if not self.width or not self.height:
            raise ValueError("pas d'image dans cette vidéo")
        num, _, den = str(st.get("avg_frame_rate") or "0/1").partition("/")
        self.fps = float(num) / float(den or 1) if float(den or 1) else None
        n = st.get("nb_frames")
        dur = float(st.get("duration") or (info.get("format") or {}).get("duration") or 0)
        self.count = int(n) if n and str(n).isdigit() else int(round(dur * (self.fps or 0)))
        self.maxval = 255.0
        self.bayer = None
        quand = ((info.get("format") or {}).get("tags") or {}).get("creation_time")
        try:
            self.date = datetime.fromisoformat(quand.replace("Z", "+00:00")) if quand else None
        except ValueError:
            self.date = None
        if self.date is None:                         # Dwarf 3 : DWARF3_TELE_2026-09-22-19-59-55-589.mp4
            m = re.search(r"(\d{4})-(\d\d)-(\d\d)-(\d\d)-(\d\d)-(\d\d)", os.path.basename(path))
            if m:
                self.date = datetime(*map(int, m.groups())).astimezone()   # heure locale du téléphone
        self.ffmpeg = ffmpeg

    def frames(self, cancel=None):
        """Générateur des images (float32, valeurs 0..maxval)."""
        if self.ser is not None:
            for i in range(self.count):
                if cancel and cancel():
                    return
                a = self.ser.read_frame(i).astype(np.float32)
                if self.bayer:
                    a = debayer_superpixel(a, self.bayer)
                yield a
            return
        taille = self.width * self.height * 3
        p = subprocess.Popen([self.ffmpeg, "-v", "error", "-i", self.path, "-f", "rawvideo",
                              "-pix_fmt", "rgb24", "-"], stdout=subprocess.PIPE,
                             stderr=subprocess.DEVNULL, bufsize=taille * 2)
        try:
            while True:
                if cancel and cancel():
                    return
                buf = p.stdout.read(taille)
                if len(buf) < taille:
                    return
                yield np.frombuffer(buf, np.uint8).reshape(self.height, self.width, 3).astype(np.float32)
        finally:
            p.stdout.close()
            p.kill()
            p.wait()


def luminance(a):
    return a if a.ndim == 2 else a[..., 0] * 0.299 + a[..., 1] * 0.587 + a[..., 2] * 0.114


def lucky_measure(img):
    """Netteté de l'image (énergie du laplacien sur l'astre, normalisée par sa luminosité),
    centre de l'astre et sa boîte, en pixels de l'image entière. L'astre est repéré sur une image
    réduite (rapide), la netteté mesurée en pleine résolution autour de lui seulement."""
    g = luminance(img)
    f = max(1, min(g.shape) // 270)                      # repérage sur ~270 px de haut
    h, w = g.shape[0] // f * f, g.shape[1] // f * f
    p = g[:h, :w].reshape(h // f, f, w // f, f).mean(axis=(1, 3)) if f > 1 else g
    fond = float(np.percentile(p, 10))
    haut = float(np.percentile(p, 99.7))
    centre = (g.shape[1] / 2, g.shape[0] / 2)
    if haut - fond < 1e-6:
        return 0.0, *centre, None
    masque = p > fond + 0.35 * (haut - fond)
    if masque.sum() < 4:
        return 0.0, *centre, None
    ys, xs = np.nonzero(masque)
    poids = p[ys, xs] - fond
    cx = float((xs * poids).sum() / poids.sum() + 0.5) * f - 0.5
    cy = float((ys * poids).sum() / poids.sum() + 0.5) * f - 0.5
    x0, y0 = max(0, xs.min() * f - f), max(0, ys.min() * f - f)
    x1, y1 = min(g.shape[1], (xs.max() + 2) * f), min(g.shape[0], (ys.max() + 2) * f)
    boite = (x0, y0, x1, y1)
    zone = g[y0:y1, x0:x1]
    if min(zone.shape) < 5:
        return 0.0, cx, cy, boite
    s = box3(zone)
    lap = 4 * s[1:-1, 1:-1] - s[:-2, 1:-1] - s[2:, 1:-1] - s[1:-1, :-2] - s[1:-1, 2:]
    m = zone[1:-1, 1:-1] > fond + 0.35 * (haut - fond)
    if m.sum() < 10:
        return 0.0, cx, cy, boite
    q = float((lap[m] ** 2).mean() / max(1e-9, float(zone[1:-1, 1:-1][m].mean() - fond) ** 2))
    return q, cx, cy, boite


def crop_at(img, x0, y0, size):
    """Carré de côté size dont le coin est en (x0, y0), sous-pixel (bilinéaire) ; bords prolongés."""
    ix, iy = int(np.floor(x0)), int(np.floor(y0))
    fx, fy = x0 - ix, y0 - iy
    h, w = img.shape[:2]
    ys = np.clip(np.arange(iy, iy + size + 1), 0, h - 1)
    xs = np.clip(np.arange(ix, ix + size + 1), 0, w - 1)
    a = img[ys][:, xs]
    return ((1 - fy) * ((1 - fx) * a[:-1, :-1] + fx * a[:-1, 1:])
            + fy * ((1 - fx) * a[1:, :-1] + fx * a[1:, 1:])).astype(np.float32)


def phase_shift(ref, img):
    """Décalage (dx, dy) à appliquer à img pour la superposer à ref (corrélation de phase,
    précision sous-pixel)."""
    h, w = ref.shape
    win = np.outer(np.hanning(h), np.hanning(w)).astype(np.float32)
    a = np.fft.rfft2((ref - ref.mean()) * win)
    b = np.fft.rfft2((img - img.mean()) * win)
    r = a * np.conj(b)
    r /= np.abs(r) + 1e-9
    c = np.fft.irfft2(r, s=(h, w))
    py, px = np.unravel_index(int(np.argmax(c)), c.shape)

    def fin(c0, cm, cp):                              # sommet d'une parabole par 3 points
        d = cm - 2 * c0 + cp
        return 0.0 if abs(d) < 1e-12 else 0.5 * (cm - cp) / d
    dy = py + fin(c[py, px], c[(py - 1) % h, px], c[(py + 1) % h, px])
    dx = px + fin(c[py, px], c[py, (px - 1) % w], c[py, (px + 1) % w])
    if dy > h / 2:
        dy -= h
    if dx > w / 2:
        dx -= w
    return float(dx), float(dy)


def atrous(img, niveaux=5):
    """Couches d'ondelettes « à trous » (B3-spline) : détails du plus fin au plus large, puis le reste."""
    k = np.array([1, 4, 6, 4, 1], np.float32) / 16
    couches, c = [], img.astype(np.float32)
    for n in range(niveaux):
        pas = 2 ** n
        lisse = c
        for axe in (0, 1):
            p = [(0, 0)] * lisse.ndim
            p[axe] = (2 * pas, 2 * pas)
            e = np.pad(lisse, p, mode="reflect")
            t = lisse.shape[axe]
            lisse = sum(k[i] * np.take(e, np.arange(i * pas, i * pas + t), axis=axe) for i in range(5))
        couches.append(c - lisse)
        c = lisse
    return couches, c


def lucky_sharpen(img, force=1.0, maxval=1.0):
    """Accentuation par ondelettes, comme dans Registax : renforce les détails fins, doucement les
    moyens ; les grains de bruit les plus fins sont d'abord atténués."""
    if force <= 0:
        return img
    couches, reste = atrous(img, 5)
    gains = [1 + 0.6 * force, 1 + 1.6 * force, 1 + 0.9 * force, 1 + 0.3 * force, 1.0]
    bruit = float(np.median(np.abs(couches[0]))) / 0.6745
    c0 = couches[0]
    couches[0] = np.sign(c0) * np.maximum(np.abs(c0) - 1.5 * bruit, 0)      # seuil doux : moins de grain
    out = reste + sum(g * c for g, c in zip(gains, couches))
    return np.clip(out, 0, maxval).astype(np.float32)


def lucky_stack(path, garder=0.25, progress=None, cancel=None):
    """Empile les meilleures images d'une vidéo. Renvoie un dict : pile (float32, 0..1), meilleure
    image seule, nombres d'images, notes de netteté, date de la vidéo."""
    src = VideoSource(path)
    total = src.count or 0
    # 1re lecture : netteté et position de l'astre dans chaque image
    mesures, meilleure, note_max = [], None, -1.0
    for i, img in enumerate(src.frames(cancel)):
        mesures.append(lucky_measure(img))
        if mesures[-1][0] > note_max:                 # la meilleure image servira de référence
            note_max, meilleure = mesures[-1][0], img
        if progress and i % 10 == 0:
            progress(0.5 * i / max(1, total), f"Netteté des images : {i + 1} / {total or '?'}")
    if cancel and cancel():
        raise Cancelled()
    n = len(mesures)
    if n == 0:
        raise ValueError("aucune image lue dans la vidéo")
    notes = np.array([m[0] for m in mesures])
    ordre = np.argsort(-notes)
    n_garde = max(1, min(n, int(round(n * garder))))
    gardees = set(int(i) for i in ordre[:n_garde])
    # fenêtre autour de l'astre : d'après les boîtes des meilleures images
    boites = [mesures[i][3] for i in ordre[:max(5, n_garde // 4)] if mesures[i][3]]
    if boites:
        tl = np.median([b[2] - b[0] for b in boites])
        th = np.median([b[3] - b[1] for b in boites])
        cote = int(max(tl, th) * 1.3) + 64
    else:
        cote = min(src.width, src.height)
    cote = int(min(max(cote, 160), src.width, src.height)) // 2 * 2
    ref_i = int(ordre[0])
    _q, rcx, rcy, _b = mesures[ref_i]
    ref = luminance(crop_at(meilleure, rcx - cote / 2, rcy - cote / 2, cote))
    seule = crop_at(meilleure, rcx - cote / 2, rcy - cote / 2, cote)
    del meilleure
    # 2e lecture : chaque image gardée est recalée sur la meilleure, puis toutes sont moyennées
    somme, poids = None, 0
    for i, img in enumerate(src.frames(cancel)):
        if progress and i % 10 == 0:
            progress(0.5 + 0.5 * i / max(1, n), f"Alignement et empilement : {poids} / {n_garde}")
        if i not in gardees:
            continue
        _q, cx, cy, _b = mesures[i]
        x0, y0 = cx - cote / 2, cy - cote / 2
        dx, dy = phase_shift(ref, luminance(crop_at(img, x0, y0, cote)))
        morceau = crop_at(img, x0 - dx, y0 - dy, cote)
        somme = morceau.astype(np.float64) if somme is None else somme + morceau
        poids += 1
    if cancel and cancel():
        raise Cancelled()
    pile = (somme / max(1, poids) / src.maxval).astype(np.float32)
    seule = seule / src.maxval
    if progress:
        progress(1.0, "Terminé")
    return {"pile": pile, "seule": seule.astype(np.float32), "n": n, "gardees": poids,
            "notes": notes, "date": src.date, "fps": src.fps, "taille": (src.width, src.height)}


def write_png16(path, img):
    """PNG 16 bits (RVB ou gris) sans dépendance ; img en 0..1."""
    import zlib
    a = np.clip(np.asarray(img, np.float64), 0, 1)
    a = (a * 65535 + 0.5).astype(">u2")
    h, w = a.shape[:2]
    couleur = 2 if a.ndim == 3 else 0
    lignes = a.reshape(h, -1)
    brut = b"".join(b"\x00" + lignes[y].tobytes() for y in range(h))

    def bloc(t, d):
        return struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d) & 0xFFFFFFFF)
    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n")
        f.write(bloc(b"IHDR", struct.pack(">IIBBBBB", w, h, 16, couleur, 0, 0, 0)))
        f.write(bloc(b"IDAT", zlib.compress(brut, 6)))
        f.write(bloc(b"IEND", b""))


def write_stack_fits(path, img, res, source):
    """Pile brute (non accentuée) en FITS 32 bits, pour Siril ou PixInsight."""
    data = np.moveaxis(img, -1, 0) if img.ndim == 3 else img
    h = fits.Header()
    h["SOFTWARE"] = (APP_NAME, "Lucky imaging stack")
    h["NCOMBINE"] = (int(res["gardees"]), "Frames stacked")
    h["NFRAMES"] = (int(res["n"]), "Frames in the video")
    h["SOURCE"] = to_ascii(os.path.basename(source))
    if res.get("date"):
        h["DATE-OBS"] = res["date"].astimezone(timezone.utc).replace(tzinfo=None).isoformat(timespec="seconds")
    fits.PrimaryHDU(data.astype(np.float32), header=h).writeto(path, overwrite=False)


# ----------------------------------------------------------------------------
# Chargement en arrière-plan
# ----------------------------------------------------------------------------

class LoaderSignals(QObject):
    done = pyqtSignal(object, object, object)   # clé, résultat, erreur


class LoadJob(QRunnable):
    def __init__(self, key, params, signals):
        super().__init__()
        self.key, self.params, self.signals = key, params, signals

    def run(self):
        src, _mode, debayer = self.key
        try:
            res = process_source(src, self.params, debayer)
            self.signals.done.emit(self.key, res, None)
        except Exception as e:   # noqa: BLE001
            self.signals.done.emit(self.key, None, str(e))


class AnalyzeSignals(QObject):
    done = pyqtSignal(object, object, object)   # source, mesures, erreur


class AnalyzeJob(QRunnable):
    def __init__(self, src, signals):
        super().__init__()
        self.src, self.signals = src, signals

    def run(self):
        try:
            self.signals.done.emit(self.src, measure_source(self.src), None)
        except Exception as e:   # noqa: BLE001
            self.signals.done.emit(self.src, None, str(e))


# ----------------------------------------------------------------------------
# Widgets
# ----------------------------------------------------------------------------

class ImageView(QGraphicsView):
    """Vue avec zoom molette, déplacement à la souris, double-clic = ajuster."""

    def __init__(self):
        super().__init__()
        self._scene = QGraphicsScene(self)
        self.setScene(self._scene)
        self.pix = QGraphicsPixmapItem()
        self.pix.setTransformationMode(Qt.TransformationMode.SmoothTransformation)
        self._scene.addItem(self.pix)
        self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag)
        self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
        self.setBackgroundBrush(QColor(24, 24, 26))
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.setAcceptDrops(False)
        self.viewport().setAcceptDrops(False)
        self.fit_mode = True

    def set_image(self, qimg):
        self.pix.setPixmap(QPixmap.fromImage(qimg))
        self._scene.setSceneRect(self.pix.boundingRect())
        if self.fit_mode:
            self.fit()

    def clear(self):
        self.pix.setPixmap(QPixmap())

    def fit(self):
        self.fit_mode = True
        if not self.pix.pixmap().isNull():
            self.fitInView(self.pix, Qt.AspectRatioMode.KeepAspectRatio)

    def zoom_100(self):
        self.fit_mode = False
        self.resetTransform()

    def wheelEvent(self, e):
        factor = 1.25 if e.angleDelta().y() > 0 else 0.8
        self.fit_mode = False
        self.scale(factor, factor)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self.fit_mode:
            self.fit()

    def mouseDoubleClickEvent(self, e):
        self.fit()


class ImageItem(QTreeWidgetItem):
    """Ligne de la liste ; le tri suit la valeur numérique des colonnes de
    mesure, les images rejetées puis les images non mesurées restant
    toujours en bas."""

    def __lt__(self, other):
        tree = self.treeWidget()
        col = tree.sortColumn() if tree else 0
        ra, rb = bool(self.data(0, ROLE_REJ)), bool(other.data(0, ROLE_REJ))
        if ra != rb:
            descending = (tree is not None and tree.header().sortIndicatorOrder()
                          == Qt.SortOrder.DescendingOrder)
            return ra == descending           # rejetée en bas, quel que soit le sens
        if col == COL_NAME:
            return self.text(0) < other.text(0)
        a, b = self.data(col, ROLE_SORT), other.data(col, ROLE_SORT)
        if a is None or b is None:
            if a is None and b is None:
                return self.text(0) < other.text(0)
            descending = tree.header().sortIndicatorOrder() == Qt.SortOrder.DescendingOrder
            # « vide » doit finir en bas quel que soit le sens du tri
            return (a is None) == descending
        if a == b:
            return self.text(0) < other.text(0)
        return a < b


class NightGraph(QWidget):
    """Évolution des mesures des brutes au fil de la nuit.
    Un clic sur un point affiche l'image correspondante."""
    pointClicked = pyqtSignal(object)

    STATE_COLORS = {"kept": "#4a90d9", "auto": "#e08a3c", "manual": "#e05555"}

    def __init__(self):
        super().__init__()
        self.setMouseTracking(True)
        self.setMinimumHeight(240)
        self.points = []        # (source, x, {mesure: valeur}, état, nom)
        self.panels = []        # (clé, titre, décimales)
        self.limits = {}        # clé -> (médiane, seuil)
        self.time_axis = False
        self.t0 = None
        self.current = None
        self._hits = []

    def set_data(self, entries, limits, planet, rot=None, alt=None):
        """entries : [(source, date ou None, mesures, état, nom)] ;
        rot : {source: rotation du champ en degrés}."""
        rot, alt = rot or {}, alt or {}
        if planet:
            self.panels = [("sharp", "Netteté (%)", 0), ("bg", "Fond", 0)]
        else:
            self.panels = [("fwhm", "FWHM (px)", 2), ("ecc", "Excent.", 2),
                           ("stars", "Étoiles", 0), ("bg", "Fond", 0),
                           ("glow", "Lumière parasite", 0)]
            if rot:
                self.panels.append(("rot", "Rotation (°)", 1))
        if alt:
            self.panels.append(("alt", "Hauteur (°)", 0))
        self.limits = {}
        for k, (med, lim, _sense) in ((k, v) for k, v in limits.items()
                                      if k != "mode"):
            self.limits[k] = (med, lim)
        med_sh = limits.get("sharp", (None,))[0] if planet else None
        self.time_axis = bool(entries) and all(e[1] for e in entries)
        self.segments = []      # nuits : (x début, x fin, date de début)
        self.seg_of = {}
        if self.time_axis:
            entries = sorted(entries, key=lambda e: e[1])
            self.t0 = entries[0][1]
            # une coupure de plus de 3 h sépare deux nuits
            starts = [0] + [k for k in range(1, len(entries))
                            if (entries[k][1] - entries[k - 1][1])
                            > timedelta(hours=3)]
            bounds = list(zip(starts, starts[1:] + [len(entries)]))
            lengths = [(entries[b - 1][1] - entries[a][1]).total_seconds()
                       / 60.0 for a, b in bounds]
            gap = max(10.0, 0.04 * sum(lengths))
            off = 0.0
            for (a, b), ln in zip(bounds, lengths):
                self.segments.append((off, off + ln, entries[a][1]))
                for e in entries[a:b]:
                    self.seg_of[e[0]] = len(self.segments) - 1
                off += ln + gap
        else:
            entries = sorted(entries, key=lambda e: (e[4], e[0]))
        self.points = []
        for i, (src, date, m, state, name) in enumerate(entries):
            if self.time_axis:
                x0_, _x1, t_start = self.segments[self.seg_of[src]]
                x = x0_ + (date - t_start).total_seconds() / 60.0
            else:
                x = float(i + 1)
            vals = {k: m.get(k) for k in ("fwhm", "ecc", "stars", "bg", "glow")}
            vals["rot"] = rot.get(src)
            vals["alt"] = alt.get(src)
            if planet and med_sh:
                vals["sharp"] = 100.0 * m["sharp"] / med_sh
            self.points.append((src, x, vals, state, name))
        if planet and med_sh and "sharp" in self.limits:
            med, lim = self.limits["sharp"]
            self.limits["sharp"] = (100.0, 100.0 * lim / med_sh)
        self.update()

    def set_current(self, src):
        self.current = src
        self.update()

    def _xfmt(self, x):
        if not self.time_axis:
            return f"{x:.0f}"
        t = self.t0 + timedelta(minutes=x)
        return t.strftime("%H:%M")

    def paintEvent(self, _e):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        pal = self.palette()
        bg, fg = pal.color(QPalette.ColorRole.Base), pal.color(QPalette.ColorRole.Text)
        mid = QColor(fg)
        mid.setAlpha(60)
        p.fillRect(self.rect(), bg)
        self._hits = []
        if not self.points:
            p.setPen(fg)
            p.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                       "Lancez l'analyse (Ctrl+R) pour voir l'évolution des "
                       "mesures pendant la nuit.")
            return
        W, H = self.width(), self.height()
        L, R, T, B = 70, 14, 22, 22
        xs = [pt[1] for pt in self.points]
        x0, x1 = min(xs), max(xs)
        if x1 <= x0:
            x0, x1 = x0 - 1, x1 + 1
        span = x1 - x0
        x0, x1 = x0 - 0.02 * span, x1 + 0.02 * span

        def px(x):
            return L + (x - x0) / (x1 - x0) * (W - L - R)

        n = len(self.panels)
        ph = (H - T - B) / max(n, 1)
        small = p.font()
        small.setPointSizeF(max(7.0, small.pointSizeF() - 1))
        p.setFont(small)
        cur_x = None
        for i, (key, title, dec) in enumerate(self.panels):
            top, bottom = T + i * ph + 4, T + (i + 1) * ph - 4
            vals = [pt[2].get(key) for pt in self.points
                    if pt[2].get(key) is not None]
            if not vals:
                continue
            lo, hi = min(vals), max(vals)
            med, lim = self.limits.get(key, (None, None))
            rng = (hi - lo) or abs(hi) * 0.05 or 1.0
            if lim is not None and lo - 0.6 * rng <= lim <= hi + 0.6 * rng:
                lo, hi = min(lo, lim), max(hi, lim)
            rng = (hi - lo) or 1.0
            lo, hi = lo - 0.08 * rng, hi + 0.08 * rng

            def py(v, lo=lo, hi=hi, top=top, bottom=bottom):
                return bottom - (v - lo) / (hi - lo) * (bottom - top)

            p.setBrush(Qt.BrushStyle.NoBrush)
            p.setPen(QPen(mid, 1))
            p.drawRect(QRectF(L, top, W - L - R, bottom - top))
            line_h = p.fontMetrics().height()
            p.setPen(fg)
            p.drawText(QRectF(2, top, L - 8, line_h), Qt.AlignmentFlag.AlignRight, title)
            if bottom - top >= 3 * line_h:        # place pour mini et maxi
                p.setPen(QColor(fg.red(), fg.green(), fg.blue(), 150))
                p.drawText(QRectF(2, top + line_h, L - 8, line_h),
                           Qt.AlignmentFlag.AlignRight, fr(hi, dec))
                p.drawText(QRectF(2, bottom - line_h, L - 8, line_h),
                           Qt.AlignmentFlag.AlignRight, fr(lo, dec))
            if med is not None and lo <= med <= hi:
                pen = QPen(QColor(fg.red(), fg.green(), fg.blue(), 110), 1,
                           Qt.PenStyle.DashLine)
                p.setPen(pen)
                p.drawLine(QPointF(L, py(med)), QPointF(W - R, py(med)))
            if lim is not None and lo <= lim <= hi:
                pen = QPen(QColor("#e08a3c"), 1, Qt.PenStyle.DotLine)
                p.setPen(pen)
                p.drawLine(QPointF(L, py(lim)), QPointF(W - R, py(lim)))
            # tracé
            line = QPen(QColor(fg.red(), fg.green(), fg.blue(), 45), 1)
            p.setPen(line)
            prev, prev_seg = None, None
            for pt in self.points:
                v = pt[2].get(key)
                seg = self.seg_of.get(pt[0])
                if v is None or seg != prev_seg:
                    prev = None
                prev_seg = seg
                if v is None:
                    continue
                cur = QPointF(px(pt[1]), py(v))
                if prev is not None:
                    p.drawLine(prev, cur)
                prev = cur
            p.setPen(Qt.PenStyle.NoPen)
            for src, x, vals_, state, name in self.points:
                v = vals_.get(key)
                if v is None:
                    continue
                c = QPointF(px(x), py(v))
                p.setBrush(QColor(self.STATE_COLORS[state]))
                r = 2.6 if state == "kept" else 3.4
                p.drawEllipse(c, r, r)
                self._hits.append((c, src, f"{name}\n{title} : {fr(v, dec)}"))
                if src == self.current:
                    cur_x = c.x()
        # image affichée
        if cur_x is not None:
            p.setPen(QPen(QColor(fg.red(), fg.green(), fg.blue(), 140), 1))
            p.drawLine(QPointF(cur_x, T), QPointF(cur_x, H - B))
        # axe horizontal
        p.setPen(QColor(fg.red(), fg.green(), fg.blue(), 170))
        if self.time_axis and len(self.segments) > 1:
            total = x1 - x0
            for k, (sa, sb, t_start) in enumerate(self.segments):
                share = max(1, int(8 * (sb - sa + 1) / total))
                step = next((s_ for s_ in (5, 10, 15, 30, 60, 120, 240)
                             if (sb - sa) / s_ <= share), 480)
                day0 = t_start.replace(hour=0, minute=0, second=0,
                                       microsecond=0)
                off = (t_start - day0).total_seconds() / 60.0 - sa
                a = -(-(sa + off) // step) * step
                p.setPen(QColor(fg.red(), fg.green(), fg.blue(), 170))
                while a - off <= sb:
                    t = day0 + timedelta(minutes=a)
                    p.drawText(QRectF(px(a - off) - 30, H - B + 4, 60, 16),
                               Qt.AlignmentFlag.AlignHCenter,
                               t.strftime("%H:%M"))
                    a += step
                night = (t_start - timedelta(hours=12)).strftime("%d/%m")
                p.drawText(QRectF(px(sa), T - 16, 160, 14),
                           Qt.AlignmentFlag.AlignLeft,
                           f"nuit du {night}")
                if k:
                    p.setPen(QPen(QColor(fg.red(), fg.green(), fg.blue(), 90),
                                  1, Qt.PenStyle.DashLine))
                    xs_ = (px(self.segments[k - 1][1]) + px(sa)) / 2
                    p.drawLine(QPointF(xs_, T), QPointF(xs_, H - B))
            p.setPen(QColor(fg.red(), fg.green(), fg.blue(), 170))
        elif self.time_axis:
            total = x1 - x0
            step = next((s_ for s_ in (5, 10, 15, 30, 60, 120, 240)
                         if total / s_ <= 8), 480)
            day0 = self.t0.replace(hour=0, minute=0, second=0, microsecond=0)
            off = (self.t0 - day0).total_seconds() / 60.0
            a = -(-(x0 + off) // step) * step       # première heure ronde
            while a - off <= x1:
                t = day0 + timedelta(minutes=a)
                p.drawText(QRectF(px(a - off) - 30, H - B + 4, 60, 16),
                           Qt.AlignmentFlag.AlignHCenter, t.strftime("%H:%M"))
                a += step
        else:
            n_pts = len(self.points)
            step = max(1, round(n_pts / 8))
            for k in range(1, n_pts + 1, step):
                p.drawText(QRectF(px(k) - 30, H - B + 4, 60, 16),
                           Qt.AlignmentFlag.AlignHCenter, f"n° {k}")
        # légende, en haut à droite
        fm = p.fontMetrics()
        items = (("kept", "gardée"), ("auto", "présélection"),
                 ("manual", "rejet manuel"))
        x = W - R - sum(fm.horizontalAdvance(lbl) + 26 for _, lbl in items)
        if self.time_axis and len(self.segments) < 2:
            p.setPen(QColor(fg.red(), fg.green(), fg.blue(), 150))
            p.drawText(QRectF(L, 3, 200, T - 4), Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                       "heure locale")
        for state, label in items:
            p.setPen(Qt.PenStyle.NoPen)
            p.setBrush(QColor(self.STATE_COLORS[state]))
            p.drawEllipse(QPointF(x + 4, T / 2 + 1), 3.4, 3.4)
            p.setPen(fg)
            p.drawText(QRectF(x + 11, 3, fm.horizontalAdvance(label) + 10, T - 4),
                       Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter, label)
            x += fm.horizontalAdvance(label) + 26

    def _nearest(self, pos):
        best, bd = None, 81.0
        for c, src, text in self._hits:
            d = (c.x() - pos.x()) ** 2 + (c.y() - pos.y()) ** 2
            if d < bd:
                best, bd = (src, text), d
        return best

    def mouseMoveEvent(self, e):
        hit = self._nearest(e.position().toPoint())
        if hit:
            QToolTip.showText(e.globalPosition().toPoint(), hit[1], self)
        else:
            QToolTip.hideText()

    def mousePressEvent(self, e):
        hit = self._nearest(e.position().toPoint())
        if hit:
            self.pointClicked.emit(hit[0])


class FileList(QTreeWidget):
    """Liste des images, avec une interface proche de QListWidget."""
    toggleRequested = pyqtSignal()

    def __init__(self):
        super().__init__()
        self.setColumnCount(len(COLUMNS))
        self.setHeaderLabels(COLUMNS)
        self.setColumnHidden(COL_SHARP, True)    # affichée en planétaire
        self.setColumnHidden(COL_ROT, True)      # affichée si le champ tourne
        self.setColumnHidden(COL_ALT, True)      # affichée si on la connaît
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.setRootIsDecorated(False)
        self.setUniformRowHeights(True)        # rapide avec un long SER
        self.setAllColumnsShowFocus(True)
        hdr = self.header()
        hdr.setStretchLastSection(False)
        hdr.setSectionResizeMode(COL_NAME, QHeaderView.ResizeMode.Stretch)
        for c in range(1, len(COLUMNS)):
            hdr.setSectionResizeMode(c, QHeaderView.ResizeMode.Interactive)
            if c not in LEFT_COLUMNS:
                set_align(self.headerItem(), c, ALIGN_RIGHT)
        for c, w in ((COL_NUM, 50), (COL_TYPE, 70), (COL_TEMP, 54),
                     (COL_ALT, 50), (COL_SCORE, 58),
                     (COL_FWHM, 52), (COL_ECC, 56), (COL_ROT, 56),
                     (COL_STARS, 58), (COL_BG, 62), (COL_SHARP, 62),
                     (COL_REASON, 150)):
            self.setColumnWidth(c, w)
        tips = {COL_TYPE: "Brute, dark, flat, offset ou dark de flat, "
                          "d'après l'en-tête FITS ou le nom du fichier",
                COL_NUM: "Numéro de l'image dans la séquence de prise de vue "
                         "(1 = la première), par dossier et par type ; ne "
                         "change ni avec l'analyse ni avec le tri",
                COL_TEMP: "Température du capteur en °C (en-tête FITS : "
                          "CCD-TEMP, DET-TEMP…, ou nom du fichier)",
                COL_ALT: "Hauteur de l'objet au-dessus de l'horizon, en "
                         "degrés, au moment de la pose (d'après RA, DEC, la "
                         "date et le lieu d'observation)",
                COL_ROT: "Rotation du champ par rapport à l'image de "
                         "référence, en degrés (monture alt-azimutale)",
                COL_SCORE: "Qualité globale des brutes, 100 = image de "
                           "référence",
                COL_FWHM: "Largeur à mi-hauteur des étoiles, en pixels du "
                          "capteur (plus petit = plus net)",
                COL_ECC: "Excentricité des étoiles : 0 = rondes, "
                         "proche de 1 = allongées (filé, vent, suivi)",
                COL_STARS: "Nombre d'étoiles détectées (baisse avec nuages, "
                           "buée, voile)",
                COL_BG: "Niveau du fond de ciel (monte avec Lune, aube, "
                        "voile, pollution)",
                COL_SHARP: "Netteté relative, utile en planétaire "
                           "(100 = la plus nette)",
                COL_REASON: "Pourquoi l'image est rejetée : par la "
                            "présélection ou à la main"}
        for c, t in tips.items():
            self.headerItem().setToolTip(c, t)
        self.sortByColumn(COL_NAME, Qt.SortOrder.AscendingOrder)
        self.setSortingEnabled(True)

    # interface façon QListWidget
    def count(self):
        return self.topLevelItemCount()

    def item(self, row):
        return self.topLevelItem(row)

    def row(self, item):
        return self.indexOfTopLevelItem(item)

    def takeItem(self, row):
        return self.takeTopLevelItem(row)

    def addItem(self, item):
        self.addTopLevelItem(item)

    def currentRow(self):
        it = self.currentItem()
        return self.indexOfTopLevelItem(it) if it is not None else -1

    def setCurrentRow(self, row):
        it = self.topLevelItem(row)
        if it is not None:
            self.setCurrentItem(it)
            self.scrollToItem(it)

    def keyPressEvent(self, e):
        if (e.key() in (Qt.Key.Key_Space.value, Qt.Key.Key_Delete.value,
                        Qt.Key.Key_X.value)
                and e.modifiers() == Qt.KeyboardModifier.NoModifier):
            self.toggleRequested.emit()
            return
        super().keyPressEvent(e)


SETTINGS = None


def settings():
    """Réglages mémorisés entre deux lancements (~/.config/astrocheck).
    Au premier lancement, les réglages de fitsview sont repris."""
    global SETTINGS
    if SETTINGS is None:
        SETTINGS = QSettings(APP_ID, APP_ID)
        if not SETTINGS.allKeys():
            old = QSettings("fitsview", "fitsview")
            for key in old.allKeys():
                SETTINGS.setValue(key, old.value(key))
    return SETTINGS


def setting_bool(key, default):
    v = settings().value(key, default)
    if isinstance(v, str):
        return v.lower() in ("1", "true", "yes")
    return bool(v)


_SIRIL_CMD = None


_SIRIL_VERSION = None


def siril_version():
    """Version de siril-cli installée (tuple d'entiers), ou None."""
    global _SIRIL_VERSION
    if _SIRIL_VERSION is not None:
        return _SIRIL_VERSION or None
    ver = ()
    cmd = find_siril()
    if cmd:
        try:
            out = subprocess.run(cmd + ["--version"], capture_output=True, text=True,
                                 timeout=20, stdin=subprocess.DEVNULL)
            m = re.search(r"(\d+)\.(\d+)(?:\.(\d+))?", (out.stdout or "") + (out.stderr or ""))
            if m:
                ver = tuple(int(x) for x in m.groups(default="0"))
        except (OSError, subprocess.SubprocessError):
            pass
    _SIRIL_VERSION = ver
    return ver or None


def find_siril():
    """Commande pour lancer siril-cli : installé normalement ou en Flatpak.
    Renvoie une liste (programme et arguments) ou None."""
    global _SIRIL_CMD
    if _SIRIL_CMD is not None:
        return _SIRIL_CMD or None
    cmd = []
    exe = shutil.which("siril-cli")
    if exe:
        cmd = [exe]
    elif shutil.which("flatpak"):
        try:
            ok = subprocess.run(["flatpak", "info", "org.siril.Siril"],
                                capture_output=True, timeout=10).returncode == 0
        except (OSError, subprocess.SubprocessError):
            ok = False
        if ok:
            cmd = ["flatpak", "run", "--command=siril-cli", "org.siril.Siril"]
    _SIRIL_CMD = cmd
    return cmd or None


class SirilStackDialog(QDialog):
    """Réglages de l'empilement Siril : rejet, normalisation, pondération,
    cadrage, drizzle, profondeur des images intermédiaires."""

    def __init__(self, parent=None, info=None):
        super().__init__(parent)
        self.setWindowTitle("Réglages de l'empilement Siril")
        self.info = info        # (nombre de brutes, (l, h), couleur, types, flats, place libre)
        o = siril_stack_options()
        lay = QVBoxLayout(self)
        form = QFormLayout()
        self.rej = QComboBox()
        for k, (name, _lo, _hi) in SIRIL_REJECTIONS.items():
            self.rej.addItem(name, k)
        self.rej.setCurrentIndex(list(SIRIL_REJECTIONS).index(o["rej"]))
        self.rej.setToolTip("Winsorized : le choix sûr. ESD généralisé : très efficace "
                            "au-delà d'une cinquantaine d'images. Percentile : peu "
                            "d'images (moins de 6). Linear Fit : beaucoup d'images "
                            "avec un fond qui change.")
        form.addRow("Rejet des pixels aberrants", self.rej)
        row = QHBoxLayout()
        self.lo, self.hi = QDoubleSpinBox(), QDoubleSpinBox()
        for sb, v in ((self.lo, o["lo"]), (self.hi, o["hi"])):
            sb.setRange(0.0, 10.0)
            sb.setDecimals(2)
            sb.setSingleStep(0.1)
            sb.setValue(v)
        row.addWidget(QLabel("bas"))
        row.addWidget(self.lo)
        row.addWidget(QLabel("haut"))
        row.addWidget(self.hi)
        row.addStretch(1)
        form.addRow("Seuils", row)
        self.rej.currentIndexChanged.connect(self._rej_changed)
        self.norm = QComboBox()
        for k, name in SIRIL_NORMS.items():
            self.norm.addItem(name, k)
        self.norm.setCurrentIndex(list(SIRIL_NORMS).index(o["norm"]))
        self.norm.setToolTip("Additive avec mise à l'échelle : le choix habituel pour les "
                             "brutes (le fond change au fil de la nuit). Multiplicative : "
                             "pour les flats.")
        form.addRow("Normalisation", self.norm)
        self.weight = QComboBox()
        for k, name in SIRIL_WEIGHTS.items():
            self.weight.addItem(name, k)
        self.weight.setCurrentIndex(list(SIRIL_WEIGHTS).index(o["weight"]))
        self.weight.setToolTip("Bruit de fond : les poses voilées ou plus bruitées comptent "
                               "moins. wFWHM et nombre d'étoiles : mesurés par Siril pendant "
                               "l'alignement.")
        form.addRow("Pondération", self.weight)
        self.framing = QComboBox()
        for k, name in SIRIL_FRAMINGS.items():
            self.framing.addItem(name, k)
        self.framing.setCurrentIndex(list(SIRIL_FRAMINGS).index(o["framing"]))
        self.framing.setToolTip("Avec une rotation de champ (Dwarf en alt-azimutal) ou une "
                                "dérive, « zone commune » donne une image sans bords "
                                "vides, « toutes les images » garde tout le champ couvert.")
        form.addRow("Cadrage du résultat", self.framing)
        self.drizzle = QCheckBox("Drizzle (drizzle bayer pour un capteur couleur)")
        self.drizzle.setChecked(o["drizzle"])
        form.addRow("", self.drizzle)
        row = QHBoxLayout()
        self.scale, self.pixfrac = QDoubleSpinBox(), QDoubleSpinBox()
        self.scale.setRange(1.0, 3.0)
        self.scale.setSingleStep(0.5)
        self.scale.setDecimals(1)
        self.scale.setValue(o["scale"])
        self.scale.setPrefix("× ")
        self.pixfrac.setRange(0.1, 1.0)
        self.pixfrac.setSingleStep(0.05)
        self.pixfrac.setDecimals(2)
        self.pixfrac.setValue(o["pixfrac"])
        row.addWidget(QLabel("échelle"))
        row.addWidget(self.scale)
        row.addWidget(QLabel("pixfrac"))
        row.addWidget(self.pixfrac)
        row.addStretch(1)
        form.addRow("", row)
        self.rgb_equal = QCheckBox("Égaliser le fond des trois couleurs (capteur couleur)")
        self.rgb_equal.setChecked(o["rgb_equal"])
        form.addRow("", self.rgb_equal)
        self.bits = QComboBox()
        for k, name in (("auto", "Automatique : 32 bits, ou 16 bits si la place manque"),
                        ("32", "32 bits"), ("16", "16 bits (deux fois moins de place)")):
            self.bits.addItem(name, k)
        self.bits.setCurrentIndex(["auto", "32", "16"].index(o["bits"]))
        form.addRow("Images intermédiaires", self.bits)
        lay.addLayout(form)
        self.space = QLabel()
        self.space.setWordWrap(True)
        lay.addWidget(self.space)
        for w_ in (self.drizzle, self.rgb_equal):
            w_.toggled.connect(lambda *_a: self._update())
        for w_ in (self.scale, self.pixfrac, self.lo, self.hi):
            w_.valueChanged.connect(lambda *_a: self._update())
        for w_ in (self.norm, self.weight, self.framing, self.bits):
            w_.currentIndexChanged.connect(lambda *_a: self._update())
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                              | QDialogButtonBox.StandardButton.Cancel
                              | QDialogButtonBox.StandardButton.RestoreDefaults)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        bb.button(QDialogButtonBox.StandardButton.RestoreDefaults).setText("Réglages conseillés")
        bb.button(QDialogButtonBox.StandardButton.RestoreDefaults).clicked.connect(self.defaults)
        lay.addWidget(bb)
        self._update()

    def _rej_changed(self, *_a):
        _name, lo, hi = SIRIL_REJECTIONS[self.rej.currentData()]
        if lo is not None:
            self.lo.setValue(lo)
            self.hi.setValue(hi)
        self._update()

    def defaults(self):
        d = SIRIL_STACK_DEFAULTS
        for combo, table, key in ((self.rej, SIRIL_REJECTIONS, "rej"), (self.norm, SIRIL_NORMS, "norm"),
                                  (self.weight, SIRIL_WEIGHTS, "weight"),
                                  (self.framing, SIRIL_FRAMINGS, "framing")):
            combo.setCurrentIndex(list(table).index(d[key]))
        self.lo.setValue(d["lo"])
        self.hi.setValue(d["hi"])
        self.drizzle.setChecked(d["drizzle"])
        self.scale.setValue(d["scale"])
        self.pixfrac.setValue(d["pixfrac"])
        self.rgb_equal.setChecked(d["rgb_equal"])
        self.bits.setCurrentIndex(0)

    def options(self):
        return {"rej": self.rej.currentData(), "lo": self.lo.value(), "hi": self.hi.value(),
                "norm": self.norm.currentData(), "weight": self.weight.currentData(),
                "framing": self.framing.currentData(), "drizzle": self.drizzle.isChecked(),
                "scale": self.scale.value(), "pixfrac": self.pixfrac.value(),
                "rgb_equal": self.rgb_equal.isChecked(), "bits": self.bits.currentData()}

    def _update(self):
        o = self.options()
        none = o["rej"] == "n"
        self.lo.setEnabled(not none)
        self.hi.setEnabled(not none)
        self.scale.setEnabled(o["drizzle"])
        self.pixfrac.setEnabled(o["drizzle"])
        self.framing.setEnabled(not o["drizzle"])
        self.framing.setToolTip(self.framing.toolTip() if not o["drizzle"] else
                                "Avec le drizzle, le cadrage est celui de la référence.")
        txt = "Empilement : " + siril_stack_summary(o) + "."
        if self.info:
            n, shape, cfa, types, n_flats, free = self.info
            go = lambda b: f"{b / 1e9:.0f} Go"
            n32 = siril_disk_need(n, shape, cfa, types, n_flats, 32, o)
            n16 = siril_disk_need(n, shape, cfa, types, n_flats, 16, o)
            txt += (f"\nPlace disque pour {n} brutes : {go(n32)} en 32 bits, {go(n16)} en 16 bits"
                    + (f" ; {go(free)} libres." if free else "."))
            if free and n16 > free:
                txt += " ⚠ Même en 16 bits, ça ne tient pas."
        self.space.setText(txt)

    def accept(self):
        save_siril_stack_options(self.options())
        super().accept()


class ExportDialog(QDialog):
    """Options de l'export vers un dossier de traitement."""

    def __init__(self, parent, n_kept, n_sel, folder, has_raw, has_ser,
                 has_measures, has_ref, kept_summary=""):
        super().__init__(parent)
        self.setWindowTitle("Exporter vers un dossier de traitement")
        self.setMinimumWidth(540)
        self.has_raw, self.has_measures, self.has_ref = \
            has_raw, has_measures, has_ref
        self.siril_cmd = find_siril()
        lay = QVBoxLayout(self)

        box = QGroupBox("Logiciel de traitement")
        bl = QHBoxLayout(box)
        self.rb_pi = QRadioButton("PixInsight")
        self.rb_siril = QRadioButton("Siril")
        bl.addWidget(self.rb_pi)
        bl.addWidget(self.rb_siril)
        bl.addStretch(1)
        lay.addWidget(box)

        box = QGroupBox("Images à exporter")
        bl = QVBoxLayout(box)
        self.rb_kept = QRadioButton(
            f"Toutes les images gardées ({kept_summary or n_kept})")
        self.rb_sel = QRadioButton(
            f"Seulement les images surlignées dans la liste ({n_sel})")
        bl.addWidget(self.rb_kept)
        bl.addWidget(self.rb_sel)
        self.rb_sel.setEnabled(n_sel > 0)
        (self.rb_sel if n_sel > 1 else self.rb_kept).setChecked(True)
        lay.addWidget(box)

        box = QGroupBox("Destination")
        bl = QVBoxLayout(box)
        row = QHBoxLayout()
        self.dest = QLineEdit(folder)
        browse = QPushButton("Parcourir…")
        browse.clicked.connect(self.browse)
        row.addWidget(self.dest)
        row.addWidget(browse)
        bl.addLayout(row)
        self.cb_lights = QCheckBox("Ranger par type : sous-dossiers lights, "
                                   "darks, flats, biases")
        bl.addWidget(self.cb_lights)
        lay.addWidget(box)

        box = QGroupBox("Fichiers")
        bl = QVBoxLayout(box)
        self.rb_copy = QRadioButton("Copier les fichiers")
        self.rb_link = QRadioButton("Créer des liens vers les originaux "
                                    "(instantané, ne prend pas de place)")
        bl.addWidget(self.rb_copy)
        bl.addWidget(self.rb_link)
        self.cb_raw = QCheckBox("Convertir les CR2 en FITS 16 bits")
        self.cb_raw.setToolTip("Décoché, les CR2 sont gardés tels quels : "
                               "Siril et PixInsight les lisent directement.")
        self.cb_raw.setVisible(has_raw)
        bl.addWidget(self.cb_raw)
        self.cb_num = QCheckBox("Renommer les brutes light_00001, "
                                "light_00002… avec l'image de référence en "
                                "premier")
        self.cb_num.setToolTip(
            "Siril aligne par défaut sur la première image de la séquence.\n"
            "Les autres images restent dans l'ordre de prise de vue.")
        self.cb_num.setEnabled(has_ref)
        bl.addWidget(self.cb_num)
        self.cb_weight = QCheckBox(
            f"Écrire le score de chaque brute dans les copies "
            f"(mot-clé {WEIGHT_KEY}, de 0 à 1)")
        self.cb_weight.setToolTip(
            "Pour pondérer l'empilement par la qualité mesurée par AstroCheck.\n"
            "PixInsight, ImageIntegration : Weights = FITS keyword, "
            f"Weight keyword = {WEIGHT_KEY}.\n"
            "Seulement avec « Copier les fichiers » : les originaux ne sont "
            "jamais modifiés.")
        self.cb_weight.setVisible(has_measures)
        bl.addWidget(self.cb_weight)
        self.cb_csv = QCheckBox("Joindre le tableau des mesures (mesures.csv)")
        self.cb_csv.setVisible(has_measures)
        bl.addWidget(self.cb_csv)
        if has_ser:
            note = QLabel("Les images issues d'une vidéo SER sont toujours "
                          "écrites en fichiers FITS.")
            note.setStyleSheet("color: gray;")
            note.setWordWrap(True)
            bl.addWidget(note)
        lay.addWidget(box)

        self.siril_box = QGroupBox("Siril")
        bl = QVBoxLayout(self.siril_box)
        self.cb_script = QCheckBox("Écrire le script de prétraitement "
                                   "(traitement.ssf)")
        bl.addWidget(self.cb_script)
        self.cb_run = QCheckBox("Lancer Siril tout de suite et afficher le "
                                "résultat dans AstroCheck")
        if self.siril_cmd:
            self.cb_run.setToolTip("Commande : " + " ".join(self.siril_cmd))
        else:
            self.cb_run.setEnabled(False)
            self.cb_run.setToolTip("siril-cli introuvable (ni installé, ni en "
                                   "Flatpak)")
        bl.addWidget(self.cb_run)
        row = QHBoxLayout()
        row.addWidget(QLabel("Après l'empilement :"))
        self.narrow = QComboBox()
        for k, label in NARROW_MODES.items():
            self.narrow.addItem(label, k)
        self.narrow.setToolTip(
            "Avec un filtre bi, tri ou quadri-bande sur une caméra couleur, "
            "AstroCheck sépare Ha (rouge) et OIII (vert + bleu) dans l'image "
            "empilée et compose les palettes choisies.")
        row.addWidget(self.narrow, 1)
        bl.addLayout(row)
        row = QHBoxLayout()
        self.stack_label = QLabel(siril_stack_summary(siril_stack_options()))
        self.stack_label.setWordWrap(True)
        self.stack_btn = QPushButton("Réglages de l'empilement…")
        self.stack_btn.clicked.connect(self.stack_settings)
        row.addWidget(self.stack_label, 1)
        row.addWidget(self.stack_btn)
        bl.addLayout(row)
        self.stack_info = None
        self.cb_script.toggled.connect(self._sync)
        self.cb_lights.toggled.connect(self._sync)
        self.cb_run.toggled.connect(self._sync)
        lay.addWidget(self.siril_box)

        self.pi_note = QLabel(
            "PixInsight : dans WeightedBatchPreprocessing, « Add Directory » "
            "sur le dossier exporté. Le fichier astrocheck_resume.txt indique "
            "l'image de référence à choisir si vous la fixez à la main.")
        self.pi_note.setWordWrap(True)
        self.pi_note.setStyleSheet("color: gray;")
        lay.addWidget(self.pi_note)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("Exporter")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

        # réglages mémorisés
        target = settings().value("export/target", "pixinsight")
        (self.rb_siril if target == "siril" else self.rb_pi).setChecked(True)
        self.cb_lights.setChecked(setting_bool("export/structure", True))
        (self.rb_link if setting_bool("export/link", False)
         else self.rb_copy).setChecked(True)
        self.cb_raw.setChecked(setting_bool("export/raw_to_fits", False))
        self.cb_csv.setChecked(setting_bool("export/csv", True))
        self.cb_weight.setChecked(setting_bool("export/weight", False))
        self.rb_link.toggled.connect(self._sync)
        self.cb_script.setChecked(setting_bool("export/script", True))
        self.cb_run.setChecked(setting_bool("export/run_siril", False)
                               and bool(self.siril_cmd))
        mode = settings().value("export/narrow", "rgb")
        self.narrow.setCurrentIndex(max(0, list(NARROW_MODES).index(mode)
                                        if mode in NARROW_MODES else 0))
        self.rb_pi.toggled.connect(self.target_changed)
        self.target_changed()

    def target_changed(self, *_):
        siril = self.rb_siril.isChecked()
        self.siril_box.setVisible(siril)
        self.pi_note.setVisible(not siril)
        key = "export/numbered_" + ("siril" if siril else "pixinsight")
        self.cb_num.setChecked(setting_bool(key, siril) and self.has_ref)
        self._sync()
        self.adjustSize()

    def stack_settings(self):
        dlg = SirilStackDialog(self, self.stack_info)
        if dlg.exec():
            self.stack_label.setText(siril_stack_summary(siril_stack_options()))

    def _sync(self, *_):
        self.cb_weight.setEnabled(not self.rb_link.isChecked())
        structure = self.cb_lights.isChecked()
        self.cb_script.setEnabled(structure)
        self.cb_run.setEnabled(bool(self.siril_cmd) and structure
                               and self.cb_script.isChecked())
        self.narrow.setEnabled(self.cb_run.isEnabled()
                               and self.cb_run.isChecked())
        self.stack_btn.setEnabled(structure and self.cb_script.isChecked())

    def browse(self):
        d = QFileDialog.getExistingDirectory(self, "Dossier de destination",
                                             self.dest.text())
        if d:
            self.dest.setText(d)

    def options(self):
        siril = self.rb_siril.isChecked()
        o = {
            "target": "siril" if siril else "pixinsight",
            "selected_only": self.rb_sel.isChecked(),
            "dest": os.path.expanduser(self.dest.text().strip()),
            "lights": self.cb_lights.isChecked(),
            "link": self.rb_link.isChecked(),
            "raw_to_fits": self.cb_raw.isChecked() and self.has_raw,
            "numbered": self.cb_num.isChecked() and self.has_ref,
            "csv": self.cb_csv.isChecked() and self.has_measures,
            "weight": self.cb_weight.isChecked() and self.has_measures
            and not self.rb_link.isChecked(),
            "script": siril and self.cb_script.isChecked()
            and self.cb_lights.isChecked(),
            "run": siril and self.cb_run.isEnabled() and self.cb_run.isChecked(),
            "narrow": self.narrow.currentData() or "rgb",
        }
        st = settings()
        st.setValue("export/target", o["target"])
        st.setValue("export/structure", o["lights"])
        st.setValue("export/link", o["link"])
        st.setValue("export/raw_to_fits", self.cb_raw.isChecked())
        st.setValue("export/csv", self.cb_csv.isChecked())
        st.setValue("export/weight", self.cb_weight.isChecked())
        st.setValue("export/script", self.cb_script.isChecked())
        st.setValue("export/run_siril", self.cb_run.isChecked())
        st.setValue("export/narrow", o["narrow"])
        st.setValue("export/numbered_" + o["target"], self.cb_num.isChecked())
        return o


class SirilRunDialog(QDialog):
    """Exécute un script avec siril-cli et affiche sa sortie en direct."""
    resultsReady = pyqtSignal(object)

    def __init__(self, parent, workdir, script):
        super().__init__(parent)
        self.setWindowTitle("Siril — " + os.path.basename(script))
        self.resize(820, 520)
        self.workdir, self.script = workdir, script
        self.started = datetime.now().timestamp()
        lay = QVBoxLayout(self)
        self.status = QLabel("Démarrage de Siril…")
        lay.addWidget(self.status)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        mono = QFont("Monospace")
        mono.setStyleHint(QFont.StyleHint.TypeWriter)
        mono.setPointSize(9)
        self.log.setFont(mono)
        lay.addWidget(self.log)
        row = QHBoxLayout()
        self.btn_save = QPushButton("Enregistrer le journal…")
        self.btn_save.clicked.connect(self.save_log_as)
        self.btn_stop = QPushButton("Arrêter")
        self.btn_close = QPushButton("Fermer")
        self.btn_close.setEnabled(False)
        row.addWidget(self.btn_save)
        row.addStretch(1)
        row.addWidget(self.btn_stop)
        row.addWidget(self.btn_close)
        lay.addLayout(row)
        self.btn_stop.clicked.connect(self.stop)
        self.btn_close.clicked.connect(self.accept)

        self.proc = QProcess(self)
        self.proc.setProcessChannelMode(QProcess.ProcessChannelMode.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self.read_output)
        self.proc.finished.connect(self.done_running)
        self.proc.errorOccurred.connect(self.failed)
        cmd = find_siril() or ["siril-cli"]
        args = cmd[1:] + ["-d", workdir, "-s", script]
        self.log.appendPlainText("$ " + " ".join(
            [cmd[0]] + [f'"{a}"' if " " in a else a for a in args]) + "\n")
        self.proc.setWorkingDirectory(workdir)
        self.proc.start(cmd[0], args)

    def read_output(self):
        text = bytes(self.proc.readAllStandardOutput()).decode(
            "utf-8", "replace")
        for line in text.splitlines():
            line = line.rstrip()
            if not line:
                continue
            self.log.appendPlainText(line)
            low = line.lower()
            if "running command" in low or "exécution de la commande" in low:
                self.status.setText(line.split(":", 1)[-1].strip()[:90])

    def auto_log_path(self):
        stamp = datetime.fromtimestamp(self.started).strftime("%Y%m%d_%H%M%S")
        return os.path.join(self.workdir, f"siril_{stamp}.log")

    def write_log(self, path):
        try:
            with open(path, "w", encoding="utf-8") as f:
                f.write(self.log.toPlainText() + "\n")
            return True
        except OSError as e:
            QMessageBox.warning(self, APP_NAME, f"Journal non enregistré :\n{e}")
            return False

    def save_log_as(self):
        out, _ = QFileDialog.getSaveFileName(
            self, "Enregistrer le journal de Siril", self.auto_log_path(),
            "Journal (*.log *.txt)")
        if out and self.write_log(out):
            self.status.setText(f"Journal enregistré : {out}")

    def find_results(self):
        """Images produites par ce passage du script (dossier de travail)."""
        out = []
        try:
            names = os.listdir(self.workdir)
        except OSError:
            return out
        for n in names:
            full = os.path.join(self.workdir, n)
            if (os.path.isfile(full) and is_fits(n)
                    and n.lower().startswith(("resultat", "result"))
                    and os.path.getmtime(full) >= self.started - 1):
                out.append(full)
        return out

    def stop(self):
        if self.proc.state() != QProcess.ProcessState.NotRunning:
            self.proc.kill()
            self.log.appendPlainText("\n— arrêté par l'utilisateur —")

    def failed(self, err):
        if err == QProcess.ProcessError.FailedToStart:
            self.status.setText("Impossible de lancer siril-cli.")
            self.btn_stop.setEnabled(False)
            self.btn_close.setEnabled(True)

    def done_running(self, code, _status):
        self.btn_stop.setEnabled(False)
        self.btn_close.setEnabled(True)
        self.log.appendPlainText(f"\n— fin de Siril, code {code} —")
        log_path = self.auto_log_path()
        saved = self.write_log(log_path)
        results = sorted(self.find_results())
        note = (f"  Journal : {os.path.basename(log_path)}" if saved else "")
        if code == 0 and results:
            self.status.setText(f"Terminé : {len(results)} image(s) produite(s), "
                                "ouverte(s) dans AstroCheck." + note)
            self.resultsReady.emit(results)
        elif code == 0:
            self.status.setText("Siril a terminé, mais aucun fichier résultat "
                                "n'a été trouvé. Consultez le journal." + note)
        else:
            self.status.setText(f"Siril s'est arrêté avec une erreur "
                                f"(code {code}). Les dernières lignes du "
                                "journal indiquent pourquoi." + note)

    def reject(self):
        if self.proc.state() != QProcess.ProcessState.NotRunning:
            if QMessageBox.question(self, APP_NAME, "Siril travaille encore. "
                                    "L'arrêter ?") != QMessageBox.StandardButton.Yes:
                return
            self.proc.kill()
            self.proc.waitForFinished(3000)
        super().reject()


class PreselectDialog(QDialog):
    """Réglage des critères, avec le nombre d'images écartées en direct."""

    def __init__(self, parent, criteria, measures):
        super().__init__(parent)
        self.setWindowTitle("Critères de présélection")
        self.measures = measures
        self.planet = series_mode(measures) == "planet"
        form = QFormLayout(self)

        intro = QLabel(
            "Série planétaire : les images sont jugées sur leur netteté."
            if self.planet else
            "Les seuils sont relatifs à la série : une image est écartée "
            "quand elle s'éloigne nettement de ses voisines. Plus la valeur "
            "est petite, plus la présélection est sévère.")
        intro.setWordWrap(True)
        form.addRow(intro)

        def spin(lo, hi, step, dec, val, suffix=""):
            sb = QDoubleSpinBox()
            sb.setRange(lo, hi)
            sb.setSingleStep(step)
            sb.setDecimals(dec)
            sb.setValue(val)
            sb.setSuffix(suffix)
            sb.valueChanged.connect(self.update_preview)
            return sb

        self.sb = {
            "fwhm": spin(1.0, 5.0, 0.05, 2, criteria["fwhm"], " × médiane"),
            "stars": spin(0.5, 50, 0.5, 1, criteria["stars"], " × dispersion"),
            "ecc": spin(0.5, 50, 0.5, 1, criteria["ecc"], " × dispersion"),
            "bg": spin(0.5, 50, 0.5, 1, criteria["bg"], " × dispersion"),
            "glow": spin(0.5, 50, 0.5, 1, criteria.get("glow", PRESELECT_DEFAULTS["glow"]),
                         " × dispersion"),
            "sharp": spin(0, 100, 5, 0, criteria["sharp"], " % de la médiane"),
        }
        labels = {"fwhm": "FWHM maximale",
                  "stars": "Étoiles : écart maximal (en moins)",
                  "ecc": "Excentricité : écart maximal",
                  "bg": "Fond de ciel : écart maximal",
                  "glow": "Lumière parasite : écart maximal",
                  "sharp": "Netteté minimale"}
        keys = ["sharp"] if self.planet else ["fwhm", "stars", "ecc", "bg", "glow"]
        for k in keys:
            form.addRow(labels[k], self.sb[k])

        self.preview = QLabel()
        self.preview.setStyleSheet("font-weight: bold;")
        form.addRow(self.preview)

        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
                                | QDialogButtonBox.StandardButton.RestoreDefaults)
        btns.button(QDialogButtonBox.StandardButton.Ok).setText("Appliquer")
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        btns.button(QDialogButtonBox.StandardButton.RestoreDefaults).clicked.connect(
            self.restore)
        form.addRow(btns)
        note = QLabel("Les images que vous avez rejetées ou gardées à la "
                      "main ne sont pas modifiées.")
        note.setStyleSheet("color: gray;")
        note.setWordWrap(True)
        form.addRow(note)
        self.update_preview()

    def values(self):
        return OrderedDict((k, sb.value()) for k, sb in self.sb.items())

    def restore(self):
        for k, sb in self.sb.items():
            sb.setValue(PRESELECT_DEFAULTS[k])

    def update_preview(self, *_):
        n_bad = len(preselect(self.measures, self.values()))
        n = len(self.measures)
        self.preview.setText(f"→ {n_bad} image(s) sur {n} seraient écartées")


# ----------------------------------------------------------------------------
# Fenêtre principale
# ----------------------------------------------------------------------------

class PublishDialog(QDialog):
    """Publier une image finale sur le site : image, textes, fiche technique,
    nuits de pose tirées du journal, et résolution astrométrique de l'image."""

    def __init__(self, parent, target, entries, solver_ok):
        super().__init__(parent)
        self.setWindowTitle("Publier sur le site")
        self.entries = entries
        self.catalogue = None
        self.existing = []
        st = settings()
        lay = QVBoxLayout(self)

        site = QGroupBox("Site")
        sf = QFormLayout(site)
        self.url = QLineEdit(st.value("site/url", SITE_DEFAUT) or SITE_DEFAUT)
        self.token = QLineEdit(st.value("site/jeton", "") or "")
        self.token.setEchoMode(QLineEdit.EchoMode.Password)
        self.token.setPlaceholderText("le jeton ERICASTRO_JETON_API du serveur")
        row = QHBoxLayout()
        row.addWidget(self.token, 1)
        test = QPushButton("Tester")
        test.clicked.connect(self.test_site)
        row.addWidget(test)
        sf.addRow("Adresse", self.url)
        sf.addRow("Jeton", row)
        self.site_state = QLabel("")
        self.site_state.setWordWrap(True)
        sf.addRow("", self.site_state)
        lay.addWidget(site)

        form = QFormLayout()
        img_row = QHBoxLayout()
        self.image = QLineEdit(st.value("site/derniere_image", "") or "")
        self.image.setPlaceholderText("l'image finale traitée (JPEG, PNG, TIFF)")
        pick = QPushButton("Choisir…")
        pick.clicked.connect(self.pick_image)
        img_row.addWidget(self.image, 1)
        img_row.addWidget(pick)
        form.addRow("Image finale", img_row)
        sol_row = QHBoxLayout()
        self.solve_image = QLineEdit()
        self.solve_image.setPlaceholderText("facultatif : l'empilement FITS, ou l'image avant réduction d'étoiles (même cadrage)")
        self.solve_image.setToolTip("La réduction d'étoiles empêche souvent ASTAP de reconnaître le champ. "
                                    "Avec l'empilement FITS (non recadré), AstroCheck le résout puis retrouve où "
                                    "l'image finale s'y place. C'est toujours l'image finale qui est publiée.")
        pick2 = QPushButton("Choisir…")
        pick2.clicked.connect(lambda: self.pick_image(self.solve_image))
        sol_row.addWidget(self.solve_image, 1)
        sol_row.addWidget(pick2)
        form.addRow("Pour la résolution", sol_row)
        self.send_fits = QCheckBox("Envoyer aussi ce FITS au site (conservé sur le serveur, jamais affiché)")
        self.send_fits.setEnabled(False)
        self.solve_image.textChanged.connect(
            lambda t: self.send_fits.setEnabled(t.strip().lower().endswith(FITS_EXT)))
        form.addRow("", self.send_fits)
        self.target = QLineEdit(target or "")
        self.target.editingFinished.connect(self.lookup_target)
        form.addRow("Cible", self.target)
        self.replace = QComboBox()
        self.replace.addItem("Nouvelle photo", "")
        self.replace.currentIndexChanged.connect(self.mode_changed)
        form.addRow("Sur le site", self.replace)
        vrow = QHBoxLayout()
        self.version_name = QLineEdit()
        self.version_name.setPlaceholderText("RGB, HOO, Hubble… (facultatif pour une photo seule)")
        self.version_palette = QLineEdit()
        self.version_palette.setPlaceholderText("palette : Hα + OIII, SHO synthétique…")
        vrow.addWidget(self.version_name, 1)
        vrow.addWidget(self.version_palette, 1)
        form.addRow("Version", vrow)
        nrow = QHBoxLayout()
        self.version_note = QLineEdit()
        self.version_note.setPlaceholderText("facultatif : ce que change ce traitement")
        self.version_main = QCheckBox("Version principale (vignette de la galerie)")
        nrow.addWidget(self.version_note, 1)
        nrow.addWidget(self.version_main)
        form.addRow("Note de version", nrow)
        self.title_fr = QLineEdit()
        self.title_fr.setPlaceholderText("vide : le nom de la cible")
        self.title_en = QLineEdit()
        self.title_en.setPlaceholderText("vide : traduit automatiquement par le site")
        form.addRow("Titre", self.title_fr)
        form.addRow("Titre (anglais)", self.title_en)
        self.text_fr = QPlainTextEdit()
        self.text_fr.setPlaceholderText("Les conditions de la nuit, ce que montre l'image…")
        self.text_fr.setFixedHeight(80)
        self.text_en = QPlainTextEdit()
        self.text_en.setPlaceholderText("vide : traduit automatiquement par le site (DeepL), à relire dans l'administration")
        self.text_en.setFixedHeight(60)
        form.addRow("Texte", self.text_fr)
        form.addRow("Texte (anglais)", self.text_en)
        self.filters = QLineEdit()
        form.addRow("Filtres", self.filters)
        self.processing = QLineEdit(st.value("site/traitement", "") or "")
        self.processing.setPlaceholderText("Siril, PixInsight, GraXpert…")
        form.addRow("Traitement", self.processing)
        inst = QHBoxLayout()
        self.rig_boxes = {}
        for code, label in (("n200", "TS 200/800"), ("o85", "Omegon 85"), ("a60z", "Askar 60F + ASI294"),
                            ("a60c", "Askar 60F + Canon"), ("o85c", "Omegon 85 + Canon"),
                            ("dtele", "Dwarf TELE"), ("dwide", "Dwarf WIDE")):
            cb = QCheckBox(label)
            self.rig_boxes[code] = cb
            inst.addWidget(cb)
        form.addRow("Instruments", inst)
        self.fov = QDoubleSpinBox()
        self.fov.setRange(0, 60)
        self.fov.setDecimals(2)
        self.fov.setSingleStep(0.05)
        self.fov.setSuffix(" °")
        self.fov.setSpecialValueText("d'après l'instrument coché")
        self.fov.setToolTip("Hauteur du champ de l'image finale, pour ASTAP. À saisir pour un instrument "
                            "absent de la liste (par exemple : 57,3 × hauteur du capteur en mm / focale en mm).")
        form.addRow("Champ vertical", self.fov)
        lay.addLayout(form)

        vhead = QHBoxLayout()
        vhead.addWidget(QLabel("Autres versions de la même image (HOO, Hubble…) :"), 1)
        addv = QPushButton("Ajouter des versions…")
        addv.clicked.connect(self.add_versions)
        delv = QPushButton("Retirer")
        delv.clicked.connect(self.remove_version)
        vhead.addWidget(addv)
        vhead.addWidget(delv)
        lay.addLayout(vhead)
        self.vtable = QTableWidget(0, 4)
        self.vtable.setHorizontalHeaderLabels(["Fichier", "Nom", "Palette", "Note"])
        self.vtable.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.vtable.setMinimumHeight(90)
        self.vtable.itemChanged.connect(lambda *_: self.refresh_main_choice())
        lay.addWidget(self.vtable)
        mrow = QHBoxLayout()
        mrow.addWidget(QLabel("Mise en avant (vignette de la galerie) :"))
        self.main_choice = QComboBox()
        mrow.addWidget(self.main_choice, 1)
        lay.addLayout(mrow)
        self.version_name.textChanged.connect(lambda *_: self.refresh_main_choice())
        self.refresh_main_choice()

        lay.addWidget(QLabel("Nuits de pose (journal d'AstroCheck) :"))
        self.table = QTableWidget(0, 6)
        self.table.setHorizontalHeaderLabels(["Nuit", "Instrument", "Filtre", "Poses gardées", "Total", "FWHM"])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setMinimumHeight(140)
        lay.addWidget(self.table)

        self.solve = QCheckBox("Résoudre l'image finale (grille RA/DEC et noms d'objets sur le site)")
        self.solve.setChecked(solver_ok)
        self.solve.setEnabled(solver_ok)
        if not solver_ok:
            self.solve.setToolTip("ASTAP ou Siril introuvable")
        lay.addWidget(self.solve)
        self.publish_now = QCheckBox("Mettre en ligne tout de suite (sinon brouillon à relire dans l'administration)")
        lay.addWidget(self.publish_now)

        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.button(QDialogButtonBox.StandardButton.Ok).setText("Envoyer")
        bb.accepted.connect(self.check_and_accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.resize(900, 760)
        self.fill_sessions()
        if self.token.text().strip():
            QTimer.singleShot(0, self.lookup_target)

    # -- site
    def site(self):
        return self.url.text().strip() or SITE_DEFAUT, self.token.text().strip()

    def test_site(self):
        base, tok = self.site()
        self.site_state.setText("Connexion…")
        QApplication.processEvents()
        code, body = site_request(base, tok, "/api/instruments/", timeout=10)
        if code == 200:
            self.site_state.setText(f"Connecté : {len(body.get('instruments', []))} instruments sur le site.")
            settings().setValue("site/url", base)
            settings().setValue("site/jeton", tok)
            self.lookup_target()
        else:
            self.site_state.setText(site_error(code, body))

    def lookup_target(self):
        """Interroge le site : nom officiel, alias et photos déjà publiées de la cible."""
        base, tok = self.site()
        name = self.target.text().strip()
        if not tok or not name:
            return
        code, body = site_request(base, tok, "/api/cible/?" + urllib.parse.urlencode({"q": name}), timeout=10)
        if code != 200:
            self.site_state.setText(site_error(code, body))
            return
        self.catalogue = body.get("catalogue")
        self.existing = body.get("photos") or []
        self.replace.clear()
        self.replace.addItem("Nouvelle photo", "")
        for p in self.existing:
            draft = "" if p.get("publiee") else " (brouillon)"
            self.replace.addItem(f"Ajouter une version à « {p['titre']} »{draft}", "version:" + p["slug"])
            self.replace.addItem(f"Remplacer « {p['titre']} »{draft}", p["slug"])
        c = self.catalogue
        self.site_state.setText(
            (f"{name} : {c['designation']}" + (f" · {c['nom_fr']}" if c.get("nom_fr") else "")
             + (f" · {len(self.existing)} photo(s) déjà sur le site" if self.existing else ""))
            if c else f"« {name} » n'est pas dans le catalogue : la cible sera créée sans coordonnées.")
        self.fill_sessions()

    def names(self):
        n = [self.target.text().strip()]
        c = self.catalogue
        if c:
            n += [c.get("designation"), *(c.get("alias") or []), c.get("nom_fr"), c.get("nom_en")]
        return n

    def fill_sessions(self):
        self.sessions = seances_for(self.entries, self.names())
        self.table.setRowCount(len(self.sessions))
        for i, x in enumerate(self.sessions):
            total = (x["pose_s"] or 0) * (x["n_gardees"] or 0)
            cells = [x["nuit"], x["instrument"] or x["camera"] or "?", x["filtre"] or "—",
                     f"{x['n_gardees'] or '?'}/{x['n_total'] or '?'} × {fr(x['pose_s'] or 0, 0)} s",
                     hm(total), f"{fr(x['fwhm'], 1)} px" if x.get("fwhm") else "—"]
            for j, t in enumerate(cells):
                it = QTableWidgetItem(str(t))
                if j == 0:
                    it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                    it.setCheckState(Qt.CheckState.Checked)
                self.table.setItem(i, j, it)
        rigs = {x["instrument"] for x in self.sessions if x["instrument"]}
        for code, cb in self.rig_boxes.items():
            cb.setChecked(code in rigs)
        if not self.filters.text().strip():
            self.filters.setText(" + ".join(OrderedDict.fromkeys(x["filtre"] for x in self.sessions if x["filtre"])))

    def chosen_sessions(self):
        return [x for i, x in enumerate(self.sessions)
                if self.table.item(i, 0) and self.table.item(i, 0).checkState() == Qt.CheckState.Checked]

    def pick_image(self, edit=None):
        edit = edit or self.image
        start = os.path.dirname(edit.text() or self.image.text()) or os.path.expanduser("~")
        filt = "Images (*.jpg *.jpeg *.png *.tif *.tiff *.webp)"
        if edit is self.solve_image:
            filt = "Empilement ou image (*.fit *.fits *.fts *.jpg *.jpeg *.png *.tif *.tiff);;" + filt
        f, _ = QFileDialog.getOpenFileName(self, "Image", start, filt)
        if f:
            edit.setText(f)

    def check_and_accept(self):
        base, tok = self.site()
        if not tok:
            QMessageBox.warning(self, APP_NAME, "Indiquez le jeton du site (voir le README d'ericastro.fr).")
            return
        path = os.path.expanduser(self.image.text().strip())
        if not path:
            QMessageBox.warning(self, APP_NAME, "Choisissez l'image finale à publier.")
            return
        if not os.path.isfile(path):
            QMessageBox.warning(self, APP_NAME, f"Image finale introuvable :\n{path}\n\nUtilisez « Choisir… » "
                                "pour la désigner.")
            return
        self.image.setText(path)
        other = os.path.expanduser(self.solve_image.text().strip())
        if other and not os.path.isfile(other):
            QMessageBox.warning(self, APP_NAME, f"Fichier « Pour la résolution » introuvable :\n{other}")
            return
        self.solve_image.setText(other)
        for v in self.extra_versions():
            if not v["nom"]:
                QMessageBox.warning(self, APP_NAME, f"Donnez un nom à la version {os.path.basename(v['path'])}.")
                return
            if not os.path.isfile(v["path"]):
                QMessageBox.warning(self, APP_NAME, f"Version introuvable :\n{v['path']}")
                return
        if self.vtable.rowCount() and not self.version_name.text().strip():
            QMessageBox.warning(self, APP_NAME, "Donnez aussi un nom à l'image finale (RGB par exemple) : "
                                "c'est le nom de son onglet sur le site.")
            return
        if self.mode()[0] == "version" and not self.version_name.text().strip():
            QMessageBox.warning(self, APP_NAME, "Donnez un nom à cette version (HOO, Hubble…).")
            return
        if not self.target.text().strip() and not self.replace.currentData():
            QMessageBox.warning(self, APP_NAME, "Indiquez la cible (par exemple IC 1805).")
            return
        st = settings()
        st.setValue("site/url", base)
        st.setValue("site/jeton", tok)
        st.setValue("site/derniere_image", self.image.text().strip())
        st.setValue("site/traitement", self.processing.text().strip())
        self.accept()

    @staticmethod
    def guess_version_name(path):
        stem = os.path.splitext(os.path.basename(path))[0]
        last = re.split(r"[_\-\s]+", stem)[-1]
        known = {"rgb": "RGB", "hoo": "HOO", "sho": "Hubble (SHO)", "hubble": "Hubble", "hso": "HSO",
                 "starless": "Sans étoiles", "ha": "Hα", "oiii": "OIII"}
        return known.get(last.lower(), last.upper() if len(last) <= 4 else last.capitalize())

    def add_versions(self):
        start = os.path.dirname(self.image.text()) or os.path.expanduser("~")
        files, _ = QFileDialog.getOpenFileNames(self, "Autres versions", start,
                                                "Images (*.jpg *.jpeg *.png *.tif *.tiff *.webp)")
        self.vtable.blockSignals(True)
        for f in files:
            r = self.vtable.rowCount()
            self.vtable.insertRow(r)
            it = QTableWidgetItem(os.path.basename(f))
            it.setData(Qt.ItemDataRole.UserRole, f)
            it.setFlags(it.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.vtable.setItem(r, 0, it)
            self.vtable.setItem(r, 1, QTableWidgetItem(self.guess_version_name(f)))
            self.vtable.setItem(r, 2, QTableWidgetItem(""))
            self.vtable.setItem(r, 3, QTableWidgetItem(""))
        self.vtable.blockSignals(False)
        if files and not self.version_name.text().strip():
            self.version_name.setText(self.guess_version_name(self.image.text()) if self.image.text() else "RGB")
        self.refresh_main_choice()

    def remove_version(self):
        rows = sorted({i.row() for i in self.vtable.selectedIndexes()}, reverse=True)
        for r in rows:
            self.vtable.removeRow(r)
        self.refresh_main_choice()

    def extra_versions(self):
        out = []
        for r in range(self.vtable.rowCount()):
            cell = lambda c: (self.vtable.item(r, c).text().strip() if self.vtable.item(r, c) else "")  # noqa: E731
            out.append({"path": self.vtable.item(r, 0).data(Qt.ItemDataRole.UserRole),
                        "nom": cell(1), "palette": cell(2), "note": cell(3)})
        return out

    def refresh_main_choice(self):
        keep = self.main_choice.currentIndex()
        self.main_choice.blockSignals(True)
        self.main_choice.clear()
        self.main_choice.addItem(f"l'image finale ({self.version_name.text().strip() or 'sans nom'})")
        for v in self.extra_versions():
            self.main_choice.addItem(v["nom"] or os.path.basename(v["path"]))
        self.main_choice.setCurrentIndex(keep if 0 <= keep < self.main_choice.count() else 0)
        self.main_choice.blockSignals(False)
        self.main_choice.setEnabled(self.vtable.rowCount() > 0 or self.mode()[0] == "version")

    def mode(self):
        """("nouvelle", None), ("version", slug) ou ("remplacer", slug)."""
        d = self.replace.currentData() or ""
        if d.startswith("version:"):
            return "version", d[8:]
        return ("remplacer", d) if d else ("nouvelle", None)

    def mode_changed(self, *_):
        kind, _slug = self.mode()
        is_version = kind == "version"
        self.version_main.setEnabled(is_version)
        for w in (self.title_fr, self.title_en, self.text_fr, self.text_en, self.filters, self.processing, self.table):
            w.setEnabled(not is_version)            # une version reprend la fiche de la photo
        for cb in self.rig_boxes.values():
            cb.setEnabled(not is_version)
        if is_version and self.solve.isEnabled():
            self.solve.setChecked(False)            # même cadrage : la solution de la photo sert
            self.solve.setText("Résoudre l'image (seulement si son cadrage diffère de la photo)")
        elif self.solve.isEnabled():
            self.solve.setChecked(True)
            self.solve.setText("Résoudre l'image finale (grille RA/DEC et noms d'objets sur le site)")

    def payload(self):
        kind, slug = self.mode()
        if kind == "version":
            return {"version_de": slug, "version_nom": self.version_name.text().strip(),
                    "version_palette": self.version_palette.text().strip(),
                    "version_note_fr": self.version_note.text().strip(),
                    "principale": self.version_main.isChecked() or (self.vtable.rowCount() > 0 and self.main_choice.currentIndex() == 0),
                    "designation": self.target.text().strip()}
        d = {"designation": self.target.text().strip(),
             "titre_fr": self.title_fr.text().strip(), "titre_en": self.title_en.text().strip(),
             "texte_fr": self.text_fr.toPlainText().strip(), "texte_en": self.text_en.toPlainText().strip(),
             "filtres": self.filters.text().strip(), "traitement": self.processing.text().strip(),
             "instruments": [c for c, cb in self.rig_boxes.items() if cb.isChecked()],
             "seances": self.chosen_sessions(), "publier": self.publish_now.isChecked()}
        for k, w in (("version_nom", self.version_name), ("version_palette", self.version_palette),
                     ("version_note_fr", self.version_note)):
            if w.text().strip():
                d[k] = w.text().strip()
        if kind == "remplacer":
            d["remplacer"] = slug
            for k in ("titre_fr", "titre_en", "texte_fr", "texte_en"):   # vide : on garde le texte du site
                if not d[k]:
                    del d[k]
        return d


# ----------------------------------------------------------------------------
# Fenêtre « Empiler une vidéo »
# ----------------------------------------------------------------------------

class LuckyWorker(QThread):
    progress = pyqtSignal(float, str)
    done = pyqtSignal(object)
    failed = pyqtSignal(str)

    def __init__(self, path, garder):
        super().__init__()
        self.path, self.garder, self.stop = path, garder, False

    def run(self):
        try:
            res = lucky_stack(self.path, self.garder, progress=lambda f, m: self.progress.emit(f, m),
                              cancel=lambda: self.stop)
            self.done.emit(res)
        except Cancelled:
            self.failed.emit("")
        except Exception as e:  # noqa: BLE001  affiché tel quel à l'utilisateur
            self.failed.emit(str(e))


class LuckyDialog(QDialog):
    """Empiler une vidéo de la Lune, du Soleil ou d'une planète (MP4 du Dwarf 3, SER) :
    tri des images par netteté, alignement, moyenne des meilleures, puis accentuation."""

    def __init__(self, parent, path=""):
        super().__init__(parent)
        self.setWindowTitle("Empiler une vidéo (Lune, Soleil, planètes)")
        self.resize(980, 720)
        self.res, self.worker, self.saved = None, None, None
        st = settings()
        lay = QVBoxLayout(self)

        row = QHBoxLayout()
        self.path = QLineEdit(path)
        self.path.setPlaceholderText("une vidéo MP4 du Dwarf 3, ou un SER")
        self.path.editingFinished.connect(self.read_info)
        pick = QPushButton("Choisir…")
        pick.clicked.connect(self.pick)
        row.addWidget(QLabel("Vidéo"))
        row.addWidget(self.path, 1)
        row.addWidget(pick)
        lay.addLayout(row)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        lay.addWidget(self.info)

        form = QFormLayout()
        self.keep = QSpinBox()
        self.keep.setRange(2, 90)
        self.keep.setSuffix(" %")
        self.keep.setValue(int(st.value("video/garder", 25) or 25))
        self.keep.setToolTip("Part des images les plus nettes à empiler. Plus on en garde, moins il y a de "
                             "bruit ; moins on en garde, plus on écarte les moments de turbulence.")
        form.addRow("Images gardées", self.keep)
        sl = QHBoxLayout()
        self.sharp = QSlider(Qt.Orientation.Horizontal)
        self.sharp.setRange(0, 30)
        self.sharp.setValue(int(st.value("video/accentuation", 10) or 10))
        self.sharp_txt = QLabel("")
        self.sharp.valueChanged.connect(self.on_sharp)
        sl.addWidget(self.sharp, 1)
        sl.addWidget(self.sharp_txt)
        form.addRow("Accentuation", sl)
        lay.addLayout(form)

        go = QHBoxLayout()
        self.run_btn = QPushButton("Empiler")
        self.run_btn.clicked.connect(self.start)
        self.cancel_btn = QPushButton("Arrêter")
        self.cancel_btn.clicked.connect(self.cancel)
        self.cancel_btn.setEnabled(False)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.state = QLabel("")
        go.addWidget(self.run_btn)
        go.addWidget(self.cancel_btn)
        go.addWidget(self.bar, 1)
        lay.addLayout(go)
        lay.addWidget(self.state)

        vues = QHBoxLayout()
        self.before, self.after = QLabel(), QLabel()
        for titre, lab in (("Meilleure image seule", self.before), ("Empilement accentué", self.after)):
            box = QVBoxLayout()
            box.addWidget(QLabel(f"<b>{titre}</b>"))
            lab.setMinimumSize(420, 420)
            lab.setAlignment(Qt.AlignmentFlag.AlignCenter)
            lab.setStyleSheet("background:#05070c")
            box.addWidget(lab, 1)
            vues.addLayout(box, 1)
        lay.addLayout(vues, 1)

        btns = QHBoxLayout()
        self.save_btn = QPushButton("Enregistrer…")
        self.save_btn.clicked.connect(self.save)
        self.pub_btn = QPushButton("Publier sur le site…")
        self.pub_btn.clicked.connect(self.publish)
        close = QPushButton("Fermer")
        close.clicked.connect(self.reject)
        for b in (self.save_btn, self.pub_btn):
            b.setEnabled(False)
            btns.addWidget(b)
        btns.addStretch(1)
        btns.addWidget(close)
        lay.addLayout(btns)

        self.timer = QTimer(self)
        self.timer.setSingleShot(True)
        self.timer.setInterval(250)
        self.timer.timeout.connect(self.render)
        self.on_sharp()
        if path:
            self.read_info()

    # -- choix de la vidéo
    def pick(self):
        start = os.path.dirname(self.path.text()) or settings().value("video/dossier", "") or os.path.expanduser("~")
        f, _ = QFileDialog.getOpenFileName(self, "Vidéo", start,
                                           "Vidéos (*.mp4 *.MP4 *.mov *.m4v *.avi *.mkv *.ser *.SER)")
        if f:
            self.path.setText(f)
            self.read_info()

    def read_info(self):
        p = self.path.text().strip()
        if not p:
            return
        if not os.path.isfile(p):
            self.info.setText("Fichier introuvable.")
            return
        if not is_ser(p) and not find_ffmpeg()[0]:
            self.info.setText("Pour lire les MP4, installez ffmpeg : <code>sudo apt install ffmpeg</code>")
            return
        try:
            v = VideoSource(p)
        except Exception as e:  # noqa: BLE001
            self.info.setText(f"Vidéo illisible : {e}")
            return
        dur = f", {v.count / v.fps:.0f} s à {v.fps:.0f} images/s" if v.fps else ""
        quand = f" — filmée le {v.date.astimezone():%d/%m/%Y à %H:%M}" if v.date else ""
        self.info.setText(f"{v.width} × {v.height} pixels, {v.count} images{dur}{quand}.")

    # -- calcul
    def start(self):
        p = self.path.text().strip()
        if not os.path.isfile(p):
            QMessageBox.warning(self, APP_NAME, "Choisissez d'abord une vidéo.")
            return
        st = settings()
        st.setValue("video/garder", self.keep.value())
        st.setValue("video/dossier", os.path.dirname(p))
        self.res, self.saved = None, None
        self.worker = LuckyWorker(p, self.keep.value() / 100)
        self.worker.progress.connect(lambda f, m: (self.bar.setValue(int(f * 1000)), self.state.setText(m)))
        self.worker.done.connect(self.finished)
        self.worker.failed.connect(self.failed)
        self.run_btn.setEnabled(False)
        self.cancel_btn.setEnabled(True)
        for b in (self.save_btn, self.pub_btn):
            b.setEnabled(False)
        self.worker.start()

    def cancel(self):
        if self.worker:
            self.worker.stop = True

    def failed(self, msg):
        self.run_btn.setEnabled(True)
        self.cancel_btn.setEnabled(False)
        self.bar.setValue(0)
        self.state.setText("Arrêté." if not msg else "")
        if msg:
            QMessageBox.warning(self, APP_NAME, f"L'empilement a échoué :\n{msg}")

    def finished(self, res):
        self.res = res
        self.run_btn.setEnabled(True)
        self.cancel_btn.setEnabled(False)
        for b in (self.save_btn, self.pub_btn):
            b.setEnabled(True)
        n = res["notes"]
        ecart = 100 * (n.max() - np.median(n)) / max(1e-12, np.median(n))
        self.state.setText(f"{res['gardees']} images empilées sur {res['n']}. La meilleure est {ecart:.0f} % plus "
                           f"nette que la moyenne" + (" : turbulence faible, gardez-en beaucoup pour moins de bruit."
                                                       if ecart < 15 else "."))
        self.show_image(self.before, res["seule"])
        self.render()

    # -- accentuation et aperçu
    def on_sharp(self):
        self.sharp_txt.setText(f"{self.sharp.value() / 10:.1f}")
        settings().setValue("video/accentuation", self.sharp.value())
        self.saved = None
        if self.res is not None:
            self.timer.start()

    def sharpened(self):
        return lucky_sharpen(self.res["pile"], self.sharp.value() / 10)

    def render(self):
        if self.res is not None:
            self.show_image(self.after, self.sharpened())

    def show_image(self, lab, img):
        a = (np.clip(img, 0, 1) * 255 + 0.5).astype(np.uint8)
        if a.ndim == 3 and a.shape[2] == 1:
            a = a[..., 0]
        pm = QPixmap.fromImage(numpy_to_qimage(np.ascontiguousarray(a)))
        lab.setPixmap(pm.scaled(lab.width(), lab.height(), Qt.AspectRatioMode.KeepAspectRatio,
                                Qt.TransformationMode.SmoothTransformation))

    # -- enregistrer, publier
    def save(self, ask=True):
        """Écrit la pile brute (FITS 32 bits, pour Siril ou PixInsight) et la pile accentuée (PNG 16 bits).
        Rien n'est écrasé ; la vidéo n'est pas modifiée."""
        src = self.path.text().strip()
        folder = os.path.dirname(src)
        if ask:
            folder = QFileDialog.getExistingDirectory(self, "Dossier où enregistrer", folder)
            if not folder:
                return None
        stem = split_ext(os.path.basename(src))[0]
        try:
            fits_path = unique_path(os.path.join(folder, f"{stem}_pile.fits"))
            write_stack_fits(fits_path, self.res["pile"], self.res, src)
            png_path = unique_path(os.path.join(folder, f"{stem}_pile_accentuee.png"))
            write_png16(png_path, self.sharpened())
        except OSError as e:
            QMessageBox.warning(self, APP_NAME, f"Enregistrement impossible :\n{e}")
            return None
        self.saved = png_path
        if ask:
            QMessageBox.information(self, APP_NAME, "Enregistré :\n"
                                    f"• {os.path.basename(png_path)} : l'empilement accentué (PNG 16 bits), "
                                    "prêt à publier ou à retoucher ;\n"
                                    f"• {os.path.basename(fits_path)} : l'empilement brut (FITS 32 bits), pour "
                                    "des ondelettes plus fines dans Siril ou PixInsight.")
        return png_path

    def publish(self):
        png = self.saved
        if not png:                                   # pas encore enregistrée : une copie dans le cache suffit
            dossier = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"),
                                   APP_ID, "publier")
            os.makedirs(dossier, exist_ok=True)
            stem = split_ext(os.path.basename(self.path.text().strip()))[0]
            png = os.path.join(dossier, f"{stem}_pile_accentuee.png")
            write_png16(png, self.sharpened())
        quand = self.res.get("date")
        self.parent().publish_dialog(image=png, solve=False, prise_le=quand)


# ----------------------------------------------------------------------------
# Cadrages : carte du ciel et gestionnaire
# ----------------------------------------------------------------------------

class SkySignals(QObject):
    loaded = pyqtSignal(object, object, object)     # clé, octets JPEG, erreur


class SkyView(QWidget):
    """Carte du ciel en projection gnomonique, nord en haut et est à gauche :
    image DSS2 couleur (si permise), grille RA/DEC, champs des cadrages et
    contours des séances. On déplace le cadrage modifiable en le faisant
    glisser, on le tourne avec Ctrl + molette (Ctrl + Maj : au dixième de
    degré), on zoome avec la molette, on se déplace dans le ciel au clic droit
    ou en glissant hors du cadrage."""
    framingMoved = pyqtSignal(float, float)          # nouveau centre
    framingRotated = pyqtSignal(float)               # nouvel angle

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumSize(480, 340)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.ra, self.dec, self.fov = 83.82, -5.39, 5.0
        self.framing = None           # cadrage modifiable
        self.highlight = None         # panneau mis en avant (clé)
        self.others = []              # [(coins RA/DEC, couleur, légende)]
        self.sky = None               # (QImage, ra, dec, fov, w, h)
        self.online = True
        self.status = ""
        self._drag = None
        self._want = None
        self._have = None
        self._signals = SkySignals()
        self._signals.loaded.connect(self._on_loaded)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(450)
        self._timer.timeout.connect(self._fetch)

    # -- projection
    def view_wcs(self):
        w, h = max(1, self.width()), max(1, self.height())
        s = self.fov / w
        return {"crval": (self.ra % 360.0, self.dec), "crpix": (w / 2.0 + 0.5, h / 2.0 + 0.5),
                "cd": np.array([[-s, 0.0], [0.0, s]], dtype=np.float64)}

    def to_screen(self, ra, dec, vw=None):
        vw = vw or self.view_wcs()
        x, y = wcs_world_to_pix(vw, ra, dec)
        return np.asarray(x) - 0.5, self.height() - (np.asarray(y) - 0.5)

    def to_world(self, x, y, vw=None):
        vw = vw or self.view_wcs()
        r, d = wcs_pix_to_world(vw, x + 0.5, self.height() - y + 0.5)
        return float(r), float(d)

    # -- contenu
    def set_view(self, ra, dec, fov=None):
        self.ra, self.dec = float(ra) % 360.0, float(np.clip(dec, -89.9, 89.9))
        if fov:
            self.fov = float(np.clip(fov, 0.05, 100.0))
        self.request_sky()
        self.update()

    def fit(self, fm=None, extra=None):
        """Centre la vue sur un cadrage (et les contours en plus), avec de la marge."""
        fm = fm or self.framing
        if not fm:
            return
        sw, sh = mosaic_size(fm)
        span = max(sw, sh * max(1, self.width()) / max(1, self.height()))
        for corners, _c, _l in (extra or []):
            sep = max(angular_sep(fm["ra"], fm["dec"], r, d) for r, d in corners)
            span = max(span, 2 * sep)
        self.set_view(fm["ra"], fm["dec"], span * 1.6)

    def set_framing(self, fm, fit=False):
        self.framing = fm
        if fit:
            self.fit()
        self.update()

    def set_online(self, on):
        self.online = bool(on)
        if not on:
            self.sky, self.status = None, "Image du ciel désactivée : grille RA/DEC seule."
        self.request_sky()
        self.update()

    # -- image du ciel (en arrière-plan)
    def request_sky(self):
        if self.online:
            self._timer.start()

    def _fetch(self):
        w, h = self.width(), self.height()
        k = min(1.0, SKY_MAX_PX / float(max(w, h)))
        pw, ph = max(64, int(w * k)), max(64, int(h * k))
        fov = self.fov * max(w, h) / float(w)            # hips2fits : plus grand côté
        key = (round(self.ra, 4), round(self.dec, 4), round(fov, 4), pw, ph)
        if key == self._have or key == self._want:
            return
        self._want = key
        self.status = "Téléchargement de l'image du ciel (DSS2, CDS)…"
        self.update()
        sig = self._signals

        def run():
            try:
                sig.loaded.emit(key, sky_cutout(*key), None)
            except Exception as e:   # noqa: BLE001
                sig.loaded.emit(key, None, str(e))
        threading.Thread(target=run, daemon=True).start()

    def _on_loaded(self, key, data, err):
        try:
            self._show_loaded(key, data)
        except RuntimeError:          # fenêtre fermée pendant le téléchargement
            pass

    def _show_loaded(self, key, data):
        if not self.online:
            return
        ra, dec, fov, pw, ph = key
        wfov = fov * pw / float(max(pw, ph))             # largeur du champ de l'image
        if data is None:
            near = sky_cached_near(self.ra, self.dec, self.fov)
            if near:
                data, ra, dec, f2, pw, ph = near
                wfov = f2 * pw / float(max(pw, ph))
                self.status = "Hors connexion : image du ciel tirée du cache."
            else:
                if key == self._want:
                    self.status = ("Image du ciel indisponible (pas de connexion ?) : "
                                   "la grille RA/DEC et les champs restent justes.")
                    self.update()
                return
        elif key == self._want:
            self.status = ""
        img = QImage()
        if img.loadFromData(data):
            self.sky = (img, ra, dec, wfov, pw, ph)
            if key == self._want:
                self._have = key
        self.update()

    # -- dessin
    def _poly(self, corners, vw):
        x, y = self.to_screen(corners[:, 0], corners[:, 1], vw)
        if not (np.isfinite(x).all() and np.isfinite(y).all()):
            return None
        return QPolygonF([QPointF(float(a), float(b)) for a, b in zip(x, y)])

    def panel_polys(self, vw=None):
        vw = vw or self.view_wcs()
        out = []
        if self.framing:
            for p in mosaic_panels(self.framing):
                poly = self._poly(field_corners(p["ra"], p["dec"], p["angle"],
                                                self.framing["instrument"]), vw)
                if poly is not None:
                    out.append((p, poly))
        return out

    def paintEvent(self, _e):
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(self.rect(), QColor(8, 10, 18))
        vw = self.view_wcs()
        w, h = self.width(), self.height()
        if self.sky and self.online:
            img, ra, dec, f, _pw, _ph = self.sky
            cx, cy = self.to_screen(ra, dec, vw)
            if np.isfinite(cx) and np.isfinite(cy):
                dw = f * w / self.fov
                dh = dw * img.height() / float(img.width())
                p.drawImage(QRectF(float(cx) - dw / 2, float(cy) - dh / 2, dw, dh), img)
        # grille RA/DEC
        p.setPen(QPen(QColor(110, 160, 220, 90), 1))
        font = p.font()
        font.setPixelSize(11)
        p.setFont(font)
        try:
            lines = grid_lines(vw, (h, w))
        except Exception:   # noqa: BLE001
            lines = []
        for kind, val, pts in lines:
            prev, label = None, None
            for x, y in pts:
                if not (np.isfinite(x) and np.isfinite(y)) or not (-w < x < 2 * w and -h < y < 2 * h):
                    prev = None
                    continue
                sx, sy = x - 0.5, h - (y - 0.5)
                if prev is not None:
                    p.drawLine(QPointF(*prev), QPointF(sx, sy))
                if label is None and 4 < sx < w - 70 and 14 < sy < h - 20:
                    label = (sx, sy)
                prev = (sx, sy)
            if label:
                p.setPen(QColor(150, 190, 240, 170))
                p.drawText(QPointF(label[0] + 3, label[1] - 3),
                           dec_text(val) if kind == "dec" else ra_text(val).rsplit(" ", 1)[0])
                p.setPen(QPen(QColor(110, 160, 220, 90), 1))
        # contours des séances
        for corners, color, legend in self.others:
            poly = self._poly(np.asarray(corners, float), vw)
            if poly is None:
                continue
            p.setPen(QPen(QColor(color), 2, Qt.PenStyle.DashLine))
            p.setBrush(Qt.BrushStyle.NoBrush)
            p.drawPolygon(poly)
            if legend:
                p.setPen(QColor(color))
                p.drawText(poly[3] + QPointF(4, 14), legend)
        # cadrage et panneaux
        if self.framing:
            done = set((self.framing.get("mosaique") or {}).get("faits", []))
            polys = self.panel_polys(vw)
            for pan, poly in polys:
                hi = pan["cle"] == self.highlight
                if pan["cle"] in done:
                    p.setBrush(QColor(80, 200, 120, 55))
                else:
                    p.setBrush(Qt.BrushStyle.NoBrush)
                p.setPen(QPen(QColor(255, 210, 90) if hi else QColor(90, 230, 140), 3 if hi else 2))
                p.drawPolygon(poly)
                # haut de l'image : trait épais et petit triangle
                a, b = poly[2], poly[3]
                p.setPen(QPen(QColor(255, 120, 90), 3))
                p.drawLine(a, b)
                mid = (a + b) / 2.0
                cen = (poly[0] + poly[1] + poly[2] + poly[3]) / 4.0
                d = mid - cen
                n = max(1e-6, (d.x() ** 2 + d.y() ** 2) ** 0.5)
                tip = mid + d / n * 10
                side = QPointF(-d.y() / n * 6, d.x() / n * 6)
                p.setBrush(QColor(255, 120, 90))
                p.drawPolygon(QPolygonF([mid + side, mid - side, tip]))
                if len(polys) > 1:
                    p.setPen(QColor(255, 255, 255, 220))
                    p.drawText(cen + QPointF(-8, 5), pan["cle"])
        # boussole et légende
        p.setPen(QPen(QColor(255, 200, 80, 230), 2))
        ox, oy, L = 34.0, 40.0, 22.0
        p.drawLine(QPointF(ox, oy), QPointF(ox, oy - L))
        p.drawLine(QPointF(ox, oy), QPointF(ox - L, oy))
        p.drawText(QPointF(ox - 4, oy - L - 4), "N")
        p.drawText(QPointF(ox - L - 12, oy + 4), "E")
        p.setPen(QColor(230, 230, 230, 220))
        info = f"Vue : {fr(self.fov, 2)}° de large"
        if self.sky and self.online:
            info += " · image DSS2 couleur (CDS, Strasbourg)"
        p.drawText(QPointF(8, h - 8), info)
        if self.status:
            p.setPen(QColor(255, 200, 120))
            p.drawText(QRectF(8, 6, w - 16, 40), int(Qt.AlignmentFlag.AlignRight.value), self.status)
        p.end()

    # -- souris
    def _inside_framing(self, pos):
        for _pan, poly in self.panel_polys():
            if poly.containsPoint(pos, Qt.FillRule.OddEvenFill):
                return True
        return False

    def mousePressEvent(self, e):
        pos = e.position()
        vw = self.view_wcs()
        if e.button() == Qt.MouseButton.LeftButton and self.framing and self._inside_framing(pos):
            cx, cy = self.to_screen(self.framing["ra"], self.framing["dec"], vw)
            self._drag = ("framing", pos, (float(cx), float(cy)), vw)
            self.setCursor(Qt.CursorShape.ClosedHandCursor)
        else:
            self._drag = ("view", pos, None, vw)
            self.setCursor(Qt.CursorShape.SizeAllCursor)

    def mouseMoveEvent(self, e):
        if not self._drag:
            if self.framing and self._inside_framing(e.position()):
                self.setCursor(Qt.CursorShape.OpenHandCursor)
            else:
                self.unsetCursor()
            return
        kind, start, c0, vw = self._drag
        d = e.position() - start
        if kind == "framing":
            ra, dec = self.to_world(c0[0] + d.x(), c0[1] + d.y(), vw)
            self.framingMoved.emit(ra, dec)
        else:
            ra, dec = self.to_world(self.width() / 2.0 - d.x(), self.height() / 2.0 - d.y(), vw)
            self.ra, self.dec = ra, float(np.clip(dec, -89.9, 89.9))
            self.update()

    def mouseReleaseEvent(self, _e):
        if self._drag and self._drag[0] == "view":
            self.request_sky()
        self._drag = None
        self.unsetCursor()

    def wheelEvent(self, e):
        steps = e.angleDelta().y() / 120.0
        if not steps:
            return
        mods = e.modifiers()
        if mods & Qt.KeyboardModifier.ControlModifier and self.framing:
            step = 0.1 if mods & Qt.KeyboardModifier.ShiftModifier else 1.0
            self.framingRotated.emit(norm_angle(self.framing.get("angle", 0.0) + step * steps))
            return
        self.fov = float(np.clip(self.fov * (0.8 ** steps), 0.05, 100.0))
        self.request_sky()
        self.update()

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self.request_sky()


def custom_instruments():
    """Instruments ajoutés par l'utilisateur (réglages)."""
    try:
        data = json.loads(settings().value("cadrage/instruments", "[]") or "[]")
        return [d for d in data if all(k in d for k in ("nom", "focale", "pixel", "largeur", "hauteur"))]
    except (TypeError, ValueError):
        return []


class InstrumentDialog(QDialog):
    """Saisie d'un instrument : focale, taille des pixels et du capteur."""

    def __init__(self, parent=None, inst=None):
        super().__init__(parent)
        self.setWindowTitle("Instrument")
        inst = inst or {"nom": "", "focale": 400.0, "pixel": 3.76, "largeur": 6248, "hauteur": 4176}
        form = QFormLayout(self)
        self.nom = QLineEdit(inst.get("nom", ""))
        self.nom.setPlaceholderText("ex. Canon 1100D + objectif 135 mm")
        self.focale = QDoubleSpinBox()
        self.focale.setRange(1, 20000)
        self.focale.setDecimals(1)
        self.focale.setSuffix(" mm")
        self.focale.setValue(float(inst["focale"]))
        self.pixel = QDoubleSpinBox()
        self.pixel.setRange(0.5, 30)
        self.pixel.setDecimals(2)
        self.pixel.setSuffix(" µm")
        self.pixel.setValue(float(inst["pixel"]))
        self.largeur, self.hauteur = QSpinBox(), QSpinBox()
        for sb, v in ((self.largeur, inst["largeur"]), (self.hauteur, inst["hauteur"])):
            sb.setRange(16, 20000)
            sb.setSuffix(" px")
            sb.setValue(int(v))
        self.info = QLabel()
        form.addRow("Nom", self.nom)
        form.addRow("Focale", self.focale)
        form.addRow("Taille des pixels", self.pixel)
        form.addRow("Largeur du capteur", self.largeur)
        form.addRow("Hauteur du capteur", self.hauteur)
        form.addRow("", self.info)
        for sb in (self.focale, self.pixel, self.largeur, self.hauteur):
            sb.valueChanged.connect(lambda *_a: self._update())
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        form.addRow(bb)
        self._update()

    def instrument(self):
        return {"code": "", "nom": self.nom.text().strip() or "Instrument",
                "focale": self.focale.value(), "pixel": self.pixel.value(),
                "largeur": self.largeur.value(), "hauteur": self.hauteur.value()}

    def _update(self):
        inst = self.instrument()
        fw, fh = instrument_fov(inst)
        self.info.setText(f"Champ {fr(fw, 2)}° × {fr(fh, 2)}° · {fr(instrument_scale(inst), 2)}″/px")


class FramingManager(QDialog):
    """Gestionnaire de cadrages : liste par cible, préparation sur la carte du
    ciel, mosaïques, coordonnées à saisir et historique des séances."""

    def __init__(self, parent=None, select_id=None, series_inst=None):
        super().__init__(parent)
        self.setWindowTitle("Gestionnaire de cadrages")
        self.resize(1280, 820)
        self.framings = load_framings()
        self.series_inst = series_inst
        self.cur = None
        self._busy = False
        self._save_timer = QTimer(self)
        self._save_timer.setSingleShot(True)
        self._save_timer.setInterval(600)
        self._save_timer.timeout.connect(self.save)
        split = QSplitter(Qt.Orientation.Horizontal, self)
        lay = QVBoxLayout(self)
        lay.addWidget(split)

        # à gauche : la liste
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        self.list = QTreeWidget()
        self.list.setHeaderLabels(["Cible", "Instrument", "Mosaïque", "Séances"])
        self.list.setRootIsDecorated(False)
        self.list.currentItemChanged.connect(lambda *_a: self._on_select())
        ll.addWidget(self.list, 1)
        row = QHBoxLayout()
        for text, slot in (("Nouveau", self.new), ("Dupliquer", self.duplicate), ("Supprimer", self.delete)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            row.addWidget(b)
        ll.addLayout(row)
        split.addWidget(left)

        # à droite : le cadrage choisi
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        form = QFormLayout()
        trow = QHBoxLayout()
        self.cible = QLineEdit()
        self.cible.setPlaceholderText("M 42, NGC 7380, Sh2-129, IC 1396…")
        self.cible.editingFinished.connect(self._on_fields)
        self.cible.returnPressed.connect(self.lookup)
        look = QPushButton("Chercher la cible")
        look.setToolTip("Coordonnées par le service Sesame du CDS (internet)")
        look.clicked.connect(self.lookup)
        trow.addWidget(self.cible, 1)
        trow.addWidget(look)
        form.addRow("Cible", trow)
        crow = QHBoxLayout()
        self.ra_edit, self.dec_edit = QLineEdit(), QLineEdit()
        self.ra_edit.setPlaceholderText("05 35 17,3 (heures) ou 83,82°")
        self.dec_edit.setPlaceholderText("−05 23 28")
        for ed in (self.ra_edit, self.dec_edit):
            ed.editingFinished.connect(self._on_fields)
        crow.addWidget(QLabel("RA"))
        crow.addWidget(self.ra_edit, 1)
        crow.addWidget(QLabel("DEC"))
        crow.addWidget(self.dec_edit, 1)
        form.addRow("Centre", crow)
        irow = QHBoxLayout()
        self.inst = QComboBox()
        self.inst.activated.connect(lambda *_a: self._on_instrument())
        irow.addWidget(self.inst, 1)
        self.angle = QDoubleSpinBox()
        self.angle.setRange(-180.0, 180.0)
        self.angle.setDecimals(1)
        self.angle.setSingleStep(0.5)
        self.angle.setWrapping(True)
        self.angle.setSuffix(" °")
        self.angle.setToolTip("Angle de position (convention ASTAP, celle de l'aperçu "
                              "d'empilement). Sur la carte : Ctrl + molette.")
        self.angle.valueChanged.connect(lambda *_a: self._on_fields())
        irow.addWidget(QLabel("Angle"))
        irow.addWidget(self.angle)
        form.addRow("Instrument", irow)
        mrow = QHBoxLayout()
        self.cols, self.rows, self.ovl = QSpinBox(), QSpinBox(), QSpinBox()
        for sb, lo, hi in ((self.cols, 1, 12), (self.rows, 1, 12), (self.ovl, 0, 50)):
            sb.setRange(lo, hi)
            sb.valueChanged.connect(lambda *_a: self._on_fields())
        self.ovl.setSuffix(" %")
        mrow.addWidget(self.cols)
        mrow.addWidget(QLabel("colonne(s) ×"))
        mrow.addWidget(self.rows)
        mrow.addWidget(QLabel("rangée(s), recouvrement"))
        mrow.addWidget(self.ovl)
        mrow.addStretch(1)
        form.addRow("Mosaïque", mrow)
        self.notes = QLineEdit()
        self.notes.editingFinished.connect(self._on_fields)
        form.addRow("Notes", self.notes)
        rl.addLayout(form)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        rl.addWidget(self.hint)
        vrow = QHBoxLayout()
        self.online = QCheckBox("Image du ciel (DSS2, internet)")
        self.online.setChecked(setting_bool("cadrage/ciel", True))
        self.online.toggled.connect(self._on_online)
        center = QPushButton("Centrer la vue")
        center.clicked.connect(lambda: self.sky.fit())
        here = QPushButton("Centre de la vue → cadrage")
        here.setToolTip("Place le cadrage au centre de la carte")
        here.clicked.connect(lambda: self._move(self.sky.ra, self.sky.dec))
        vrow.addWidget(self.online)
        vrow.addStretch(1)
        vrow.addWidget(here)
        vrow.addWidget(center)
        rl.addLayout(vrow)
        self.sky = SkyView()
        self.sky.set_online(self.online.isChecked())
        self.sky.framingMoved.connect(self._move)
        self.sky.framingRotated.connect(self.angle.setValue)
        tabs_split = QSplitter(Qt.Orientation.Vertical)
        tabs_split.addWidget(self.sky)
        self.tabs = QTabWidget()
        # coordonnées
        cw = QWidget()
        cl = QVBoxLayout(cw)
        self.coords = QPlainTextEdit()
        self.coords.setReadOnly(True)
        cl.addWidget(self.coords)
        crow2 = QHBoxLayout()
        copy = QPushButton("Copier les coordonnées")
        copy.clicked.connect(lambda: QApplication.clipboard().setText(self.coords.toPlainText()))
        crow2.addStretch(1)
        crow2.addWidget(copy)
        cl.addLayout(crow2)
        self.tabs.addTab(cw, "Coordonnées")
        # panneaux
        self.panels = QTableWidget(0, 5)
        self.panels.setHorizontalHeaderLabels(["Panneau", "RA", "DEC", "Angle", "Fait"])
        self.panels.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.panels.itemChanged.connect(self._on_panel_item)
        self.panels.currentCellChanged.connect(lambda r, *_a: self._on_panel_row(r))
        self.tabs.addTab(self.panels, "Panneaux")
        # historique
        hw = QWidget()
        hl = QVBoxLayout(hw)
        self.hist = QTableWidget(0, 6)
        self.hist.setHorizontalHeaderLabels(["Nuit", "Panneau", "Décalage", "Rotation",
                                             "Recouvrement", "Dossier"])
        self.hist.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.hist.horizontalHeader().setStretchLastSection(True)
        self.hist.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.hist.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.hist.currentCellChanged.connect(lambda r, *_a: self._on_hist_row(r))
        hl.addWidget(self.hist)
        hrow = QHBoxLayout()
        hrow.addWidget(QLabel("Les séances s'ajoutent par Cadrage ▸ Comparer la série à son cadrage."))
        hrow.addStretch(1)
        rm = QPushButton("Retirer la séance")
        rm.clicked.connect(self.remove_session)
        hrow.addWidget(rm)
        hl.addLayout(hrow)
        self.tabs.addTab(hw, "Séances")
        tabs_split.addWidget(self.tabs)
        tabs_split.setStretchFactor(0, 3)
        tabs_split.setStretchFactor(1, 1)
        rl.addWidget(tabs_split, 1)
        split.addWidget(right)
        split.setStretchFactor(1, 3)
        split.setSizes([330, 950])
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(self.close)
        bb.accepted.connect(self.close)
        lay.addWidget(bb)
        self._fill_list(select_id)
        if not self.framings:
            self.new()

    # -- liste
    def _fill_list(self, select_id=None):
        self._busy = True
        self.list.clear()
        sel = None
        for fm in sorted(self.framings, key=lambda f: (norm_name(f.get("cible")), f.get("cree", ""))):
            mos = fm.get("mosaique") or {}
            n = int(mos.get("colonnes", 1)) * int(mos.get("lignes", 1))
            done = len(set(mos.get("faits", [])))
            it = QTreeWidgetItem([fm.get("cible") or "Sans nom", fm["instrument"].get("nom", "?"),
                                  f"{mos.get('colonnes', 1)} × {mos.get('lignes', 1)} ({done}/{n})" if n > 1 else "—",
                                  str(len(fm.get("seances", [])))])
            it.setData(0, USER_ROLE, fm["id"])
            self.list.addTopLevelItem(it)
            if fm["id"] == select_id or (sel is None and select_id is None):
                sel = it
        for c in range(4):
            self.list.resizeColumnToContents(c)
        if sel is not None:
            self.list.setCurrentItem(sel)
        self._busy = False
        self._show(self._find(sel.data(0, USER_ROLE)) if sel is not None else None)

    def _find(self, fid):
        return next((f for f in self.framings if f["id"] == fid), None)

    def _on_select(self):
        if self._busy:
            return
        it = self.list.currentItem()
        self._show(self._find(it.data(0, USER_ROLE)) if it else None)

    def _refresh_item(self):
        it = self.list.currentItem()
        fm = self.cur
        if not it or not fm:
            return
        mos = fm.get("mosaique") or {}
        n = int(mos.get("colonnes", 1)) * int(mos.get("lignes", 1))
        it.setText(0, fm.get("cible") or "Sans nom")
        it.setText(1, fm["instrument"].get("nom", "?"))
        it.setText(2, f"{mos.get('colonnes', 1)} × {mos.get('lignes', 1)} "
                      f"({len(set(mos.get('faits', [])))}/{n})" if n > 1 else "—")
        it.setText(3, str(len(fm.get("seances", []))))

    # -- affichage d'un cadrage
    def _fill_instruments(self, fm):
        self.inst.clear()
        for code in FRAMING_RIGS:
            self.inst.addItem(FRAMING_RIGS[code][0], rig_instrument(code))
        for inst in custom_instruments():
            self.inst.addItem(inst["nom"], dict(inst, code=""))
        if self.series_inst:
            self.inst.addItem(f"Série affichée : {self.series_inst['nom']}", dict(self.series_inst))
        cur = fm["instrument"] if fm else None
        idx = -1
        for i in range(self.inst.count()):
            d = self.inst.itemData(i)
            if cur and d.get("nom") == cur.get("nom") and abs(float(d["focale"]) - float(cur["focale"])) < 0.05 \
                    and int(d["largeur"]) == int(cur["largeur"]):
                idx = i
                break
        if cur and idx < 0:
            self.inst.addItem(cur.get("nom", "Instrument du cadrage"), dict(cur))
            idx = self.inst.count() - 1
        self.inst.addItem("Autre instrument…", None)
        self.inst.setCurrentIndex(max(0, idx))

    def _show(self, fm):
        self.cur = fm
        self._busy = True
        enabled = fm is not None
        for w_ in (self.cible, self.ra_edit, self.dec_edit, self.inst, self.angle, self.cols,
                   self.rows, self.ovl, self.notes):
            w_.setEnabled(enabled)
        if fm:
            self.cible.setText(fm.get("cible", ""))
            self.ra_edit.setText(ra_hms(fm["ra"]))
            self.dec_edit.setText(dec_dms(fm["dec"]))
            self._fill_instruments(fm)
            self.angle.setValue(norm_angle(fm.get("angle", 0.0)))
            mos = fm.get("mosaique") or {}
            self.cols.setValue(int(mos.get("colonnes", 1)))
            self.rows.setValue(int(mos.get("lignes", 1)))
            self.ovl.setValue(int(round(float(mos.get("recouvrement", 15)))))
            self.notes.setText(fm.get("notes", ""))
        self._busy = False
        self.sky.others = []
        self.sky.set_framing(fm, fit=True)
        self._update_details()

    def _update_details(self):
        fm = self.cur
        if not fm:
            self.coords.setPlainText("")
            self.panels.setRowCount(0)
            self.hist.setRowCount(0)
            self.hint.setText("Aucun cadrage : cliquez sur Nouveau.")
            return
        self.coords.setPlainText(framing_text(fm) + (f"\nNotes : {fm['notes']}" if fm.get("notes") else ""))
        code = fm["instrument"].get("code", "")
        hint = ("Glissez le cadrage sur la carte pour le déplacer, Ctrl + molette pour le tourner "
                "(Ctrl + Maj : au dixième de degré). Le trait rouge marque le haut de l'image.")
        if code in ("dtele", "dwide"):
            hint += (" Le Dwarf ne règle pas l'angle : en alt-azimutal le champ tourne pendant la nuit, "
                     "en équatorial l'angle dépend de la mise en station ; gardez de la marge autour "
                     "de l'objet.")
        self.hint.setText(hint)
        self._busy = True
        panels = mosaic_panels(fm)
        done = set((fm.get("mosaique") or {}).get("faits", []))
        self.panels.setRowCount(len(panels))
        for i, pn in enumerate(panels):
            vals = [pn["cle"], ra_hms(pn["ra"]), dec_dms(pn["dec"]), f"{fr(pn['angle'], 1)}°"]
            for j, v in enumerate(vals):
                item = QTableWidgetItem(v)
                item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.panels.setItem(i, j, item)
            chk = QTableWidgetItem("")
            chk.setFlags(Qt.ItemFlag.ItemIsUserCheckable | Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
            chk.setCheckState(Qt.CheckState.Checked if pn["cle"] in done else Qt.CheckState.Unchecked)
            chk.setData(USER_ROLE, pn["cle"])
            self.panels.setItem(i, 4, chk)
        seances = fm.get("seances", [])
        self.hist.setRowCount(len(seances))
        for i, s in enumerate(seances):
            vals = [s.get("nuit", ""), s.get("panneau", ""), f"{fr(s.get('decalage', 0), 1)}′",
                    f"{fr_signed(s.get('rotation', 0), 1)}°", f"{fr(100 * s.get('recouvrement', 0), 0)} %",
                    s.get("dossier", "")]
            for j, v in enumerate(vals):
                self.hist.setItem(i, j, QTableWidgetItem(v))
        self._busy = False
        self.tabs.setTabText(1, f"Panneaux ({len(done & {p['cle'] for p in panels})}/{len(panels)})")
        self.tabs.setTabText(2, f"Séances ({len(seances)})")

    # -- modifications
    def _changed(self, refit=False):
        if not self.cur:
            return
        self.cur["modifie"] = datetime.now().isoformat(timespec="seconds")
        self._save_timer.start()
        self._refresh_item()
        if refit:
            self.sky.fit()
        self.sky.update()
        self._update_details()

    def _on_fields(self):
        if self._busy or not self.cur:
            return
        fm = self.cur
        fm["cible"] = self.cible.text().strip()
        ra, dec = parse_ra(self.ra_edit.text()), parse_dec(self.dec_edit.text())
        moved = False
        if ra is not None and dec is not None:
            moved = angular_sep(ra, dec, fm["ra"], fm["dec"]) > 1e-6
            fm["ra"], fm["dec"] = ra, dec
        else:
            self.ra_edit.setText(ra_hms(fm["ra"]))
            self.dec_edit.setText(dec_dms(fm["dec"]))
        fm["angle"] = norm_angle(self.angle.value())
        mos = fm.setdefault("mosaique", {})
        grown = (self.cols.value(), self.rows.value()) != (mos.get("colonnes", 1), mos.get("lignes", 1))
        mos["colonnes"], mos["lignes"] = self.cols.value(), self.rows.value()
        mos["recouvrement"] = self.ovl.value()
        keys = {panel_key(c, r) for c in range(mos["colonnes"]) for r in range(mos["lignes"])}
        mos["faits"] = [k for k in mos.get("faits", []) if k in keys]
        fm["notes"] = self.notes.text().strip()
        self._changed(refit=moved or grown)

    def _on_instrument(self):
        if self._busy or not self.cur:
            return
        data = self.inst.currentData()
        if data is None:                                  # « Autre instrument… »
            dlg = InstrumentDialog(self, self.cur["instrument"])
            if not dlg.exec():
                self._fill_instruments(self.cur)
                return
            data = dlg.instrument()
            lst = [i for i in custom_instruments() if i["nom"] != data["nom"]] + [data]
            settings().setValue("cadrage/instruments", json.dumps(lst, ensure_ascii=False))
        self.cur["instrument"] = dict(data)
        self._busy = True
        self._fill_instruments(self.cur)
        self._busy = False
        self._changed(refit=True)

    def _move(self, ra, dec):
        if not self.cur:
            return
        self.cur["ra"], self.cur["dec"] = float(ra) % 360.0, float(np.clip(dec, -89.99, 89.99))
        self._busy = True
        self.ra_edit.setText(ra_hms(self.cur["ra"]))
        self.dec_edit.setText(dec_dms(self.cur["dec"]))
        self._busy = False
        self._changed()

    def _on_panel_item(self, item):
        if self._busy or not self.cur or item.column() != 4:
            return
        key = item.data(USER_ROLE)
        mos = self.cur.setdefault("mosaique", {})
        done = set(mos.get("faits", []))
        if item.checkState() == Qt.CheckState.Checked:
            done.add(key)
        else:
            done.discard(key)
        mos["faits"] = sorted(done)
        self._changed()

    def _on_panel_row(self, row):
        it = self.panels.item(row, 0) if row >= 0 else None
        self.sky.highlight = it.text() if it else None
        self.sky.update()

    def _on_hist_row(self, row):
        seances = (self.cur or {}).get("seances", [])
        if not (0 <= row < len(seances)):
            self.sky.others = []
        else:
            s = seances[row]
            if s.get("coins"):
                self.sky.others = [(np.array(s["coins"], float), "#ff9a3c", s.get("nuit", ""))]
        self.sky.update()

    def _on_online(self, on):
        settings().setValue("cadrage/ciel", bool(on))
        self.sky.set_online(on)

    def lookup(self):
        if not self.cur:
            return
        name = self.cible.text().strip()
        if not name:
            return
        QApplication.setOverrideCursor(QCursor(Qt.CursorShape.WaitCursor))
        try:
            ra, dec = sesame_resolve(name)
        except ValueError as e:
            QApplication.restoreOverrideCursor()
            QMessageBox.information(self, APP_NAME, f"{e}. Vérifiez l'orthographe (M 42, "
                                    "NGC 7380, IC 1396, Sh2-129…) ou saisissez RA et DEC.")
            return
        except OSError as e:
            QApplication.restoreOverrideCursor()
            known = framing_for_target([f for f in self.framings if f is not self.cur], name)
            if known and norm_name(known[0].get("cible")) == norm_name(name):
                ra, dec = known[0]["ra"], known[0]["dec"]
                QMessageBox.information(self, APP_NAME, "Pas de connexion : centre repris du "
                                        f"cadrage « {framing_title(known[0])} ».")
            else:
                QMessageBox.warning(self, APP_NAME, f"Recherche impossible : {e}.\n"
                                    "Saisissez RA et DEC à la main.")
                return
        finally:
            if QApplication.overrideCursor():
                QApplication.restoreOverrideCursor()
        self.cur["cible"] = name
        self._move(ra, dec)
        self.sky.fit()

    def new(self):
        base = self.cur["instrument"] if self.cur else (self.series_inst or rig_instrument("dtele"))
        fm = new_framing("", self.sky.ra if self.cur else 83.82, self.sky.dec if self.cur else -5.39, base)
        self.framings.append(fm)
        self.save()
        self._fill_list(fm["id"])
        self.cible.setFocus()

    def duplicate(self):
        if not self.cur:
            return
        fm = json.loads(json.dumps(self.cur))
        fm.update(id=uuid.uuid4().hex[:12], seances=[], origine="plan",
                  cree=datetime.now().isoformat(timespec="seconds"))
        fm["mosaique"]["faits"] = []
        fm["cible"] = (fm.get("cible") or "") + " (copie)"
        self.framings.append(fm)
        self.save()
        self._fill_list(fm["id"])

    def delete(self):
        if not self.cur:
            return
        if QMessageBox.question(self, APP_NAME, f"Supprimer le cadrage « {framing_title(self.cur)} » "
                                "et son historique ?") != QMessageBox.StandardButton.Yes:
            return
        self.framings = [f for f in self.framings if f is not self.cur]
        self.cur = None
        self.save()
        self._fill_list()

    def remove_session(self):
        row = self.hist.currentRow()
        if not self.cur or not (0 <= row < len(self.cur.get("seances", []))):
            return
        del self.cur["seances"][row]
        self.sky.others = []
        self._changed()

    def save(self):
        try:
            save_framings(self.framings)
        except OSError as e:
            QMessageBox.warning(self, APP_NAME, f"Cadrages non enregistrés : {e}")

    def closeEvent(self, e):
        if self._save_timer.isActive():
            self._save_timer.stop()
            self.save()
        super().closeEvent(e)

    def done(self, r):
        if self._save_timer.isActive():
            self._save_timer.stop()
            self.save()
        super().done(r)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{APP_NAME} {APP_VERSION}")
        self.resize(1400, 860)
        self.setAcceptDrops(True)

        self.pool = QThreadPool(self)
        self.pool.setMaxThreadCount(max(2, min(4, QThread.idealThreadCount())))
        self.signals = LoaderSignals()
        self.signals.done.connect(self.on_loaded)
        self.cache = OrderedDict()
        self.pending = set()
        self.current_src = None
        self.shown_key = None            # clé de l'image actuellement affichée

        self.play_timer = QTimer(self)
        self.play_timer.timeout.connect(self.play_step)

        self.measures = {}               # source -> mesures (ou None)
        self.scores = {}
        self.planet = False
        self.ref = None
        self.criteria = OrderedDict(PRESELECT_DEFAULTS)
        self.analysis_pool = QThreadPool(self)
        self.analysis_pool.setMaxThreadCount(
            max(1, min(4, QThread.idealThreadCount() - 1)))
        self.asignals = AnalyzeSignals()
        self.asignals.done.connect(self.on_measured)
        self.analysis_todo = 0
        self.analysis_done = 0
        self.analysis_errors = []
        self.analysis_prog = None
        self._item_index = {}
        self.ref_manual = None       # référence choisie à la main
        self.transforms = {}         # source -> rotation/décalage vers la réf.
        self.rot_rates = {}          # source -> vitesse de rotation (°/min)
        self.zone = None             # zone utile (calculée à la demande)
        self.zone_dirty = True
        self._geom_key = None
        self._dark_stats = {}        # source -> (médiane, bruit) des darks
        self._flat_stats = {}        # source -> mesures des flats

        self._build_ui()
        self._build_menus()
        self.update_count()
        self.statusBar().showMessage(
            "Glissez-déposez des fichiers FITS, SER ou CR2, ou un dossier, "
            "ou utilisez Fichier ▸ Ajouter des fichiers")

    # --- interface -----------------------------------------------------------

    def _build_ui(self):
        self.list = FileList()
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.setAcceptDrops(False)
        self.list.viewport().setAcceptDrops(False)
        self.list.currentItemChanged.connect(self.on_current_changed)
        self.list.toggleRequested.connect(self.toggle_reject)
        self.list.customContextMenuRequested.connect(self.list_menu)

        hint = QLabel("Espace / Suppr / X : rejeter ou garder\n"
                      "↑ ↓ : image précédente / suivante\n"
                      "P : lire / mettre en pause\n"
                      "Ctrl+R : analyser et classer\n"
                      "C : vue des coins   G : graphique")
        hint.setStyleSheet("color: gray;")
        self.count_label = QLabel()

        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(4, 4, 4, 4)
        lv.setSpacing(0)
        self.series_label_w = QLabel("Série :")
        self.series_box = QComboBox()
        self.series_box.setToolTip(
            "Plusieurs séries de brutes (caméra TELE ou WIDE du Dwarf, "
            "filtre, pose, gain) : l'analyse, la présélection, la référence "
            "et l'export portent sur la série choisie")
        self.series_box.currentIndexChanged.connect(self.on_series_selected)
        self.series_box.hide()
        self.series_label_w.hide()
        self.series_keys = []
        self.active_series = None
        srow = QHBoxLayout()
        srow.setContentsMargins(0, 0, 0, 4)
        srow.addWidget(self.series_label_w)
        srow.addWidget(self.series_box, 1)
        lv.addLayout(srow)
        self.type_tabs = QTabBar()
        self.type_tabs.setExpanding(False)
        self.type_tabs.setDrawBase(False)
        self.type_tabs.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.type_tabs.currentChanged.connect(self.apply_type_filter)
        self.type_tabs.hide()
        self.tab_keys = []
        lv.addWidget(self.type_tabs)
        lv.addWidget(self.list)
        lv.addWidget(self.count_label)
        lv.addWidget(hint)

        self.view = ImageView()

        self.header_view = QPlainTextEdit()
        self.header_view.setReadOnly(True)
        self.header_view.setAcceptDrops(False)
        self.header_view.viewport().setAcceptDrops(False)
        self.header_view.setFocusPolicy(Qt.FocusPolicy.ClickFocus)
        self.header_view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        mono = QFont("Monospace")
        mono.setStyleHint(QFont.StyleHint.TypeWriter)
        mono.setPointSize(9)
        self.header_view.setFont(mono)

        splitter = QSplitter(Qt.Orientation.Horizontal)
        splitter.addWidget(left)
        splitter.addWidget(self.view)
        splitter.addWidget(self.header_view)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([660, 520, 260])
        self.setCentralWidget(splitter)

        self.graph = NightGraph()
        self.graph.pointClicked.connect(self.goto_src)
        self.graph_dock = QDockWidget("Évolution pendant la nuit", self)
        self.graph_dock.setObjectName("graphique")
        self.graph_dock.setWidget(self.graph)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.graph_dock)
        self.graph_dock.hide()

        tb = self.addToolBar("Affichage")
        tb.setMovable(False)
        tb.addWidget(QLabel(" Étirement : "))
        self.stretch_combo = QComboBox()
        self.stretch_combo.addItems(list(STRETCH_MODES.keys()))
        self.stretch_combo.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.stretch_combo.currentIndexChanged.connect(self.refresh_current)
        tb.addWidget(self.stretch_combo)
        tb.addSeparator()
        self.debayer_cb = QCheckBox("Débayeriser (couleur)")
        self.debayer_cb.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.debayer_cb.setToolTip(
            "Utilise la matrice de Bayer des images de caméras couleur")
        self.debayer_cb.toggled.connect(self.refresh_current)
        tb.addWidget(self.debayer_cb)
        tb.addSeparator()
        self.advance_cb = QCheckBox("Passer à l'image suivante après marquage")
        self.advance_cb.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.advance_cb.setChecked(True)
        tb.addWidget(self.advance_cb)
        tb.addSeparator()

        self.play_action = QAction("▶ Lire", self)
        self.play_action.setCheckable(True)
        self.play_action.setShortcut(QKeySequence("P"))
        self.play_action.setToolTip("Lire la liste comme une vidéo (P)")
        self.play_action.toggled.connect(self.set_playing)
        tb.addAction(self.play_action)
        tb.addWidget(QLabel(" Vitesse : "))
        self.fps_spin = QSpinBox()
        self.fps_spin.setRange(1, 60)
        self.fps_spin.setValue(10)
        self.fps_spin.setSuffix(" im/s")
        self.fps_spin.setFocusPolicy(Qt.FocusPolicy.ClickFocus)
        self.fps_spin.valueChanged.connect(self.update_play_speed)
        tb.addWidget(self.fps_spin)
        tb.addSeparator()
        self.analyze_action = QAction("Analyser et classer", self)
        self.analyze_action.setShortcut(QKeySequence("Ctrl+R"))
        self.analyze_action.setToolTip(
            "Mesure chaque image, la classe de la meilleure à la plus "
            "mauvaise et présélectionne les mauvaises (Ctrl+R)")
        self.analyze_action.triggered.connect(lambda: self.analyze())
        tb.addAction(self.analyze_action)
        self.toolbar = tb

        self.list.setFocus()

    def _build_menus(self):
        mb = self.menuBar()

        m = mb.addMenu("&Fichier")
        self._action(m, "Ajouter des fichiers FITS, SER ou CR2…",
                     self.add_files_dialog, QKeySequence.StandardKey.Open)
        self._action(m, "Ajouter un dossier…", self.add_folder_dialog, "Ctrl+D")
        m.addSeparator()
        self._action(m, "Retirer la sélection de la liste", self.remove_selected)
        self._action(m, "Vider la liste", self.clear_list)
        m.addSeparator()
        self._action(m, "Quitter", self.close, QKeySequence.StandardKey.Quit)

        m = mb.addMenu("&Tri")
        self._action(m, "Rejeter / garder la sélection   (Espace)",
                     self.toggle_reject)
        self._action(m, "Garder toutes les images", self.unmark_all)
        m.addSeparator()
        self._action(m, f"Déplacer les fichiers rejetés dans « {REJECT_DIR} »…",
                     self.move_rejected, "Ctrl+M")
        self._action(m, "Supprimer définitivement les fichiers rejetés…",
                     self.delete_rejected)

        m = mb.addMenu("A&nalyse")
        m.addAction(self.analyze_action)
        self._action(m, "Critères de présélection…", self.preselect_dialog,
                     "Ctrl+P")
        self._action(m, "Annuler la présélection automatique",
                     self.clear_preselection)
        m.addSeparator()
        self._action(m, "Classer par score (meilleure en haut)",
                     lambda: self.list.sortByColumn(COL_SCORE,
                                                    Qt.SortOrder.DescendingOrder))
        self._action(m, "Classer par nom (ordre de prise de vue)",
                     lambda: self.list.sortByColumn(COL_NAME, Qt.SortOrder.AscendingOrder))
        self._action(m, "Aller à l'image de référence", self.goto_reference,
                     "Ctrl+Home")
        self._action(m, "Définir l'image affichée comme référence",
                     self.set_reference, "Ctrl+Shift+R")
        self._action(m, "Prendre la première image comme référence "
                        "(comme le Dwarf 3)", self.first_as_reference,
                     "Ctrl+Shift+Home")
        self._action(m, "Revenir à la référence automatique",
                     self.reset_reference)
        m.addSeparator()
        self._action(m, "Bilan de la séance…", self.show_session_report,
                     "Ctrl+B")
        self._action(m, "Aperçu d'empilement rapide…",
                     self.quick_stack_preview, "Ctrl+Shift+A")
        self._action(m, "Mettre à jour le journal AstroPlan",
                     self.update_journal, "Ctrl+J")
        self._action(m, "Envoi automatique du journal au serveur…",
                     self.upload_dialog)
        self._action(m, "Publier une image sur le site…", self.publish_dialog,
                     "Ctrl+Shift+P")
        self._action(m, "Rotation de champ et zone utile…",
                     self.show_geometry_report, "Ctrl+U")
        self._action(m, "Lieu d'observation…", self.site_dialog)
        m.addSeparator()
        self._action(m, "Vérifier les fichiers de calibration…",
                     self.show_calibration_check, "Ctrl+K")
        self._action(m, "Contrôle des darks…", self.show_dark_control,
                     "Ctrl+Shift+K")
        self._action(m, "Contrôle des flats…", self.show_flat_control,
                     "Ctrl+Shift+F")
        m.addSeparator()
        self._action(m, "Enregistrer les mesures (CSV)…", self.save_csv)

        m = mb.addMenu("&Cadrage")
        self._action(m, "Gestionnaire de cadrages…", self.framing_manager, "Ctrl+Shift+G")
        self._action(m, "Comparer la série à son cadrage…", self.compare_framing_dialog,
                     "Ctrl+Shift+C")

        m = mb.addMenu("&Export")
        self._action(m, "Créer un SER avec les images sélectionnées…",
                     lambda: self.export_ser(selected_only=True), "Ctrl+E")
        self._action(m, "Créer un SER avec toutes les images gardées…",
                     lambda: self.export_ser(selected_only=False),
                     "Ctrl+Shift+E")
        m.addSeparator()
        self._action(m, "Exporter vers un dossier pour Siril / PixInsight…",
                     self.export_folder, "Ctrl+Shift+S")

        m = mb.addMenu("T&raitement")
        self._action(m, "Lancer un script Siril…", self.run_siril_dialog)
        self._action(m, "Composer en bande étroite (Ha, OIII, HOO, SHO)…",
                     self.compose_dialog)
        m.addSeparator()
        self._action(m, "Empiler les brutes avec drizzle…",
                     self.drizzle_dialog, "Ctrl+Shift+D")
        self._action(m, "Empiler une vidéo (Lune, Soleil, planètes)…",
                     self.lucky_dialog, "Ctrl+Shift+V")

        m = mb.addMenu("&Affichage")
        m.addAction(self.play_action)
        m.addSeparator()
        self._action(m, "Ajuster à la fenêtre", self.view.fit, "F")
        self._action(m, "Zoom 100 %", self.view.zoom_100, "1")
        self.flip_action = self._action(m, "Retourner verticalement",
                                        self.redisplay, "V")
        self.flip_action.setCheckable(True)
        self.flip_action.toggled.connect(self.on_flip)
        m.addSeparator()
        self.corners_action = self._action(
            m, "Vue des coins (inspection du champ)", self.toggle_corners, "C")
        self.corners_action.setCheckable(True)
        self.corners_action.setIconText("Coins")
        self.corners_action.setToolTip("Vue des coins : centre, bords et "
                                       "coins de l'image côte à côte (C)")
        self.toolbar.addAction(self.corners_action)
        self.zone_action = self._action(
            m, "Zone utile après empilement", self.redisplay, "Z")
        self.zone_action.setCheckable(True)
        self.zone_action.setIconText("Zone")
        self.zone_action.setToolTip(
            "Zone couverte par toutes les images gardées une fois alignées : "
            "ce qui restera après recadrage (Z)")
        self.toolbar.addAction(self.zone_action)
        graph_act = self.graph_dock.toggleViewAction()
        graph_act.setText("Graphique de la nuit")
        graph_act.setShortcut(QKeySequence("G"))
        graph_act.setIconText("Graphique")
        graph_act.setToolTip("Évolution des mesures pendant la nuit (G)")
        m.addAction(graph_act)
        self.toolbar.addAction(graph_act)

        m = mb.addMenu("Ai&de")
        self._action(m, "Notice (en ligne)…",
                     lambda: QDesktopServices.openUrl(QUrl(APP_URL + "/blob/main/NOTICE.md")),
                     "F1")
        m.addSeparator()
        self._action(m, f"À propos d'{APP_NAME}…", self.about)

    def about(self):
        """Fenêtre « À propos » : version, date, environnement."""
        def ver(mod):
            try:
                return __import__(mod).__version__
            except Exception:   # noqa: BLE001
                return "absent"
        from PyQt6.QtCore import PYQT_VERSION_STR, QT_VERSION_STR
        sv = siril_version()
        astap = find_astap()
        rows = [
            ("Version", f"<b>{APP_VERSION}</b> du {fr_date(APP_DATE)}"),
            ("Fichier", os.path.abspath(__file__)),
            ("Python", sys.version.split()[0]),
            ("PyQt / Qt", f"{PYQT_VERSION_STR} / {QT_VERSION_STR}"),
            ("NumPy", ver("numpy")),
            ("Astropy", ver("astropy")),
            ("Siril", ".".join(map(str, sv)) if sv else ("trouvé" if find_siril() else "introuvable")),
            ("ASTAP", astap[0] if astap else "introuvable"),
            ("Réglages", settings().fileName()),
            ("Cadrages", framings_path()),
        ]
        table = "".join(f"<tr><td style='padding-right:12px;color:#999'>{k}</td>"
                        f"<td>{html_escape(str(v)) if k != 'Version' else v}</td></tr>"
                        for k, v in rows)
        box = QMessageBox(self)
        box.setWindowTitle(f"À propos d'{APP_NAME}")
        icon = QApplication.windowIcon()
        if not icon.isNull():
            box.setIconPixmap(icon.pixmap(96, 96))
        box.setTextFormat(Qt.TextFormat.RichText)
        box.setText(f"<h2>{APP_NAME} {APP_VERSION}</h2>"
                    "<p>Tri et analyse des brutes d'astrophotographie avant "
                    "l'empilement.</p>")
        box.setInformativeText(
            f"<table>{table}</table><p>Logiciel libre, licence GPL-2.0.<br>"
            f"<a href='{APP_URL}'>{APP_URL}</a></p>")
        box.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        copy = box.addButton("Copier", QMessageBox.ButtonRole.ActionRole)
        box.addButton(QMessageBox.StandardButton.Close)
        box.exec()
        if box.clickedButton() is copy:
            QApplication.clipboard().setText(
                f"{APP_NAME} {APP_VERSION} ({APP_DATE})\n"
                + "\n".join(f"{k} : {v}" for k, v in rows[1:]))

    def _action(self, menu, text, slot, shortcut=None):
        act = QAction(text, self)
        if shortcut is not None:
            act.setShortcut(QKeySequence(shortcut))
        act.triggered.connect(lambda checked=False: slot())
        menu.addAction(act)
        return act

    # --- gestion de la liste -------------------------------------------------

    def all_items(self):
        return [self.list.item(i) for i in range(self.list.count())]

    # --- séries (caméra, filtre, pose, gain) ---------------------------------

    @staticmethod
    def series_key(meta):
        """Une série = mêmes caméra, filtre, pose, gain et binning : ses
        brutes se comparent et s'empilent ensemble."""
        meta = meta or {}
        return (meta.get("camera") or meta.get("instrument") or "",
                meta.get("filter") or "", meta.get("exptime"),
                meta.get("gain"), meta.get("binning") or "")

    @staticmethod
    def series_label(key, n=None):
        cam, filt, exp, gain, binning = key
        parts = [x for x in (cam, filt) if x]
        if exp is not None:
            parts.append(f"{_fs(exp)} s")
        if gain is not None:
            parts.append(f"gain {fr(gain, 0)}")
        if binning and binning != "1x1":
            parts.append(f"bin {binning}")
        text = " · ".join(parts) or "série sans en-tête"
        return text + (f"  ({n})" if n is not None else "")

    def in_work(self, it):
        """Vrai si la ligne fait partie du travail en cours : toutes les
        calibrations, et les brutes de la série choisie."""
        if self.active_series is None or self.item_type(it) != "light":
            return True
        return self.series_key(it.data(0, ROLE_META)) == self.active_series

    def working_items(self):
        return [it for it in self.all_items() if self.in_work(it)]

    def update_series_box(self):
        counts = {}
        for it in self.all_items():
            if self.item_type(it) == "light":
                k = self.series_key(it.data(0, ROLE_META))
                counts[k] = counts.get(k, 0) + 1
        keys = sorted(counts, key=lambda k: (-counts[k], str(k)))
        if len(keys) < 2:
            changed = self.active_series is not None
            self.series_keys, self.active_series = keys, None
            self.series_box.hide()
            self.series_label_w.hide()
            if changed:
                self.series_changed()
            return
        active = self.active_series if self.active_series in keys else keys[0]
        self.series_box.blockSignals(True)
        self.series_box.clear()
        for k in keys:
            self.series_box.addItem(self.series_label(k, counts[k]))
        self.series_keys = keys
        self.series_box.setCurrentIndex(keys.index(active))
        self.series_box.blockSignals(False)
        self.series_box.show()
        self.series_label_w.show()
        if active != self.active_series:
            self.active_series = active
            self.series_changed()

    def on_series_selected(self, index):
        if 0 <= index < len(self.series_keys) and \
                self.series_keys[index] != self.active_series:
            self.active_series = self.series_keys[index]
            self.series_changed()
            self.statusBar().showMessage(
                "Série : " + self.series_label(self.active_series), 6000)

    def series_changed(self):
        """Classement, présélection, référence et graphique ne portent que
        sur la série choisie."""
        self.apply_type_filter()
        self._geom_key = None
        if self.measures:
            self.update_scores()
        self.refresh_graph()
        self.redisplay()

    def _add_item(self, src, text, meta):
        item = ImageItem([text])
        item.setData(0, ROLE_SRC, src)
        item.setData(0, ROLE_REJ, False)
        item.setData(0, ROLE_AUTO, False)
        item.setData(0, ROLE_MANUAL, False)
        item.setData(0, ROLE_META, meta)
        label = FRAME_TYPES.get(meta["type"], "Brute")
        item.setText(COL_TYPE, label)
        item.setData(COL_TYPE, ROLE_SORT,
                     list(FRAME_TYPES).index(meta["type"]))
        t = meta.get("temp")
        item.setText(COL_TEMP, "" if t is None else fr(t, 1))
        item.setData(COL_TEMP, ROLE_SORT, t)
        self.fill_altitude(item)
        for c in range(1, len(COLUMNS)):
            if c not in LEFT_COLUMNS:
                set_align(item, c, ALIGN_RIGHT)
        self.list.addItem(item)
        self.update_item(item)

    # --- lieu d'observation et hauteur de l'objet ----------------------------

    def site(self, meta=None):
        """(latitude, longitude est) : celles de l'en-tête, sinon celles
        réglées dans Analyse ▸ Lieu d'observation. None si inconnues."""
        meta = meta or {}
        if meta.get("site_lat") is not None and \
                meta.get("site_lon") is not None:
            return meta["site_lat"], meta["site_lon"]
        st = settings()
        try:
            lat = st.value("site/lat")
            lon = st.value("site/lon")
            if lat in (None, "") or lon in (None, ""):
                return None
            return float(lat), float(lon)
        except (TypeError, ValueError):
            return None

    def sky_position(self, meta):
        """(hauteur, azimut, latitude) de l'objet pendant la pose."""
        meta = meta or {}
        site = self.site(meta)
        utc = meta.get("date_utc")
        if site is None or utc is None or meta.get("ra") is None \
                or meta.get("dec") is None:
            return None
        exp = meta.get("exptime") or 0
        if (meta.get("camera") or "").upper() in ("TELE", "WIDE"):
            utc = utc - timedelta(seconds=exp / 2)   # Dwarf : date de fin
        else:
            utc = utc + timedelta(seconds=exp / 2)   # milieu de la pose
        alt, az = alt_az(meta["ra"], meta["dec"], site[0], site[1], utc)
        return alt, az, site[0]

    def fill_altitude(self, item):
        pos = self.sky_position(item.data(0, ROLE_META))
        if pos is None:
            item.setText(COL_ALT, "")
            item.setData(COL_ALT, ROLE_SORT, None)
            return False
        item.setText(COL_ALT, f"{pos[0]:.0f}°")
        item.setData(COL_ALT, ROLE_SORT, pos[0])
        return True

    def refresh_altitudes(self):
        sorting = self.list.isSortingEnabled()
        self.list.setSortingEnabled(False)
        known = [self.fill_altitude(it) for it in self.all_items()
                 if self.item_type(it) == "light"]
        self.list.setSortingEnabled(sorting)
        self.list.setColumnHidden(COL_ALT, not any(known))
        self.refresh_graph()

    def site_dialog(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("Lieu d'observation")
        form = QFormLayout(dlg)
        st = settings()
        lat, lon = QDoubleSpinBox(), QDoubleSpinBox()
        for w, lim in ((lat, 90), (lon, 180)):
            w.setRange(-lim, lim)
            w.setDecimals(4)
            w.setSuffix(" °")
        try:
            lat.setValue(float(st.value("site/lat", 46.0)))
            lon.setValue(float(st.value("site/lon", 2.0)))
        except (TypeError, ValueError):
            pass
        note = QLabel("Sert à calculer la hauteur de l'objet et la rotation "
                      "de champ attendue quand l'en-tête FITS ne donne pas "
                      "le lieu (SITELAT, SITELONG). Longitude positive à "
                      "l'est de Greenwich.")
        note.setWordWrap(True)
        form.addRow(note)
        form.addRow("Latitude (nord +) :", lat)
        form.addRow("Longitude (est +) :", lon)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                               | QDialogButtonBox.StandardButton.Cancel)
        box.accepted.connect(dlg.accept)
        box.rejected.connect(dlg.reject)
        form.addRow(box)
        if not dlg.exec():
            return
        st.setValue("site/lat", lat.value())
        st.setValue("site/lon", lon.value())
        self.refresh_altitudes()
        self.statusBar().showMessage(
            f"Lieu d'observation : {fr(lat.value(), 4)}°, "
            f"{fr(lon.value(), 4)}°", 6000)

    def seq_label(self, src):
        """Nom de l'image suivi de son numéro dans la séquence."""
        n = self.seq_number(src)
        return src_name(src) + (f" (n° {n} de la séquence)" if n else "")

    def seq_number(self, src):
        it = self.find_item(src)
        return it.data(COL_NUM, ROLE_SORT) if it is not None else None

    def number_sequence(self):
        """Numérote les images dans l'ordre de prise de vue (1 = la
        première), séparément pour chaque dossier et chaque type, et pour
        chaque SER. Indépendant de l'analyse et du tri de la liste."""
        groups = {}
        for it in self.all_items():
            path, frame = it.data(0, ROLE_SRC)
            if frame >= 0:
                key = ("ser", path)
            else:
                key = (os.path.dirname(path), self.item_type(it))
            groups.setdefault(key, []).append(it)
        for key, items in groups.items():
            if key[0] == "ser":
                order = sorted(items, key=lambda i: i.data(0, ROLE_SRC)[1])
            else:
                def when(i):
                    d = (i.data(0, ROLE_META) or {}).get("date")
                    return (d is None, d or datetime.min,
                            natural_key(os.path.basename(
                                i.data(0, ROLE_SRC)[0])))
                order = sorted(items, key=when)
            width = len(str(len(order)))
            for n, it in enumerate(order, 1):
                it.setText(COL_NUM, f"{n:0{width}d}")
                it.setData(COL_NUM, ROLE_SORT, n)

    def add_paths(self, paths, force_type=None):
        files = []
        for p in paths:
            if os.path.isdir(p):
                base = p.rstrip(os.sep).count(os.sep)
                for root, dirs, names in os.walk(p):
                    # sous-dossiers : darks, flats… mais pas nos exports
                    dirs[:] = sorted(
                        d for d in dirs if not d.startswith(".")
                        and d.lower() not in SKIP_DIRS
                        and root.count(os.sep) - base < 3)
                    files += [os.path.join(root, n) for n in sorted(names)
                              if is_supported(n)]
            elif os.path.isfile(p) and is_supported(p):
                files.append(p)
        if len(files) > 50:
            QApplication.setOverrideCursor(QCursor(Qt.CursorShape.WaitCursor))

        existing = {it.data(0, ROLE_SRC) for it in self.all_items()}
        added, errors = 0, []
        self.list.setUpdatesEnabled(False)
        self.list.setSortingEnabled(False)     # tri unique à la fin : rapide
        try:
            for f in files:
                f = os.path.abspath(f)
                name = os.path.basename(f)
                if is_ser(f):
                    try:
                        ser = open_ser(f)
                    except (OSError, ValueError) as e:
                        errors.append(f"{name} : {e}")
                        continue
                    digits = len(str(ser.count))
                    bayer = SER_BAYER.get(ser.color_id, "")
                    for i in range(ser.count):
                        if (f, i) not in existing:
                            meta = {"type": "light", "exptime": None,
                                    "gain": None, "temp": None,
                                    "binning": None, "filter": "",
                                    "size": (ser.width, ser.height),
                                    "bayer": bayer, "date": None}
                            if ser.timestamps is not None:
                                meta["date"] = utc_to_local(
                                    ticks_to_datetime(ser.timestamps[i]))
                            self._add_item((f, i),
                                           f"{name}  #{i + 1:0{digits}d}", meta)
                            added += 1
                elif (f, -1) not in existing:
                    meta = read_meta(f)
                    if force_type:
                        meta["type"] = force_type
                    self._add_item((f, -1), name, meta)
                    added += 1
            if added:
                self.number_sequence()
                self.list.setColumnHidden(
                    COL_ALT, not any(it.data(COL_ALT, ROLE_SORT) is not None
                                     for it in self.all_items()))
        finally:
            self.list.setSortingEnabled(True)
            self.list.setUpdatesEnabled(True)
            if len(files) > 50:
                QApplication.restoreOverrideCursor()

        self.update_count()
        if added and self.list.currentItem() is None:
            self.list.setCurrentRow(0)
        if errors:
            QMessageBox.warning(self, APP_NAME, "Fichiers illisibles :\n"
                                + "\n".join(errors[:20]))
        elif not added and paths:
            self.statusBar().showMessage(
                "Aucune nouvelle image trouvée", 4000)

    def add_files_dialog(self):
        files, _ = QFileDialog.getOpenFileNames(
            self, "Ajouter des fichiers FITS, SER ou CR2", "",
            "Images FITS, vidéos SER, RAW Canon (*.fit *.fits *.fts *.ser "
            "*.cr2 *.FIT *.FITS *.FTS *.SER *.CR2 *.gz);;Tous les fichiers (*)")
        if files:
            self.add_paths(files)

    def add_folder_dialog(self):
        d = QFileDialog.getExistingDirectory(self, "Ajouter un dossier")
        if d:
            self.add_paths([d])

    def remove_selected(self):
        self.list.setUpdatesEnabled(False)
        for it in self.list.selectedItems():
            self.list.takeItem(self.list.row(it))
        self.list.setUpdatesEnabled(True)
        self.update_count()

    def clear_list(self):
        self.play_action.setChecked(False)
        self.analysis_pool.clear()
        self.list.clear()
        self.cache.clear()
        self.measures.clear()
        self.scores.clear()
        self.ref = None
        self.ref_manual = None
        self.transforms, self.rot_rates = {}, {}
        self.zone, self.zone_dirty, self._geom_key = None, True, None
        self._dark_stats = {}
        self._flat_stats = {}
        self._item_index = {}
        self.refresh_graph()
        self.current_src = None
        self.shown_key = None
        self.view.clear()
        self.header_view.clear()
        self.update_count()

    def update_count_quiet(self):
        """Comme update_count, sans changer l'image affichée."""
        self._quiet_tabs = True
        try:
            self.update_count()
        finally:
            self._quiet_tabs = False

    def update_count(self):
        n = self.list.count()
        items = self.all_items()
        r = sum(1 for it in items if it.data(0, ROLE_REJ))
        a = sum(1 for it in items
                if it.data(0, ROLE_REJ) and it.data(0, ROLE_AUTO))
        auto = f" (dont {a} par la présélection)" if a else ""
        if r != getattr(self, "_rej_seen", None):          # une rejetée descend
            self._rej_seen = r
            self.resort()
        text = f"{n} image(s)   —   {n - r} gardée(s), {r} rejetée(s){auto}"
        counts = {}
        for it in items:
            t = (it.data(0, ROLE_META) or {}).get("type", "light")
            counts[t] = counts.get(t, 0) + 1
        if len(counts) > 1:
            text += "\n" + " · ".join(type_count(t, counts[t])
                                       for t in FRAME_TYPES if t in counts)
        self.count_label.setText(text)
        kept = {}
        for it in items:
            if not it.data(0, ROLE_REJ):
                t = (it.data(0, ROLE_META) or {}).get("type", "light")
                kept[t] = kept.get(t, 0) + 1
        self.update_type_tabs(counts, kept, r,
                              select=not getattr(self, "_quiet_tabs", False))
        self.update_series_box()
        self.refresh_graph()

    # --- onglets par type ----------------------------------------------------

    TAB_LABELS = {None: "Toutes", "light": "Brutes", "dark": "Darks",
                  "flat": "Flats", "darkflat": "Darks de flat",
                  "bias": "Offsets", "master": "Résultats", "rejected": "Rejetées"}

    def update_type_tabs(self, counts, kept=None, n_rej=0, select=True):
        """Un onglet par type d'image présent (images gardées), plus « Toutes »
        (tout, rejetées en bas) et « Rejetées »."""
        kept = counts if kept is None else kept
        keys = [t for t in FRAME_TYPES if counts.get(t)]
        keys = ([None] + keys) if len(keys) > 1 else keys
        if n_rej:
            keys = keys + ["rejected"]
        elif len(keys) == 1:
            keys = []
        total = sum(counts.values())
        if keys != self.tab_keys:
            current = self.current_tab_key()
            first_time = not self.tab_keys
            self.type_tabs.blockSignals(True)
            while self.type_tabs.count():
                self.type_tabs.removeTab(0)
            for k in keys:
                self.type_tabs.addTab("")
            self.tab_keys = keys
            if (first_time or current == "rejected") and "light" in keys:
                current = "light"          # les brutes d'abord ; plus de rejetées : retour aux brutes
            idx = keys.index(current) if current in keys else 0
            self.type_tabs.setCurrentIndex(idx)
            self.type_tabs.blockSignals(False)
            self.type_tabs.setVisible(bool(keys))
        for i, k in enumerate(keys):
            n = total if k is None else n_rej if k == "rejected" else kept.get(k, 0)
            self.type_tabs.setTabText(i, f"{self.TAB_LABELS[k]} ({n})")
        self.apply_type_filter(select=select)

    def current_tab_key(self):
        i = self.type_tabs.currentIndex()
        return self.tab_keys[i] if 0 <= i < len(self.tab_keys) else None

    def show_type_tab(self, key):
        if key in self.tab_keys:
            self.type_tabs.setCurrentIndex(self.tab_keys.index(key))

    def tab_shows(self, key, it):
        """L'onglet key montre-t-il la ligne it ? « Toutes » montre tout ;
        « Rejetées » les rejetées ; un onglet de type, les gardées de ce type."""
        if key == "rejected":
            return bool(it.data(0, ROLE_REJ))
        if key is None:
            return True
        return self.item_type(it) == key and not it.data(0, ROLE_REJ)

    def reveal(self, item):
        """Affiche un onglet où la ligne est visible."""
        if item is None or not item.isHidden() or not self.tab_keys:
            return
        for key in (self.item_type(item), "rejected", None):
            if key in self.tab_keys and self.tab_shows(key, item):
                self.show_type_tab(key)
                return

    def resort(self):
        """Retrie la liste (une image rejetée descend en bas)."""
        if self.list.isSortingEnabled():
            self.list.sortItems(self.list.sortColumn(),
                                self.list.header().sortIndicatorOrder())

    def apply_type_filter(self, *_, select=True):
        key = self.current_tab_key() if self.tab_keys else None
        self.list.setUpdatesEnabled(False)
        for it in self.all_items():
            it.setHidden(not self.tab_shows(key, it) or not self.in_work(it))
        self.list.setUpdatesEnabled(True)
        if not select:
            return
        cur = self.list.currentItem()
        if cur is None or cur.isHidden():
            self.list.clearSelection()
            row = self.visible_row(-1, +1)
            if row is not None:
                self.list.setCurrentRow(row)
        else:
            self.list.scrollToItem(cur)

    def visible_row(self, row, step):
        """Prochaine ligne visible dans l'onglet courant, ou None."""
        r = row + step
        while 0 <= r < self.list.count():
            if not self.list.item(r).isHidden():
                return r
            r += step
        return None

    # --- marquage ------------------------------------------------------------

    def set_rejected(self, item, flag, auto=False, manual=False):
        item.setData(0, ROLE_REJ, flag)
        item.setData(0, ROLE_AUTO, bool(flag and auto))
        if manual:
            item.setData(0, ROLE_MANUAL, True)
        color = None
        if flag:
            color = QColor("#e08a3c") if auto else QColor("#e05555")
        for c in range(len(COLUMNS)):
            font = item.font(c)
            font.setStrikeOut(flag and c != COL_REASON)
            item.setFont(c, font)
            item.setData(c, FOREGROUND_ROLE, color)
        self.update_reason(item)
        if item.data(0, ROLE_SRC) in self.transforms:
            self.zone_dirty = True
        # garder ou rejeter peut changer la meilleure image gardée (référence)
        if self.scores and not getattr(self, "_rescore_pending", False):
            self._rescore_pending = True
            QTimer.singleShot(0, self._rescore_after_reject)

    def _rescore_after_reject(self):
        self._rescore_pending = False
        old = self.ref
        self.update_scores()
        if self.ref != old:
            self.reference_changed()

    def update_reason(self, item):
        """Remplit la colonne Raison d'une ligne."""
        reasons = item.data(0, ROLE_REASONS) or []
        short = []
        for r in reasons:
            label = REASON_SHORT.get(reason_kind(r), r)
            if label not in short:
                short.append(label)
        if item.data(0, ROLE_REJ):
            if item.data(0, ROLE_AUTO):
                text = ", ".join(short)
            elif "dark non conforme" in short:
                text = "dark non conforme"
            elif "flat non conforme" in short:
                text = "flat non conforme"
            else:
                text = "à la main"
        elif short and item.data(0, ROLE_MANUAL):
            text = "gardée (" + ", ".join(short) + ")"
        else:
            text = ""
        m = self.measures.get(item.data(0, ROLE_SRC)) or {}
        if m.get("trail"):
            text = (text + ", traînée") if text else "traînée"
        item.setText(COL_REASON, text)
        item.setData(COL_REASON, ROLE_SORT, text or None)
        if reasons:
            item.setToolTip(COL_REASON, "\n".join(reasons))

    def toggle_reject(self):
        items = self.list.selectedItems()
        if not items and self.list.currentItem():
            items = [self.list.currentItem()]
        if not items:
            return
        new_state = not all(it.data(0, ROLE_REJ) for it in items)
        # voisines visibles, avant que la liste ne change (l'image marquée
        # peut changer d'onglet ou descendre en bas de la liste)
        rows = sorted(self.list.row(it) for it in items)
        marked = set(id(it) for it in items)
        after = [self.list.item(r) for r in range(rows[-1] + 1, self.list.count())]
        before = [self.list.item(r) for r in range(rows[0] - 1, -1, -1)]
        after = [it for it in after if not it.isHidden() and id(it) not in marked]
        before = [it for it in before if not it.isHidden() and id(it) not in marked]
        cur = self.list.currentItem()
        for it in items:
            self.set_rejected(it, new_state, manual=True)
        self.resort()
        self.update_count_quiet()
        advance = (len(items) == 1 and self.advance_cb.isChecked()
                   and not self.play_action.isChecked())
        gone = any(it.isHidden() for it in items)
        if advance or gone:
            target = next((it for it in after if not it.isHidden()), None) \
                or next((it for it in before if not it.isHidden()), None)
            if target is not None:
                self.list.clearSelection()
                self.list.setCurrentItem(target)
                self.list.scrollToItem(target)
        elif cur is not None:
            self.list.scrollToItem(cur)

    def unmark_all(self):
        for it in self.all_items():
            it.setData(0, ROLE_MANUAL, False)
            if it.data(0, ROLE_REJ):
                self.set_rejected(it, False)
        self.update_count()

    def rejected_fits_items(self):
        """Images rejetées qui sont des fichiers FITS, et nombre d'images
        rejetées issues de SER (qui ne sont pas des fichiers séparés)."""
        rej = [it for it in self.all_items() if it.data(0, ROLE_REJ)]
        files = [it for it in rej if it.data(0, ROLE_SRC)[1] < 0]
        return files, len(rej) - len(files)

    def _ser_note(self, n_ser):
        if not n_ser:
            return ""
        return (f"\n\n{n_ser} image(s) rejetée(s) proviennent de vidéos SER : "
                "ce ne sont pas des fichiers séparés, elles restent dans la "
                "liste. Pour les écarter, exportez les images gardées en SER "
                "ou en FITS (menu Export).")

    def move_rejected(self):
        rej, n_ser = self.rejected_fits_items()
        if not rej:
            QMessageBox.information(self, APP_NAME, "Aucun fichier rejeté."
                                    + self._ser_note(n_ser))
            return
        if QMessageBox.question(
                self, APP_NAME,
                f"Déplacer {len(rej)} fichier(s) rejeté(s) dans un "
                f"sous-dossier « {REJECT_DIR} » placé à côté de chaque fichier ?"
                + self._ser_note(n_ser)
        ) != QMessageBox.StandardButton.Yes:
            return
        done, errors = 0, []
        for it in rej:
            src = it.data(0, ROLE_SRC)[0]
            dst_dir = os.path.join(os.path.dirname(src), REJECT_DIR)
            try:
                os.makedirs(dst_dir, exist_ok=True)
                shutil.move(src, unique_path(
                    os.path.join(dst_dir, os.path.basename(src))))
                self.forget(it)
                done += 1
            except OSError as e:
                errors.append(f"{os.path.basename(src)} : {e}")
        self.report(f"{done} fichier(s) déplacé(s).", errors)

    def delete_rejected(self):
        rej, n_ser = self.rejected_fits_items()
        if not rej:
            QMessageBox.information(self, APP_NAME, "Aucun fichier rejeté."
                                    + self._ser_note(n_ser))
            return
        box = QMessageBox(QMessageBox.Icon.Warning, APP_NAME,
                          f"Supprimer définitivement {len(rej)} fichier(s) "
                          f"du disque ?\nCette action est irréversible."
                          + self._ser_note(n_ser),
                          QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, self)
        box.setDefaultButton(QMessageBox.StandardButton.No)
        box.exec()
        if box.standardButton(box.clickedButton()) != \
                QMessageBox.StandardButton.Yes:
            return
        done, errors = 0, []
        for it in rej:
            path = it.data(0, ROLE_SRC)[0]
            try:
                os.remove(path)
                self.forget(it)
                done += 1
            except OSError as e:
                errors.append(f"{os.path.basename(path)} : {e}")
        self.report(f"{done} fichier(s) supprimé(s).", errors)

    def forget(self, item):
        src = item.data(0, ROLE_SRC)
        for k in [k for k in self.cache if k[0] == src]:
            del self.cache[k]
        self.measures.pop(src, None)
        self.scores.pop(src, None)
        self.list.takeItem(self.list.row(item))

    def report(self, msg, errors):
        self.update_count()
        if errors:
            QMessageBox.warning(self, APP_NAME,
                                msg + "\n\nErreurs :\n" + "\n".join(errors[:20]))
        else:
            self.statusBar().showMessage(msg, 6000)

    # --- export --------------------------------------------------------------

    def chosen_sources(self, selected_only):
        if selected_only:
            items = sorted(self.list.selectedItems(), key=self.list.row)
            if not items:
                QMessageBox.information(
                    self, APP_NAME,
                    "Aucune image sélectionnée.\nSélectionnez des images avec "
                    "Ctrl+clic ou Maj+clic dans la liste.")
                return None
        else:
            items = [it for it in self.all_items() if not it.data(0, ROLE_REJ)]
            if not items:
                QMessageBox.information(self, APP_NAME,
                                        "Aucune image gardée dans la liste.")
                return None
        return [it.data(0, ROLE_SRC) for it in items]

    def run_with_progress(self, title, srcs, work):
        """Exécute work(progress) avec une barre de progression annulable.
        Renvoie le résultat de work, ou None en cas d'annulation ou d'erreur."""
        self.play_action.setChecked(False)
        prog = QProgressDialog(title, "Annuler", 0, len(srcs), self)
        prog.setWindowTitle(APP_NAME)
        prog.setWindowModality(Qt.WindowModality.WindowModal)
        prog.setMinimumDuration(0)

        def progress(i, src):
            prog.setValue(i)
            prog.setLabelText(f"{title}\nImage {i + 1} / {len(srcs)} : "
                              f"{src_name(src)}")
            QApplication.processEvents()
            return not prog.wasCanceled()

        result, error, cancelled = None, None, False
        try:
            result = work(progress)
        except Cancelled:
            cancelled = True
        except Exception as e:   # noqa: BLE001
            error = e
        finally:
            prog.setValue(len(srcs))
            prog.close()

        if cancelled:
            self.statusBar().showMessage(f"{title} : annulé", 5000)
        elif error is not None:
            QMessageBox.warning(self, APP_NAME, f"{title} : échec.\n{error}")
        return result

    def export_ser(self, selected_only):
        srcs = self.chosen_sources(selected_only)
        if not srcs:
            return
        first_path, first_frame = srcs[0]
        folder = os.path.dirname(first_path)
        if first_frame >= 0:
            stem = os.path.splitext(os.path.basename(first_path))[0]
            default = os.path.join(folder, f"{stem}_selection.ser")
        else:
            default = os.path.join(folder, os.path.basename(folder) + ".ser")
        out, _ = QFileDialog.getSaveFileName(
            self, f"Créer un SER ({len(srcs)} images)", default,
            "Vidéo SER (*.ser)")
        if not out:
            return
        if not out.lower().endswith(".ser"):
            out += ".ser"
        if os.path.abspath(out) in {os.path.abspath(p) for p, _ in srcs}:
            QMessageBox.warning(self, APP_NAME,
                                "Le SER ne peut pas remplacer une vidéo dont "
                                "il reprend les images. Choisissez un autre nom.")
            return

        res = self.run_with_progress(
            "Création du SER", srcs,
            lambda progress: write_ser(out, srcs, progress))
        if res:
            n, size = res
            QMessageBox.information(
                self, APP_NAME,
                f"{n} images enregistrées dans\n{out}\n({size / 1e6:.0f} Mo)")

    def export_folder(self):
        items = self.working_items()
        if not items:
            QMessageBox.information(self, APP_NAME, "La liste est vide.")
            return
        kept_items = [it for it in items if not it.data(0, ROLE_REJ)]
        kept = [it.data(0, ROLE_SRC) for it in kept_items]
        sel = [it.data(0, ROLE_SRC)
               for it in sorted(self.list.selectedItems(), key=self.list.row)]
        everything = [it.data(0, ROLE_SRC) for it in items]
        counts = {}
        for it in kept_items:
            counts[self.item_type(it)] = counts.get(self.item_type(it), 0) + 1
        kept_summary = ", ".join(type_count(t, counts[t])
                                 for t in FRAME_TYPES if t in counts)
        light_dirs = [os.path.dirname(it.data(0, ROLE_SRC)[0]) for it in items
                      if self.item_type(it) == "light"] or \
            [os.path.dirname(everything[0][0])]
        base = max(set(light_dirs), key=light_dirs.count)
        default = os.path.join(base, "traitement")
        dlg = ExportDialog(
            self, len(kept), len(sel), default,
            has_raw=any(is_raw(p) for p, f in everything if f < 0),
            has_ser=any(f >= 0 for _, f in everything),
            has_measures=bool(self.measures),
            has_ref=self.ref is not None, kept_summary=kept_summary)
        dlg.stack_info = self.stack_space_info(kept, default)
        if not dlg.exec():
            return
        o = dlg.options()
        srcs = sel if o["selected_only"] else kept
        if not srcs or not o["dest"]:
            if not srcs:
                QMessageBox.information(self, APP_NAME,
                                        "Aucune image à exporter.")
            return
        root = os.path.abspath(o["dest"])
        siril = o["lights"]

        # répartition par type
        groups = OrderedDict((t, []) for t in FRAME_TYPES)
        metas = []
        for src in srcs:
            it = self.find_item(src)
            meta = (it.data(0, ROLE_META) if it is not None else None) or \
                {"type": "light"}
            groups[meta["type"]].append(src)
            metas.append(meta)
        groups = OrderedDict((t, v) for t, v in groups.items() if v)

        def out_dir_for(t):
            return os.path.join(root, SIRIL_DIRS[t]) if siril else root

        sources = {os.path.dirname(os.path.abspath(p)) for p, _ in srcs}
        if any(os.path.abspath(out_dir_for(t)) in sources for t in groups):
            QMessageBox.warning(self, APP_NAME,
                                "Choisissez un dossier différent de celui "
                                "des images d'origine.")
            return
        busy = [out_dir_for(t) for t in groups
                if os.path.isdir(out_dir_for(t)) and os.listdir(out_dir_for(t))]
        if busy:
            if QMessageBox.question(
                    self, APP_NAME,
                    "Ces dossiers contiennent déjà des fichiers :\n"
                    + "\n".join(sorted(set(busy))) +
                    "\nAjouter les images à côté ? (rien ne sera écrasé)") \
                    != QMessageBox.StandardButton.Yes:
                return

        need = export_size(srcs, o["link"], o["raw_to_fits"])
        try:
            probe = root
            while not os.path.exists(probe):
                probe = os.path.dirname(probe)
            free = shutil.disk_usage(probe).free
        except OSError:
            free = None
        if free is not None and need > free * 0.98:
            QMessageBox.warning(
                self, APP_NAME,
                f"Place insuffisante : il faut environ {need / 1e9:.1f} Go, "
                f"{free / 1e9:.1f} Go sont libres.\nEssayez l'option "
                "« Créer des liens », qui ne prend pas de place.")
            return

        ordered = []
        for t, group in groups.items():
            numbered = o["numbered"] and t == "light"
            ordered.append((t, export_order(group, self.ref, numbered),
                            numbered))
        flat_list = [src for _, g, _ in ordered for src in g]

        def work(progress):
            done, created = 0, {}
            for t, group, numbered in ordered:
                def prog(i, src, done=done):
                    return progress(done + i, src)
                created[t] = export_files(
                    out_dir_for(t), group, prog, link=o["link"],
                    raw_to_fits=o["raw_to_fits"], numbered=numbered,
                    prefix="light")
                done += len(group)
            return created

        created = self.run_with_progress("Export des images", flat_list, work)
        if not created:
            return
        if o["csv"]:
            self.write_csv(os.path.join(root, "mesures.csv"))
        journal = self.update_journal(quiet=True)
        weight_note = ""
        if o.get("weight") and created.get("light"):
            group = next(g for t, g, _ in ordered if t == "light")
            n_w = sum(write_weight(dst, self.scores[src] / 100.0)
                      for src, dst in zip(group, created["light"])
                      if self.scores.get(src) is not None)
            weight_note = (f"Poids {WEIGHT_KEY} écrit dans {n_w} brute(s) "
                           f"sur {len(group)}.")

        script_note, space_bad = "", False
        if o["script"]:
            lights_meta = [m for m in metas if m["type"] == "light"]
            filters = {m.get("filter") for m in lights_meta if m.get("filter")}
            if "light" not in groups:
                script_note = "Pas de script : aucune brute exportée."
            elif len(filters) > 1:
                script_note = ("Pas de script : les brutes ont plusieurs "
                               "filtres, à traiter séparément.")
            else:
                stack_opts = siril_stack_options()
                bits, space_note, space_bad = self.siril_space_plan(
                    root, groups, created, is_cfa(lights_meta), stack_opts)
                try:
                    with open(os.path.join(root, "traitement.ssf"), "w",
                              encoding="ascii", newline="\n") as f:
                        f.write(siril_script(set(groups), is_cfa(lights_meta), siril_version(),
                                             bits, stack_opts))
                    ver = siril_version()
                    script_note = ("Script Siril : traitement.ssf ("
                                   + siril_stack_summary(stack_opts)
                                   + (f" ; syntaxe de Siril {'.'.join(map(str, ver))}" if ver
                                      else " ; syntaxe de Siril 1.4") + ")"
                                   + (f"\n{space_note}" if space_note else ""))
                except OSError as e:
                    script_note = f"Script non écrit : {e}"

        n = sum(len(v) for v in created.values())
        ref_export = None
        for t, group, _numbered in ordered:
            if t == "light" and self.ref in group and created.get("light"):
                ref_export = created["light"][group.index(self.ref)]
        report, warn = self.calibration_report(metas)
        self.write_summary(root, created, report, ref_export, o)

        lines = [f"{n} image(s) exportée(s) dans\n{root}"]
        if siril:
            lines.append(" · ".join(
                f"{SIRIL_DIRS[t]} : {len(v)}" for t, v in created.items()))
        if ref_export:
            lines.append(f"\nImage de référence : "
                         f"{os.path.basename(ref_export)}"
                         + (f" ({src_name(self.ref)})"
                            if o["numbered"] else ""))
        if warn or len(groups) > 1:
            lines.append("\n" + report.split("\n", 2)[-1])
        if script_note:
            lines.append("\n" + script_note)
        if journal:
            lines.append(f"\nJournal AstroPlan mis à jour : {journal}")
        if weight_note:
            lines.append("\n" + weight_note + " Dans ImageIntegration : "
                         f"Weights = FITS keyword, Weight keyword = "
                         f"{WEIGHT_KEY}.")
        if self.active_series is not None:
            lines.append("\nBrutes de la série : "
                         + self.series_label(self.active_series))
        if o["target"] == "pixinsight":
            lines.append("\nPixInsight : dans WeightedBatchPreprocessing, "
                         "« Add Directory » sur ce dossier ; WBPP classe "
                         "lui-même brutes et calibrations. Pour fixer la "
                         "référence d'alignement, choisissez l'image indiquée "
                         "ci-dessus (Registration Reference Image : manual).")
        elif siril and script_note.startswith("Script Siril") and not o["run"]:
            lines.append("\nSiril : choisissez ce dossier comme répertoire de "
                         "travail, puis tapez @traitement.ssf dans la ligne de "
                         "commande. Ou cochez « Lancer Siril tout de suite » "
                         "au prochain export.")
        lines.append("\nRésumé de la nuit : " + SUMMARY_NAME)

        if space_bad and o["run"]:
            lines.append("\nSiril n'a pas été lancé : libérez de la place d'abord.")
        if o["run"] and script_note.startswith("Script Siril") and not space_bad:
            self.statusBar().showMessage(
                f"{n} image(s) exportée(s) ; Siril démarre…", 8000)
            if warn:
                QMessageBox.warning(self, APP_NAME, "\n".join(lines))
            self.run_siril(root, os.path.join(root, "traitement.ssf"),
                           o["narrow"])
            return

        box = QMessageBox(QMessageBox.Icon.Warning if (warn or space_bad) else
                          QMessageBox.Icon.Information, APP_NAME, "\n".join(lines),
                          QMessageBox.StandardButton.Ok, self)
        open_btn = box.addButton("Ouvrir le dossier", QMessageBox.ButtonRole.ActionRole)
        box.exec()
        if box.clickedButton() is open_btn:
            QDesktopServices.openUrl(QUrl.fromLocalFile(root))

    # --- Siril ---------------------------------------------------------------

    def stack_space_info(self, srcs, dest):
        """Pour la fenêtre des réglages d'empilement : (nombre de brutes, taille,
        couleur, types, nombre de flats, place libre), ou None."""
        metas = []
        for src in srcs:
            it = self.find_item(src)
            metas.append((it.data(0, ROLE_META) if it is not None else None) or {"type": "light"})
        lights = [src for src, m in zip(srcs, metas) if m["type"] == "light"]
        m = self.measures.get(lights[0]) if lights else None
        if not m or not m.get("shape"):
            return None
        try:
            probe = os.path.abspath(dest or ".")
            while not os.path.exists(probe):
                probe = os.path.dirname(probe)
            free = shutil.disk_usage(probe).free
        except OSError:
            free = None
        types = {mm["type"] for mm in metas}
        return (len(lights), tuple(m["shape"]), is_cfa(metas), types,
                sum(1 for mm in metas if mm["type"] == "flat"), free)

    def siril_space_plan(self, root, groups, created, cfa, stack_opts=None):
        """Place disque pour le script Siril : propose de vider les fichiers
        intermédiaires d'un traitement précédent (dossier process), puis
        choisit 32 bits, ou 16 bits si la place manque.
        Renvoie (bits, phrase pour le compte rendu, place insuffisante)."""
        lights = groups.get("light") or []
        shape = None
        m = self.measures.get(lights[0]) if lights else None
        if m and m.get("shape"):
            shape = tuple(m["shape"])
        elif created.get("light"):
            try:
                h = fits.getheader(created["light"][0])
                shape = (int(h["NAXIS1"]), int(h["NAXIS2"]))
            except Exception:   # noqa: BLE001
                shape = None
        if not shape:
            return 32, "", False
        proc = os.path.join(root, "process")
        old = 0
        for dirpath, _dirs, files in os.walk(proc):
            for f in files:
                try:
                    old += os.lstat(os.path.join(dirpath, f)).st_size
                except OSError:
                    pass
        if old > 1e9 and QMessageBox.question(
                self, APP_NAME,
                f"Le dossier process contient {old / 1e9:.0f} Go de fichiers "
                "intermédiaires d'un traitement Siril précédent (brutes calibrées, "
                "alignées…). Les supprimer avant le nouveau traitement ?\n"
                f"{proc}") == QMessageBox.StandardButton.Yes:
            for entry in os.listdir(proc):
                path = os.path.join(proc, entry)
                try:
                    if os.path.isdir(path) and not os.path.islink(path):
                        shutil.rmtree(path)
                    else:
                        os.remove(path)
                except OSError:
                    pass
        try:
            free = shutil.disk_usage(root).free
        except OSError:
            return 32, "", False
        n_flats = len(groups.get("flat") or [])
        so = stack_opts or SIRIL_STACK_DEFAULTS
        need32 = siril_disk_need(len(lights), shape, cfa, set(groups), n_flats, 32, so)
        need16 = siril_disk_need(len(lights), shape, cfa, set(groups), n_flats, 16, so)
        go = lambda b: f"{b / 1e9:.0f} Go"
        forced = so.get("bits", "auto")
        if forced == "32":
            return 32, (f"Place disque pour Siril (32 bits) : {go(need32)} nécessaires, "
                        f"{go(free)} libres." + (" ⚠ Ça ne tient pas." if need32 > free else "")), \
                need32 > free
        if forced == "16":
            return 16, (f"Place disque pour Siril (16 bits) : {go(need16)} nécessaires, "
                        f"{go(free)} libres." + (" ⚠ Ça ne tient pas." if need16 > free else "")), \
                need16 > free
        if need32 <= free:
            return 32, f"Place disque pour Siril : {go(need32)} nécessaires, {go(free)} libres.", False
        if need16 <= free:
            return 16, (f"Place disque : en 32 bits il faudrait {go(need32)} ({go(free)} libres) ; "
                        f"les images intermédiaires seront en 16 bits ({go(need16)}), "
                        "le résultat reste en 32 bits."), False
        return 16, (f"⚠ Place insuffisante pour Siril : il faut {go(need16)} même en 16 bits, "
                    f"{go(free)} sont libres. Libérez de la place, exportez sur un autre "
                    "disque, ou gardez moins de brutes."), True

    def run_siril(self, workdir, script, narrow="rgb"):
        if not find_siril():
            QMessageBox.warning(
                self, APP_NAME, "siril-cli est introuvable. Installez Siril "
                "(paquet de la distribution ou Flatpak org.siril.Siril).")
            return
        dlg = SirilRunDialog(self, workdir, script)
        dlg.resultsReady.connect(lambda paths: self.open_results(paths, narrow))
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        dlg.show()
        self._siril_dialog = dlg

    def run_siril_dialog(self):
        script, _ = QFileDialog.getOpenFileName(
            self, "Lancer un script Siril", "", "Scripts Siril (*.ssf)")
        if script:
            self.run_siril(os.path.dirname(script), script)

    def open_results(self, paths, narrow="rgb"):
        if narrow in ("hoo", "sho"):
            palettes = ("hoo", "sho") if narrow == "sho" else ("hoo",)
            extra = []
            for p in paths:
                try:
                    extra += narrowband_compose(
                        p, palettes, float(settings().value(
                            "compose/green_ha", 0.5)))
                except Exception as e:   # noqa: BLE001
                    QMessageBox.warning(self, APP_NAME,
                                        f"Composition impossible pour "
                                        f"{os.path.basename(p)} :\n{e}")
            paths = list(paths) + extra
        self.add_paths(paths, force_type="master")
        self.show_type_tab("master")
        item = self.find_item((os.path.abspath(paths[-1] if narrow != "rgb"
                                               else paths[0]), -1))
        if item is not None:
            if self.corners_action.isChecked():
                self.corners_action.setChecked(False)
            self.list.setCurrentRow(self.list.row(item))
            self.list.setFocus()

    def compose_dialog(self):
        """Composition HOO / SHO synthétique d'une image couleur empilée."""
        src = self.current_src
        start = src[0] if src and src[1] < 0 else ""
        path, _ = QFileDialog.getOpenFileName(
            self, "Image empilée en couleur (filtre multibande)",
            start, "Images FITS (*.fit *.fits *.fts)")
        if not path:
            return
        dlg = QDialog(self)
        dlg.setWindowTitle("Composer en bande étroite")
        form = QFormLayout(dlg)
        intro = QLabel(
            "Pour une caméra couleur avec un filtre bi, tri ou quadri-bande : "
            "Ha = canal rouge, OIII = moyenne du vert et du bleu, ramené au "
            "niveau du Ha. Le SII ne peut pas être séparé du Ha avec un "
            "capteur couleur : le SHO obtenu est synthétique.")
        intro.setWordWrap(True)
        form.addRow(intro)
        cb_hoo = QCheckBox("HOO")
        cb_hoo.setChecked(True)
        cb_sho = QCheckBox("SHO synthétique")
        cb_sho.setChecked(True)
        form.addRow(cb_hoo)
        form.addRow(cb_sho)
        green = QDoubleSpinBox()
        green.setRange(0, 100)
        green.setDecimals(0)
        green.setSingleStep(5)
        green.setSuffix(" % de Ha")
        green.setValue(100 * float(settings().value("compose/green_ha", 0.5)))
        form.addRow("Vert du SHO", green)
        btns = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        form.addRow(btns)
        if not dlg.exec():
            return
        settings().setValue("compose/green_ha", green.value() / 100.0)
        palettes = tuple(k for k, cb in (("hoo", cb_hoo), ("sho", cb_sho))
                         if cb.isChecked())
        QApplication.setOverrideCursor(QCursor(Qt.CursorShape.WaitCursor))
        try:
            written = narrowband_compose(path, palettes, green.value() / 100.0)
        except Exception as e:   # noqa: BLE001
            QApplication.restoreOverrideCursor()
            QMessageBox.warning(self, APP_NAME, f"Composition impossible :\n{e}")
            return
        QApplication.restoreOverrideCursor()
        self.add_paths(written, force_type="master")
        self.show_type_tab("master")
        self.goto_src((os.path.abspath(written[-1]), -1))
        self.statusBar().showMessage(
            f"{len(written)} image(s) créée(s) à côté de "
            f"{os.path.basename(path)}", 8000)

    def write_summary(self, root, created, report, ref_export, o):
        """Résumé de la nuit, à garder avec les données."""
        lines = ["AstroCheck — résumé de la nuit",
                 "=" * 40,
                 f"Export du {datetime.now():%d/%m/%Y à %H:%M} "
                 f"(AstroCheck {APP_VERSION} du {fr_date(APP_DATE)})",
                 f"Dossier : {root}",
                 f"Logiciel prévu : "
                 f"{'Siril' if o['target'] == 'siril' else 'PixInsight'}",
                 "",
                 report.replace("Images gardées", "Images exportées"),
                 ""]
        if self.ref is not None:
            lines.append("Image de référence (choisie à la main) :"
                         if self.ref == self.ref_manual else
                         "Image de référence (meilleur score) :")
            lines.append(f"  {self.seq_label(self.ref)}{self.measure_text(self.ref)}")
            if ref_export:
                lines.append(f"  exportée sous : "
                             f"{os.path.relpath(ref_export, root)}")
            lines.append("")
        verdict, detail = self.series_field() if self.measures else ("", "")
        if verdict:
            lines += [f"Champ (médiane de la série) : {verdict}",
                      f"  {detail}", ""]
        geo = self.geometry_text()
        if geo:
            lines += geo + [""]
        lines += ["Bilan de la séance", "-" * 18, self.session_report(), ""]
        rejected = [it for it in self.all_items() if it.data(0, ROLE_REJ)]
        if self.measures:
            c = self.criteria
            lines.append(
                f"Critères de présélection : FWHM ≤ {fr(c['fwhm'], 2)} × "
                f"médiane ; étoiles, excentricité et fond à moins de "
                f"{fr(c['stars'], 1)} / {fr(c['ecc'], 1)} / {fr(c['bg'], 1)} "
                "× dispersion")
        lines.append(f"Images écartées : {len(rejected)}")
        for it in rejected:
            why = " ; ".join(it.data(0, ROLE_REASONS) or []) or "à la main"
            if not it.data(0, ROLE_AUTO):
                why = "à la main"
            lines.append(f"  - {it.text(COL_NAME)} : {why}")
        try:
            with open(os.path.join(root, SUMMARY_NAME), "w",
                      encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")
        except OSError:
            pass

    # --- analyse et classement ----------------------------------------------

    def analyze(self, srcs=None):
        """Mesure les images pas encore mesurées, puis classe et
        présélectionne."""
        if self.analysis_todo:
            return
        if srcs is None:
            srcs = [it.data(0, ROLE_SRC) for it in self.working_items()
                    if self.item_type(it) == "light"]
            if not srcs and self.list.count():
                QMessageBox.information(
                    self, APP_NAME, "Aucune image brute dans la liste : "
                    "l'analyse ne porte que sur les brutes, pas sur les "
                    "darks, flats et offsets.")
                return
        srcs = [s for s in srcs if s not in self.measures]
        if not srcs:
            if self.list.count():
                self.finish_analysis(cancelled=False)
            return
        self.play_action.setChecked(False)
        self.list.setSortingEnabled(False)      # pas de re-tri à chaque mesure
        self.analysis_todo, self.analysis_done = len(srcs), 0
        self.analysis_errors = []
        prog = QProgressDialog("Analyse des images…", "Arrêter", 0,
                               len(srcs), self)
        prog.setWindowTitle(APP_NAME)
        prog.setWindowModality(Qt.WindowModality.WindowModal)
        prog.setMinimumDuration(0)
        prog.setAutoClose(False)
        prog.setAutoReset(False)
        prog.canceled.connect(self.cancel_analysis)
        prog.setValue(0)
        self.analysis_prog = prog
        for s in srcs:
            self.analysis_pool.start(AnalyzeJob(s, self.asignals))

    def cancel_analysis(self):
        self.analysis_pool.clear()       # les mesures en cours se terminent
        self.analysis_todo = self.analysis_done = 0
        self.close_progress()
        self.finish_analysis(cancelled=True)

    def close_progress(self):
        if self.analysis_prog is not None:
            prog, self.analysis_prog = self.analysis_prog, None
            prog.canceled.disconnect(self.cancel_analysis)
            prog.close()
            prog.deleteLater()

    def on_measured(self, src, m, error):
        self.measures[src] = m
        if error:
            self.analysis_errors.append(f"{src_name(src)} : {error}")
        item = self.find_item(src)
        if item is not None:
            self.update_item(item)
        if not self.analysis_todo:
            return                        # analyse arrêtée entre-temps
        self.analysis_done += 1
        if self.analysis_prog is not None:
            self.analysis_prog.setValue(self.analysis_done)
            self.analysis_prog.setLabelText(
                f"Analyse des images…\n{self.analysis_done} / "
                f"{self.analysis_todo} : {src_name(src)}")
        if self.analysis_done >= self.analysis_todo:
            self.analysis_todo = 0
            self.close_progress()
            self.finish_analysis(cancelled=False)

    @staticmethod
    def item_type(item):
        return (item.data(0, ROLE_META) or {}).get("type", "light")

    def find_item(self, src):
        it = self._item_index.get(src)
        if it is not None and self.list.row(it) >= 0:
            return it
        self._item_index = {i.data(0, ROLE_SRC): i for i in self.all_items()}
        return self._item_index.get(src)

    def finish_analysis(self, cancelled):
        self.update_scores()
        crit_msg = self.apply_preselection()
        self.list.setSortingEnabled(True)
        self.list.sortByColumn(COL_SCORE, Qt.SortOrder.DescendingOrder)
        self.show_type_tab("light")
        self.goto_reference()
        self.refresh_graph()
        if self.measures:
            self.graph_dock.show()
        if cancelled:
            self.statusBar().showMessage(
                "Analyse arrêtée : classement des images déjà mesurées", 8000)
            return
        ref = self.reference_src()
        lines = []
        if ref is not None:
            lines.append(f"Image de référence : {self.seq_label(ref)}"
                         f"{self.measure_text(ref)}")
        lines.append(crit_msg)
        cost = self.cost_text()
        if cost:
            lines.append(cost)
        n_tr = sum(1 for r in self.session_rows() if r["trail"])
        if n_tr:
            lines.append(f"Traînées (satellites, avions) repérées sur "
                         f"{n_tr} image(s) : colonne Raison.")
        geo = self.geometry_text(short=True)
        if geo:
            lines.append("\n" + "\n".join(geo)
                         + "\nDétails : Analyse ▸ Rotation de champ et zone "
                           "utile (Ctrl+U), zone sur l'image : touche Z.")
        verdict, detail = self.series_field()
        if verdict:
            lines.append(f"\nChamp (médiane de la série) : {verdict}.\n"
                         f"{detail}.\nVue des coins : touche C.")
        lines.append("\nLes images présélectionnées sont en orange barré. "
                     "Vérifiez-les : Espace pour en garder une.\n"
                     "Critères réglables dans Analyse ▸ Critères de "
                     "présélection (Ctrl+P).")
        if self.analysis_errors:
            lines.append("\nImages illisibles :\n"
                         + "\n".join(self.analysis_errors[:10]))
        QMessageBox.information(self, APP_NAME, "\n".join(lines))

    def update_scores(self):
        work = self.working_items()
        present = {it.data(0, ROLE_SRC) for it in work}
        kept = {it.data(0, ROLE_SRC) for it in work if not it.data(0, ROLE_REJ)}
        ms = {k: m for k, m in self.measures.items() if k in present}
        self.scores = compute_scores(ms, kept)
        self.planet = series_mode(ms) == "planet"
        self.ref = self.reference_src()
        sharp = [m["sharp"] for m in ms.values() if m]
        self.sharp_best = max(sharp) if sharp else 1.0
        # colonnes utiles selon le type de série
        for c in (COL_FWHM, COL_ECC, COL_STARS):
            self.list.setColumnHidden(c, self.planet and bool(ms))
        self.list.setColumnHidden(COL_SHARP, not self.planet)
        self.update_geometry()
        sorting = self.list.isSortingEnabled()
        self.list.setSortingEnabled(False)
        for it in self.all_items():
            self.update_item(it)
        self.list.setSortingEnabled(sorting)

    def reference_src(self):
        if not self.scores:
            return None
        if (self.ref_manual is not None and self.ref_manual in self.scores
                and self.find_item(self.ref_manual) is not None):
            return self.ref_manual
        # la meilleure image GARDÉE ; à égalité, la première prise
        def kept(k):
            it = self.find_item(k)
            return it is not None and not it.data(0, ROLE_REJ)
        pool = [k for k in self.scores if kept(k)] or list(self.scores)
        return max(sorted(pool, key=lambda k: (k[0], k[1])),
                   key=self.scores.get)

    def goto_reference(self):
        ref = self.reference_src()
        item = self.find_item(ref) if ref is not None else None
        self.reveal(item)
        if item is not None:
            self.list.setCurrentRow(self.list.row(item))
            self.list.setFocus()

    def update_item(self, item):
        """Remplit les colonnes de mesure d'une ligne."""
        src = item.data(0, ROLE_SRC)
        m = self.measures.get(src)
        score = self.scores.get(src)
        ref = src == self.ref

        def put(col, text, value):
            item.setText(col, text)
            item.setData(col, ROLE_SORT, value)

        if src in self.measures and m is None:
            put(COL_SCORE, "erreur", None)
        else:
            put(COL_SCORE, "" if score is None else
                (f"★ {score:.0f}" if ref else f"{score:.0f}"), score)
        tr = self.transforms.get(src)
        if tr is not None:
            ang = self.display_angle(tr["angle"])
            put(COL_ROT, fr(ang, 2), ang)
        else:
            put(COL_ROT, "—" if src in self.transforms else "", None)
        if m:
            f, e = m["fwhm"], m["ecc"]
            put(COL_FWHM, fr(f, 2) if f else "—", f)
            put(COL_ECC, fr(e, 2) if e is not None else "—", e)
            put(COL_STARS, str(m["stars"]), m["stars"])
            put(COL_BG, f"{m['bg']:.0f}", m["bg"])
            sh = 100.0 * m["sharp"] / max(getattr(self, "sharp_best", 1.0)
                                          or 1.0, 1e-12)
            put(COL_SHARP, f"{sh:.0f}" if self.scores else "", m["sharp"])
        else:
            for c in (COL_FWHM, COL_ECC, COL_STARS, COL_BG, COL_SHARP):
                put(c, "", None)
        font = item.font(0)
        font.setBold(ref)
        item.setFont(0, font)

        tip = src[0] if src[1] < 0 else f"{src[0]}\nimage {src[1] + 1}"
        if ref:
            tip += ("\n★ Image de référence (choisie à la main)"
                    if src == self.ref_manual else
                    "\n★ Image de référence (meilleur score)")
        if m and m.get("trail"):
            tip += (f"\nTraînée probable (satellite, avion) : "
                    f"{m['trail']['length']:.0f} px")
        meta = item.data(0, ROLE_META) or {}
        if meta.get("temp") is not None:
            tip += f"\nCapteur : {fr(meta['temp'], 1)} °C"
        if tr is not None and not ref:
            tip += (f"\nRotation : {fr(self.display_angle(tr['angle']), 2)}°"
                    f" par rapport à la référence")
            rate = self.rot_rates.get(src)
            if rate is not None:
                tip += f" ({fr(self.display_angle(rate) * 60, 1)}°/h)"
        reasons = item.data(0, ROLE_REASONS)
        if reasons:
            tip += "\nPrésélection : " + " ; ".join(reasons)
        for c in range(len(COLUMNS)):
            item.setToolTip(c, tip)
        self.update_reason(item)

    def measure_text(self, src):
        m = self.measures.get(src)
        if not m:
            return ""
        parts = []
        sc = self.scores.get(src)
        if sc is not None:
            parts.append(f"score {sc:.0f}")
        if self.planet:
            best = getattr(self, "sharp_best", 0) or 1.0
            parts.append(f"netteté {100 * m['sharp'] / best:.0f} %")
            return "   |   " + "   ".join(parts)
        if m["fwhm"]:
            t = f"FWHM {fr(m['fwhm'], 2)} px"
            if m["arcsec"]:
                t += f" ({fr(m['fwhm'] * m['arcsec'], 1)}\")"
            parts.append(t)
            parts.append(f"excentricité {fr(m['ecc'], 2)}")
        parts.append(f"{m['stars']} étoiles")
        if m.get("trail"):
            parts.append("traînée")
        return "   |   " + "   ".join(parts)

    def apply_preselection(self):
        """Rejette les mauvaises images selon les critères. Les images
        tranchées à la main ne sont jamais modifiées. Renvoie un résumé."""
        present = {it.data(0, ROLE_SRC) for it in self.working_items()}
        ms = {k: m for k, m in self.measures.items() if k in present}
        bad = preselect(ms, self.criteria)
        n_auto, causes = 0, {}
        sorting = self.list.isSortingEnabled()
        self.list.setSortingEnabled(False)
        for it in self.working_items():
            src = it.data(0, ROLE_SRC)
            reasons = bad.get(src)
            it.setData(0, ROLE_REASONS, reasons)
            if not it.data(0, ROLE_MANUAL):
                if reasons:
                    self.set_rejected(it, True, auto=True)
                    n_auto += 1
                    for r in reasons:
                        key = reason_kind(r)
                        causes[key] = causes.get(key, 0) + 1
                elif it.data(0, ROLE_AUTO):
                    self.set_rejected(it, False)
            self.update_item(it)
        self.list.setSortingEnabled(sorting)
        self.resort()
        self.update_count()
        n = len(ms)
        if not n:
            return "Aucune image mesurée."
        mode = ("Série planétaire : classement par netteté."
                if series_mode(ms) == "planet" else "")
        msg = (f"Présélection : {n_auto} image(s) sur {n} écartée(s)"
               + (f" ({100 * n_auto / n:.0f} %)." if n else "."))
        if causes:
            labels = {"fwhm": "étoiles trop larges (flou, mise au point, "
                      "turbulence)", "ecc": "étoiles allongées (suivi, vent)",
                      "stars": "trop peu d'étoiles (nuages, buée)",
                      "bg": "fond de ciel élevé (voile, Lune, aube)",
                      "glow": "lumière parasite ou obstacle (branche, toit, "
                              "reflet, phare)",
                      "none": "aucune étoile mesurable",
                      "sharp": "netteté insuffisante"}
            msg += "\n" + "\n".join(
                f"  • {labels.get(k, k)} : {v}" for k, v in causes.items())
        if n and n_auto > n / 2:
            msg += ("\n\nAttention : plus de la moitié des images sont "
                    "écartées. Les critères sont peut-être trop stricts "
                    "pour cette série.")
        return (mode + "\n" if mode else "") + msg

    def clear_preselection(self):
        sorting = self.list.isSortingEnabled()
        self.list.setSortingEnabled(False)
        for it in self.all_items():
            it.setData(0, ROLE_REASONS, None)
            if it.data(0, ROLE_AUTO) and it.data(0, ROLE_REJ):
                self.set_rejected(it, False)
            self.update_item(it)
        self.list.setSortingEnabled(sorting)
        self.update_count()

    def preselect_dialog(self):
        present = {it.data(0, ROLE_SRC) for it in self.all_items()}
        ms = {k: m for k, m in self.measures.items() if k in present}
        if not ms:
            if QMessageBox.question(
                    self, APP_NAME, "Les images n'ont pas encore été "
                    "analysées. Lancer l'analyse maintenant ?") == \
                    QMessageBox.StandardButton.Yes:
                self.analyze()
            return
        dlg = PreselectDialog(self, self.criteria, ms)
        if dlg.exec():
            self.criteria = dlg.values()
            msg = self.apply_preselection()
            self.statusBar().showMessage(msg.replace("\n", " "), 10000)

    def save_csv(self):
        if not self.measures:
            QMessageBox.information(self, APP_NAME,
                                    "Analysez d'abord les images (Ctrl+R).")
            return
        first = self.list.item(0).data(0, ROLE_SRC)[0] if self.list.count() \
            else os.path.expanduser("~")
        out, _ = QFileDialog.getSaveFileName(
            self, "Enregistrer les mesures",
            os.path.join(os.path.dirname(first), "mesures.csv"),
            "Tableau CSV (*.csv)")
        if not out:
            return
        if self.write_csv(out):
            self.statusBar().showMessage(f"Mesures enregistrées dans {out}",
                                         6000)

    def write_csv(self, out):
        try:
            with open(out, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, delimiter=";")
                w.writerow(["rang", "image", "fichier", "numero", "score",
                            "fwhm_px", "fwhm_arcsec", "excentricite",
                            "etoiles", "fond", "lumiere_parasite", "bruit", "nettete", "statut",
                            "raisons"])
                for i, it in enumerate(self.all_items(), 1):
                    path, frame = it.data(0, ROLE_SRC)
                    m = self.measures.get((path, frame)) or {}
                    sc = self.scores.get((path, frame))

                    def num(v, nd=3):
                        return "" if v is None else fr(v, nd)
                    arc = (m.get("fwhm") * m["arcsec"]
                           if m.get("fwhm") and m.get("arcsec") else None)
                    w.writerow([
                        i, src_name((path, frame)), path,
                        it.data(COL_NUM, ROLE_SORT) or "", num(sc, 1),
                        num(m.get("fwhm")), num(arc, 2), num(m.get("ecc")),
                        m.get("stars", ""), num(m.get("bg"), 1), num(m.get("glow"), 1),
                        num(m.get("noise"), 2), num(m.get("sharp"), 6),
                        "rejetée" if it.data(0, ROLE_REJ) else "gardée",
                        " ; ".join(it.data(0, ROLE_REASONS) or [])])
        except OSError as e:
            QMessageBox.warning(self, APP_NAME, f"Enregistrement impossible :"
                                f"\n{e}")
            return False
        return True

    # --- lecture vidéo -------------------------------------------------------

    def set_playing(self, on):
        if on and self.list.count() == 0:
            self.play_action.setChecked(False)
            return
        self.play_action.setText("⏸ Pause" if on else "▶ Lire")
        if on:
            if self.list.currentRow() < 0:
                self.list.setCurrentRow(0)
            self.update_play_speed()
        else:
            self.play_timer.stop()

    def update_play_speed(self, *_):
        if self.play_action.isChecked():
            self.play_timer.start(max(1, int(1000 / self.fps_spin.value())))

    def next_play_row(self, row):
        """Image suivante pour la lecture : saute les rejetées et boucle.
        Pour un SER, la lecture reste dans la même vidéo."""
        n = self.list.count()
        if n == 0:
            return None
        if row < 0:
            return 0
        path, frame = self.list.item(row).data(0, ROLE_SRC)
        if frame >= 0:
            def in_group(r):
                return self.list.item(r).data(0, ROLE_SRC)[0] == path
        else:
            def in_group(_r):
                return True
        r = row
        for _ in range(n):
            r += 1
            if r >= n or not in_group(r):          # retour au début
                r = row
                while r > 0 and in_group(r - 1):
                    r -= 1
            it = self.list.item(r)
            if not it.data(0, ROLE_REJ) and not it.isHidden():
                return r
        return None

    def play_step(self):
        if (self.current_src is not None
                and self.shown_key != self.make_key(self.current_src)):
            return                     # image courante pas encore prête
        nxt = self.next_play_row(self.list.currentRow())
        if nxt is None:
            self.play_action.setChecked(False)
        elif nxt != self.list.currentRow():
            self.list.setCurrentRow(nxt)

    # --- affichage -----------------------------------------------------------

    def make_key(self, src):
        return (src, self.stretch_combo.currentText(),
                self.debayer_cb.isChecked())

    def submit(self, src, priority=0):
        key = self.make_key(src)
        if key in self.cache or key in self.pending:
            return
        self.pending.add(key)
        self.pool.start(LoadJob(key, STRETCH_MODES[key[1]], self.signals),
                        priority)

    def on_current_changed(self, cur, _prev):
        if cur is None:
            self.current_src = None
            self.view.clear()
            self.header_view.clear()
            return
        self.show_src(cur.data(0, ROLE_SRC))

    def show_src(self, src):
        self.current_src = src
        self.graph.set_current(src)
        key = self.make_key(src)
        if key in self.cache:
            self.cache.move_to_end(key)
            self.display(key, self.cache[key])
        else:
            if not self.play_action.isChecked():
                self.statusBar().showMessage(f"Chargement de {src_name(src)}…")
            self.submit(src, priority=10)
        self.prefetch()

    def prefetch(self):
        row = self.list.currentRow()
        if row < 0:
            return
        if self.play_action.isChecked():
            rows, r = [], row
            for _ in range(4):
                r = self.next_play_row(r)
                if r is None or r == row or r in rows:
                    break
                rows.append(r)
        else:
            rows = [r for r in (self.visible_row(row, +1),
                                self.visible_row(row, -1)) if r is not None]
            nxt = self.visible_row(rows[0], +1) if rows and rows[0] > row \
                else None
            if nxt is not None:
                rows.append(nxt)
        for r in rows:
            if 0 <= r < self.list.count():
                self.submit(self.list.item(r).data(0, ROLE_SRC))

    def on_loaded(self, key, result, error):
        self.pending.discard(key)
        is_current = (self.current_src is not None
                      and key == self.make_key(self.current_src))
        if error:
            if is_current:
                self.shown_key = key   # la lecture vidéo ne reste pas bloquée
                self.view.clear()
                self.header_view.setPlainText(f"Lecture impossible :\n{error}")
                self.statusBar().showMessage(
                    f"{src_name(key[0])} : lecture impossible ({error})")
            return
        self.cache[key] = result
        self.cache.move_to_end(key)
        while len(self.cache) > CACHE_MAX:
            self.cache.popitem(last=False)
        if is_current:
            self.display(key, result)

    def display(self, key, result):
        img, tile = result["image"], None
        if self.corners_action.isChecked():
            img, tile = corner_mosaic(img)
        qimg = numpy_to_qimage(img)
        flip = self.flip_action.isChecked()
        if flip:
            qimg = qimg.mirrored(False, True)
        extra = self.measure_text(key[0])
        if not tile and self.zone_action.isChecked():
            qimg = self.zone_overlay(qimg, key[0])
            z = self.zone
            if z and z["rect"]:
                x0, y0, x1, y1 = z["rect"]
                extra += (f"   |   zone utile {int(x1 - x0)}×{int(y1 - y0)}"
                          f" px ({pct((x1 - x0) * (y1 - y0) / (z['w'] * z['h']))})")
            elif key[0] not in self.transforms:
                extra += "   |   zone utile : lancez l'analyse (Ctrl+R)"
        if tile:
            qimg, verdict = self.annotate_corners(qimg, tile, key[0])
            if verdict:
                extra += "   |   champ : " + verdict
        self.view.set_image(qimg)
        self.header_view.setPlainText(result["header"])
        self.statusBar().showMessage(result["info"] + extra)
        self.shown_key = key

    def display_grid(self, m):
        """Grille de mesures orientée comme l'image affichée."""
        if not m or not m.get("grid"):
            return None
        return orient_grid(m["grid"], m.get("rowflip", True)
                           != self.flip_action.isChecked())

    def annotate_corners(self, qimg, tile, src, gap=6):
        """Inscrit la FWHM de chaque zone sur la mosaïque des coins."""
        grid = self.display_grid(self.measures.get(src))
        qimg = qimg.convertToFormat(QImage.Format.Format_RGB32)
        painter = QPainter(qimg)
        font = painter.font()
        texts = {}
        for r in range(3):
            for c in range(3):
                cell = grid[r][c] if grid else None
                text = ZONE_NAMES[r][c]
                if cell:
                    text += f"  ·  FWHM {fr(cell[0], 2)}  ·  e {fr(cell[1], 2)}"
                texts[r, c] = text
        # une seule taille pour toutes les vignettes, la plus grande qui tient
        size = max(12, tile // 14)
        while size > 9:
            font.setPixelSize(size)
            painter.setFont(font)
            widest = max(painter.fontMetrics().horizontalAdvance(t) for t in texts.values())
            if widest + 14 <= tile:
                break
            size -= 1
        fm = painter.fontMetrics()
        for (r, c), text in texts.items():
            x, y = c * (tile + gap), r * (tile + gap)
            w = min(tile, fm.horizontalAdvance(text) + 14)
            painter.fillRect(x, y, w, fm.height() + 8, QColor(0, 0, 0, 170))
            painter.setPen(QColor(255, 220, 120))
            painter.drawText(QRectF(x + 7, y + 4, w - 10, fm.height()),
                             Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter,
                             fm.elidedText(text, Qt.TextElideMode.ElideRight, w - 10))
        painter.end()
        verdict = field_summary(grid)[0] if grid else ""
        if not grid:
            verdict = "lancez l'analyse (Ctrl+R) pour mesurer chaque zone"
        return qimg, verdict

    def toggle_corners(self):
        self.redisplay()
        self.view.fit()

    def goto_src(self, src):
        item = self.find_item(src)
        self.reveal(item)
        if item is not None:
            self.list.setCurrentRow(self.list.row(item))
            self.list.setFocus()

    def series_field(self):
        """Diagnostic du champ sur toute la série (grille médiane)."""
        grids = [self.display_grid(m) for k, m in self.measures.items()
                 if m and self.find_item(k) is not None]
        return field_summary(median_grid(grids))

    def refresh_graph(self):
        entries = []
        for it in self.working_items():
            src = it.data(0, ROLE_SRC)
            m = self.measures.get(src)
            if not m or self.item_type(it) != "light":
                continue
            state = "kept"
            if it.data(0, ROLE_REJ):
                state = "auto" if it.data(0, ROLE_AUTO) else "manual"
            date = (it.data(0, ROLE_META) or {}).get("date")
            entries.append((src, date, m, state, it.text(COL_NAME)))
        present = {e[0]: self.measures[e[0]] for e in entries}
        limits = preselect_limits(present, self.criteria) if present else {}
        rot = {s: self.display_angle(t["angle"])
               for s, t in self.transforms.items() if t} \
            if self.field_rotates() else {}
        alt = {e[0]: self.find_item(e[0]).data(COL_ALT, ROLE_SORT)
               for e in entries}
        alt = {k: v for k, v in alt.items() if v is not None}
        self.graph.set_data(entries, limits,
                            limits.get("mode") == "planet", rot, alt)
        self.graph.set_current(self.current_src)

    # --- rotation de champ et zone utile -------------------------------------

    def mirrored(self):
        """Vrai si l'image affichée est le miroir vertical du fichier."""
        m = self.measures.get(self.ref) or {}
        return bool(m.get("rowflip", True)) != self.flip_action.isChecked()

    def display_angle(self, angle):
        """Angle tel qu'on le voit à l'écran (positif = sens antihoraire)."""
        a = -angle if self.mirrored() else angle
        return 0.0 if abs(a) < 0.005 else a

    def light_order(self, srcs):
        """Sources triées dans l'ordre de prise de vue."""
        def key(s):
            it = self.find_item(s)
            d = (it.data(0, ROLE_META) or {}).get("date") if it else None
            return (d is None, d or datetime.min, s[0], s[1])
        return sorted(srcs, key=key)

    def update_geometry(self, force=False):
        """Aligne toutes les brutes mesurées sur la référence : rotation de
        champ de chaque image et vitesse de rotation."""
        stars = {}
        if not self.planet:
            for it in self.working_items():
                src = it.data(0, ROLE_SRC)
                m = self.measures.get(src)
                if (m and self.item_type(it) == "light"
                        and len(m.get("stars_xy", ())) >= 6):
                    stars[src] = m["stars_xy"]
        key = (self.ref, frozenset(stars))
        if not force and key == self._geom_key:
            return
        self._geom_key = key
        self.transforms, self.rot_rates = {}, {}
        self.zone, self.zone_dirty = None, True
        if self.ref in stars and len(stars) > 1:
            QApplication.setOverrideCursor(QCursor(Qt.CursorShape.WaitCursor))
            try:
                order = self.light_order(stars)
                found = align_series(stars, order, self.ref)
            finally:
                QApplication.restoreOverrideCursor()
            self.transforms = {s: found.get(s) for s in stars}
            entries = []
            for s, tr in found.items():
                it = self.find_item(s)
                d = (it.data(0, ROLE_META) or {}).get("date") if it else None
                entries.append((s, d, tr["angle"]))
            self.rot_rates = rotation_rates(entries)
        self.list.setColumnHidden(COL_ROT, not self.field_rotates())

    def field_rotates(self):
        """La colonne Rot. n'est utile que si le champ tourne vraiment."""
        if not self.transforms:
            return False
        if any((it.data(0, ROLE_META) or {}).get("eqmode") == 0
               for it in self.all_items()):
            return True
        angles = [abs(t["angle"]) for t in self.transforms.values() if t]
        return bool(angles) and max(angles) >= 0.1

    def compute_zone(self):
        """Zone couverte par toutes les brutes gardées après alignement."""
        if not self.zone_dirty:
            return self.zone
        self.zone_dirty = False
        self.zone = None
        m = self.measures.get(self.ref)
        if not m or not self.transforms or "shape" not in m:
            return None
        w, h = m["shape"]
        kept = {}
        for it in self.working_items():
            src = it.data(0, ROLE_SRC)
            if src in self.transforms and not it.data(0, ROLE_REJ):
                kept[src] = self.transforms[src]
        aligned = {s: t for s, t in kept.items() if t is not None}
        if not aligned:
            return None
        poly, rect, frac = usable_area(w, h, aligned)
        # les images qui rognent le plus : gain si on les retirait
        gains = []
        if rect and len(aligned) > 2:
            def reach(t):
                # distance du coin le plus éloigné de sa place d'origine
                c = frame_polygon(w, h, t) - frame_polygon(w, h)
                return float(np.hypot(c[:, 0], c[:, 1]).max())
            area = (rect[2] - rect[0]) * (rect[3] - rect[1])
            worst = sorted(aligned, key=lambda s: -reach(aligned[s]))[:8]
            for s in worst:
                rest = {k: v for k, v in aligned.items() if k != s}
                _p, r2, _f = usable_area(w, h, rest)
                if r2:
                    a2 = (r2[2] - r2[0]) * (r2[3] - r2[1])
                    if a2 > area * 1.005:
                        gains.append((s, a2 / area - 1.0))
            gains.sort(key=lambda g: -g[1])
        x0, y0, x1, y1 = rect if rect else (0, 0, 0, 0)
        if self.mirrored():
            top, bottom = h - y1, y0
        else:
            top, bottom = y0, h - y1
        self.zone = {"w": w, "h": h, "poly": poly, "rect": rect,
                     "frac": frac, "n": len(aligned),
                     "unaligned": [s for s, t in kept.items() if t is None],
                     "margins": (x0, w - x1, top, bottom), "gains": gains}
        return self.zone

    def mark_zone_dirty(self):
        self.zone_dirty = True
        if self.zone_action.isChecked():
            self.redisplay()

    def rotation_stats(self):
        """Amplitude, vitesse et filé dans les coins pour la série."""
        trs = {s: t for s, t in self.transforms.items() if t}
        if len(trs) < 2:
            return None
        angles = [t["angle"] for t in trs.values()]
        st = {"span": max(angles) - min(angles), "n": len(trs),
              "missing": sum(1 for t in self.transforms.values() if not t)}
        rates = {s: r for s, r in self.rot_rates.items() if s in trs}
        if rates:
            fast = max(rates, key=lambda s: abs(rates[s]))
            st["rate_med"] = float(np.median(np.abs(list(rates.values()))))
            st["rate_max"] = abs(rates[fast])
            it = self.find_item(fast)
            st["fast_date"] = ((it.data(0, ROLE_META) or {}).get("date")
                               if it else None)
            st["fast_src"] = fast
            m = self.measures.get(self.ref) or {}
            w, h = m.get("shape", (0, 0))
            halfdiag = 0.5 * float(np.hypot(w, h))
            exps = _vals([(self.find_item(s).data(0, ROLE_META) or {})
                          for s in trs if self.find_item(s)], "exptime")
            exp = float(np.median(exps)) if exps else None
            fw = _median([(self.measures.get(s) or {}).get("fwhm")
                          for s in trs])
            st["exptime"], st["fwhm"], st["halfdiag"] = exp, fw, halfdiag
            if exp:
                rad_s = np.radians(st["rate_max"]) / 60.0
                st["trail"] = rad_s * exp * halfdiag
                st["trail_med"] = np.radians(st["rate_med"]) / 60.0 * exp \
                    * halfdiag
                if fw and rad_s > 0:
                    st["t_max"] = 0.5 * fw / (rad_s * halfdiag)
        return st

    def geometry_text(self, short=False):
        """Résumé de la rotation de champ et de la zone utile."""
        st = self.rotation_stats()
        if not st:
            return []
        lines = []
        if self.field_rotates():
            lines.append(f"Rotation de champ : {fr(st['span'], 1)}° sur la "
                         f"série" + (f", jusqu'à {fr(st['rate_max'] * 60, 1)}"
                                     f"°/h" if "rate_max" in st else ""))
            if "trail" in st and not short:
                lines.append(f"  filé dans les coins pendant une pose : "
                             f"{fr(st['trail'], 1)} px au pire "
                             f"(FWHM {fr(st['fwhm'], 1)} px)")
        if st["missing"] and not short:
            lines.append(f"  {st['missing']} image(s) non alignée(s)")
        z = self.compute_zone()
        if z and z["rect"]:
            x0, y0, x1, y1 = z["rect"]
            part = (x1 - x0) * (y1 - y0) / (z["w"] * z["h"])
            if part < 0.995 or lines:
                lines.append(f"Zone utile après empilement : "
                             f"{int(x1 - x0)}×{int(y1 - y0)} px "
                             f"({pct(part)} du champ)")
        return lines

    def show_geometry_report(self):
        if not self.transforms:
            QMessageBox.information(
                self, APP_NAME,
                "Lancez d'abord l'analyse (Ctrl+R) : la rotation se mesure "
                "sur les étoiles des brutes.")
            return
        st = self.rotation_stats() or {}
        z = self.compute_zone()
        out = [f"Image de référence : {self.seq_label(self.ref)}"
               + (" (choisie à la main)" if self.ref == self.ref_manual
                  else ""), ""]
        alt = any((it.data(0, ROLE_META) or {}).get("eqmode") == 0
                  for it in self.all_items())
        out.append("ROTATION DE CHAMP")
        if alt:
            out.append("Monture alt-azimutale (EQMODE = 0) : le champ tourne "
                       "autour de l'axe optique pendant la séance.")
        if st:
            out.append(f"• Amplitude sur la série : {fr(st['span'], 2)}° "
                       f"({st['n']} images alignées)")
            if "rate_max" in st:
                when = (f" vers {st['fast_date']:%H:%M}"
                        if st.get("fast_date") else "")
                out.append(f"• Vitesse : {fr(st['rate_med'] * 60, 1)}°/h en "
                           f"médiane, {fr(st['rate_max'] * 60, 1)}°/h au "
                           f"maximum{when}")
            if "trail" in st:
                out.append(f"• Filé dans les coins pendant une pose de "
                           f"{fr(st['exptime'], 0)} s : "
                           f"{fr(st['trail_med'], 1)} px en médiane, "
                           f"{fr(st['trail'], 1)} px au pire, pour une FWHM "
                           f"de {fr(st['fwhm'], 2)} px")
                if st["trail"] > 0.5 * st["fwhm"]:
                    out.append("  ⚠ les étoiles des coins sont allongées "
                               "par la rotation pendant la pose")
                if st.get("t_max"):
                    out.append(f"• Pose maximale conseillée au moment le plus "
                               f"rapide : {fr(st['t_max'], 0)} s (filé "
                               f"inférieur à une demi-FWHM)")
            if st["missing"]:
                out.append(f"• {st['missing']} image(s) n'ont pas pu être "
                           "alignées (trop peu d'étoiles, nuages)")
        else:
            out.append("Pas assez d'images alignées pour mesurer la rotation.")
        out += ["", "ZONE UTILE APRÈS EMPILEMENT (images gardées)"]
        if z and z["rect"]:
            w, h = z["w"], z["h"]
            x0, y0, x1, y1 = z["rect"]
            l, r, t, b = z["margins"]
            out.append(f"• Zone couverte par toutes les images : "
                       f"{pct(z['frac'])} du champ")
            out.append(f"• Plus grand rectangle : {int(x1 - x0)}×"
                       f"{int(y1 - y0)} px sur {w}×{h} "
                       f"({pct((x1 - x0) * (y1 - y0) / (w * h))})")
            out.append(f"• À rogner : {int(l)} px à gauche, {int(r)} à "
                       f"droite, {int(t)} en haut, {int(b)} en bas")
            if z["gains"]:
                out.append("• Images qui réduisent le plus la zone :")
                for s, g in z["gains"][:5]:
                    out.append(f"    {src_name(s)} : +{pct(g)} de surface "
                               f"si on la rejette")
            out.append("La touche Z affiche la zone sur l'image.")
        else:
            out.append("Les images gardées n'ont pas de zone commune : "
                       "rejetez celles qui sont trop décalées.")
        dlg = QDialog(self)
        dlg.setWindowTitle("Rotation de champ et zone utile")
        lay = QVBoxLayout(dlg)
        txt = QPlainTextEdit("\n".join(out))
        txt.setReadOnly(True)
        txt.setMinimumSize(620, 380)
        lay.addWidget(txt)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        box.rejected.connect(dlg.reject)
        lay.addWidget(box)
        dlg.exec()

    def zone_overlay(self, qimg, src):
        """Assombrit ce qui sera rogné et trace la zone utile."""
        z = self.compute_zone()
        tr = self.transforms.get(src)
        if not z or tr is None or len(z["poly"]) < 3:
            return qimg
        w, h = z["w"], z["h"]
        dw, dh = qimg.width(), qimg.height()
        sx, sy = dw / float(w), dh / float(h)
        mir = self.mirrored()

        def to_disp(pts):
            # repère de la référence -> repère de l'image affichée
            pts = _rot(np.asarray(pts, float) - [tr["dx"], tr["dy"]],
                       -tr["angle"])
            return QPolygonF([QPointF(x * sx, (h - y) * sy if mir else y * sy)
                              for x, y in pts])

        qimg = qimg.convertToFormat(QImage.Format.Format_RGB32)
        p = QPainter(qimg)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        poly = to_disp(z["poly"])
        outside = QPainterPath()
        outside.addRect(QRectF(0, 0, dw, dh))
        inner = QPainterPath()
        inner.addPolygon(poly)
        p.fillPath(outside.subtracted(inner), QColor(0, 0, 0, 140))
        pen = QPen(QColor(255, 200, 80), max(1.0, dw / 900.0))
        p.setPen(pen)
        p.setBrush(Qt.BrushStyle.NoBrush)
        p.drawPolygon(poly)
        if z["rect"]:
            x0, y0, x1, y1 = z["rect"]
            pen = QPen(QColor(90, 220, 120), max(1.5, dw / 600.0))
            pen.setStyle(Qt.PenStyle.DashLine)
            p.setPen(pen)
            p.drawPolygon(to_disp([[x0, y0], [x1, y0], [x1, y1], [x0, y1]]))
        p.end()
        return qimg

    # --- choix de la référence -------------------------------------------------

    def set_reference(self, src=None):
        if src is None:
            src = self.current_src
        it = self.find_item(src) if src is not None else None
        if it is None or self.item_type(it) != "light":
            QMessageBox.information(self, APP_NAME,
                                    "Choisissez une brute dans la liste.")
            return
        if src not in self.scores:
            QMessageBox.information(
                self, APP_NAME, "Cette image n'a pas été mesurée : lancez "
                "l'analyse (Ctrl+R) avant de la choisir comme référence.")
            return
        self.ref_manual = src
        self.reference_changed()
        self.statusBar().showMessage(
            f"Nouvelle image de référence : {self.seq_label(src)}", 6000)

    def first_as_reference(self):
        """Référence = la première brute prise, comme le Dwarf 3."""
        lights = [it.data(0, ROLE_SRC) for it in self.working_items()
                  if self.item_type(it) == "light"]
        scored = [s for s in self.light_order(lights) if s in self.scores]
        if not scored:
            QMessageBox.information(
                self, APP_NAME, "Lancez d'abord l'analyse (Ctrl+R) : la "
                "référence doit être une brute mesurée.")
            return
        first = scored[0]
        self.set_reference(first)
        if self.seq_number(first) != 1:
            self.statusBar().showMessage(
                f"La première image n'a pas pu être mesurée : référence sur "
                f"{self.seq_label(first)}", 8000)
        self.goto_reference()

    def reset_reference(self):
        self.ref_manual = None
        self.reference_changed()
        self.statusBar().showMessage(
            "Image de référence : retour au meilleur score", 6000)

    def on_flip(self, _checked=False):
        """Le sens des angles et des marges suit l'orientation affichée."""
        self.zone_dirty = True
        if self.transforms:
            self.reference_changed()

    def reference_changed(self):
        self.ref = self.reference_src()
        self.update_geometry()
        sorting = self.list.isSortingEnabled()
        self.list.setSortingEnabled(False)
        for it in self.all_items():
            self.update_item(it)
        self.list.setSortingEnabled(sorting)
        self.refresh_graph()
        self.redisplay()

    def list_menu(self, pos):
        it = self.list.itemAt(pos)
        if it is None:
            return
        menu = QMenu(self)

        def add(text, slot):
            act = QAction(text, menu)
            act.triggered.connect(lambda checked=False: slot())
            menu.addAction(act)
            return act
        rej = it.data(0, ROLE_REJ)
        add("Garder" if rej else "Rejeter", self.toggle_reject)
        if self.item_type(it) == "light":
            menu.addSeparator()
            src = it.data(0, ROLE_SRC)
            a = add("Définir comme image de référence",
                    lambda: self.set_reference(src))
            a.setEnabled(src in self.scores and src != self.ref)
            if self.ref_manual is not None:
                add("Revenir à la référence automatique", self.reset_reference)
        menu.exec(self.list.viewport().mapToGlobal(pos))
        menu.deleteLater()

    # --- contrôle des darks ------------------------------------------------------

    def dark_tolerance(self):
        try:
            return float(settings().value("darks/temp_tol", 2.0))
        except (TypeError, ValueError):
            return 2.0

    def show_dark_control(self):
        items = list(self.working_items())
        darks = [(it.data(0, ROLE_SRC), it.data(0, ROLE_META) or {})
                 for it in items if self.item_type(it) == "dark"]
        lights = [(it.data(0, ROLE_SRC), it.data(0, ROLE_META) or {})
                  for it in items if self.item_type(it) == "light"
                  and not it.data(0, ROLE_REJ)]
        if not darks:
            QMessageBox.information(
                self, "Contrôle des darks",
                "Aucun dark dans la liste.\nAjoutez le dossier des darks "
                "(par exemple DWARF_DARK pour le Dwarf 3) : leur type est "
                "reconnu d'après l'en-tête ou le nom du dossier.")
            return
        # mesure de chaque dark (médiane, bruit) pour repérer les intrus
        stats = self._dark_stats
        todo = [s for s, _ in darks if s not in stats]
        if todo:
            prog = QProgressDialog("Mesure des darks…", "Arrêter", 0,
                                   len(todo), self)
            prog.setWindowModality(Qt.WindowModality.WindowModal)
            prog.setMinimumDuration(300)
            for k, s in enumerate(todo):
                prog.setValue(k)
                QApplication.processEvents()
                if prog.wasCanceled():
                    break
                try:
                    stats[s] = dark_stats(read_source(s)[0])
                except Exception:   # noqa: BLE001
                    pass
            prog.close()
        self._dark_stats = stats

        dlg = QDialog(self)
        dlg.setWindowTitle("Contrôle des darks")
        dlg.resize(900, 600)
        lay = QVBoxLayout(dlg)
        row = QHBoxLayout()
        row.addWidget(QLabel("Écart de température toléré :"))
        tol_spin = QDoubleSpinBox()
        tol_spin.setRange(0.5, 10.0)
        tol_spin.setSingleStep(0.5)
        tol_spin.setDecimals(1)
        tol_spin.setSuffix(" °C")
        tol_spin.setValue(self.dark_tolerance())
        row.addWidget(tol_spin)
        row.addStretch(1)
        lay.addLayout(row)
        lay.addWidget(QLabel("<b>Brutes gardées et darks compatibles</b>"))
        gtab = QTableWidget()
        gtab.setColumnCount(7)
        gtab.setHorizontalHeaderLabels(
            ["Pose", "Gain", "Binning", "Brutes (temp.)", "Darks (temp.)",
             "Couverture", "Verdict"])
        lay.addWidget(gtab, 1)
        lay.addWidget(QLabel("<b>Darks</b>"))
        dtab = QTableWidget()
        dtab.setColumnCount(8)
        dtab.setHorizontalHeaderLabels(
            ["Fichier", "Pose", "Gain", "Binning", "Temp.", "Médiane",
             "Bruit", "Verdict"])
        lay.addWidget(dtab, 2)
        advice = QLabel()
        advice.setWordWrap(True)
        lay.addWidget(advice)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        reject_btn = box.addButton("Rejeter les darks non conformes",
                                   QDialogButtonBox.ButtonRole.ActionRole)
        box.rejected.connect(dlg.reject)
        lay.addWidget(box)
        colors = {"ok": QColor("#3c9d5d"), "warn": QColor("#d08a20"),
                  "bad": QColor("#e05555"), "info": None}
        state = {}

        def cell(tab, r, c, text, level=None, right=False):
            itm = QTableWidgetItem(text)
            itm.setFlags(itm.flags() & ~Qt.ItemFlag.ItemIsEditable)
            if right:
                set_align(itm, None, ALIGN_RIGHT)
            if level and colors.get(level) is not None:
                itm.setForeground(colors[level])
            tab.setItem(r, c, itm)

        def rng(t):
            if not t:
                return "?"
            return (f"{fr(t[0], 1)} °C" if t[1] - t[0] < 0.05 else
                    f"{fr(t[0], 1)} à {fr(t[1], 1)} °C")

        def fill():
            tol = tol_spin.value()
            groups, verdicts, tips = dark_control(lights, darks, tol, stats)
            state["verdicts"] = verdicts
            gtab.setRowCount(len(groups))
            for r, g in enumerate(groups):
                cell(gtab, r, 0, f"{_fs(g['exptime'])} s", right=True)
                cell(gtab, r, 1, fr(g["gain"], 0), right=True)
                cell(gtab, r, 2, g["binning"] or "?")
                cell(gtab, r, 3, f"{g['n']}  ({rng(g['temps'])})")
                cell(gtab, r, 4, f"{g['darks']}  ({rng(g['dark_temps'])})"
                     if g["darks"] else "0")
                cell(gtab, r, 5, "?" if g["cover"] is None
                     else f"{pct(g['cover'])}", right=True)
                cell(gtab, r, 6, g["verdict"][1], g["verdict"][0])
            dtab.setRowCount(len(darks))
            for r, (s, m) in enumerate(darks):
                med, noise = stats.get(s, (None, None))
                lvl, txt = verdicts[s]
                cell(dtab, r, 0, src_name(s))
                cell(dtab, r, 1, f"{_fs(m.get('exptime'))} s"
                     if m.get("exptime") is not None else "?", right=True)
                cell(dtab, r, 2, fr(m.get("gain"), 0)
                     if m.get("gain") is not None else "?", right=True)
                cell(dtab, r, 3, m.get("binning") or "?")
                cell(dtab, r, 4, f"{fr(m['temp'], 1)} °C"
                     if m.get("temp") is not None else "?", right=True)
                cell(dtab, r, 5, "" if med is None else f"{med:.0f}",
                     right=True)
                cell(dtab, r, 6, "" if noise is None else fr(noise, 1),
                     right=True)
                cell(dtab, r, 7, txt, lvl)
            for tab in (gtab, dtab):
                tab.resizeColumnsToContents()
                tab.horizontalHeader().setStretchLastSection(True)
            bad = sum(1 for v in verdicts.values() if v[0] == "bad")
            ok = sum(1 for v in verdicts.values() if v[0] == "ok")
            head = f"{ok} dark(s) conforme(s), {bad} non conforme(s). "
            advice.setText(head + " ".join(tips) if tips else
                           head + "Les darks couvrent toutes les brutes.")
            reject_btn.setEnabled(bad > 0)

        def on_tol(v):
            settings().setValue("darks/temp_tol", float(v))
            fill()

        def reject_bad():
            n = 0
            for s, (lvl, txt) in state["verdicts"].items():
                it = self.find_item(s)
                if lvl == "bad" and it is not None and \
                        not it.data(0, ROLE_REJ):
                    it.setData(0, ROLE_REASONS, [f"dark : {txt}"])
                    self.set_rejected(it, True, manual=True)
                    n += 1
            self.update_count()
            self.statusBar().showMessage(f"{n} dark(s) rejeté(s)", 6000)
            reject_btn.setEnabled(False)

        tol_spin.valueChanged.connect(on_tol)
        reject_btn.clicked.connect(reject_bad)
        fill()
        dlg.exec()

    # --- bilan de la séance ------------------------------------------------------

    def session_rows(self):
        """Une ligne par brute de la série en cours, avec ses mesures."""
        rows = []
        for it in self.working_items():
            if self.item_type(it) != "light":
                continue
            src = it.data(0, ROLE_SRC)
            meta = it.data(0, ROLE_META) or {}
            m = self.measures.get(src) or {}
            pos = self.sky_position(meta)
            rows.append({
                "src": src, "name": it.text(COL_NAME), "date": meta.get("date"),
                "exp": meta.get("exptime"), "temp": meta.get("temp"),
                "alt": pos[0] if pos else None, "az": pos[1] if pos else None,
                "lat": pos[2] if pos else None, "fwhm": m.get("fwhm"),
                "bg": m.get("bg"), "trail": m.get("trail"),
                "measured": bool(m), "kept": not it.data(0, ROLE_REJ),
                "eqmode": meta.get("eqmode")})
        return rows

    def cost_text(self, rows=None):
        rows = [r for r in (rows or self.session_rows()) if r["measured"]]
        if not rows:
            return ""
        c = rejection_cost(rows)
        if c["kept"] == c["n"]:
            return ""
        txt = (f"Tri : {c['n'] - c['kept']} image(s) écartée(s), "
               f"{pct(c['time_lost'])} du temps de pose")
        if c["exp_total"]:
            txt += f" ({hm(c['exp_total'] - c['exp_kept'])})"
        txt += f", soit environ {pct(c['snr_loss'])} de signal/bruit en moins"
        if "fwhm_gain" in c and c["fwhm_gain"] > 0.002:
            txt += (f" ; FWHM médiane {fr(c['fwhm_all'], 2)} → "
                    f"{fr(c['fwhm_kept'], 2)} px ({pct(c['fwhm_gain'])} plus "
                    f"fin)")
        return txt + "."

    def session_report(self):
        rows = self.session_rows()
        meas = [r for r in rows if r["measured"]]
        out = []
        if self.active_series is not None:
            out += [f"Série : {self.series_label(self.active_series)}", ""]
        kept = [r for r in rows if r["kept"]]
        exp_k = sum(r["exp"] or 0 for r in kept)
        exp_t = sum(r["exp"] or 0 for r in rows)
        out.append(f"{len(rows)} brute(s), {len(kept)} gardée(s)"
                   + (f" : {hm(exp_k)} de pose sur {hm(exp_t)}"
                      if exp_t else ""))
        # coût du tri
        out += ["", "CE QUE COÛTE LE TRI"]
        if meas:
            c = rejection_cost(meas)
            if c["kept"] == c["n"]:
                out.append("• Aucune image écartée.")
            else:
                out.append(f"• Temps de pose perdu : {pct(c['time_lost'])}"
                           + (f" ({hm(c['exp_total'] - c['exp_kept'])})"
                              if c["exp_total"] else ""))
                out.append(f"• Rapport signal/bruit : environ "
                           f"{pct(c['snr_loss'])} de moins qu'avec toutes "
                           f"les images (il varie comme la racine du temps "
                           f"de pose)")
                if "fwhm_gain" in c:
                    out.append(f"• FWHM médiane : {fr(c['fwhm_all'], 2)} px "
                               f"avec toutes les images, "
                               f"{fr(c['fwhm_kept'], 2)} px avec les "
                               f"gardées ({pct(c['fwhm_gain'], sign=True)} de finesse)")
                out.append("  Écarter une image vaut la peine quand elle "
                           "dégrade la finesse plus qu'elle n'apporte de "
                           "signal.")
        else:
            out.append("• Lancez l'analyse (Ctrl+R).")
        # nuits
        nights = nights_summary(rows)
        if nights and nights[0]["night"] is not None:
            out += ["", "NUITS" if len(nights) > 1 else "LA NUIT"]
            for n in nights:
                line = f"• Nuit du {n['night']:%d/%m/%Y}"
                if n["span"]:
                    line += (f", {n['span'][0]:%H:%M} – "
                             f"{n['span'][1]:%H:%M}")
                line += (f" : {n['kept']}/{n['n']} gardées, "
                         f"{hm(n['exp_kept'])} de pose")
                out.append(line)
                det = []
                if n["fwhm"]:
                    det.append(f"FWHM {fr(n['fwhm'], 2)} px")
                if n["bg"] is not None:
                    det.append(f"fond {n['bg']:.0f}")
                if n["temps"]:
                    det.append(f"capteur {fr(n['temps'][0], 1)} à "
                               f"{fr(n['temps'][1], 1)} °C")
                if n["alts"]:
                    det.append(f"hauteur {n['alts'][0]:.0f}° à "
                               f"{n['alts'][1]:.0f}°")
                if n["trails"]:
                    det.append(f"{n['trails']} traînée(s)")
                if det:
                    out.append("    " + ", ".join(det))
            if len(nights) > 1:
                fw = [n["fwhm"] for n in nights if n["fwhm"]]
                best = min((n for n in nights if n["fwhm"]),
                           key=lambda n: n["fwhm"], default=None)
                if best and max(fw) > 1.03 * min(fw):
                    out.append(f"  Meilleure nuit pour la finesse : "
                               f"{best['night']:%d/%m}. L'export réunit "
                               f"toutes les nuits gardées dans un seul "
                               f"empilement.")
        # mise au point et température
        out += ["", "MISE AU POINT ET TEMPÉRATURE"]
        fd = focus_drift(rows)
        if fd is None:
            out.append("• Pas assez de brutes mesurées avec une température "
                       "(il en faut 10).")
        elif not fd["enough"]:
            out.append(f"• Le capteur n'a varié que de {fr(fd['range'], 1)} °C"
                       " : pas de dérive mesurable.")
        else:
            out.append(f"• Capteur de {fr(fd['t_min'], 1)} à "
                       f"{fr(fd['t_max'], 1)} °C sur {fd['n']} images.")
            if fd["significant"]:
                sens = "baisse" if fd["slope"] < 0 else "hausse"
                out.append(f"• La FWHM augmente d'environ "
                           f"{fr(abs(fd['slope']) * 100, 1)} % par degré de "
                           f"{sens} (corrélation {fr(fd['r'], 2)}"
                           + (", hauteur de l'objet prise en compte"
                              if fd["with_alt"] else "") + ").")
                if "refocus_every" in fd:
                    out.append(f"• Conseil : refaites la mise au point "
                               f"tous les {fr(fd['refocus_every'], 1)} °C "
                               f"environ (5 % de FWHM perdus au-delà).")
                else:
                    out.append("• La FWHM se dégrade quand le capteur se "
                               "réchauffe : vérifiez la mise au point en "
                               "début de séance.")
            else:
                out.append(f"• Pas de lien net entre FWHM et température "
                           f"(corrélation {fr(fd['r'], 2)}) : la mise au "
                           f"point a tenu.")
        # hauteur et rotation
        out += ["", "HAUTEUR DE L'OBJET"]
        with_alt = [r for r in rows if r["alt"] is not None]
        if not with_alt:
            if not any(self.site(it.data(0, ROLE_META))
                       for it in self.working_items()):
                out.append("• Lieu d'observation inconnu : indiquez-le dans "
                           "Analyse ▸ Lieu d'observation pour calculer la "
                           "hauteur et la rotation attendue.")
            else:
                out.append("• Les en-têtes ne donnent pas la position de "
                           "l'objet (RA, DEC).")
        else:
            alts = [r["alt"] for r in with_alt]
            out.append(f"• De {min(alts):.0f}° à {max(alts):.0f}° au-dessus "
                       f"de l'horizon.")
            low = [r for r in with_alt if r["alt"] < 30]
            if low:
                out.append(f"• {len(low)} image(s) sous 30° : l'atmosphère "
                           f"y épaissit les étoiles et monte le fond.")
            alt_az_mount = any(r["eqmode"] == 0 for r in rows) or \
                self.field_rotates()
            if alt_az_mount:
                lat = with_alt[0]["lat"]
                theo = {r["src"]: rotation_rate_theory(lat, r["alt"], r["az"])
                        for r in with_alt}
                pairs = [(abs(self.rot_rates[s] * 60), abs(v))
                         for s, v in theo.items()
                         if v is not None and s in self.rot_rates
                         and abs(v) > 2]
                if len(pairs) >= 5:
                    ratio = float(np.median([a / b for a, b in pairs]))
                    out.append(f"• Rotation mesurée / rotation attendue : "
                               f"{fr(ratio, 2)}"
                               + (" (cohérent)" if 0.8 < ratio < 1.25 else
                                  " : vérifiez le lieu d'observation"))
                st = self.rotation_stats() or {}
                win = slow_exposure_windows(
                    with_alt, lat, st.get("fwhm"), st.get("halfdiag"),
                    st.get("exptime"))
                for a, b, rate in win:
                    out.append(f"• De {a:%H:%M} à {b:%H:%M}, la rotation "
                               f"(jusqu'à {fr(rate, 0)}°/h) allonge les "
                               f"étoiles des coins pendant les poses de "
                               f"{_fs(st.get('exptime'))} s.")
                if st and not win and st.get("exptime"):
                    out.append(f"• La rotation reste assez lente pour des "
                               f"poses de {_fs(st['exptime'])} s.")
        # traînées
        out += ["", "TRAÎNÉES (satellites, avions)"]
        tr = [r for r in meas if r["trail"]]
        if not meas:
            out.append("• Lancez l'analyse (Ctrl+R).")
        elif not tr:
            out.append("• Aucune traînée repérée.")
        else:
            out.append(f"• {len(tr)} image(s) sur {len(meas)} : "
                       + ", ".join(r["name"] for r in tr[:8])
                       + (" …" if len(tr) > 8 else ""))
            out.append("  La réjection des pixels à l'empilement (sigma "
                       "clipping) efface en général les traînées : inutile "
                       "de rejeter ces images si elles sont nombreuses.")
        return "\n".join(out)

    def journal_rows(self):
        rows = []
        for it in self.all_items():
            if self.item_type(it) != "light":
                continue
            src = it.data(0, ROLE_SRC)
            meta = it.data(0, ROLE_META) or {}
            m = self.measures.get(src) or {}
            rows.append({"object": target_name(meta, src[0]),
                         "date": meta.get("date"),
                         "camera": meta.get("camera") or meta.get("instrument"),
                         "filter": meta.get("filter"),
                         "exptime": meta.get("exptime"), "gain": meta.get("gain"),
                         "focal": meta.get("focal"), "fwhm": m.get("fwhm"),
                         "kept": not it.data(0, ROLE_REJ)})
        return rows

    def update_journal(self, quiet=False):
        """Écrit le bilan de chaque cible, nuit et série dans le journal
        lu par AstroPlan."""
        entries = journal_entries(self.journal_rows())
        if not entries:
            if not quiet:
                QMessageBox.information(
                    self, APP_NAME, "Aucune brute datée dans la liste : le "
                    "journal a besoin de la date de prise de vue (DATE-OBS).")
            return None
        path = journal_path()
        try:
            merge_journal(path, entries)
        except OSError as e:
            if not quiet:
                QMessageBox.warning(self, APP_NAME,
                                    f"Journal non enregistré :\n{e}")
            return None
        sending = self.start_journal_upload(path)
        if not quiet:
            lines = [f"Journal AstroPlan mis à jour : {len(entries)} "
                     f"séance(s).", ""]
            for e in entries[:8]:
                lines.append(f"  {e['object']} · nuit du {e['night']} · "
                             f"{e['kept']}/{e['n']} gardées · "
                             f"{hm(e['exp_kept'])}")
            if sending:
                lines += ["", f"Fichier : {path}",
                          "Envoi au serveur en cours : le résultat s'affichera "
                          "dans la barre d'état."]
            else:
                lines += ["", f"Fichier : {path}",
                          "Importez-le dans AstroPlan (onglet Journal), ou "
                          "réglez l'envoi automatique (Analyse ▸ Envoi "
                          "automatique du journal au serveur)."]
            QMessageBox.information(self, APP_NAME, "\n".join(lines))
        return path

    # -- publication sur le site
    def publish_dialog(self, image=None, solve=None, prise_le=None):
        rows = self.journal_rows()
        current = journal_entries(rows)
        targets = [r["object"] for r in rows if r.get("object")]
        target = max(set(targets), key=targets.count) if targets else ""
        if image:                                     # empilement d'une vidéo : pas la cible des brutes
            target = ""
        dlg = PublishDialog(self, target, read_journal() + current, bool(self.find_solver()))
        if image:
            dlg.image.setText(image)
        if solve is not None:
            dlg.solve.setChecked(solve)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        base, tok = dlg.site()
        data = dlg.payload()
        if prise_le and "version_de" not in data:      # heure de la vidéo : terminateur juste pour les noms lunaires
            data["prise_le"] = prise_le.astimezone(timezone.utc).isoformat(timespec="seconds")
        msg = self.publish(base, tok, dlg.image.text().strip(), data,
                           dlg.solve.isChecked(), dlg.catalogue, dlg.fov.value() or None,
                           dlg.solve_image.text().strip() or None,
                           dlg.send_fits.isEnabled() and dlg.send_fits.isChecked())
        extras = dlg.extra_versions()
        if msg and msg[0] and extras:
            ok, text, body = msg
            slug = data.get("version_de") or body.get("slug")
            choice = dlg.main_choice.currentIndex()        # 0 : l'image finale ; k : la k-ième version
            lines = [text]
            for k, v in enumerate(extras, 1):
                r = self.publish_version(base, tok, slug, v, principale=(choice == k), main_src=dlg.image.text().strip(),
                                         instruments=data.get("instruments") or [], catalogue=dlg.catalogue,
                                         label=f"{k}/{len(extras)}")
                lines.append(r)
            msg = (ok, "\n".join(lines), body)
        if msg:
            self.show_publish_result(*msg)

    def publish_version(self, base, token, slug, v, principale, main_src, instruments, catalogue, label=""):
        """Envoie une autre version d'une photo ; renvoie une ligne de bilan."""
        folder = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"), APP_ID, "publier")
        os.makedirs(folder, exist_ok=True)
        img = QImage(v["path"])
        if img.isNull():
            return f"• {v['nom']} : image illisible, non envoyée."
        if v["path"].lower().endswith((".jpg", ".jpeg")) and max(img.width(), img.height()) <= SITE_COTE_MAX:
            with open(v["path"], "rb") as f:
                jpeg = f.read()
        else:
            small = img
            if max(img.width(), img.height()) > SITE_COTE_MAX:
                small = img.scaled(SITE_COTE_MAX, SITE_COTE_MAX, Qt.AspectRatioMode.KeepAspectRatio,
                                   Qt.TransformationMode.SmoothTransformation)
            out = os.path.join(folder, "version.jpg")
            if not small.convertToFormat(QImage.Format.Format_RGB888).save(out, "JPG", 92):
                return f"• {v['nom']} : conversion en JPEG impossible."
            with open(out, "rb") as f:
                jpeg = f.read()
        data = {"version_de": slug, "version_nom": v["nom"], "version_palette": v["palette"],
                "version_note_fr": v["note"], "principale": principale}
        note = ""
        main = QImage(main_src)
        if not main.isNull() and abs(img.width() / img.height() - main.width() / main.height()) > 0.01:
            # cadrage différent de l'image finale : cette version a besoin de sa propre solution
            solver = self.find_solver()
            wcs = None
            if solver:
                s2 = img if max(img.width(), img.height()) <= 2400 else img.scaled(
                    2400, 2400, Qt.AspectRatioMode.KeepAspectRatio, Qt.TransformationMode.SmoothTransformation)
                gray = qimage_gray(s2)
                path = os.path.join(folder, "solve_version.fit")
                fits.PrimaryHDU(data=np.ascontiguousarray(gray)).writeto(path, overwrite=True)
                hints = {"ra": (catalogue or {}).get("ra"), "dec": (catalogue or {}).get("dec"), "scale": None, "fov_h": None}
                for f in fov_candidates(instruments, img.height(), gray.shape) + [None]:
                    hints["fov_h"] = f
                    wcs, _out = self._run_solver(solver, path, hints, folder)
                    if wcs:
                        data["wcs"] = wcs_payload(wcs, gray.shape)
                        break
            note = " (cadrage différent : résolue à part)" if wcs else " (cadrage différent et non résolue : grille absente)"
        result = {}
        th = threading.Thread(target=lambda: result.update(r=site_request(
            base, token, "/api/photos/", fields={"donnees": json.dumps(data, ensure_ascii=False)},
            files={"image": ("version.jpg", jpeg, "image/jpeg")}, timeout=900)), daemon=True)
        th.start()
        prog = QProgressDialog(f"Envoi de la version {v['nom']} {label}…", "", 0, 0, self)
        prog.setCancelButton(None)
        prog.setWindowModality(Qt.WindowModality.WindowModal)
        prog.setMinimumDuration(0)
        while th.is_alive():
            QApplication.processEvents()
            time.sleep(0.05)
        prog.close()
        code, body = result.get("r", (0, {"erreur": "pas de réponse"}))
        if code in (200, 201):
            return f"• Version « {v['nom']} » ajoutée{' et mise en avant' if principale else ''}{note}."
        return f"• Version « {v['nom']} » : {site_error(code, body)}"

    def publish(self, base, token, src, data, solve, catalogue, fov=None, solve_src=None, send_fits=False):
        """Prépare l'image, la résout, l'envoie. Renvoie (ok, texte, réponse)."""
        folder = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"),
                              APP_ID, "publier")
        os.makedirs(folder, exist_ok=True)
        img = QImage(src)
        if img.isNull():
            return False, ("Image illisible. Pour un TIFF 16 bits, exportez d'abord un JPEG "
                           "depuis votre logiciel de traitement."), None
        src_height = img.height()                         # avant toute réduction pour l'envoi
        full = img
        big = max(img.width(), img.height())
        if src.lower().endswith((".jpg", ".jpeg")) and big <= SITE_COTE_MAX:
            with open(src, "rb") as f:                   # JPEG déjà prêt : envoyé tel quel
                jpeg = f.read()
        else:
            if big > SITE_COTE_MAX:
                img = img.scaled(SITE_COTE_MAX, SITE_COTE_MAX, Qt.AspectRatioMode.KeepAspectRatio,
                                 Qt.TransformationMode.SmoothTransformation)
            out = os.path.join(folder, "image.jpg")
            if not img.convertToFormat(QImage.Format.Format_RGB888).save(out, "JPG", 92):
                return False, "Conversion en JPEG impossible.", None
            with open(out, "rb") as f:
                jpeg = f.read()
            img = QImage(out)
        note = ""
        original = None
        is_fits = bool(solve_src) and solve_src.lower().endswith(FITS_EXT)
        if solve or (is_fits and send_fits):
            if is_fits and send_fits:
                try:
                    with open(solve_src, "rb") as f:
                        original = (os.path.basename(solve_src), f.read(), "application/fits")
                except OSError as e:
                    return False, f"FITS illisible : {e}", None
        if solve:
            solver = self.find_solver()
            hints = {"ra": None, "dec": None, "scale": None, "fov_h": None}
            if catalogue and catalogue.get("ra") is not None:
                hints["ra"], hints["dec"] = catalogue["ra"], catalogue["dec"]
            path = os.path.join(folder, "solve.fit")
            for old in os.listdir(folder):
                if old.startswith("solve"):
                    try:
                        os.remove(os.path.join(folder, old))
                    except OSError:
                        pass
            if is_fits:
                # empilement : résolu entier, puis l'image finale y est replacée par ses étoiles
                try:
                    sdata, sheader, _bp = read_fits(solve_src)
                except Exception as e:  # noqa: BLE001
                    return False, f"FITS illisible : {e}", None
                mono = sdata.mean(axis=2) if sdata.ndim == 3 else sdata
                hdr = fits.Header()
                for k in ("OBJECT", "DATE-OBS", "RA", "DEC", "OBJCTRA", "OBJCTDEC"):
                    if k in sheader:
                        hdr[k] = sheader[k]
                fits.PrimaryHDU(data=np.ascontiguousarray(mono, dtype=np.float32), header=hdr).writeto(path, overwrite=True)
                h = solve_hints(sheader, 1, mono.shape)
                for k in ("ra", "dec"):
                    if h.get(k) is not None:
                        hints[k] = h[k]
                candidates = [fov] if fov else []
                for f in (h.get("fov_h"), rig_fov(data.get("instruments") or [], mono.shape)):
                    if f and all(abs(f - g) / g > 0.08 for g in candidates):
                        candidates.append(float(f))
                solved_shape = mono.shape
            else:
                small = img
                if solve_src:                             # version sans réduction d'étoiles, même cadrage
                    other = QImage(solve_src)
                    if other.isNull():
                        return False, "L'image pour la résolution est illisible.", None
                    if abs(other.width() / other.height() - img.width() / img.height()) > 0.01:
                        return False, (f"L'image pour la résolution ({other.width()} × {other.height()}) n'a pas "
                                       f"le même cadrage que l'image finale : la grille serait décalée."), None
                    small = other
                if max(small.width(), small.height()) > 2400:     # plus rapide, et assez précis pour le site
                    small = small.scaled(2400, 2400, Qt.AspectRatioMode.KeepAspectRatio,
                                         Qt.TransformationMode.SmoothTransformation)
                gray = qimage_gray(small)
                fits.PrimaryHDU(data=np.ascontiguousarray(gray)).writeto(path, overwrite=True)
                # champ saisi, sinon calculé : image recadrée à l'échelle des brutes, entière, ou drizzle ×2
                candidates = [fov] if fov else fov_candidates(data.get("instruments") or [], src_height, gray.shape)
                solved_shape = gray.shape
            fov = candidates[0] if candidates else None
            wcs, out = None, ""
            tried, first_out = [], ""
            for f in candidates + [None]:
                if not solver:
                    break
                hints["fov_h"] = f
                wcs, out = self._run_solver(solver, path, hints, folder)
                tried.append(f"champ {fr(f, 2)}°" if f else "recherche libre")
                first_out = first_out or out
                if wcs:
                    break
            failure = None
            if wcs and is_fits:
                final_gray = qimage_gray(full)
                reg = register_crop(final_gray, mono)
                if reg:
                    wcs = transfer_wcs(wcs, reg[0], reg[1])
                    solved_shape = final_gray.shape
                else:
                    wcs = None
                    failure = ("L'empilement est résolu, mais l'image finale n'a pas pu y être replacée : "
                               "ses étoiles ne correspondent pas à celles de l'empilement (image "
                               "redimensionnée ou drizzle ? autre empilement ?).")
            if wcs:
                data["wcs"] = wcs_payload(wcs, solved_shape)
                sm = wcs_summary(wcs, solved_shape)
                note = (f"Résolue{' (par l’empilement)' if is_fits else ''} : centre RA {ra_text(sm['ra'])}, "
                        f"DEC {dec_text(sm['dec'])}, champ {fr(sm['fov'][0], 2)}° × {fr(sm['fov'][1], 2)}°"
                        # FITS écrit ligne du haut en premier : à l'écran, det < 0 = miroir
                        + (", image en miroir" if np.linalg.det(np.asarray(wcs["cd"], float)) < 0 else "") + ".")
            else:
                if failure:
                    text = failure
                else:
                    hint = ("Essais : " + ", ".join(tried) + ". Si l'instrument coché n'est pas celui de "
                            "la photo, corrigez-le ou indiquez le « Champ vertical ». Après une réduction "
                            "d'étoiles, donnez l'empilement FITS dans « Pour la résolution »." if fov else
                            "Aucun instrument connu n'est coché : ASTAP ne connaît pas la taille du champ. "
                            "Cochez l'instrument de la photo, ou indiquez le « Champ vertical », et recommencez.")
                    text = (self._solver_failure(solver, first_out) if solver else "Aucun solveur.") + "\n\n" + hint
                ask = QMessageBox.question(self, APP_NAME, text + "\n\nEnvoyer quand même, sans grille ni noms d'objets ?")
                if ask != QMessageBox.StandardButton.Yes:
                    return None
                note = "Image non résolue : pas de grille ni de noms d'objets sur le site."
        # envoi dans un fil à part, la fenêtre reste vivante
        result = {}

        def work():
            files = {"image": ("image.jpg", jpeg, "image/jpeg")}
            if original:
                files["original"] = original
            result["r"] = site_request(base, token, "/api/photos/", fields={"donnees": json.dumps(data, ensure_ascii=False)},
                                       files=files, timeout=900)
        th = threading.Thread(target=work, daemon=True)
        th.start()
        size = (len(jpeg) + (len(original[1]) if original else 0)) / 1e6
        prog = QProgressDialog(f"Envoi {'de l’image et du FITS' if original else 'de l’image'} ({size:.1f} Mo)…", "", 0, 0, self)
        prog.setCancelButton(None)
        prog.setWindowModality(Qt.WindowModality.WindowModal)
        prog.setMinimumDuration(0)
        while th.is_alive():
            QApplication.processEvents()
            time.sleep(0.05)
        prog.close()
        code, body = result.get("r", (0, {"erreur": "pas de réponse"}))
        if code in (200, 201) and body.get("version"):
            return True, f"Version « {body['version']} » ajoutée à la photo.\n{note}", body
        if code in (200, 201):
            etat = "en ligne" if body.get("publiee") else "enregistrée en brouillon : relisez-la puis cochez « publiée » dans l'administration"
            return True, f"Photo {etat}.\n{note}", body
        return False, site_error(code, body) + (f"\n{note}" if note else ""), body

    def show_publish_result(self, ok, text, body):
        box = QMessageBox(self)
        box.setWindowTitle(APP_NAME)
        box.setIcon(QMessageBox.Icon.Information if ok else QMessageBox.Icon.Warning)
        box.setText(text)
        links = []
        if ok and body:
            links = [("Voir la page", body.get("url")), ("Ouvrir dans l'administration", body.get("gestion"))]
            for label, url in links:
                if url:
                    b = box.addButton(label, QMessageBox.ButtonRole.ActionRole)
                    b.clicked.connect(lambda _=False, u=url: QDesktopServices.openUrl(QUrl(u)))
        box.addButton(QMessageBox.StandardButton.Close)
        box.exec()

    # -- envoi du journal au serveur d'AstroPlan
    def start_journal_upload(self, path, template=None):
        """Envoie le journal : au site par son API si le jeton est réglé (fenêtre Publier),
        sinon par la commande réglée. Renvoie True si l'envoi est lancé."""
        if template is None:
            token = settings().value("site/jeton", "") or ""
            if token:
                return self.start_journal_api(path, settings().value("site/url", SITE_DEFAUT) or SITE_DEFAUT, token)
            template = settings().value("journal/upload", "") or ""
        cmd = upload_command(template, path)
        if not cmd:
            return False
        if getattr(self, "_upload", None) and self._upload.poll() is None:
            self._upload_again = path          # un envoi est en cours : on refera après
            return True
        try:
            self._upload = subprocess.Popen(
                cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT, text=True)
        except OSError as e:
            self.statusBar().showMessage(f"Envoi du journal impossible : {e}", 10000)
            return False
        self._upload_again = None
        self._upload_t0 = datetime.now()
        self.statusBar().showMessage("Envoi du journal au serveur…")
        if not getattr(self, "_upload_timer", None):
            self._upload_timer = QTimer(self)
            self._upload_timer.timeout.connect(self._poll_upload)
        self._upload_timer.start(500)
        return True

    def start_journal_api(self, path, base, token):
        try:
            with open(path, "rb") as f:
                body = f.read()
        except OSError as e:
            self.statusBar().showMessage(f"Journal illisible : {e}", 10000)
            return False
        result = {}

        def work():
            url = base.rstrip("/") + "/api/journal/"
            req = urllib.request.Request(url, data=body, method="POST", headers={
                "Authorization": f"Bearer {token}", "Content-Type": "application/json", "User-Agent": APP_NAME})
            try:
                with urllib.request.urlopen(req, timeout=60) as r:
                    result["r"] = (r.status, json.loads(r.read().decode("utf-8") or "{}"))
            except urllib.error.HTTPError as e:
                try:
                    result["r"] = (e.code, json.loads(e.read().decode("utf-8") or "{}"))
                except ValueError:
                    result["r"] = (e.code, {})
            except (urllib.error.URLError, OSError, ValueError) as e:
                result["r"] = (0, {"erreur": str(getattr(e, "reason", e))})
        th = threading.Thread(target=work, daemon=True)
        th.start()
        self.statusBar().showMessage("Envoi du journal au site…")

        def poll():
            if th.is_alive():
                return
            timer.stop()
            code, b = result.get("r", (0, {}))
            if code == 200:
                self.statusBar().showMessage(
                    f"Journal envoyé au site : {b.get('ajoutees', 0)} séance(s) nouvelle(s), "
                    f"{b.get('mises_a_jour', 0)} mise(s) à jour. AstroPlan est à jour.", 10000)
            else:
                self.statusBar().showMessage(f"Échec de l'envoi du journal : {site_error(code, b)}", 20000)
            self._upload_last = (code, b)
        timer = QTimer(self)
        timer.timeout.connect(poll)
        timer.start(300)
        self._journal_timer = timer
        return True

    def _poll_upload(self):
        p = self._upload
        if p.poll() is None:
            if (datetime.now() - self._upload_t0).total_seconds() > 90:
                p.kill()
                self.statusBar().showMessage(
                    "Envoi du journal abandonné : pas de réponse du serveur en "
                    "90 s.", 15000)
                self._upload_timer.stop()
            return
        self._upload_timer.stop()
        out = (p.stdout.read() if p.stdout else "").strip()
        if p.returncode == 0:
            self.statusBar().showMessage(
                "Journal envoyé au serveur : AstroPlan est à jour.", 10000)
        else:
            last = out.splitlines()[-1] if out else f"code {p.returncode}"
            self.statusBar().showMessage(f"Échec de l'envoi du journal : {last}",
                                         20000)
        self._upload_last = (p.returncode, out)
        if self._upload_again:
            again, self._upload_again = self._upload_again, None
            self.start_journal_upload(again)

    def upload_dialog(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("Envoi automatique du journal")
        lay = QVBoxLayout(dlg)
        info = QLabel(
            "Après chaque mise à jour du journal (export, ou Ctrl+J), AstroCheck "
            "lance cette commande pour copier le journal à côté de la page "
            "AstroPlan sur votre serveur. {fichier} est remplacé par le chemin "
            "du journal. Laissez vide pour ne rien envoyer.\n\n"
            "La commande ne doit pas demander de mot de passe : utilisez une clé "
            "SSH (ssh-keygen puis ssh-copy-id), voir le README d'AstroPlan.\n\n"
            "Avec ericastro.fr : dès que le jeton du site est réglé (Analyse ▸ Publier une image "
            "sur le site), le journal part directement au site et cette commande ne sert plus.")
        info.setWordWrap(True)
        lay.addWidget(info)
        edit = QLineEdit(settings().value("journal/upload", "") or "")
        edit.setPlaceholderText(UPLOAD_EXAMPLE)
        edit.setMinimumWidth(620)
        lay.addWidget(edit)
        row = QHBoxLayout()
        ex = QPushButton("Exemple")
        ex.clicked.connect(lambda: edit.setText(UPLOAD_EXAMPLE))
        test = QPushButton("Tester l'envoi")
        state = QLabel("")
        state.setWordWrap(True)

        def run_test():
            path = journal_path()
            if not os.path.exists(path):
                state.setText("Pas encore de journal : faites d'abord Ctrl+J.")
                return
            cmd = upload_command(edit.text(), path)
            if not cmd:
                state.setText("Commande vide.")
                return
            state.setText("Envoi…")
            QApplication.processEvents()
            try:
                r = subprocess.run(cmd, stdin=subprocess.DEVNULL,
                                   capture_output=True, text=True, timeout=60)
                msg = (r.stdout + r.stderr).strip()
                state.setText("Envoi réussi." if r.returncode == 0 else
                              f"Échec (code {r.returncode}) : {msg[-400:]}")
            except (OSError, subprocess.TimeoutExpired) as e:
                state.setText(f"Échec : {e}")
        test.clicked.connect(run_test)
        row.addWidget(ex)
        row.addWidget(test)
        row.addStretch(1)
        lay.addLayout(row)
        lay.addWidget(state)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Save
                              | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        if dlg.exec():
            settings().setValue("journal/upload", edit.text().strip())
            self.statusBar().showMessage(
                "Envoi automatique du journal : "
                + ("activé" if edit.text().strip() else "désactivé"), 6000)

    # -- aperçu d'empilement rapide
    def stack_candidates(self, what="l'aperçu"):
        """Brutes gardées et alignées sur la référence, et toutes les brutes
        alignées : ([(source, transformation)], [...], nombre non alignées),
        ou None (message déjà affiché)."""
        if getattr(self, "planet", False):
            QMessageBox.information(
                self, APP_NAME, "Série planétaire : l'empilement aligne sur les "
                "étoiles. Pour les vidéos de planètes, utilisez Traitement ▸ "
                "Empiler une vidéo, ou AutoStakkert!.")
            return None
        self.update_geometry(force=True)
        lights = [it for it in self.working_items() if self.item_type(it) == "light"]
        kept = [it for it in lights if not it.data(0, ROLE_REJ)]
        if self.ref is None or not self.transforms:
            QMessageBox.information(
                self, APP_NAME, "Il faut d'abord mesurer la série : les étoiles "
                "servent à aligner les images. Attendez la fin des mesures, "
                f"puis relancez {what}.")
            return None

        def usable(its):
            out = []
            for it in its:
                src = it.data(0, ROLE_SRC)
                if src == self.ref or self.transforms.get(src):
                    out.append((src, self.transforms.get(src)))
            return [x for x in self.light_order_pairs(out)]
        k_items, a_items = usable(kept), usable(lights)
        if len(k_items) < 2:
            QMessageBox.information(self, APP_NAME, "Pas assez d'images gardées "
                                    "et alignées pour un empilement.")
            return None
        return k_items, a_items, len(kept) - len(k_items)

    def quick_stack_preview(self):
        """Empile rapidement les brutes gardées de la série (réduites,
        alignées sur les étoiles) pour juger la série avant Siril."""
        cand = self.stack_candidates()
        if not cand:
            return
        k_items, a_items, skipped = cand
        dlg = QDialog(self)
        dlg.setWindowTitle("Aperçu d'empilement rapide")
        form = QVBoxLayout(dlg)
        n_rej = len(a_items) - len(k_items)
        lbl = QLabel(f"{len(k_items)} brute(s) gardée(s) et alignée(s)"
                     + (f", {skipped} non alignée(s) laissée(s) de côté" if skipped else "")
                     + (f". Au-delà de {QS_MAX_N}, {QS_MAX_N} images réparties dans "
                        "la série sont utilisées." if len(k_items) > QS_MAX_N else ".")
                     + "\nImages réduites (largeur ≈ 1 000 px), alignées sur les "
                     "étoiles, moyenne avec rejet des pixels aberrants (traînées).")
        lbl.setWordWrap(True)
        form.addWidget(lbl)
        cmp_all = QCheckBox(f"Empiler aussi avec les {n_rej} rejetée(s), pour comparer")
        cmp_all.setChecked(False)
        cmp_all.setEnabled(n_rej > 0)
        form.addWidget(cmp_all)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                              | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        form.addWidget(bb)
        if not dlg.exec():
            return
        want_all = cmp_all.isChecked() and n_rej > 0
        total = min(len(k_items), QS_MAX_N) + (min(len(a_items), QS_MAX_N) if want_all else 0)
        srcs = [s for s, _t in k_items] + ([s for s, _t in a_items] if want_all else [])

        def work(progress):
            res = quick_stack(k_items, self.ref, progress)
            if want_all:
                off = res["n"]
                res["all"] = quick_stack(a_items, self.ref,
                                         lambda i, src: progress(off + i, src))
            return res
        res = self.run_with_progress("Empilement rapide", srcs[:total], work)
        if not res:
            return
        exps = [((self.find_item(s).data(0, ROLE_META) or {}).get("exptime") or 0)
                for s, _t in k_items]
        res["exposure"] = sum(exps)
        self.show_quick_stack(res)

    # -- empilement complet avec drizzle
    def calibration_groups(self):
        """Darks, flats, offsets et darks de flat gardés de la liste :
        {type: [(source, pose)]}."""
        groups = {}
        for it in self.all_items():
            kind = self.item_type(it)
            if kind in ("dark", "flat", "bias", "darkflat") and not it.data(0, ROLE_REJ):
                meta = it.data(0, ROLE_META) or {}
                groups.setdefault(kind, []).append((it.data(0, ROLE_SRC), meta.get("exptime")))
        return groups

    def drizzle_dialog(self):
        """Empile en pleine résolution toutes les brutes gardées et alignées,
        avec drizzle (bayer ou mono), rejet des pixels aberrants et, si la
        liste en contient, calibration par les darks, flats et offsets."""
        cand = self.stack_candidates("l'empilement")
        if not cand:
            return
        k_items, skipped = cand[0], cand[2]
        try:
            rdata, rheader, _ = read_source(self.ref)
        except Exception as e:   # noqa: BLE001
            QMessageBox.warning(self, APP_NAME, f"Référence illisible : {e}")
            return
        H, W = rdata.shape[:2]
        bayer = str(rheader.get("BAYERPAT", "") or "").strip().upper()
        is_cfa = rdata.ndim == 2 and bayer in BAYER_PATTERNS
        color = is_cfa or rdata.ndim == 3
        del rdata
        exps = [((self.find_item(s).data(0, ROLE_META) or {}).get("exptime") or 0)
                for s, _t in k_items]
        light_exp = _median([e for e in exps if e]) if any(exps) else None
        groups = self.calibration_groups()
        st = settings()

        dlg = QDialog(self)
        dlg.setWindowTitle("Empiler les brutes avec drizzle")
        lay = QVBoxLayout(dlg)
        intro = QLabel(
            f"{len(k_items)} brute(s) gardée(s) et alignée(s) sur la référence"
            + (f" ({skipped} non alignée(s) laissée(s) de côté)" if skipped else "")
            + f", {W} × {H} pixels" + (f", matrice {bayer}" if is_cfa else "")
            + ".\nChaque pixel des brutes est déposé, après alignement, sur une grille "
            "plus fine : les petits décalages entre les poses (dithering, dérive, "
            "rotation de champ du Dwarf) rendent la finesse que des pixels trop gros "
            "ont perdue.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        form = QFormLayout()
        scale_cb = QComboBox()
        for v in DZ_SCALES:
            scale_cb.addItem(f"× {fr(v, 1).replace(',0', '')}", v)
        try:
            scale_cb.setCurrentIndex(DZ_SCALES.index(float(st.value("drizzle/scale", 2.0))))
        except ValueError:
            scale_cb.setCurrentIndex(DZ_SCALES.index(2.0))
        scale_cb.setToolTip("Agrandissement de l'image finale. × 2 convient aux images "
                            "sous-échantillonnées (étoiles de 2 pixels ou moins, Dwarf 3, "
                            "petites focales) ; × 1 garde la taille des brutes.")
        form.addRow("Échelle :", scale_cb)
        pf = QDoubleSpinBox()
        pf.setRange(0.1, 1.0)
        pf.setSingleStep(0.05)
        pf.setDecimals(2)
        pf.setValue(float(st.value("drizzle/pixfrac", 1.0)))
        pf.setToolTip("Taille des gouttes (fraction d'un pixel). Plus petite : image un "
                      "peu plus fine mais plus bruitée, et des trous si les brutes sont "
                      "peu nombreuses ou peu décalées. 1 est le choix sûr ; 0,6 à 0,8 "
                      "avec beaucoup de brutes bien décalées.")
        form.addRow("Taille des gouttes (pixfrac) :", pf)
        bayer_rb = QRadioButton("Drizzle bayer : chaque pixel nourrit sa couleur, sans débayérisation")
        super_rb = QRadioButton("Super-pixel puis drizzle : jamais de trou, un peu moins fin")
        if is_cfa:
            (super_rb if setting_bool("drizzle/superpixel", False) else bayer_rb).setChecked(True)
            cbox = QVBoxLayout()
            cbox.addWidget(bayer_rb)
            cbox.addWidget(super_rb)
            wcol = QWidget()
            wcol.setLayout(cbox)
            cbox.setContentsMargins(0, 0, 0, 0)
            form.addRow("Couleurs :", wcol)
        rej = QCheckBox("Rejeter les pixels aberrants (traînées, rayons cosmiques, pixels chauds)")
        rej.setChecked(setting_bool("drizzle/reject", True))
        kappa = QDoubleSpinBox()
        kappa.setRange(1.5, 6.0)
        kappa.setSingleStep(0.25)
        kappa.setDecimals(2)
        kappa.setValue(float(st.value("drizzle/kappa", 3.0)))
        kappa.setSuffix(" σ")
        kappa.setToolTip("Écart au-delà duquel une valeur est rejetée. Le rejet demande "
                         "deux passages sur les brutes, donc deux fois plus de temps.")
        rrow = QHBoxLayout()
        rrow.addWidget(rej)
        rrow.addWidget(kappa)
        rrow.addStretch(1)
        if len(k_items) < DZ_MIN_REJECT:
            rej.setChecked(False)
            rej.setEnabled(False)
            rej.setToolTip(f"Il faut au moins {DZ_MIN_REJECT} brutes.")
        kappa.setEnabled(rej.isChecked())
        rej.toggled.connect(kappa.setEnabled)
        lay.addLayout(form)
        lay.addLayout(rrow)
        weight = QCheckBox("Pondérer les brutes par leur bruit (les poses voilées comptent moins)")
        weight.setChecked(setting_bool("drizzle/weight", True))
        lay.addWidget(weight)
        n_dark = len(dz_matching_darks(groups.get("dark", []), light_exp))
        parts = []
        for key, name in (("dark", "dark"), ("flat", "flat"), ("bias", "offset"),
                          ("darkflat", "dark de flat")):
            n = len(groups.get(key, []))
            if n:
                txt = f"{n} {name}{'s' if n > 1 and key != 'darkflat' else ''}"
                if key == "dark" and n_dark < n:
                    txt += f" (dont {n_dark} de même pose que les brutes)"
                parts.append(txt)
        cal = QCheckBox("Calibrer avec les fichiers de la liste : "
                        + (", ".join(parts) if parts else "aucun dark, flat ni offset"))
        cal.setEnabled(bool(parts) and (is_cfa or not color))
        cal.setChecked(cal.isEnabled() and setting_bool("drizzle/calibrate", True))
        if not parts:
            cal.setToolTip("Ajoutez les dossiers de darks et de flats de la séance "
                           "pour qu'ils soient pris en compte.")
        lay.addWidget(cal)
        mem = QLabel()
        mem.setWordWrap(True)
        lay.addWidget(mem)

        def update_mem():
            s_ = scale_cb.currentData()
            need = dz_memory((H, W), color, s_, rej.isChecked())
            avail = available_memory()
            txt = (f"Image finale : {int(round(W * s_))} × {int(round(H * s_))} pixels · "
                   f"mémoire nécessaire ≈ {fr(need / 1e9, 1)} Go"
                   + (f" (disponible : {fr(avail / 1e9, 1)} Go)" if avail else ""))
            if avail and need > 0.85 * avail:
                txt = ("<span style='color:#d33'>" + txt + " — trop juste : choisissez "
                       "une échelle plus petite ou fermez d'autres programmes.</span>")
            mem.setText(txt)
        scale_cb.currentIndexChanged.connect(lambda *_a: update_mem())
        rej.toggled.connect(lambda *_a: update_mem())
        update_mem()
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                              | QDialogButtonBox.StandardButton.Cancel)
        bb.button(QDialogButtonBox.StandardButton.Ok).setText("Empiler")
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        if not dlg.exec():
            return
        opts = {"scale": scale_cb.currentData(), "pixfrac": pf.value(),
                "superpixel": is_cfa and super_rb.isChecked(),
                "reject": rej.isChecked(), "kappa": kappa.value(),
                "weight": weight.isChecked()}
        st.setValue("drizzle/scale", opts["scale"])
        st.setValue("drizzle/pixfrac", opts["pixfrac"])
        st.setValue("drizzle/superpixel", bool(super_rb.isChecked()))
        st.setValue("drizzle/reject", opts["reject"])
        st.setValue("drizzle/kappa", opts["kappa"])
        st.setValue("drizzle/weight", opts["weight"])
        if cal.isEnabled():
            st.setValue("drizzle/calibrate", cal.isChecked())
        use_cal = cal.isEnabled() and cal.isChecked()
        n_reads = (calibration_reads(groups, light_exp) if use_cal else 0) \
            + len(k_items) * (2 if opts["reject"] else 1)
        title = ("Empilement drizzle" + (" : calibration, puis" if use_cal else " :")
                 + (" deux passages sur les brutes" if opts["reject"] else " un passage sur les brutes"))

        def work(progress):
            state = {"i": 0, "src": self.ref}

            def tick(src):
                state["src"] = src
                if not progress(min(state["i"], n_reads - 1), src):
                    raise Cancelled()
                state["i"] += 1

            def poll():
                if not progress(min(max(state["i"] - 1, 0), n_reads - 1), state["src"]):
                    raise Cancelled()
            calib = (build_calibration(groups, (H, W), bayer if is_cfa else "",
                                       light_exp, tick) if use_cal else None)
            return drizzle_stack(k_items, self.ref, opts, calib, tick, poll)
        QApplication.setOverrideCursor(QCursor(Qt.CursorShape.WaitCursor))
        try:
            res = self.run_with_progress(title, [self.ref] * max(1, n_reads), work)
        finally:
            QApplication.restoreOverrideCursor()
        if not res:
            return
        res["exposure"] = sum(exps)
        dz = res["drizzle"]
        h_, w_ = res["stack"].shape[:2]
        s_txt = fr(dz["scale"], 1).replace(",0", "")
        info = [f"{res['n']} brutes empilées en pleine résolution, drizzle × {s_txt}, "
                f"gouttes {fr(dz['pixfrac'], 2)}"
                + (", drizzle bayer" if dz["cfa"] and not dz["superpixel"] else "")
                + (", super-pixel" if dz["superpixel"] else "")
                + (", pondérées par leur bruit" if dz["weight"] else "")
                + f". Image finale : {w_} × {h_} pixels."]
        if res.get("exposure"):
            info.append(f"Temps de pose : {hm(res['exposure'])}.")
        if dz["reject"]:
            info.append(f"Pixels rejetés au-delà de {fr(dz['kappa'], 2)} σ (traînées, "
                        f"rayons cosmiques, pixels chauds) : {fr(100 * res['rejected'], 2)} %.")
        else:
            info.append("Sans rejet des pixels aberrants.")
        if res.get("calib_notes"):
            info.append("Calibration : " + ", ".join(res["calib_notes"]) + ".")
        else:
            info.append("Sans calibration : le vignetage et les poussières restent ; les "
                        "pixels chauds ne partent que si les brutes sont décalées.")
        if dz["holes"] > 0.002:
            info.append(f"{fr(100 * dz['holes'], 1)} % des pixels n'avaient reçu aucune goutte "
                        "d'une couleur et ont été comblés par leurs voisins : augmentez "
                        "la taille des gouttes, ou empilez davantage de brutes décalées.")
        info.append("« Une seule image » montre la référence agrandie à la même échelle, "
                    "pour juger du gain de finesse. L'empilement est linéaire : "
                    "enregistrez-le en FITS pour le traiter dans Siril ou PixInsight.")
        res.update({
            "title": "Empilement drizzle", "info": info,
            "filename": f"empilement_drizzle_x{s_txt.replace(',', '.')}.fit",
            "history": (f"AstroCheck : empilement drizzle x{dz['scale']:g}, pixfrac "
                        f"{dz['pixfrac']:g}, {res['n']} brutes"),
            "fits_extra": {
                "EXPTIME": (float(res["exposure"] or 0), "[s] total exposure"),
                "DRIZSCAL": (float(dz["scale"]), "drizzle output scale"),
                "DRIZPIXF": (float(dz["pixfrac"]), "drizzle pixfrac"),
            },
        })
        self.show_quick_stack(res)

    # -- cadrages
    def series_instrument(self):
        """Instrument de la série affichée, d'après l'en-tête de sa référence
        (focale, taille des pixels, taille de l'image), ou None."""
        src = self.ref
        if src is None:
            src = next((it.data(0, ROLE_SRC) for it in self.working_items()
                        if self.item_type(it) == "light"), None)
        if src is None:
            return None
        try:
            if src[1] < 0 and is_fits(src[0]):
                h = fits.getheader(src[0], 0)
                if int(h.get("NAXIS", 0) or 0) < 2:
                    h = fits.getheader(src[0], 1)
                wid, hgt = int(h.get("NAXIS1") or 0), int(h.get("NAXIS2") or 0)
            else:
                data, h, _ = read_source(src)
                hgt, wid = data.shape[:2]
            foc = float(h.get("FOCALLEN") or h.get("FOCAL") or 0)
            pix = float(h.get("XPIXSZ") or h.get("PIXSIZE1") or 0)
        except Exception:   # noqa: BLE001
            return None
        if foc <= 0 or pix <= 0 or wid <= 0 or hgt <= 0:
            return None
        code = rig_of({"camera": h.get("CAMERA") or h.get("INSTRUME") or "", "focal": foc})
        nom = FRAMING_RIGS[code][0] if code in FRAMING_RIGS else (
            str(h.get("TELESCOP") or h.get("INSTRUME") or "").strip() or f"{foc:g} mm")
        return {"code": code or "", "nom": nom, "focale": foc, "pixel": pix,
                "largeur": wid, "hauteur": hgt}

    def framing_manager(self, select_id=None):
        """Ouvre le gestionnaire de cadrages (fenêtre non bloquante)."""
        old = getattr(self, "_framing_dlg", None)
        if old is not None:
            try:
                old.close()
            except RuntimeError:
                pass
        dlg = FramingManager(self, select_id, self.series_instrument())
        dlg.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self._framing_dlg = dlg
        dlg.show()

    def series_nights(self):
        """Une brute gardée par nuit de la série affichée : la référence pour
        sa nuit, sinon la première de la nuit. [(nuit, source)]."""
        by = OrderedDict()
        lights = [it for it in self.working_items()
                  if self.item_type(it) == "light" and not it.data(0, ROLE_REJ)]
        for src in self.light_order([it.data(0, ROLE_SRC) for it in lights]):
            meta = self.find_item(src).data(0, ROLE_META) or {}
            by.setdefault(night_of(meta.get("date")), []).append(src)
        out = []
        for night, srcs in by.items():
            out.append((night, self.ref if self.ref in srcs else srcs[0]))
        return out

    def compare_framing_dialog(self):
        """Résout une brute par nuit de la série et la compare à un cadrage
        enregistré : décalage, rotation, recouvrement, panneau de mosaïque."""
        if getattr(self, "planet", False):
            QMessageBox.information(self, APP_NAME, "Série planétaire : pas de cadrage à comparer.")
            return
        nights = self.series_nights()
        if not nights:
            QMessageBox.information(self, APP_NAME, "Aucune brute gardée dans la série affichée.")
            return
        if not self.find_solver():
            _w, msg = self.run_plate_solve({"stack": np.zeros((2, 2, 1), np.float32),
                                            "header": fits.Header(), "scale": 1}, self)
            QMessageBox.information(self, APP_NAME, msg)
            return
        solved, failures = [], []
        for night, src in nights:
            try:
                data, header, _ = read_source(src)
                img, factor = qs_prepare(data, header)
            except Exception as e:   # noqa: BLE001
                failures.append(f"{src_name(src)} : {e}")
                continue
            wcs, msg = self.run_plate_solve({"stack": img, "header": header, "scale": factor}, self)
            if wcs:
                solved.append({"night": night, "src": src, "wcs": wcs, "shape": img.shape[:2],
                               "factor": factor, "header": header})
            else:
                failures.append(f"{src_name(src)} : {msg}")
        if not solved:
            QMessageBox.warning(self, APP_NAME, "Aucune image résolue.\n" + "\n".join(failures))
            return
        first = solved[0]
        meta = self.find_item(first["src"]).data(0, ROLE_META) or {}
        cible = target_name(meta, first["src"][0])
        s0 = wcs_summary(first["wcs"], first["shape"], first["factor"])
        framings = load_framings()

        dlg = QDialog(self)
        dlg.setWindowTitle("Comparer la série à son cadrage")
        dlg.resize(1100, 820)
        lay = QVBoxLayout(dlg)
        top = QHBoxLayout()
        top.addWidget(QLabel(f"Séance : {cible} · {len(solved)} nuit(s) résolue(s)"
                             + (f", {len(failures)} échec(s)" if failures else "") + " · cadrage :"))
        combo = QComboBox()
        for fm in framing_for_target(framings, cible, s0["ra"], s0["dec"]):
            d = angular_sep(fm["ra"], fm["dec"], s0["ra"], s0["dec"])
            combo.addItem(f"{framing_title(fm)}  ({fr(d, 1)}° du centre)", fm["id"])
        if not framings:
            combo.addItem("aucun cadrage enregistré", None)
        top.addWidget(combo, 1)
        lay.addLayout(top)
        sky = SkyView()
        sky.set_online(setting_bool("cadrage/ciel", True))
        lay.addWidget(sky, 3)
        report = QPlainTextEdit()
        report.setReadOnly(True)
        lay.addWidget(report, 1)
        state = {"fm": None, "cmps": []}

        def label(n):
            return n.strftime("%d/%m/%Y") if n else "date inconnue"

        def refresh():
            fid = combo.currentData()
            fm = next((f for f in framings if f["id"] == fid), None)
            state["fm"], state["cmps"] = fm, []
            colors = ["#ff9a3c", "#ff5ad1", "#5ad1ff", "#ffe15a", "#b28cff"]
            others, lines = [], []
            for k, s in enumerate(solved):
                corners = wcs_corners(s["wcs"], s["shape"])
                others.append((corners, colors[k % len(colors)], f"nuit du {label(s['night'])}"))
                if fm:
                    cmp = compare_framing(fm, s["wcs"], s["shape"], s["factor"])
                    state["cmps"].append((s, cmp))
                    lines.append(f"Nuit du {label(s['night'])} ({src_name(s['src'])}) :")
                    lines += ["  " + t for t in framing_report(fm, cmp)]
                else:
                    sm = wcs_summary(s["wcs"], s["shape"], s["factor"])
                    lines.append(f"Nuit du {label(s['night'])} : centre RA {ra_hms(sm['ra'])}, "
                                 f"DEC {dec_dms(sm['dec'])}, angle {fr(sm['angle'], 1)}°, champ "
                                 f"{fr(sm['fov'][0], 2)}° × {fr(sm['fov'][1], 2)}°.")
            if not fm:
                lines.append("")
                lines.append("Aucun cadrage enregistré : « Nouveau cadrage d'après cette séance » "
                             "garde celui-ci comme référence pour les prochaines nuits.")
            if failures:
                lines.append("")
                lines += ["Non résolue : " + f for f in failures]
            sky.others = others
            if fm:
                sky.set_framing(fm)
                sky.fit(fm, others)
            else:
                sky.set_framing(None)
                sky.set_view(s0["ra"], s0["dec"], max(s0["fov"]) * 2.2)
            report.setPlainText("\n".join(lines))
        combo.currentIndexChanged.connect(lambda *_a: refresh())

        def add_history():
            fm = state["fm"]
            if not fm or not state["cmps"]:
                return
            all_f = load_framings()
            tgt = next((f for f in all_f if f["id"] == fm["id"]), None)
            if tgt is None:
                return
            done = set(tgt["mosaique"].get("faits", []))
            for s, cmp in state["cmps"]:
                rec = session_record(cmp, s["night"], os.path.dirname(s["src"][0]))
                tgt["seances"] = [x for x in tgt["seances"]
                                  if not (x.get("nuit") == rec["nuit"] and x.get("dossier") == rec["dossier"])]
                tgt["seances"].append(rec)
                if cmp["multi"] and cmp["recouvrement"] >= FRAMING_NEAR:
                    done.add(cmp["panneau"])
            tgt["seances"].sort(key=lambda x: x.get("nuit", ""))
            tgt["mosaique"]["faits"] = sorted(done)
            tgt["modifie"] = datetime.now().isoformat(timespec="seconds")
            try:
                save_framings(all_f)
            except OSError as e:
                QMessageBox.warning(dlg, APP_NAME, f"Historique non enregistré : {e}")
                return
            framings[:] = all_f
            self.statusBar().showMessage(
                f"{len(state['cmps'])} séance(s) ajoutée(s) à « {framing_title(tgt)} »", 8000)

        def from_session():
            all_f = load_framings()
            fm = framing_from_solution(first["wcs"], first["shape"], first["factor"], first["header"], cible)
            cmp = compare_framing(fm, first["wcs"], first["shape"], first["factor"])
            fm["seances"].append(session_record(cmp, first["night"], os.path.dirname(first["src"][0])))
            all_f.append(fm)
            try:
                save_framings(all_f)
            except OSError as e:
                QMessageBox.warning(dlg, APP_NAME, f"Cadrage non enregistré : {e}")
                return
            dlg.accept()
            self.framing_manager(fm["id"])

        brow = QHBoxLayout()
        b_add = QPushButton("Ajouter à l'historique du cadrage")
        b_add.setToolTip("Garde ces nuits dans l'historique du cadrage choisi ; les panneaux "
                         f"de mosaïque couverts à {int(FRAMING_NEAR * 100)} % ou plus sont cochés.")
        b_add.clicked.connect(add_history)
        b_add.setEnabled(bool(framings))
        b_new = QPushButton("Nouveau cadrage d'après cette séance")
        b_new.clicked.connect(from_session)
        b_open = QPushButton("Ouvrir le gestionnaire")
        b_open.clicked.connect(lambda: (dlg.accept(), self.framing_manager(state["fm"]["id"] if state["fm"] else None)))
        close = QPushButton("Fermer")
        close.clicked.connect(dlg.accept)
        for b in (b_add, b_new, b_open):
            brow.addWidget(b)
        brow.addStretch(1)
        brow.addWidget(close)
        lay.addLayout(brow)
        refresh()
        dlg.exec()

    def run_plate_solve(self, res, parent=None):
        """Résout l'aperçu avec ASTAP (ou Siril). Renvoie (solution, message)."""
        solver = self.find_solver()
        if not solver:
            return None, ("Aucun solveur trouvé. Installez ASTAP (gratuit, hors ligne) : "
                          "le paquet astap_amd64.deb et la base d'étoiles D50 sur "
                          "www.hnsky.org/astap.htm, puis « sudo apt install "
                          "./astap_amd64.deb ./d50_star_database.deb ». Siril "
                          "(siril-cli) fonctionne aussi, avec une connexion internet.")
        folder = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.expanduser("~/.cache"),
                              APP_ID, "astrometrie")
        os.makedirs(folder, exist_ok=True)
        for old in os.listdir(folder):
            try:
                os.remove(os.path.join(folder, old))
            except OSError:
                pass
        path = os.path.join(folder, "apercu.fit")
        a = res["stack"]
        mono = a.mean(axis=2) if a.ndim == 3 else a
        hdr = fits.Header()
        for k in ("OBJECT", "DATE-OBS", "RA", "DEC", "OBJCTRA", "OBJCTDEC"):
            if k in res["header"]:
                hdr[k] = res["header"][k]
        fits.PrimaryHDU(data=np.ascontiguousarray(mono, dtype=np.float32), header=hdr).writeto(path, overwrite=True)
        hints = solve_hints(res["header"], res["scale"], mono.shape)
        wcs, out = self._run_solver(solver, path, hints, folder, parent)
        name = "ASTAP" if solver[0] == "astap" else "Siril"
        if not wcs:
            return None, self._solver_failure(solver, out)
        s = wcs_summary(wcs, res["stack"].shape[:2], res["scale"])
        return wcs, (f"Centre : RA {ra_text(s['ra'])}, DEC {dec_text(s['dec'])} · "
                     f"échelle {fr(s['scale_file'], 2)}″/px dans les brutes · champ "
                     f"{fr(s['fov'][0], 2)}° × {fr(s['fov'][1], 2)}° · angle de position "
                     f"{fr(s['angle'], 1)}° (convention ASTAP)"
                     + (" · image en miroir" if s["mirrored"] else "")
                     + f". Résolu par {name} ; la solution est ajoutée au FITS enregistré.")

    @staticmethod
    def find_solver():
        if find_astap():
            return ("astap", find_astap())
        return ("siril", find_siril()) if find_siril() else None

    @staticmethod
    def _solver_failure(solver, out):
        last = [l for l in (out or "").strip().splitlines() if l.strip()][-3:]
        return ("Pas de solution. " + (
            "Vérifiez que la base d'étoiles d'ASTAP couvre ce champ (D50 au-delà de 0,5°). "
            if solver[0] == "astap" else "Siril a-t-il accès à internet (catalogue en ligne) ? ")
            + ("Fin du journal : " + " / ".join(last) if last else ""))

    def _run_solver(self, solver, path, hints, folder, parent=None):
        """Lance ASTAP ou Siril sur un FITS ; renvoie (solution ou None, sortie du solveur)."""
        cmd, solved = solver_command(solver, path, hints)
        if solver[0] == "astap" and not hints.get("fov_h"):
            cmd += ["-fov", "0"]                     # champ inconnu : ASTAP le cherche
        name = "ASTAP" if solver[0] == "astap" else "Siril"
        prog = QProgressDialog(f"Résolution astrométrique avec {name}…", "Annuler", 0, 0, parent or self)
        prog.setWindowModality(Qt.WindowModality.WindowModal)
        prog.setMinimumDuration(0)
        try:
            proc = subprocess.Popen(cmd, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, cwd=folder)
        except OSError as e:
            prog.close()
            return None, f"Impossible de lancer {name} : {e}"
        t0 = datetime.now()
        while proc.poll() is None:
            QApplication.processEvents()
            if prog.wasCanceled() or (datetime.now() - t0).total_seconds() > 240:
                proc.kill()
                proc.wait()
                break
            time.sleep(0.1)
        prog.close()
        out = proc.stdout.read() if proc.stdout else ""
        return read_solution(solver[0], path, solved), out

    def light_order_pairs(self, pairs):
        order = self.light_order([s for s, _t in pairs])
        d = dict(pairs)
        return [(s, d[s]) for s in order]

    def show_quick_stack(self, res):
        """Fenêtre de résultat de l'aperçu rapide et de l'empilement drizzle."""
        dlg = QDialog(self)
        dlg.setWindowTitle(res.get("title", "Aperçu d'empilement rapide"))
        lay = QVBoxLayout(dlg)
        view = QLabel()
        view.setAlignment(Qt.AlignmentFlag.AlignCenter)
        view.setMinimumSize(640, 420)
        lay.addWidget(view, 1)
        flip = self.mirrored()
        params = ("stf", -2.8, 0.25)
        cache, state = {}, {"k": "stack"}

        def render(key):
            state["k"] = key
            if key not in cache:
                a = res["all"]["stack"] if key == "all" else res[key]
                ch = [stretch(a[..., c].copy(), params) for c in range(a.shape[2])]
                img = np.dstack(ch) if len(ch) == 3 else ch[0]
                img8 = (img * 255.0 + 0.5).astype(np.uint8)
                if flip:
                    img8 = img8[::-1]
                cache[key] = QPixmap.fromImage(numpy_to_qimage(np.ascontiguousarray(img8)))
            pm = cache[key] if key == "all" else overlay(cache[key])   # « all » : autre recadrage
            view.setPixmap(pm.scaled(view.width(), view.height(),
                                     Qt.AspectRatioMode.KeepAspectRatio,
                                     Qt.TransformationMode.SmoothTransformation))
        row = QHBoxLayout()
        choices = [("stack", f"Empilement ({res['n']} images)"),
                   ("single", "Une seule image (référence)")]
        if res.get("all"):
            choices.append(("all", f"Avec les rejetées ({res['all']['n']} images)"))
        buttons = []
        for key, text in choices:
            b = QRadioButton(text)
            b.toggled.connect(lambda on, k=key: on and render(k))
            row.addWidget(b)
            buttons.append(b)
        row.addStretch(1)
        lay.addLayout(row)
        info = list(res.get("info") or [])
        if not info:                                 # aperçu rapide
            if res.get("gain"):
                info.append(f"Bruit du fond divisé par {res['gain']:.1f} par rapport à une "
                            f"image seule (au mieux √{res['n']} = {np.sqrt(res['n']):.1f}).")
            if res.get("exposure"):
                info.append(f"Temps de pose gardé : {hm(res['exposure'])}.")
            info.append(f"Pixels rejetés (traînées, rayons cosmiques, pixels chauds) : "
                        f"{100 * res['rejected']:.2f} %.")
            if res.get("all") and res["all"].get("gain") and res.get("gain"):
                info.append("Avec les rejetées : bruit divisé par "
                            f"{res['all']['gain']:.1f}. Comparez la finesse des étoiles "
                            "et le fond : si l'image est plus douce ou plus sale, le tri "
                            "était justifié.")
            info.append("Aperçu réduit et sans calibration (darks, flats) : il sert à "
                        "juger la série, pas à remplacer l'empilement dans Siril. Pour "
                        "un empilement complet : Traitement ▸ Empiler les brutes avec drizzle.")
        txt = QLabel("\n".join(info))
        txt.setWordWrap(True)
        lay.addWidget(txt)
        brow = QHBoxLayout()
        save = QPushButton("Enregistrer l'empilement (FITS)…")

        def do_save():
            first = res["header"]
            default = os.path.join(os.path.dirname(self.ref[0]),
                                   res.get("filename", "apercu_empilement.fit"))
            path, _f = QFileDialog.getSaveFileName(dlg, "Enregistrer l'empilement",
                                                   default, "FITS (*.fit *.fits)")
            if not path:
                return
            a = res["stack"]
            arr = np.moveaxis(a, -1, 0) if a.shape[2] == 3 else a[..., 0]
            hdr = fits.Header()
            for k in ("OBJECT", "FILTER", "INSTRUME", "DATE-OBS", "ROWORDER"):
                if k in first:
                    hdr[k] = first[k]
            hdr["NCOMBINE"] = res["n"]
            if state.get("wcs"):
                wcs = state["wcs"]
                hdr["CTYPE1"], hdr["CTYPE2"] = "RA---TAN", "DEC--TAN"
                hdr["CRVAL1"], hdr["CRVAL2"] = wcs["crval"]
                hdr["CRPIX1"], hdr["CRPIX2"] = wcs["crpix"]
                for i in range(2):
                    for j in range(2):
                        hdr[f"CD{i + 1}_{j + 1}"] = float(wcs["cd"][i, j])
            for k, v in (res.get("fits_extra") or {}).items():
                hdr[k] = v
            hdr["HISTORY"] = to_ascii(res.get("history", "AstroCheck : apercu d'empilement rapide (reduit)"))
            fits.PrimaryHDU(data=np.ascontiguousarray(arr, dtype=np.float32),
                            header=hdr).writeto(path, overwrite=True)
            self.statusBar().showMessage(f"Empilement enregistré : {path}", 8000)
        save.clicked.connect(do_save)
        close = QPushButton("Fermer")
        close.clicked.connect(dlg.accept)
        brow.addWidget(save)
        brow.addStretch(1)
        brow.addWidget(close)
        lay.addLayout(brow)
        # résolution astrométrique : grille RA/DEC et boussole
        solve_row = QHBoxLayout()
        solve_btn = QPushButton("Résolution astrométrique")
        grid_cb = QCheckBox("Grille RA/DEC et boussole")
        grid_cb.setEnabled(False)
        solve_info = QLabel("")
        solve_info.setWordWrap(True)
        solve_info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        solve_row.addWidget(solve_btn)
        solve_row.addWidget(grid_cb)
        solve_row.addStretch(1)
        lay.insertLayout(2, solve_row)
        lay.insertWidget(3, solve_info)

        def overlay(pm):
            """Dessine la grille et la boussole sur une copie du pixmap."""
            wcs = state.get("wcs")
            if not wcs or not grid_cb.isChecked():
                return pm
            pm = pm.copy()
            h, w = res["stack"].shape[:2]
            def disp(x, y):                       # pixel FITS -> pixel affiché
                col, row = x - 1.0, y - 1.0
                return col, (h - 1 - row) if flip else row
            p = QPainter(pm)
            p.setRenderHint(QPainter.RenderHint.Antialiasing)
            pen = QPen(QColor(120, 200, 255, 150), max(1.0, w / 900.0))
            p.setPen(pen)
            font = p.font()
            font.setPixelSize(max(11, int(w / 70)))
            p.setFont(font)
            for kind, val, pts in grid_lines(wcs, (h, w)):
                prev, label_at = None, None
                for x, y in pts:
                    if not (np.isfinite(x) and np.isfinite(y)) or not (-w < x < 2 * w and -h < y < 2 * h):
                        prev = None
                        continue
                    cx, cy = disp(x, y)
                    if prev is not None:
                        p.drawLine(QPointF(*prev), QPointF(cx, cy))
                    if 4 < cx < w - 60 and 14 < cy < h - 4 and label_at is None:
                        label_at = (cx, cy)
                    prev = (cx, cy)
                if label_at:
                    p.setPen(QColor(170, 225, 255, 220))
                    p.drawText(QPointF(label_at[0] + 3, label_at[1] - 3),
                               dec_text(val) if kind == "dec" else ra_text(val).rsplit(" ", 1)[0])
                    p.setPen(pen)
            # boussole : nord et est, dans le coin haut gauche
            s = wcs_summary(wcs, (h, w))
            x0, y0 = wcs_world_to_pix(wcs, s["ra"], s["dec"])
            d = max(s["fov"]) / 12.0
            xn, yn = wcs_world_to_pix(wcs, s["ra"], s["dec"] + d)
            xe, ye = wcs_world_to_pix(wcs, s["ra"] + d / max(0.15, np.cos(np.radians(s["dec"]))), s["dec"])
            c0 = disp(float(x0), float(y0))
            L = w / 12.0
            ox, oy = L * 1.3, L * 1.3
            p.setPen(QPen(QColor(255, 200, 80, 230), max(1.5, w / 600.0)))
            for (xx, yy), name in (((xn, yn), "N"), ((xe, ye), "E")):
                cx, cy = disp(float(xx), float(yy))
                vx, vy = cx - c0[0], cy - c0[1]
                n = float(np.hypot(vx, vy)) or 1.0
                ex, ey = ox + vx / n * L, oy + vy / n * L
                p.drawLine(QPointF(ox, oy), QPointF(ex, ey))
                p.drawText(QPointF(ex + vx / n * 8 - 5, ey + vy / n * 8 + 5), name)
            p.end()
            return pm

        def do_solve():
            wcs, msg = self.run_plate_solve(res, dlg)
            solve_info.setText(msg)
            if wcs:
                state["wcs"] = wcs
                grid_cb.setEnabled(True)
                grid_cb.setChecked(True)
                render(state["k"])
        solve_btn.clicked.connect(do_solve)
        grid_cb.toggled.connect(lambda _on: render(state["k"]))
        dlg.resize(1000, 820)
        buttons[0].setChecked(True)

        def on_resize(e, base=dlg.resizeEvent):
            base(e)
            render(state["k"])
        dlg.resizeEvent = on_resize              # image à la taille de la fenêtre
        QTimer.singleShot(0, lambda: render(state["k"]))
        dlg.exec()

    def show_session_report(self):
        if not self.list.count():
            QMessageBox.information(self, APP_NAME, "La liste est vide.")
            return
        dlg = QDialog(self)
        dlg.setWindowTitle("Bilan de la séance")
        lay = QVBoxLayout(dlg)
        txt = QPlainTextEdit(self.session_report())
        txt.setReadOnly(True)
        txt.setMinimumSize(680, 460)
        lay.addWidget(txt)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        box.rejected.connect(dlg.reject)
        lay.addWidget(box)
        dlg.exec()

    # --- contrôle des flats ----------------------------------------------------

    def show_flat_control(self):
        items = list(self.working_items())
        flats = [(it.data(0, ROLE_SRC), it.data(0, ROLE_META) or {})
                 for it in items if self.item_type(it) == "flat"]
        lights = [(it.data(0, ROLE_SRC), it.data(0, ROLE_META) or {})
                  for it in items if self.item_type(it) == "light"
                  and not it.data(0, ROLE_REJ)]
        if not flats:
            QMessageBox.information(
                self, "Contrôle des flats",
                "Aucun flat dans la liste.\nAjoutez le dossier des flats : "
                "leur type est reconnu d'après l'en-tête (IMAGETYP) ou le nom "
                "du dossier (Flats).")
            return
        stats = self._flat_stats
        todo = [s for s, _ in flats if s not in stats]
        if todo:
            prog = QProgressDialog("Mesure des flats…", "Arrêter", 0,
                                   len(todo), self)
            prog.setWindowModality(Qt.WindowModality.WindowModal)
            prog.setMinimumDuration(300)
            for k, s in enumerate(todo):
                prog.setValue(k)
                QApplication.processEvents()
                if prog.wasCanceled():
                    break
                try:
                    data, _h, bitpix = read_source(s)
                    stats[s] = flat_stats(data, bitpix)
                except Exception:   # noqa: BLE001
                    pass
            prog.close()
        verdicts, advice = flat_control(flats, stats, lights)

        dlg = QDialog(self)
        dlg.setWindowTitle("Contrôle des flats")
        dlg.resize(820, 520)
        lay = QVBoxLayout(dlg)
        tab = QTableWidget()
        tab.setColumnCount(6)
        tab.setHorizontalHeaderLabels(["Fichier", "Filtre", "Niveau",
                                       "Dynamique", "Vignetage", "Verdict"])
        colors = {"ok": QColor("#3c9d5d"), "warn": QColor("#d08a20"),
                  "bad": QColor("#e05555")}
        tab.setRowCount(len(flats))
        for r, (s, m) in enumerate(flats):
            st = stats.get(s) or {}
            lvl, txt = verdicts[s]
            vals = [src_name(s), m.get("filter") or "",
                    f"{st['median']:.0f}" if st else "",
                    f"{pct(st['level'])}" if st else "",
                    f"{pct(st['vignetting'])}" if st else "", txt]
            for c, v in enumerate(vals):
                itm = QTableWidgetItem(v)
                itm.setFlags(itm.flags() & ~Qt.ItemFlag.ItemIsEditable)
                if c in (2, 3, 4):
                    set_align(itm, None, ALIGN_RIGHT)
                if c == 5 and lvl in colors:
                    itm.setForeground(colors[lvl])
                tab.setItem(r, c, itm)
        tab.resizeColumnsToContents()
        tab.horizontalHeader().setStretchLastSection(True)
        lay.addWidget(tab, 1)
        bad = [s for s, v in verdicts.items() if v[0] == "bad"]
        ok = sum(1 for v in verdicts.values() if v[0] == "ok")
        lab = QLabel(f"{ok} flat(s) conforme(s), {len(bad)} non conforme(s). "
                     + " ".join(advice))
        lab.setWordWrap(True)
        lay.addWidget(lab)
        box = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        btn = box.addButton("Rejeter les flats non conformes",
                            QDialogButtonBox.ButtonRole.ActionRole)
        btn.setEnabled(bool(bad))
        box.rejected.connect(dlg.reject)

        def reject_bad():
            n = 0
            for s in bad:
                it = self.find_item(s)
                if it is not None and not it.data(0, ROLE_REJ):
                    it.setData(0, ROLE_REASONS,
                               [f"flat : {verdicts[s][1]}"])
                    self.set_rejected(it, True, manual=True)
                    n += 1
            self.update_count()
            self.statusBar().showMessage(f"{n} flat(s) rejeté(s)", 6000)
            btn.setEnabled(False)
        btn.clicked.connect(reject_bad)
        lay.addWidget(box)
        dlg.exec()

    # --- calibrations --------------------------------------------------------

    def kept_metas(self):
        return [it.data(0, ROLE_META) or {"type": "light"}
                for it in self.working_items() if not it.data(0, ROLE_REJ)]

    def calibration_report(self, metas):
        summary, issues = check_calibration(metas, self.dark_tolerance())
        icons = {"ok": "✔", "info": "ℹ", "attention": "⚠"}
        order = {"attention": 0, "info": 1, "ok": 2}
        lines = [f"Images gardées : {summary}", ""]
        lines += [f"{icons[lvl]}  {txt}" for lvl, txt in
                  sorted(issues, key=lambda x: order[x[0]])]
        return "\n".join(lines), any(l == "attention" for l, _ in issues)

    def show_calibration_check(self):
        if not self.list.count():
            QMessageBox.information(self, APP_NAME, "La liste est vide.")
            return
        text, warn = self.calibration_report(self.kept_metas())
        text += ("\n\nLe type de chaque image vient de l'en-tête FITS "
                 "(IMAGETYP) ou, à défaut, du nom du fichier ou du dossier.")
        (QMessageBox.warning if warn else QMessageBox.information)(
            self, "Vérification des calibrations", text)

    def redisplay(self):
        if self.current_src:
            key = self.make_key(self.current_src)
            if key in self.cache:
                self.display(key, self.cache[key])

    def refresh_current(self, *_):
        if self.current_src:
            self.show_src(self.current_src)
        self.list.setFocus()

    # --- glisser-déposer -----------------------------------------------------

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dragMoveEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        paths = [u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()]
        videos = [p for p in paths if is_video(p)]
        if videos:                                    # MP4 du Dwarf 3 : directement à l'empilement
            e.acceptProposedAction()
            self.lucky_dialog(videos[0])
            paths = [p for p in paths if not is_video(p)]
        if paths:
            self.add_paths(paths)
            e.acceptProposedAction()

    def lucky_dialog(self, path=""):
        """Empiler une vidéo de la Lune, du Soleil ou d'une planète. Un SER sélectionné dans la liste
        est proposé d'office."""
        if not path:
            it = self.list.currentItem()
            src = it.data(0, ROLE_SRC) if it else None
            if src and is_ser(src[0]):
                path = src[0]
        LuckyDialog(self, path).exec()

    def closeEvent(self, e):
        self.play_timer.stop()
        self.analysis_pool.clear()
        self.analysis_pool.waitForDone(5000)
        self.pool.clear()
        self.pool.waitForDone(2000)
        super().closeEvent(e)


def main():
    if "--version" in sys.argv[1:]:
        print(f"{APP_NAME} {APP_VERSION} ({APP_DATE})")
        return
    app = QApplication(sys.argv)
    app.setApplicationName(APP_NAME)
    app.setApplicationVersion(APP_VERSION)
    app.setDesktopFileName(APP_ID)   # associe la fenêtre à astrocheck.desktop
    here = os.path.dirname(os.path.abspath(__file__))
    icon = QIcon.fromTheme(APP_ID)
    for name in (APP_ID + ".svg", APP_ID + ".png"):
        if icon.isNull() and os.path.exists(os.path.join(here, name)):
            icon = QIcon(os.path.join(here, name))
    app.setWindowIcon(icon)
    win = MainWindow()
    win.show()
    if len(sys.argv) > 1:
        win.add_paths(sys.argv[1:])
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
