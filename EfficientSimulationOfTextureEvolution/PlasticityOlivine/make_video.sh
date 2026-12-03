#!/usr/bin/env bash
# Erzeugt aus der Frame-Serie von PlasticityOlivine.m das Video
#
#   Frames/Ol_<k>.png   ->   DeforOl.mp4
#
# Jeder Frame zeigt alle drei Methoden nebeneinander -- links die analytische
# Loesung (Ribe2018), in der Mitte die Partikelmethode (Algorithmus 1), rechts
# die harmonische Methode (Algorithmus 2) -- und traegt die Zeit t bereits
# eingezeichnet; ffmpeg blendet nichts ein. Auf die Anzeigegroesse wirken nur
# die beiden Regler SCALE (Verkleinerung gegenueber den Frames) und HOLD_SEC
# (Standzeit des letzten Frames am Videoende) weiter unten.
#
# Damit das Video nicht wackelt, muessen alle Frames pixelgenau gleich gross
# sein. Dafuer sorgt saveVideoFrame() in PlasticityOlivine.m -- exportgraphics
# schneidet sonst auf den gezeichneten Inhalt zu, und der aendert seine
# Ausdehnung von Frame zu Frame um einige Pixel (Marker am Rand der Polfigur).
# Weicht eine Bildgroesse ab, bricht dieses Skript ab, statt ein wackelndes
# Video zu erzeugen.
#
# Aufruf:  ./make_video.sh
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FRAME_DIR="$ROOT_DIR/Frames"
PREFIX=Ol_
OUT_FILE="$ROOT_DIR/DeforOl.mp4"
FPS=20
CRF=18              # Qualitaet: kleiner = besser
HOLD_SEC=0          # so lange bleibt der letzte Frame am Ende stehen
SCALE=1          # Anzeigegroesse: 1 = Originalgroesse der Frames

command -v ffmpeg  >/dev/null || { echo "ffmpeg fehlt."  >&2; exit 1; }
command -v python3 >/dev/null || { echo "python3 fehlt." >&2; exit 1; }

if [[ ! -d "$FRAME_DIR" ]]; then
    echo "$FRAME_DIR fehlt - erst PlasticityOlivine.m laufen lassen." >&2
    exit 1
fi

# Frames pruefen: lueckenlose Numerierung ab 0 und einheitliche Bildgroesse.
# Der image2-Demuxer von ffmpeg braucht die lueckenlose Sequenz, sonst bricht er
# an der ersten Luecke ab.
python3 - "$FRAME_DIR" "$PREFIX" <<'PY'
import os, re, struct, sys

frame_dir, prefix = sys.argv[1], sys.argv[2]
pattern = re.compile(re.escape(prefix) + r'(\d+)\.png$')
frames = sorted((int(m.group(1)), f) for f in os.listdir(frame_dir)
                if (m := pattern.match(f)))

if not frames:
    sys.exit('Keine Frames (%s*.png) in %s gefunden.' % (prefix, frame_dir))

numbers = [k for k, _ in frames]
gaps = sorted(set(range(numbers[-1] + 1)) - set(numbers))
if gaps:
    sys.exit('Frames fehlen (%s) - PlasticityOlivine.m lief nicht durch.'
             % ', '.join(map(str, gaps)))

sizes = {}
for k, name in frames:
    with open(os.path.join(frame_dir, name), 'rb') as fh:
        fh.read(16)
        sizes.setdefault(struct.unpack('>II', fh.read(8)), []).append(k)

if len(sizes) > 1:
    report = '\n'.join('  %dx%d: %d Frames (ab %d)' % (w, h, len(ks), ks[0])
                       for (w, h), ks in sorted(sizes.items()))
    sys.exit('Die Frames sind nicht gleich gross:\n%s\n'
             'Das gibt ein wackelndes Video - saveVideoFrame() pruefen.' % report)

(w, h), _ = sizes.popitem()
print('%d Frames, %dx%d px' % (len(frames), w, h))
PY

# scale  verkleinert die Frames auf SCALE (trunc(.../2)*2 haelt Breite und Hoehe
#        gerade, das braucht libx264 fuer yuv420p),
# tpad   klont den letzten Frame HOLD_SEC Sekunden lang, so dass das Endbild
#        stehen bleibt statt sofort wegzuspringen.
ffmpeg -y -loglevel warning -stats -framerate "$FPS" -start_number 0 \
  -i "$FRAME_DIR/${PREFIX}%03d.png" \
  -vf "scale=trunc(iw*$SCALE/2)*2:trunc(ih*$SCALE/2)*2:flags=lanczos,\
tpad=stop_mode=clone:stop_duration=$HOLD_SEC,format=yuv420p" \
  -c:v libx264 -crf "$CRF" -pix_fmt yuv420p -movflags +faststart "$OUT_FILE"

echo "Fertig: $OUT_FILE"
