#!/usr/bin/env bash
# Render the course animations (manimgx scenes) into animations/rendered/.
#
#   animations/scenes/<name>.py     one concept animation per file
#                                   -> animations/rendered/<name>.mp4
#   animations/scenes/equations.py  one walkthrough per numbered equation of
#                                   stats.md (from animations/equations/equations.json)
#                                   -> animations/rendered/equations/eq_<number>.mp4
#
# The notebooks embed these files (course.show_animation, course.show_equations
# in Python; course$show_animation, course$show_equations in R), and the
# videos stay in animations/rendered/ for reuse anywhere else.
#
# Everything runs inside the course's Python image (learn-stats-py:1.0, which
# has manimgx), as your own user; nothing is installed on the host. manimgx
# draws on the CPU when there is no GPU.
#
# Usage:
#   tools/build_animations.sh                 # every concept scene and every equation
#   tools/build_animations.sh concepts        # concept scenes only
#   tools/build_animations.sh equations       # equation walkthroughs only
#   tools/build_animations.sh sampling_distribution   # one concept scene
#   tools/build_animations.sh equations 7.1 8.7       # some equations
set -uo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
IMAGE="learn-stats-py:1.0"
WHAT="${1:-all}"
shift || true
SIZE="1280x720"
FPS=24
CRF=28              # flat-colour graphics stay sharp at this quality, files stay small
JOBS=4
mkdir -p "$ROOT/animations/rendered/equations"

python3 "$ROOT/tools/extract_equations.py" >/dev/null

run_in_image() {
  docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -v "$ROOT":/work -w /work "$IMAGE" bash -c "$1"
}

# Render inside a scratch copy of animations/scenes, so storyboards and other
# byproducts never land in the repository; copy back only the MP4.
render_script='
set -u
scratch=$(mktemp -d)
cp -r /work/animations/scenes/. "$scratch/"
mkdir -p "$scratch/../equations" 2>/dev/null
cp -r /work/animations/equations/. "$scratch/../equations/" 2>/dev/null || true
cd "$scratch"
render_one() {          # $1 = file, $2 = scene class, $3 = output path (relative to /work)
  if out=$(manimgx render "$1" "$2" -r '"$SIZE"' --fps '"$FPS"' --crf '"$CRF"' 2>&1); then
    cp "$2.mp4" "/work/$3" && echo "  ok    $3"
    echo "$out" | grep -A3 "^layout: [1-9]" | sed "s/^/        /" | head -4
  else
    echo "  FAIL  $3"; echo "$out" | tail -5 | sed "s/^/        /"
  fi
}
export -f render_one
'

if [ "$WHAT" = all ] || [ "$WHAT" = concepts ] || { [ "$WHAT" != equations ] && [ -n "$WHAT" ]; }; then
  if [ "$WHAT" = all ] || [ "$WHAT" = concepts ]; then
    files=$(cd "$ROOT/animations/scenes" && ls *.py | grep -v -e '^course_style.py$' -e '^equations.py$')
  else
    files="$WHAT.py"
  fi
  echo "Concept animations:"
  jobs_list=""
  for f in $files; do
    class=$(grep -m1 -oP '^class \K\w+(?=\(m\.(ThreeD|MovingCamera)?Scene\))' "$ROOT/animations/scenes/$f")
    [ -z "$class" ] && { echo "  skip  $f (no Scene class)"; continue; }
    jobs_list+="${f} ${class} animations/rendered/${f%.py}.mp4"$'\n'
  done
  run_in_image "$render_script
printf '%s' '$jobs_list' | xargs -P $JOBS -L 1 bash -c 'render_one \"\$0\" \"\$1\" \"\$2\"'"
fi

if [ "$WHAT" = all ] || [ "$WHAT" = equations ]; then
  if [ "$#" -gt 0 ]; then
    numbers="$*"
  else
    numbers=$(python3 -c "import json; print(' '.join(e['number'] for e in json.load(open('$ROOT/animations/equations/equations.json'))))")
  fi
  echo "Equation walkthroughs:"
  jobs_list=""
  for n in $numbers; do
    id=${n//./_}
    jobs_list+="equations.py Eq_${id} animations/rendered/equations/eq_${id}.mp4"$'\n'
  done
  run_in_image "$render_script
printf '%s' '$jobs_list' | xargs -P $JOBS -L 1 bash -c 'render_one \"\$0\" \"\$1\" \"\$2\"'"
fi
