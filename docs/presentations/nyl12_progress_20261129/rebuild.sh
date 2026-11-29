#!/usr/bin/env bash
# Rebuild frozen presentation inputs; no scientific calculations are rerun.
set -euo pipefail
deck_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "$deck_dir/../../.." && pwd)
build_date=$(TZ=America/New_York date +%Y%m%d)
build_stamp=$(TZ=America/New_York date +%Y%m%dT%H%M%S)
output_base="$deck_dir/Nyl12_PA6_progress_${build_date}"
archive_dir="$repo_root/clutter/presentation_rebuilds/nyl12_${build_stamp}"
cd "$repo_root"
for artifact in "$deck_dir"/Nyl12_PA6_progress_*.pptx "$deck_dir"/Nyl12_PA6_progress_*.pdf "$deck_dir"/Nyl12_PA6_progress_*.build.json "$deck_dir/rendered"; do
    [[ -e "$artifact" ]] || continue
    mkdir -p "$archive_dir"
    mv "$artifact" "$archive_dir/"
done
PYTHONPATH="$deck_dir/evidence/build_source" uv run --offline --no-project --with python-pptx==1.0.2 python "$deck_dir/build_deck.py" --source "$deck_dir/slides.json" --output "$output_base.pptx"
libreoffice -env:UserInstallation=file:///tmp/nyl12_progress_20261129_final --headless --convert-to pdf --outdir "$deck_dir" "$output_base.pptx"
mkdir -p "$deck_dir/rendered"
pdftoppm -png -r 90 "$output_base.pdf" "$deck_dir/rendered/slide"
uv run --offline --no-project --with python-pptx==1.0.2 python scripts/make_presentation_contact_sheet.py --source-dir "$deck_dir/rendered" --output "$deck_dir/rendered/contact_sheet.png"
(
    cd "$deck_dir"
    sha256sum "$(basename "$output_base.pptx")" "$(basename "$output_base.pdf")" > DOWNLOAD.sha256
)
