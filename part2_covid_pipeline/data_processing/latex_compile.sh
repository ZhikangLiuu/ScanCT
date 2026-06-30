#!/bin/bash
export PATH=/path/to/home/bin:$PATH

# ps2pdf is not in PATH; use gs directly
GS=/path/to/ghostscript/gs

compile_one() {
    local dir="$1"
    local tex="$dir/latex.tex"

    if [ ! -f "$tex" ]; then
        echo "[SKIP] No latex.tex in $dir"
        return
    fi

    echo "[INFO] Compiling: $dir"
    cd "$dir" || return

    latex -interaction=nonstopmode latex.tex > /dev/null 2>&1
    if [ ! -f latex.dvi ]; then
        echo "[FAIL] latex step failed in $dir"
        cd - > /dev/null; return
    fi

    # ✅ 加 -D 600 提高 dvips 分辨率
    dvips -D 600 -o latex.ps latex.dvi > /dev/null 2>&1
    if [ ! -f latex.ps ]; then
        echo "[FAIL] dvips step failed in $dir"
        cd - > /dev/null; return
    fi

    # use gs directly (ps2pdf not in PATH)
    "$GS" -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -dPDFSETTINGS=/prepress \
        -sOutputFile=latex.pdf latex.ps > /dev/null 2>&1
    if [ -f latex.pdf ]; then
        echo "[DONE] $dir/latex.pdf"
    else
        echo "[FAIL] ps2pdf step failed in $dir"
    fi

    cd - > /dev/null
}

BASE=/path/to/project/2026_work/covid_data_fromtian
SEARCH_ROOT="${1:-$BASE}"

find "$SEARCH_ROOT" -name "latex.tex" | sort | while read -r tex; do
    compile_one "$(dirname "$tex")"
done