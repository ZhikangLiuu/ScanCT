#!/bin/bash
export PATH=/path/to/home/bin:$PATH

compile_one() {
    local dir="$1"
    local tex="$dir/latex.tex"

    if [ ! -f "$tex" ]; then
        echo "[SKIP] No latex.tex in $dir"
        return
    fi

    echo "[INFO] Compiling: $dir"
    cd "$dir" || return

    # ✅ 直接 xelatex，原生矢量 PDF，不经过 dvips/ps2pdf
    xelatex -interaction=nonstopmode latex.tex > /dev/null 2>&1
    
    if [ -f latex.pdf ]; then
        echo "[DONE] $dir/latex.pdf"
    else
        echo "[FAIL] xelatex failed in $dir"
        # 打开日志看错误
        tail -20 latex.log
    fi

    cd - > /dev/null
}

BASE=/path/to/project/2026_work/covid_data_fromtian
SEARCH_ROOT="${1:-$BASE}"

find "$SEARCH_ROOT" -name "latex.tex" | sort | while read -r tex; do
    compile_one "$(dirname "$tex")"
done