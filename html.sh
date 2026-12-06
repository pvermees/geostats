#!/usr/bin/env bash
# Convert the LaTeX notes (latex/geostats.tex) to a HTML website in html/.
#
# Usage: ./html.sh            (run from anywhere; open html/index.html)
# Requires: make4ht (TeX Live), pdftocairo (poppler-utils), python3.
# Set KEEP_BUILD=1 to keep the temporary build folder (for debugging).
#
# The conversion happens in a temporary copy of latex/ and figures/, so
# the sources are never modified. In that copy:
#  - the PDF figures are converted to (compacted) SVG, which browsers
#    can display;
#  - the dice (\Cube from ifsym) become Unicode die faces and the custom
#    \bbordermatrix becomes standard arrays, so MathJax can render them;
# make4ht then writes one HTML page per chapter, with MathJax equations.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="$ROOT/html"
for cmd in make4ht pdftocairo python3; do
    command -v "$cmd" > /dev/null || { echo "html.sh: $cmd not found" >&2; exit 1; }
done

BUILD="$(mktemp -d)"
[ -n "${KEEP_BUILD:-}" ] && echo "build folder: $BUILD" || trap 'rm -rf "$BUILD"' EXIT
cp -r "$ROOT/latex" "$ROOT/figures" "$BUILD/"
rm -f "$BUILD"/latex/*.{aux,log,out,toc,pdf}

echo "Converting figures to SVG ..."
for f in "$BUILD"/figures/*.pdf; do
    pdftocairo -svg "$f" "${f%.pdf}.svg"
done
python3 - "$BUILD"/figures/*.svg <<'PYTHON'
import re, sys

# pdftocairo writes verbose SVG: shrink it (to about 40%) without visible
# change by rounding coordinates to 0.01 pt and moving the style attributes
# that are repeated on every element into CSS classes
NUM = re.compile(r'-?\d+\.?\d*(?:e-?\d+)?')
PRES = ('fill', 'fill-rule', 'fill-opacity', 'stroke', 'stroke-width',
        'stroke-linecap', 'stroke-linejoin', 'stroke-opacity',
        'stroke-miterlimit', 'stroke-dasharray', 'stroke-dashoffset')
ATTR = re.compile(r'\s([a-zA-Z:-]+)="([^"]*)"')

def fmt(m):
    s = ('%.2f' % round(float(m.group(0)), 2)).rstrip('0').rstrip('.')
    if s in ('-0', ''): s = '0'
    if s.startswith('0.'): s = s[1:]
    elif s.startswith('-0.'): s = '-' + s[2:]
    return s

def pathdata(d):
    d = NUM.sub(fmt, d)
    d = re.sub(r'\s*([A-Za-z])\s*', r'\1', d)
    d = re.sub(r' (?=-)', '', d)
    d = re.sub(r'(\.\d+) (?=\.)', r'\1', d)
    return d.strip()

def colour(v):
    m = re.fullmatch(r'rgb\(([\d.]+)%,\s*([\d.]+)%,\s*([\d.]+)%\)', v)
    if not m: return v
    return '#%02x%02x%02x' % tuple(round(float(x) * 2.55) for x in m.groups())

def minify(s):
    classes = {}
    def element(m):
        tag, attrs, end = m.group(1), m.group(2), m.group(3)
        style, keep = [], []
        for k, v in ATTR.findall(' ' + attrs):
            if k in PRES:
                style.append('%s:%s' % (k, colour(v)))
            elif k == 'd':
                keep.append('d="%s"' % pathdata(v))
            else:
                keep.append('%s="%s"' % (k, v))
        if style:
            c = classes.setdefault(';'.join(style), 'c%d' % len(classes))
            keep.insert(0, 'class="%s"' % c)
        return '<%s %s%s>' % (tag, ' '.join(keep), end)
    s = re.sub(r'<(path|use|rect|g|circle|line|polyline|polygon|image)\s([^>]*?)\s*(/?)>',
               element, s)
    s = re.sub(r'>\s+<', '><', s)
    css = ''.join('.%s{%s}' % (c, k) for k, c in classes.items())
    return re.sub(r'(<svg[^>]*>)', r'\1<style>' + css.replace('\\', r'\\') + '</style>', s, count=1)

for f in sys.argv[1:]:
    s = open(f, encoding='utf-8').read()
    open(f, 'w', encoding='utf-8').write(minify(s))
PYTHON

python3 - "$BUILD"/latex/*.tex <<'PYTHON'
import re, sys, pathlib

DICE = {str(i): chr(0x2680 + i - 1) for i in range(1, 7)}

def group_end(s, i):
    """index just after the brace group that opens at s[i] == '{'"""
    depth = 0
    for j in range(i, len(s)):
        if s[j] == '{':
            depth += 1
        elif s[j] == '}':
            depth -= 1
            if depth == 0:
                return j + 1
    raise ValueError('unbalanced braces')

def bordermatrix(body):
    """\\bbordermatrix{ & h1 & h2 \\cr r1 & a & b \\cr ...} as MathJax arrays:
    column headers above and row labels left of a bracketed matrix. The
    columns are aligned by padding every column to the width of its widest
    entry (\\hphantom) and every row to the height of its tallest entry."""
    rows = [r for r in re.split(r'\\cr', body) if r.strip()]
    cells = [[c.strip() for c in r.split('&')] for r in rows]
    ncol = max(len(r) for r in cells)
    cells = [[('' if c == '~' else c) for c in r + [''] * (ncol - len(r))]
             for r in cells]
    head = cells[0][1:]
    labels = [r[0] for r in cells[1:]]
    data = [r[1:] for r in cells[1:]]
    m = ncol - 1
    width = ['\\hphantom{\\begin{matrix}' +
             '\\\\'.join([head[j]] + [r[j] for r in data]) +
             '\\end{matrix}}' for j in range(m)]
    height = ['\\vphantom{' + ''.join(r) + labels[i] + '}'
              for i, r in enumerate(data)]
    def pad(phantom, x):
        return '\\overset{\\textstyle' + phantom + '}{' + (x or '{}') + '}'
    hdr = '&'.join(pad(width[j], head[j]) for j in range(m))
    lab = '\\\\'.join((pad('\\hphantom{}', labels[i]) if i == 0 else labels[i])
                      + height[i] for i in range(len(data)))
    dat = '\\\\'.join(
        '&'.join((pad(width[j], r[j]) if i == 0 else r[j]) +
                 (height[i] if j == 0 else '') for j in range(m))
        for i, r in enumerate(data))
    cs = 'c' * m
    return ('{\\begin{array}{@{}c@{}c@{}}'
            '&\\begin{array}{' + cs + '}' + hdr + '\\end{array}\\\\'
            '\\begin{array}{c}' + lab + '\\end{array}&'
            '\\left[\\begin{array}{' + cs + '}' + dat + '\\end{array}\\right]'
            '\\end{array}}')

def unmbox(s):
    """MathJax cannot typeset \\big inside \\mbox: drop such \\mbox"""
    out, i = [], 0
    while True:
        k = s.find('\\mbox{', i)
        if k < 0:
            break
        b = k + len('\\mbox')
        e = group_end(s, b)
        out.append(s[i:k])
        out.append(s[b:e] if '\\big' in s[b:e] else s[k:e])
        i = e
    out.append(s[i:])
    return ''.join(out)

def process(s):
    s = unmbox(s)
    s = re.sub(r'\\raisebox\{-?[\d.]+pt\}\{((?:\s*\\Cube\{\d\})+\s*)\}', r'\1', s)
    s = re.sub(r'\\Cube\{(\d)\}', lambda m: DICE[m.group(1)], s)
    out, i = [], 0
    while True:
        k = s.find('\\bbordermatrix', i)
        if k < 0:
            break
        b = s.index('{', k)
        if s.startswith('\\bbordermatrix#1', k):  # the definition itself
            out.append(s[i:b])
            i = b
            continue
        e = group_end(s, b)
        out += [s[i:k], bordermatrix(s[b + 1:e - 1])]
        i = e
    out.append(s[i:])
    return ''.join(out)

for f in sys.argv[1:]:
    p = pathlib.Path(f)
    old = p.read_text(encoding='utf-8')
    new = process(old)
    if new != old:
        p.write_text(new, encoding='utf-8')
PYTHON

cat > "$BUILD/latex/html.cfg" <<'CFG'
\Preamble{xhtml,mathjax,2,fn-in}
% figures: use the SVG copies of the PDF figures, scaled to the same
% fraction of the text width as in the PDF version of the notes
\def\SvgFigure{\Picture[\csname a:GraphicsAlt\endcsname]%
  {{\csname Gin@base\endcsname.svg} \csname a:Gin-dim\endcsname}}
\Configure{graphics*}{pdf}{\SvgFigure}
\Configure{graphics*}{PDF}{\SvgFigure}
\ExplSyntaxOn
\Configure{Gin-dim}{class="graphics"~style="width:\fp_eval:n
  {round(100*\use:c{Gin@req@width}/\HtmlTextWidth,1)}\char_generate:nn{`\%}{12}"}
\ExplSyntaxOff
% work around a tex4ht bug: \cline refers to an undefined colour
\expandafter\def\csname hline:color\endcsname{currentColor}
% symbols that tex4ht cannot draw
\DeclareUnicodeCharacter{2680}{\HCode{&\#x2680;}}
\DeclareUnicodeCharacter{2681}{\HCode{&\#x2681;}}
\DeclareUnicodeCharacter{2682}{\HCode{&\#x2682;}}
\DeclareUnicodeCharacter{2683}{\HCode{&\#x2683;}}
\DeclareUnicodeCharacter{2684}{\HCode{&\#x2684;}}
\DeclareUnicodeCharacter{2685}{\HCode{&\#x2685;}}
\renewcommand\usymH[2]{\HCode{<span style="font-size:#2">&\#x#1;</span>}}
% MathJax numbers the equations; LaTeX restarts the numbering in every
% chapter and every chapter is one page, so prefix the chapter number
% (taken from the page title) to match the numbers in the references
\Configure{MathJaxConfig}{{
  tex: {
    packages: {"[+]": ["tagformat"]},
    tags: "ams",
    tagformat: {
      number: function (n) {
        var chapter = parseInt(document.title);
        return isNaN(chapter) ? String(n) : chapter + "." + n;
      }
    },
    macros: {
      gap: "\\hspace{4pt}",
      tgap: "\\hspace{1pt}"
    }
  }
}}
\Configure{TITLE+}{Statistics for geoscientists}
\Css{body{max-width:50em;margin:0 auto;padding:0 1em;line-height:1.4;}}
\Css{img{max-width:100\%;height:auto;}}
\Css{mjx-container[display="true"]{overflow-x:auto;overflow-y:hidden;}}
\Css{pre.fancyvrb{overflow-x:auto;}}
\begin{document}
\edef\HtmlTextWidth{\the\textwidth}
\EndPreamble
CFG

echo "Running make4ht ..."
(cd "$BUILD/latex" && make4ht -c html.cfg geostats.tex) \
    > "$BUILD/make4ht.log" 2>&1 || {
    tail -40 "$BUILD/make4ht.log" >&2
    echo "html.sh: make4ht failed" >&2
    exit 1
}

# assemble the website: html/index.html plus one page per chapter in
# html/latex/, which refer to the figures in html/figures/
find "$OUT" -mindepth 1 -maxdepth 1 ! -name .gitignore -exec rm -rf {} +
mkdir -p "$OUT/latex" "$OUT/figures"
cd "$BUILD/latex"
cp ./*.html ./*.css "$OUT/latex/"
shopt -s nullglob
for f in ./*x.svg ./*x.png; do cp "$f" "$OUT/latex/"; done   # tex4ht pictures
shopt -u nullglob
cp "$BUILD"/figures/*.svg "$BUILD"/figures/*.png "$OUT/figures/"
cd "$OUT/latex"
mv geostats.html index.html
sed -i 's/\(href=["'"'"']\)geostats\.html/\1index.html/g' ./*.html
cat > "$OUT/index.html" <<'HTML'
<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>Statistics for geoscientists</title>
<meta http-equiv="refresh" content="0; url=latex/index.html"></head>
<body><a href="latex/index.html">Statistics for geoscientists</a></body></html>
HTML
echo "Done: open $OUT/index.html"
