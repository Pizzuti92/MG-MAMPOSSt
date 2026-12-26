#!/bin/bash
# Build the API documentation: docs/html/index.html and "API Documentation.pdf".
# Requires Doxygen, LaTeX and python3. Usage, from the main folder: bash docs/build.sh
set -e
cd "$(dirname "$0")/.."
rm -rf docs/html docs/latex
doxygen docs/Doxyfile
# the groups of routines become chapters; the list of topics is already in the contents
python3 - <<'PY'
import re, glob
f = 'docs/latex/refman.tex'
s = open(f, encoding='utf-8').read()
s = re.sub(r'\\chapter\{(Topic|Module) Index\}\s*\\input\{(topics|modules)\}\s*', '', s)
s = re.sub(r'\\chapter\{(Topic|Module) Documentation\}\s*', '', s)
s = s.replace('\\documentclass[twoside]{book}', '\\documentclass[openany]{book}')
s = re.sub(r'\\clearemptydoublepage(?=\s*\n)', r'\\clearpage', s)
open(f, 'w', encoding='utf-8').write(s)
f = 'docs/latex/index.tex'
s = open(f, encoding='utf-8').read()
s = re.sub(r'\\doxysection\{\\texorpdfstring\{(.*?)\}\{(.*?)\}\}', r'\\routine{\1}{\2}', s)
# tables with horizontal rules only
s = re.sub(r'spread 0pt \[c\]\{\*\{(\d)\}\{\|X\[-1\]\}\|\}', r'spread 0pt [l]{*{\1}{X[-1,l]}}', s)
open(f, 'w', encoding='utf-8').write(s)
for f in glob.glob('docs/latex/group__*.tex'):
    s = open(f, encoding='utf-8').read()
    s = re.sub(r'\\doxysection\{', r'\\chapter{', s, count=1)
    s = re.sub(r'\\doxysubsection\{Detailed Description\}\s*', '', s)
    s = re.sub(r'\\doxysubsection\{(?:Function(?:/\\\+Subroutine)?) Documentation\}', r'\\routinesstart', s)
    s = re.sub(r'\\doxysubsubsection\{\\texorpdfstring\{(.*?)\}\{(.*?)\}\}', r'\\routine{\1}{\2}', s)
    s = re.sub(r'\{\\footnotesize\\ttfamily (.*?\)|.*?)\}[ \t]*\n', r'\\signature{\1}\n', s)
    # the short description of the group is already above the list of the routines
    m = re.search(r'\\chapter\{.*?\n(.*?)\\doxysub', s, re.S)
    brief = [l.strip() for l in m.group(1).split('\n') if l.strip() and l.strip()[0] not in '\\%'] if m else []
    for l in brief:
        k = s.find(l, m.end(1))
        if k > 0: s = s[:k] + s[k+len(l):]
    open(f, 'w', encoding='utf-8').write(s)
PY
# Doxygen reads as comments the lines of the examples starting with "call"
python3 - <<'PY'
import re, glob
def sub(pattern, repl, files):
    for f in glob.glob(files):
        s = open(f, encoding='utf-8').read()
        t = re.sub(pattern, repl, s)
        if t != s: open(f, 'w', encoding='utf-8').write(t)
sub(r'\\DoxyCodeLine\{\\textcolor\{comment\}\{call(.*)\}\}', r'\\DoxyCodeLine{\\textcolor{keyword}{call}\1}', 'docs/latex/*.tex')
sub(r'<span class="comment">call(.*?)</span>', r'<span class="keyword">call</span>\1', 'docs/html/*.html')
PY
make -C docs/latex > /dev/null 2>&1 || true
[ -f docs/latex/refman.pdf ] || { grep -A5 "^!" docs/latex/refman.log | head -40; exit 1; }
if grep -q "^!" docs/latex/refman.log; then echo "LaTeX errors, see docs/latex/refman.log"; fi
cp docs/latex/refman.pdf "API Documentation.pdf"
echo 'Written: "API Documentation.pdf" and docs/html/index.html'
