# -*- coding: utf-8 -*-
"""Genera el .docx del informe a partir del markdown.

Se ejecuta desde ChronoRepair-HM/ (no desde docs/):

    ../venv/bin/python docs/md2docx.py
    cd docs && soffice --headless --convert-to 'docx:MS Word 2007 XML' --outdir . _informe.html
    mv _informe.docx resultados_I125_nanoparticulas.docx && rm _informe.html

Tres cosas que hay que mantener, aprendidas a base de verlo salir mal:
  - Las figuras se incrustan en data URI. Con <img src="figs/..."> LibreOffice escribe
    r:link y el .docx se queda dependiendo de ficheros externos.
  - La anchura va en PIXELES como atributo. Con CSS en cm, LibreOffice usa el tamaño
    nativo del PNG y la figura se sale del margen derecho.
  - Los recuadros son una tabla de una celda con atributos bgcolor/border explicitos.
    Un <div> con borde CSS se importa como un borde POR LINEA, y el selector de clase
    para el fondo se ignora.
"""
import re, sys, html as H, base64, os, struct

def _img(src, alt=''):
    # Incrustar en data URI: con <img src="figs/..."> LibreOffice escribe r:link y el .docx
    # queda dependiendo de ficheros externos. Asi viaja solo.
    path = os.path.join('docs', src)
    raw = open(path,'rb').read()
    # Anchura/altura explicitas EN PIXELES. Con solo CSS en cm, LibreOffice usa el tamaño nativo
    # del PNG (1920 px) y la figura se sale del margen derecho. 612 px = 16,2 cm a 96 ppp.
    w0, h0 = struct.unpack('>II', raw[16:24])
    W = 612
    Hh = int(round(h0 * W / w0))
    b64 = base64.b64encode(raw).decode('ascii')
    return ('<img src="data:image/png;base64,%s" alt="%s" width="%d" height="%d"/>'
            % (b64, H.escape(alt, quote=True), W, Hh))


# Fichero de entrada: por defecto el informe de resultados, para no cambiar el comando documentado
# arriba. Un argumento opcional permite convertir otro markdown de docs/, p. ej.
#     ../venv/bin/python docs/md2docx.py docs/comparativa_chronorepair_medras_damaris.md
# El HTML intermedio sale siempre en docs/_informe.html; el .docx se obtiene con soffice igual.
SRC = sys.argv[1] if len(sys.argv) > 1 else 'docs/resultados_I125_nanoparticulas.md'
src = open(SRC, encoding='utf-8').read()
lines = src.split('\n')

def inline(t):
    t = H.escape(t, quote=False)
    t = re.sub(r'!\[([^\]]*)\]\(([^)]+)\)', lambda m: _img(m.group(2), m.group(1)), t)
    t = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'<a href="\2">\1</a>', t)
    t = re.sub(r'`([^`]+)`', r'<span class="c">\1</span>', t)
    t = re.sub(r'\*\*([^*]+)\*\*', r'<b>\1</b>', t)
    t = re.sub(r'(?<!\*)\*([^*]+)\*(?!\*)', r'<i>\1</i>', t)
    return t

out, i = [], 0
def table(i):
    rows = []
    while i < len(lines) and lines[i].startswith('|'):
        rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')]); i += 1
    if len(rows) >= 2 and set(rows[1][0]) <= set('-: '):
        head, body = rows[0], rows[2:]
    else:
        head, body = None, rows
    s = ['<table>']
    if head and any(h for h in head):
        s.append('<tr>' + ''.join(f'<th>{inline(c)}</th>' for c in head) + '</tr>')
    for r in body:
        s.append('<tr>' + ''.join(f'<td>{inline(c)}</td>' for c in r) + '</tr>')
    s.append('</table>')
    return '\n'.join(s), i

while i < len(lines):
    ln = lines[i]
    if ln.startswith('|'):
        t, i = table(i); out.append(t); continue
    if ln.startswith('```'):
        i += 1; buf = []
        while i < len(lines) and not lines[i].startswith('```'):
            buf.append(H.escape(lines[i])); i += 1
        i += 1
        out.append('<pre>' + '\n'.join(buf) + '</pre>'); continue
    if ln.startswith('> '):
        buf = []
        while i < len(lines) and (lines[i].startswith('> ') or lines[i] == '>'):
            buf.append(lines[i][2:] if len(lines[i]) > 1 else ''); i += 1
        sub, j = [], 0
        while j < len(buf):
            b = buf[j]
            if b.startswith('|'):
                saved = lines[:]; 
                k = j; rows = []
                while k < len(buf) and buf[k].startswith('|'): rows.append(buf[k]); k += 1
                globals()['lines'] = rows
                t, _ = table(0); globals()['lines'] = saved
                sub.append(t); j = k; continue
            if b.startswith('### '):
                sub.append(f'<h4>{inline(b[4:])}</h4>'); j += 1; continue
            if b.strip():
                # Juntar las lineas seguidas en UN parrafo. Una por linea parte las frases a
                # mitad, porque el fuente lleva saltos duros a 100 columnas.
                acc = []
                while j < len(buf) and buf[j].strip() and not buf[j].startswith(('### ', '|')):
                    acc.append(buf[j].strip()); j += 1
                sub.append('<p>' + inline(' '.join(acc)) + '</p>')
                continue
            j += 1
        out.append('<table class="qt" width="100%" cellpadding="9" cellspacing="0" border="1" '
                   'bordercolor="#f47230"><tr><td class="q" bgcolor="#fdf4ee" '
                   'style="background-color:#fdf4ee;border-left:3pt solid #f47230">'
                   + ''.join(sub) + '</td></tr></table>'); continue
    m = re.match(r'^(#{1,4}) (.*)', ln)
    if m:
        lv = len(m.group(1)); out.append(f'<h{lv}>{inline(m.group(2))}</h{lv}>'); i += 1; continue
    if ln.strip() == '---':
        out.append('<hr/>'); i += 1; continue
    if re.match(r'^[-*] |^\d+\. ', ln):
        tag = 'ul' if re.match(r'^[-*] ', ln) else 'ol'
        items = []
        while i < len(lines) and (re.match(r'^[-*] |^\d+\. ', lines[i]) or
                                  (lines[i].startswith('   ') and items)):
            if re.match(r'^[-*] |^\d+\. ', lines[i]):
                items.append(re.sub(r'^([-*] |\d+\. )', '', lines[i]))
            else:
                items[-1] += ' ' + lines[i].strip()
            i += 1
        out.append(f'<{tag}>' + ''.join(f'<li>{inline(x)}</li>' for x in items) + f'</{tag}>')
        continue
    if ln.strip() == '':
        i += 1; continue
    buf = []
    while i < len(lines) and lines[i].strip() and not re.match(r'^(#{1,4} |\||> |```|---$|[-*] |\d+\. )', lines[i]):
        buf.append(lines[i]); i += 1
    para = ' '.join(buf)
    cls = ' class="cap"' if para.startswith('*') and para.rstrip().endswith('*') else ''
    if para.strip().startswith('<img') or '![' in para:
        out.append(f'<p class="fig">{inline(para)}</p>')
    else:
        out.append(f'<p{cls}>{inline(para)}</p>')

CSS = """
body{font-family:'Calibri','Carlito',sans-serif;font-size:10.5pt;color:#191919;line-height:1.42}
h1{font-size:19pt;color:#0f4a96;margin:0 0 4pt 0;line-height:1.2}
h2{font-size:14pt;color:#1b64be;margin:20pt 0 6pt 0;border-bottom:1px solid #cce3fd;padding-bottom:3pt}
h3{font-size:11.5pt;color:#191919;margin:13pt 0 4pt 0}
h4{font-size:10.5pt;color:#0f4a96;margin:8pt 0 3pt 0}
p{margin:0 0 7pt 0;text-align:justify}
p.cap{font-size:9pt;color:#666666;font-style:italic;text-align:left;margin:2pt 0 11pt 0}
p.fig{text-align:center;margin:10pt 0 2pt 0}
img{width:16.2cm}
table{border-collapse:collapse;margin:4pt 0 11pt 0;font-size:9.5pt;width:100%}
th{background:#cce3fd;color:#0f4a96;border:0.5pt solid #84b9f3;padding:3.5pt 5pt;text-align:left}
td{border:0.5pt solid #b6d5f8;padding:3.5pt 5pt;vertical-align:top}
table.qt{border-collapse:collapse;width:100%;margin:10pt 0 13pt 0}
td.q{border:0.5pt solid #f6c4a3;border-left:3pt solid #f47230;background:#fdf4ee;padding:8pt 11pt}
td.q p{margin:0 0 5pt 0;text-align:justify}
td.q p:last-child{margin-bottom:0}
td.q h4{margin:0 0 5pt 0}
pre{font-family:'Consolas','DejaVu Sans Mono',monospace;font-size:9pt;background:#f4f6f8;
 border:0.5pt solid #d8dde2;padding:6pt 8pt;margin:4pt 0 11pt 0}
.c{font-family:'Consolas','DejaVu Sans Mono',monospace;font-size:9.2pt;color:#1b64be}
hr{border:0;border-top:0.5pt solid #d8dde2;margin:16pt 0}
li{margin-bottom:4pt;text-align:justify}
a{color:#1b64be}
"""
open('docs/_informe.html','w',encoding='utf-8').write(
 '<!DOCTYPE html><html><head><meta charset="utf-8"/>'
 '<title>Supervivencia clonogenica simulada I-125 con nanoparticulas</title>'
 f'<style>@page{{size:A4;margin:2.1cm 2.2cm}}{CSS}</style></head><body>'
 + '\n'.join(out) + '</body></html>')
print('HTML generado:', sum(len(o) for o in out), 'caracteres,', len(out), 'bloques')
