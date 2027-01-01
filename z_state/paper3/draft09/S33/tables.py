"""Offline XeLaTeX table generator. Run in this directory."""
import csv
def esc(s):
    return ''.join(('\\' if c in '&%#$' else '')+c for c in s)
with open('matrix.tsv', encoding='utf8') as src:
    rows={r['id']:r for r in csv.DictReader(src,delimiter='|')}
sets=['RF RO JI NI FI','LI WP CH KI CL','CK FR DZ RB PO','DO SP KA GC','FU NE YA']
assert [k for group in sets for k in group.split()]==list(rows)
for i,group in enumerate(sets,1):
    with open('table%d.tex'%i,'w',encoding='utf8') as f:
        def p(s): print(s,file=f)
        p(r'{\fontsize{10}{13.1}\selectfont\begin{tabular}{@{}>{\raggedright\arraybackslash}p{.48\linewidth}@{\hspace{.035\linewidth}}>{\raggedright\arraybackslash}p{.48\linewidth}@{}}\toprule \textbf{Что есть в источнике}&\textbf{Сопоставление с DRAFT09}\\')
        for k in group.split():
            r=rows[k]; d=r['doi']; v=r['version']
            p(r'\midrule\multicolumn{2}{@{}>{\raggedright\arraybackslash}p{.995\linewidth}@{}}{\textbf{\color{sea}'+k+' / '+r['level']+r'\quad '+esc(r['source'])+r'}\enspace '+esc(r['locator'])+r'\newline\href{https://doi.org/'+d+'}{DOI '+d+'}'+(r'\qquad\href{https://arxiv.org/abs/'+v+r'}{arXiv '+v+'}' if v else '')+r'}\\[3pt]')
            p(esc(r['prior'])+' & '+esc(r['comparison'])+r'\\[3pt]')
        p(r'\bottomrule\end{tabular}\par}')
