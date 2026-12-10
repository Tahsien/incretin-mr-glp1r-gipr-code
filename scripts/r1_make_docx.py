"""Revision 1: convert manuscript/main.tex to Word (DOM requires a .docx). Expands macros, flattens floats for pandoc, numbers captions."""
import re, subprocess
s = open('manuscript/main.tex').read(); body = s[s.index(r'\begin{document}'):]
body = body.replace(r'\GLP{}', r'\textit{GLP1R}').replace(r'\GIP{}', r'\textit{GIPR}').replace(r'\runningtitle', 'Incretin receptor genetics and drug safety signals')
body = re.sub(r'\\ci\{([^}]*)\}\{([^}]*)\}', r'\1--\2', body); body = re.sub(r'\\supp\{([^}]*)\}', r'\1', body)
body = body.replace(r'\ifsubmission\else\twocolumn[{\fi', '').replace(r'\ifsubmission\else\vspace{1.0em}}]\fi', '')
body = re.sub(r'\\begin\{tcolorbox\}\[[^\]]*\]', '', body).replace(r'\end{tcolorbox}', '')
body = re.sub(r'\\begin\{minipage\}\{[^}]*\}', '', body).replace(r'\end{minipage}', '')
body = re.sub(r'\{\\color\{dombar\}\\rule\[[^\]]*\]\{[^}]*\}\{[^}]*\}\}', '', body)
for a in [r'\begin{threeparttable}', r'\end{threeparttable}', r'\begin{tablenotes}\scriptsize', r'\begin{tablenotes}\footnotesize', r'\end{tablenotes}',
          r'\centering\scriptsize', r'\centering\small', r'\setlength{\tabcolsep}{3.2pt}']: body = body.replace(a, '')
body = body.replace(r'\begin{tabularx}{\textwidth}{@{}X r c c c c c c c c c@{}}', r'\begin{tabular}{lrccccccccc}')
body = body.replace(r'\begin{tabularx}{\linewidth}{@{}X c c c c c c@{}}', r'\begin{tabular}{lcccccc}').replace(r'\end{tabularx}', r'\end{tabular}')
body = re.sub(r'\\makecell\{([^}]*)\}', lambda m: m.group(1).replace(r'\\', ' '), body); body = re.sub(r'\\cmidrule\([^)]*\)\{[^}]*\}', '', body)
body = body.replace(r'\item ', '\n\n').replace('{figures/', '{../figures/').replace('.pdf}', '.png}')
body = body.replace(r'\begin{table*}[!t]', r'\begin{table}').replace(r'\end{table*}', r'\end{table}').replace(r'\begin{table}[!t]', r'\begin{table}')
body = body.replace(r'\begin{figure*}[!t]', r'\begin{figure}').replace(r'\end{figure*}', r'\end{figure}')
parts = re.split(r'(\\begin\{(?:figure|table)\})', body); res = parts[0]; fi = ti = 0
for i in range(1, len(parts), 2):
    env, b = parts[i], parts[i + 1]
    if 'figure' in env: fi += 1; b = b.replace(r'\caption{', rf'\caption{{FIGURE {fi}. ', 1); res += env + b
    else:
        ti += 1; c = re.search(r'\\caption\{([^}]*)\}', b); b = b.replace(c.group(0), ''); res += rf'\textbf{{TABLE {ti}. {c.group(1)}}}' + '\n\n' + env + b
open('manuscript/word/main_pandoc.tex', 'w').write('\\documentclass{article}\n\\usepackage{graphicx}\n' + res)
bib = open('manuscript/references.bib').read().replace(' and others}', ' and {et al.}}'); open('manuscript/word/refs_word.bib', 'w').write(bib)
subprocess.run(['pandoc', 'main_pandoc.tex', '-o', 'main_revised.docx', '--citeproc', '--bibliography=refs_word.bib', '--csl=ama.csl', '--resource-path=..:../figures'], cwd='manuscript/word', check=True)
print('figures', fi, 'tables', ti)
