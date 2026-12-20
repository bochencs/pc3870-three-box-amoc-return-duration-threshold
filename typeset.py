"""Build the local PC3870 paper with pdfLaTeX."""

import re
import shutil
import subprocess
from pathlib import Path

from plot import draw

base = Path(__file__).resolve().parent
src = (base / "PROOF.md").read_text()
tex = [
    r"""\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[a4paper,textwidth=164mm,top=23mm,bottom=22mm]{geometry}
\usepackage{amsmath,amssymb,lmodern,microtype,xcolor,tikz}
\definecolor{navy}{RGB}{20,52,74}
\definecolor{sea}{RGB}{14,94,106}
\usepackage[colorlinks=true,urlcolor=sea,linkcolor=sea,pdftitle={A fast cooling threshold in a three-box Atlantic circulation model}]{hyperref}
\allowdisplaybreaks[2]
\setlength{\parindent}{1.15em}
\setlength{\parskip}{1.1pt plus 0.7pt}
\setlength{\emergencystretch}{2.0em}
\setlength{\headheight}{14pt}
\raggedbottom\widowpenalty=10000\clubpenalty=10000
\pagestyle{myheadings}
\begin{document}
\setlength{\abovedisplayskip}{7pt}\setlength{\belowdisplayskip}{7pt}
\markboth{}{\footnotesize\textcolor{navy}{PC3870 \quad / \quad Post-overshoot Atlantic circulation}}
\thispagestyle{plain}
\noindent{\small\sffamily\color{sea}PC3870 \quad / \quad OCEAN DYNAMICS \quad / \quad 20 DECEMBER 2026}
\par\medskip
\noindent{\LARGE\bfseries\color{navy}A fast cooling threshold after a warm overshoot\\in a three-box Atlantic circulation model\par}
\par\medskip"""
]
display = False
table = False
items = False
for line in src.splitlines()[4:]:
    if line.startswith("!["):
        continue
    if line.startswith("**Figure 1."):
        tex.append(draw(base))
        line = r"\noindent\small " + line + r"\par\normalsize"
    if line.startswith("### "):
        line = r"\subsection*{\color{navy}" + line[4:] + "}"
    elif line.startswith("## "):
        line = (
            r"\phantomsection\pdfbookmark[1]{"
            + line[3:]
            + "}{s"
            + line[3]
            + r"}\section*{\color{navy}"
            + line[3:]
            + "}"
        )
    if line.startswith("|") and not table:
        tex.append(
            r"\begin{center}\renewcommand{\arraystretch}{1.12}\small\begin{tabular}{lrrr}\hline"
        )
        table = True
    if line.startswith("|---"):
        line = r"\hline"
    elif line.startswith("|"):
        line = " & ".join(line[1:-1].split("|")) + r"\\"
    elif table:
        tex.append(r"\hline\end{tabular}\end{center}")
        table = False
    if line.startswith("* "):
        if not items:
            tex.append(r"\begin{itemize}")
        line = r"\item " + line[2:]
        items = True
    elif items:
        tex.append(r"\end{itemize}")
        items = False
    if line.startswith("```sh"):
        line = r"\begin{verbatim}"
    elif line.startswith("```"):
        line = r"\end{verbatim}"
    line = re.sub(
        r"\[([^\]]+)\]\((https?://[^)]+)\)",
        lambda match: r"\href{" + match[2] + "}{" + match[1] + "}",
        line,
    )
    line = re.sub(
        r"\[([^\]]+\.(?:py|cpp|sh))\]\([^)]+\)",
        lambda match: r"\texttt{" + match[1].replace("_", r"\_") + "}",
        line,
    )
    line = re.sub(r"\*\*([^*]+)\*\*", lambda match: r"\textbf{" + match[1] + "}", line)
    line = line.replace("*all*", r"\emph{all}")
    if line.strip() == "$$":
        line = r"\]" if display else r"\["
        display = not display
    tex.append(line.strip())
tex.append(r"\end{document}")
temp = base / "tmp" / "pdfs"
out = base / "output" / "pdf"
temp.mkdir(parents=True, exist_ok=True)
out.mkdir(parents=True, exist_ok=True)
(temp / "PC3870.tex").write_text("\n".join(tex))
for _ in range(2):
    with (temp / "run.log").open("w") as f:
        subprocess.run(
            ["pdflatex", "-halt-on-error", "-interaction=nonstopmode", "PC3870.tex"],
            stdout=f,
            check=True,
            cwd=temp,
        )
shutil.copyfile(temp / "PC3870.pdf", out / "PC3870.pdf")
