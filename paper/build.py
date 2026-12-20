from pathlib import Path
import re, shutil, collections
d=Path('../manuscript')
out=Path('.')
out.mkdir(exist_ok=True)
tex=out/'tex'
tex.mkdir(exist_ok=True)
sha='25d68c071b4859f800ddbe07a3d51f37830104d2'
files=sorted(f for f in d.glob('*.md') if f.name!='main-en.md')
assert len(files)==12
labels={f.name:('zh' if f.name=='论文.md' else f.name[2]) for f in files}
labels['论文.md']='zh'
head=r"""\documentclass[11pt,a4paper]{article}
\usepackage{xeCJK,amsmath,amssymb,graphicx,booktabs,geometry,fancyhdr,xcolor}
\usepackage[unicode,bookmarksopen=true,bookmarksopenlevel=0]{hyperref}
\geometry{left=23mm,right=23mm,top=25mm,bottom=24mm,headheight=16pt}
\IfFontExistsTF{SimSun}{\setCJKmainfont[BoldFont=SimHei]{SimSun}}{\setCJKmainfont[BoldFont=FandolSong-Bold.otf]{FandolSong-Regular.otf}}


\xeCJKsetup{CJKmath=true}
\providecommand{\mathscr}{\mathcal}
\definecolor{ink}{HTML}{142F43}
\definecolor{sea}{HTML}{006862}
\hypersetup{colorlinks=true,urlcolor=sea,linkcolor=sea,pdftitle={Low-temperature asymptotics of the exponential mass in the square-lattice O(3) model},pdfauthor={Shuo Zhang}}
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small\sffamily\color{ink}SHUO ZHANG\quad / \quad SQUARE-LATTICE O(3)}
\fancyhead[R]{\small\sffamily\color{sea}\nouppercase{\leftmark}}
\fancyfoot[C]{\thepage}
\setlength\parindent{0pt}\setlength\parskip{4pt plus .8pt minus .8pt}
\linespread{1.16}
\setcounter{secnumdepth}{-1}
\setcounter{tocdepth}{0}
\emergencystretch=5em
\tolerance=2000
\raggedbottom
\newsavebox{\formula}
\newcommand{\displayfit}[2]{\sbox{\formula}{$\displaystyle #2$}\ifdim\wd\formula>#1\linewidth\typeout{Fit: \the\wd\formula\space on input line \the\inputlineno}\resizebox{#1\linewidth}{!}{\usebox{\formula}}\else\usebox{\formula}\fi}
\newcommand{\partstart}[3]{\clearpage\phantomsection\hypertarget{#1}{}\pdfbookmark[0]{#2}{part#1}\markboth{#2}{}\noindent{\color{sea}\sffamily\bfseries #2}\par\medskip{\LARGE\bfseries\color{ink}#3\par}\medskip}
\begin{document}
\thispagestyle{empty}
{\color{sea}\sffamily\bfseries MATHEMATICAL PHYSICS\hfill PREPRINT \quad 21 DECEMBER 2026}\par
\vspace{2mm}{\color{sea}\hrule height .9pt}\vspace{8mm}
{\fontsize{21}{26}\selectfont\raggedright\bfseries\color{ink}Low-temperature asymptotics of the\\exponential mass in the\\square-lattice \(O(3)\) model\par}
\vspace{4mm}
{\large Shuo Zhang}\hspace{1em}Independent researcher\quad\href{https://orcid.org/0009-0001-3612-7703}{0009-0001-3612-7703}\par
\vspace{6mm}
\textbf{Abstract.} We study the classical nearest-neighbor Heisenberg model on the square lattice in zero field, with unit spins and each undirected bond counted once. In the periodic thermodynamic limit let \(m(\beta)\) denote the axial exponential decay rate of the spin two-point function, in original lattice units. We give an argument for the low-temperature asymptotic
\[
 m(\beta)\sim\frac{8}{e}\sqrt{32}\,e^{\pi/2}\,(2\pi\beta)e^{-2\pi\beta}
 \qquad(\beta\to\infty).
\]
The coefficient is the physical prediction of Hasenfratz, Maggiore and Niedermayer in the lattice normalization recorded by Caracciolo, Edwards, Pelissetto and Sokal. The proof compares parity sectors at two time lengths, estimates their spectral separation using a paired gas, and determines the finite coupling shift that survives in the prefactor.\par
\medskip
\textbf{Dependencies.} The argument uses specified results from the OpenAI preprints [O3], [Pole] and [Sharp], and develops the comparison method of [O4] for three components. The cited results have not been independently re-proved here. See Section 7.2 for the versions and scope of use.\par
\medskip
\textbf{AI assistance.} Shuo Zhang directed the project and made the research and publication decisions. OpenAI GPT models developed and wrote the argument. Anthropic Claude models reviewed the manuscript in separate sessions. This is an AI-assisted preprint. Internal checks do not constitute external peer review or formal verification.\par
\vfill
{\small\color{ink}Version 1.0\quad\href{https://creativecommons.org/licenses/by/4.0/}{CC BY 4.0}\hfill\href{https://github.com/SRestia/o3-lattice-mass}{github.com/SRestia/o3-lattice-mass}}
"""
def plain(x):
 x=x.replace('σ',r'\(\sigma\)').replace('⁵',r'\(^{5}\)')
 x=re.sub(r'([%&#_])',r'\\\1',x)
 return x
def inline(s):
 parts=[]
 pat=r'\$([^$]+?)\$|\[([^\]]+)\]\(([^\s()]+(?:\([^)]+\)[^\s()]*)*)\)|\*\*([^*]+?)\*\*|\*([^*\n]+?)\*'
 pos=0
 for m in re.finditer(pat,s):
  parts.append(plain(s[pos:m.start()]))
  a,b,c,e,h=m.groups()
  if a: parts.append('$'+a+'$')
  if b:
   url=(r'\hyperlink{'+labels[c] if c in labels else r'\href{'+c.replace('/main/preprints/',f'/{sha}/preprints/'))
   parts.append(url+'}{'+inline(b)+'}')
  if e:parts.append(r'\textbf{'+inline(e)+'}')
  if h:parts.append(r'\emph{'+inline(h)+'}')
  pos=m.end()
 return ''.join(parts)+plain(s[pos:])
def display(x):
 tags=re.findall(r'\\tag\{[^}]+\}',x)
 assert len(tags)<2,tags
 for tag in tags:x=x.replace(tag,'')
 x=x.replace('{split}','{aligned}').strip()
 return r'\begin{equation*}\displayfit{'+('.855' if tags else '.994')+'}{%\n'+x+'\n}'+''.join(tags)+r'\end{equation*}'
def tbl(lines):
 rows=[re.split(r'\s+\|\s+',l.strip('| ')) for l in lines if '---' not in l]
 n=len(rows[0])
 widths={2:[.175,.77],3:[.22,.305,.395],4:[.28,.148,.285,.18],5:[.07,.18,.235,.22,.17]}[n]
 a=[r'{\small\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.25}\begin{tabular}{@{}'+''.join('p{'+str(w)+r'\linewidth}' for w in widths)+r'@{}}\toprule']
 for i,row in enumerate(rows):
  assert len(row)==n,row
  a.append(' & '.join(inline(x) for x in row)+r'\\'+(r'\midrule' if not i else ''))
 a.append(r'\bottomrule\end{tabular}\par}')
 return '\n'.join(a)
def convert(s,key):
 s=re.sub(r'\\rm\s*([一-龥]+)',lambda m:r'\text{'+m[1]+'}',s)
 lines=[l.strip() for l in s.splitlines()]; a=[]; i=0
 while i<len(lines):
  x=lines[i].strip();i+=1
  if not x or x.startswith('[返回正文]'):continue
  if x=='$$':
   end=lines.index('$$',i)
   a.append(display('\n'.join(lines[i:end])));i=end+1;continue
  if x.startswith('|') and x.endswith('|') and ' | ' in x:
   tab=[x]
   while i<len(lines) and lines[i].startswith('|'):tab.append(lines[i]);i+=1
   a.append(tbl(tab));continue
  if x.count('$')%2:x+=' '+lines[i].strip();i+=1
  assert not x.count('$')%2,x
  if x.startswith('# '):
   title={'main':'Main text','zh':'Main text (Chinese original)'}.get(key,'Appendix '+key+' (Chinese)')
   a.append(r'\partstart{'+key+'}{'+title+'}{'+inline(x[2:])+'}')
  elif x.startswith('#'):
   tag=x.split(' ')[0]
   cmd={2:'section',3:'subsection',4:'subsubsection',5:'paragraph'}[len(tag)]
   a.append('\\'+cmd+'*{'+r'\color{ink}'+inline(x[len(tag)+1:])+'}')
  elif x.startswith(('* ','- ')):a.append(r'\hangindent=1.3em\noindent\makebox[1.3em][l]{\color{sea}\textbullet}'+inline(x[2:])+r'\par')
  else:a.append(inline(x)+r'\par')
 return '\n'.join(a)+'\n'
titles=['Main text, Chinese original','Reflection and contraction','Finite rings and the bulk','Integration and regrouping','Free kernels','Initial heat strips','Spin spectrum','Finite coupling shift','Local integration','Scalar equation','Paired spectrum','Terminal comparison']
contents=[r'\clearpage\markboth{Contents}{}\section*{Contents}',r'\noindent\hyperlink{main}{\makebox[2.8em][l]{\textbf{1--7}}Main text (English)}\dotfill\pageref{entrymain}\par']
for f,title in zip(files,titles):
 k=labels[f.name];s=f.read_text('utf-8-sig')
 (tex/(k+'.tex')).write_text(convert(s,k),encoding='utf8')
 contents.append(r'\noindent\hyperlink{'+k+r'}{\makebox[2.8em][l]{\textbf{'+('zh' if k=='zh' else k)+'}}'+title+r'}\dotfill\pageref{entry'+k+r'}\par')
main=head+'\n'+'\n'.join(contents)+'\n'
en=(d/'main-en.md').read_text('utf-8-sig'); (tex/'main.tex').write_text(convert(en,'main'),encoding='utf8'); main+=r'\input{tex/main}'+'\n'
for f in files:
 k=labels[f.name]
 main+=r'\input{tex/'+k+'}\n'
main=main.replace(r'\hypertarget{#1}{}',r'\hypertarget{#1}{}\label{entry#1}')
(out/'o3-lattice-mass.tex').write_text(main+r'\end{document}'+'\n',encoding='utf8')

