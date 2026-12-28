\RequirePackage{fix-cm}
\documentclass[a4paper,11pt]{ltjsarticle}

\usepackage{amsmath,amssymb,amsthm,mathtools}
\usepackage[margin=25mm]{geometry}
\usepackage{graphicx,booktabs}
\usepackage{tikz}
\usepackage[unicode,pdfusetitle,colorlinks=true,
  linkcolor=blue,citecolor=blue,urlcolor=blue]{hyperref}

\numberwithin{equation}{section}
\theoremstyle{plain}
\newtheorem{theorem}{定理}[section]
\newtheorem{proposition}[theorem]{命題}
\newtheorem{lemma}[theorem]{補題}
\newtheorem{corollary}[theorem]{系}
\theoremstyle{definition}
\newtheorem{definition}[theorem]{定義}
\newtheorem{assumption}[theorem]{仮定}
\newtheorem{example}[theorem]{例}
\newtheorem{conjecture}[theorem]{予想}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{注意}
\renewcommand{\proofname}{証明}

\newcommand{\proofstep}[1]{%
  \par\addvspace{0.5\baselineskip}%
  \noindent\textbf{#1}\enspace\ignorespaces
}


\newcommand{\kk}{\mathbb C}
\newcommand{\ZZ}{\mathbb Z}
\newcommand{\PP}{\mathbb P}
\newcommand{\AAf}{\mathbb A}
\newcommand{\GG}{\mathbb G}
\newcommand{\OO}{\mathcal O}
\newcommand{\Cat}{\mathcal C}
\newcommand{\cD}{\mathcal D}
\newcommand{\cP}{\mathcal P}
\newcommand{\cQ}{\mathcal Q}
\newcommand{\cS}{\mathcal S}
\newcommand{\cW}{\mathcal W}
\newcommand{\fm}{\mathfrak m}
\newcommand{\eps}{\varepsilon}
\newcommand{\HH}{\mathrm{HH}}
\newcommand{\SH}{\mathrm{SH}}
\newcommand{\Db}{D^b_{\mathrm{coh}}}
\newcommand{\Dsg}{D_{\mathrm{sg}}}
\newcommand{\dual}{^{\vee}}
\DeclareMathOperator{\Ind}{Ind}
\newcommand{\id}{\mathrm{id}}
\newcommand{\Gr}{\operatorname{Gr}}
\newcommand{\Cone}{\operatorname{Cone}}
\newcommand{\fib}{\operatorname{fib}}
\newcommand{\Perf}{\operatorname{Perf}}
\DeclareMathOperator{\Hom}{Hom}
\DeclareMathOperator{\RHom}{RHom}
\DeclareMathOperator{\End}{End}
\DeclareMathOperator{\Ext}{Ext}
\DeclareMathOperator{\Spec}{Spec}
\DeclareMathOperator{\rank}{rank}
\DeclareMathOperator{\Res}{Res}
\DeclareMathOperator{\im}{im}
\DeclareMathOperator{\coker}{coker}
\DeclareMathOperator{\supp}{Supp}
\DeclareMathOperator{\Tor}{Tor}
\DeclareMathOperator{\tors}{tors}
\DeclareMathOperator{\Bl}{Bl}
\DeclareMathOperator{\Pic}{Pic}
\DeclareMathOperator{\ch}{ch}
\DeclareMathOperator{\Tr}{Tr}
\DeclareMathOperator{\thick}{thick}
\DeclareMathOperator{\pr}{pr}
\DeclareMathOperator{\Sym}{Sym}
\DeclareMathOperator{\Specan}{Specan}
