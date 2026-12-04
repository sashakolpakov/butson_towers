from pathlib import Path
from collections import Counter
import hashlib,json,re

OUT=Path(__file__).resolve().parent
source=(OUT/'before.tex').read_text()
markers={
 'finite':'\\section{Two finite correlation identities}',
 'design':'\\section{Circulants and the four-matrix construction}',
 'frame':'\\section{Two sign matrices for sixth-root scalars}',
 'scalar':'\\section{Restriction of scalars and the final entry condition}',
 'cubic':'\\section{An explicit cubic family}',
 'commuting':'\\section{Thirteen finite commuting quadruples}',
 'near':'\\section{Twelve further compatible quadruples}',
 'spence':"\\section{Sixteen infinite families from Spence's recurrence}",
 'paired':'\\section{A conditional paired-design construction}',
 'completion':'\\section{Completion of the theorem and known members}',
 'comparison':'\\section{Recovered known orders and matrix equivalence}',
 'verification':'\\section{Verification and availability}',
 'integer':'\\section{Integer check for the two finite functions}',
 'paired_integer':'\\section{Integer check for the paired-design inputs}',
 'spence_integer':'\\section{Integer check for the additional Spence sources}',
 'bibliography':'\\begin{thebibliography}'
}
positions={k:source.index(v)for k,v in markers.items()}
ideas=(OUT/'ideas.tex').read_text()
def idea(name):return ideas.split('% BEGIN_'+name)[1].split('% END_'+name)[0].strip()+'\n\n'
order=list(markers)
chunks={k:source[positions[k]:positions[order[i+1]]]for i,k in enumerate(order[:-1])}
chunks['verification']=chunks['verification'].split('\\appendix')[0]
intro=source[:positions['finite']]
intro=intro.replace('Section~\\ref{sec:known-orders} lists the known orders that our\nconstructions also give, and compares matrices at some of these orders.',
'''Section~\\ref{sec:comparison-main} discusses known orders and matrix
equivalence; Appendix~\\ref{app:comparisons} gives the full comparison data.''')
intro=intro.replace('whose correlation identity is proved in Section~\\ref{sec:finite}.',
                    'whose correlation identity is proved in Appendix~\\ref{app:t-data}.')
intro=intro.replace('''uses classical tripling of a sixth-root source. We give the finite
initial data and prove the recurrence identities below.''','''uses classical tripling of a sixth-root source. The main text develops
these constructions and their proofs. The appendices supply the finite
inputs, expanded calculations and verification programs.''')

# Keep the common construction and its short substitution proof in the body.
design=chunks['design']
design=design.replace(markers['design']+'\\label{sec:design}\n\n','')
off_start=design.index('Its six upper off-diagonal blocks, in row order, are')
off_end=design.index('\\begin{equation}\\label{eq:GS-Gram}',off_start)
off_diagonal=design[off_start:off_end]
design=design[:off_start]+'''The off-diagonal blocks vanish by the same commutation identities;
Appendix~\\ref{app:coefficient-expansions} lists all six expressions.
Thus
'''+design[off_end:]
dot_start=design.index('Each column has squared length')
dot_end=design.index('Set $f^x(u)=M(x)b(u)$',dot_start)
dot_products=design[dot_start:dot_end]
design=design[:dot_start]+'''Direct multiplication gives
$M(x)^{\\mathsf T}M(x)=(\\sum_jx_j^2)I_4$; the individual products are
listed in Appendix~\\ref{app:coefficient-expansions}.
'''+design[dot_end:]
design=design.replace('Taking $f=b$ from Section~\\ref{sec:finite}',
                      'Taking $f=b$ from Section~\\ref{sec:finite-main}')
design=design.replace('and \\eqref{eq:T} imply','and \\eqref{eq:T-main} imply')
design=design.replace('\\begin{proposition}\\label{prop:substitution}',
                      idea('SUPPORT_IDEA')+'\\begin{proposition}\\label{prop:substitution}')
finite_main=(OUT/'main-finite.tex').read_text().replace(
    '\\section{The finite T-matrix ingredient}\\label{sec:finite-main}',
    '\\section{The common coefficient construction}\\label{sec:construction-main}\\label{sec:design}\n\n\\subsection{The finite T-matrix ingredient}\\label{sec:finite-main}')
frame_main=chunks['frame'].replace('\\section{Two sign matrices for sixth-root scalars}',
                                 '\\subsection{Two sign matrices for sixth-root scalars}')
frame_main=frame_main.replace('For this section take $p=631$', 'For this subsection take $p=631$')
frame_main=frame_main.replace('It follows from \\eqref{eq:T} that', 'It follows from \\eqref{eq:T-main} that')

scalar_main=(OUT/'main-scalar.tex').read_text()
spence_main=(OUT/'main-spence.tex').read_text()
spence_main=spence_main.replace('''Let $K_q$ be the quadratic-character matrix on $\\F_q$ and $J_q$ the
all-one matrix.''','''Let $\\chi_q$ be the quadratic character on $\\F_q$, extended by zero
at zero, and put $(K_q)_{x,y}=\\chi_q(y-x)$. Let $J_q$ be the all-one matrix.''')
spence_main=spence_main.replace('recorded in Section~\\ref{sec:verification}.',
                               'recorded in Section~\\ref{sec:verification-main}.')
spence_main=spence_main.replace('''and half-difference have disjoint entry supports, so all new entries
are signs.''','''and half-difference have disjoint entry supports. Both $K_q+I_q$ and
$K_q-I_q$ have sign entries, so the new entries are signs.''')
spence_main=spence_main.replace('From $M_0=4I$ and $N_0=4qI$, induction gives',
                               idea('SPENCE_IDEA')+'From $M_0=4I$ and $N_0=4qI$, induction gives')
spence_main=spence_main.replace('Each sequence contains infinitely many orders outside the other sixteen.',
'''For example, $q=13$ starts with source width $7$ and Hadamard order
$17668$. One recurrence step gives width $91$ and order $229684$;
the same length-$631$ coefficient design is used at both stages.

Each sequence contains infinitely many orders outside the other sixteen.''')

# A compact result table replaces the field-generator table in the body.
paired_rows=[]
for line in chunks['paired'].splitlines():
    if re.match(r'\s*\d+&\d+&\d+&\d+&\d+&\d+&\d+&',line):
        cells=line.strip().split('&')
        p,d,c,delta,w,m,n=map(int,cells[:7])
        assert w==(p+1)//2 and m==10*w+1 and n==8*m
        paired_rows.append(f"{p}&{w}&{m}&{n}&{cells[7]}")
assert len(paired_rows)==15
paired_table='''\\begin{table}[htbp]
\\centering\\small
\\begin{tabular}{r|r|r|r|l}
$p$&$w$&$m$&$8m$&Status\\\\\\hline
'''+ '\n'.join(paired_rows)+'''
\\end{tabular}
\\caption{The fifteen paired-design constructions.}
\\label{tab:paired-main}
\\end{table}
'''
paired_main=(OUT/'main-paired.tex').read_text().replace('% PAIRED_SUMMARY_TABLE',paired_table)
main=''.join([intro,finite_main,design,frame_main,scalar_main,
              idea('ROUTE_IDEA'),(OUT/'main-commuting.tex').read_text(),spence_main,
              (OUT/'main-cubic.tex').read_text(),paired_main,
              (OUT/'main-comparison.tex').read_text(),(OUT/'main-verification.tex').read_text()])

def demote(text):
    # Avoid recursively converting commands introduced by an earlier step.
    return re.sub(r'\\(section|subsection|subsubsection)\{',
        lambda m:'\\'+{'section':'subsection','subsection':'subsubsection','subsubsection':'paragraph'}[m[1]]+'{',text)
def appendix(title,label,contents):
    return '\\section{'+title+'}\\label{'+label+'}\n\n'+contents+'\n'

calc_intro='''\\subsection{Expanded coefficient calculations}\\label{app:coefficient-expansions}

Use the circulants and reversal from Section~\\ref{sec:design}.
'''
off_diagonal=off_diagonal.replace('Its six upper off-diagonal blocks, in row order, are',
    'The six upper off-diagonal blocks of the Goethals--Seidel Gram, in row order, are')
off_diagonal=off_diagonal.replace('All six vanish; the lower blocks are their transposes. We have proved',
    'All six vanish; the lower blocks are their transposes. This proves \\eqref{eq:GS-Gram}.')
calc=calc_intro+off_diagonal+'\nFor the matrix $M(x)$ in the same section, the column calculation is as follows.\n'+dot_products+'\n'
appA=appendix('Finite T-matrices and coefficient calculations','app:t-data',
    demote(chunks['finite'])+calc+demote(chunks['integer']))
appB=appendix('Trace metrics and the sixth-root action','app:scalar-details',
    demote(chunks['scalar']))
appC=appendix('Finite commuting inputs and their scalar algebras','app:commuting-details',
    demote(chunks['commuting']+chunks['near']))
appC=appC.replace('The previous section uses symmetric circulants.',
                  'The preceding subsection uses symmetric circulants.')
appC=appC.replace('residue indexing have the same meaning as in the preceding section.',
                  'residue indexing have the same meaning as in the preceding subsection.')
spence_intro='''This appendix gives the literal starters and their finite checks,
including the field models used for the saved representatives. The
uniform proof in Section~\\ref{sec:spence-main} may start from Turyn's
classical source; the rows below specify particular representatives.
For $q=p^e$ and $w_0=(q+1)/2$, the full scalar algebra at stage $r$ is
$\\Q[C_{w_0}\\times(C_p)^{er}]$. Since $p$ is coprime to $w_0$, it decomposes as
\\[
 \\prod_{d\\mid w_0}\\Q(\\zeta_d)\\;\\times\\;
 \\prod_{d\\mid w_0}\\Q(\\zeta_{dp})^{(q^r-1)/(p-1)}.
\\]
Factors of multiplicity zero are omitted. All factors enter the
normalized trace, which is the identity coefficient and gives the
identity metric in the inverse-group basis of
Section~\\ref{sec:group-algebra}.

'''
appD=appendix('Spence starters, character fields and finite checks','app:spence-details',
    spence_intro+demote(chunks['spence'])+demote(chunks['spence_integer']))
appD=appD.replace('All row arguments in this subsection are reduced modulo $w$.',
                  'All row arguments in the following starter table are reduced modulo $w$.')
appE=appendix('The cubic seed and tripling identities','app:cubic-details',
    demote(chunks['cubic']))
appF=appendix('Paired-design data and finite-field recipes','app:paired-details',
    demote(chunks['paired'])+demote(chunks['paired_integer']))
appG=appendix('Earlier constructions and matrix comparisons','app:comparisons',
    demote(chunks['completion']+chunks['comparison']))
appG=appG.replace('The next section lists the earlier constructions we found for the',
                  'The next subsection lists the earlier constructions we found for the')
verification=chunks['verification'].split('\\paragraph{Computational assistance.}')[0]
appH=appendix('Formal verification and reproducibility','app:verification-details',
    (OUT/'repro-guide.tex').read_text()+demote(verification))
after=main+'\\clearpage\n\\appendix\n'+appA+appB+appC+appD+appE+appF+appG+appH+source[positions['bibliography']:]

# Moves preserve all original mathematics, literal data, bibliography and code.
def env(text,name):return re.findall(r'\\begin\{'+name+r'\}.*?\\end\{'+name+r'\}',text,re.S)
def math(text):
    for x in env(text,'verbatim'):text=text.replace(x,'')
    text=re.sub(r'(?m)(?<!\\)%.*$','',text)
    return re.findall(r'\\\[.*?\\\]|\\\(.*?\\\)|(?<!\\)\$(?:\\.|[^$])*?(?<!\\)\$',text,re.S)
lost=Counter(math(source))-Counter(math(after))
assert not lost,list(lost.elements())[:15]
for name in ('verbatim','array','tabular','longtable','equation','equation\\*','align','align\\*'):
    missing=Counter(env(source,name))-Counter(env(after,name))
    assert not missing,(name,list(missing.elements())[:1])
labels=re.findall(r'\\label\{([^}]+)\}',after)
assert len(labels)==len(set(labels)),[x for x,c in Counter(labels).items()if c>1]
old_labels=set(re.findall(r'\\label\{([^}]+)\}',source))
assert old_labels<=set(labels),old_labels-set(labels)
refs=set(re.findall(r'\\(?:eqref|ref)\{([^}]+)\}',after))
assert refs<=set(labels),refs-set(labels)
assert source.split('\\begin{thebibliography}')[1]==after.split('\\begin{thebibliography}')[1]
old_theorem=source.split('\\begin{theorem}\\label{thm:main}')[1].split('\\end{theorem}')[0]
new_theorem=after.split('\\begin{theorem}\\label{thm:main}')[1].split('\\end{theorem}')[0]
assert old_theorem==new_theorem
(OUT/'after.tex').write_text(after)
report=dict(baseline_sha256=hashlib.sha256(source.encode()).hexdigest(),staged_sha256=hashlib.sha256(after.encode()).hexdigest(),
    main_source_lines=len(main.splitlines()),total_source_lines=len(after.splitlines()),
    all_original_math_fragments_preserved=True,original_math_fragments=len(math(source)),
    all_original_display_tables_equations_and_code_preserved=True,all_original_labels_preserved=True,
    labels=len(labels),all_reference_targets_defined=True,bibliography_unchanged=True,
    main_theorem_unchanged=True,paired_summary_rows=len(paired_rows),
    claim_counts=dict(new_orders=49,known_orders=37,finite_inventory=86,families=17,Lean_finite_orders=34,Lean_families=9),
    appendices=['Finite T-matrices and coefficient calculations','Trace metrics and sixth-root action',
                'Finite commuting sources','Spence starters and arithmetic','Cubic seed and tripling',
                'Paired-design data','Earlier constructions and comparisons','Formal verification'])
(OUT/'preservation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
