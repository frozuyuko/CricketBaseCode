#usage: python 02_fulltreefigure.py [--tree tree_det3/all.treefile] [--out results] [--confident-only] [--manual input/manual_assignments.tsv] [--fs 13] [--row .25]
import argparse, glob, os, sys
from collections import Counter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from ete3 import Tree
H=os.path.dirname(os.path.abspath(__file__)); ALRT_MIN,UFB_MIN=80,95
GROUP={'Ast_C':'Ast_C/Ast_CC/Ast_CCC','Ast_CC':'Ast_C/Ast_CC/Ast_CCC','Ast_CCC':'Ast_C/Ast_CC/Ast_CCC','NPF1a':'NPF1a/NPF1b','NPF1b':'NPF1a/NPF1b'}
for f in glob.glob(os.path.join(sys.prefix,'fonts','[Aa]rial*.ttf')): font_manager.fontManager.addfont(f)
have={f.name for f in font_manager.fontManager.ttflist}
plt.rcParams['font.family']=[f for f in ('Arial','Liberation Sans') if f in have]+['DejaVu Sans']
plt.rcParams['pdf.fonttype']=42
COL={'rhodopsin':'#1b6ca8','secretin':'#b85f00','ref':'#666666'}; BR='#8C8C8C'; HI='#ffe98a'; GOOD='#1a6e1a'; LOW='#D00000'; GOODTXT='SH-aLRT \u2265 80 and UFBoot \u2265 95'; LOWTXT='SH-aLRT < 80 or UFBoot < 95'; MANUAL='manual assignment'
isref=lambda n: n.startswith('REF__')
SHOW=dict(l.split('\t')[:2] for l in list(open(f'{H}/input/display_names.tsv'))[1:])   # tree ID -> ID shown in every figure and table
def ident(n): i=n.split('__',1)[1]; return SHOW.get(i,i)
FIX={r[0]:r for r in (l.rstrip('\n').split('\t') for l in open(f'{H}/input/reference_relabel.tsv'))}   # documented label corrections
def rawfam(n):
    f,acc=ident(n).split('|')[:2]; return FIX[acc][2] if acc in FIX else f
fam=lambda n: GROUP.get(rawfam(n),rawfam(n))
NOLIGAND={r[2] for r in FIX.values() if r[3]=='no'}
def sup(n):
    try: a,b=n.name.split('/'); return float(a),float(b)
    except ValueError: return None
good=lambda s: s is not None and s[0]>=ALRT_MIN and s[1]>=UFB_MIN
fmt=lambda s: f'{s[0]:g}/{s[1]:g}' if s else 'NA'

def split(t):
    R={l.name for l in t if l.name.startswith('CRIrho')}; S={l.name for l in t if l.name.startswith('CRIsec')}
    allt=set(t.get_leaf_names()); best=None
    for n in t.traverse():
        if n.is_root(): continue
        i=set(n.get_leaf_names())
        for side in (i,allt-i):
            bad=len(side&R)+len(S-side)
            if best is None or bad<best[0]: best=(bad,n,side)
    bad,n,sec=best; s=sup(n); t.set_outgroup(n)
    return {x:'secretin' if x in sec else 'rhodopsin' for x in allt},s

def mapping(t,cls,s7):
    out=[]
    for l in t.get_leaves():
        if isref(l.name): continue
        first=hit=None; n=l.up
        while n is not None:
            refs=[x for x in n.get_leaf_names() if isref(x)]
            if refs and first is None: first=(n,refs)
            if refs:
                if len({fam(x) for x in refs})>1: break
                if fam(refs[0]) in NOLIGAND: break
                if good(sup(n)): hit=(n,refs); break
            n=n.up
        assert first is not None
        f,frefs=first; close=min(frefs,key=lambda r:(l.get_distance(t&r),r)); fams=sorted({fam(x) for x in frefs})
        i=ident(l.name); lab='rhodopsin' if l.name.startswith('CRIrho') else 'secretin'
        if hit is None and len(fams)==1 and fams[0] not in NOLIGAND: hit=(f,frefs)   # single family, support below cutoff
        why='' if hit else 'only reference has no confirmed ligand' if set(fams)<=NOLIGAND else 'nearest clade with references mixes families'
        cat='' if not hit else ('confident' if good(sup(hit[0])) else 'lower support')
        out.append(dict(tip=l.name,id=i,cls=cls[l.name],label=lab,s7=s7.get(i),mapped=bool(hit),family=fam(hit[1][0]) if hit else '',
            sup=sup(hit[0]) if hit else None,node=hit[0] if hit else None,refs=hit[1] if hit else [],cat=cat,
            basis='' if not hit else 'closest reference' if hit[0] is f else 'family clade',close=close,csup=sup(f),fams=fams,why=why))
    return out

def adjust(M,confident_only=False,manual=None):
    """Optional, off by default. confident_only: unmap receptors below 80/95. manual: TSV receptor, family, reason;
    each is mapped by decision, with the support of its smallest clade holding any reference (which may mix families)."""
    if confident_only:
        for q in M:
            if q['cat']=='lower support': q.update(mapped=False,family='',sup=None,node=None,refs=[],cat='',basis='',why='single-family clade below SH-aLRT 80 / UFBoot 95')
    if manual:
        by={q['id']:q for q in M}
        for i,f,_ in [l.rstrip('\n').split('\t') for l in open(manual)][1:]:
            q=by[i]; assert not q['mapped'],(i,'already mapped'); assert fam(q['close'])==f,(i,'closest reference is',q['close'])
            q.update(mapped=True,family=f,sup=q['csup'],refs=[q['close']],cat=MANUAL,basis='closest reference, clade mixes families',why='')

def draw(t,names,info,cls,title,out,mini=False,FS=13,row=.25):
    t=t.copy()
    if names is not None: t.prune(names,preserve_branch_length=True)
    while len(t.children)==1: t=t.children[0].detach()
    t.dist=0; t.ladderize(); L=t.get_leaves(); N=len(L)
    for i,l in enumerate(L): l.y=i
    for n in t.traverse('preorder'): n.x=0 if n.up is None else n.up.x+n.dist
    for n in t.traverse('postorder'):
        if not n.is_leaf(): n.y=(n.children[0].y+n.children[-1].y)/2
    W,top,bot,left=(12 if mini else 15),(1.75 if FS<=13 else .42+(3 if mini else 4)*FS*1.55/72+.25),.75,.2; Ht=top+N*row+bot
    fig=plt.figure(figsize=(W,Ht),facecolor='white'); r=fig.canvas.get_renderer()
    ax=fig.add_axes([0,0,1,1]); ax.axis('off'); ax.set_xlim(0,W); ax.set_ylim(Ht,0); Y=lambda y: top+(y+.5)*row
    wid=lambda a: a.get_window_extent(r).width/fig.dpi
    lab={}
    for l in L:
        q=info.get(l.name)
        if q is None:
            _,acc,sp=ident(l.name).split('|'); f=rawfam(l.name); a=ax.text(0,Y(l.y),f'{f} ({sp}, {acc})',va='center',fontsize=FS,style='italic',color=COL['ref']); lab[l]=(a,None,wid(a)); continue
        m=q['mapped']; s=q['id']+(f"  {q['family']}" if m else '')
        a=ax.text(0,Y(l.y),s,va='center',fontsize=FS,color=COL[q['cls']],fontweight='bold' if m else 'normal',bbox=dict(boxstyle='square,pad=.1',fc=HI,ec='none') if m and not mini else None)
        b=ax.text(0,Y(l.y),fmt(q['sup']),va='center',fontsize=FS,fontweight='bold',color=GOOD if good(q['sup']) else LOW) if m else None
        lab[l]=(a,b,wid(a)+(.18+wid(b) if b else 0))
    k=min((W-left-.3-lab[l][2])/l.x for l in L); X=lambda x: left+x*k; ln=dict(color=BR,lw=1.4,solid_capstyle='projecting',zorder=2)
    for n in t.traverse():
        if n.is_leaf(): continue
        ax.plot([X(n.x)]*2,[Y(n.children[0].y),Y(n.children[-1].y)],**ln)
        for h in n.children: ax.plot([X(n.x),X(h.x)],[Y(h.y)]*2,**ln)
        if not mini and n.up and good(sup(n)): ax.plot(X(n.x),Y(n.y),'o',ms=5,color='k',zorder=3)
    for l,(a,b,_) in lab.items():
        ax.plot(X(l.x),Y(l.y),'o',ms=7,color=COL[info[l.name]['cls']] if l.name in info else COL['ref'],zorder=5); a.set_x(X(l.x)+.12)
        if b: b.set_x(X(l.x)+.12+wid(a)+.18)
    yb=top+N*row+.2; ax.plot([left,left+.5*k],[yb,yb],color='k',lw=2); ax.text(left,yb+.08,'0.5 substitutions/site',va='top',fontsize=FS)
    c=Counter(info[l.name]['cls'] if l.name in info else 'ref' for l in L)
    if title: ax.text(left,.12,title,va='top',fontsize=16,fontweight='bold')
    d=lambda col,lb,m='o',ms=9: Line2D([],[],marker=m,ls='',color=col,ms=ms,label=lb)
    nm=sum(info[l.name]['mapped'] for l in L if l.name in info)
    hs=[d(COL[x],f'Cricket {x}-type receptor ({c[x]})') for x in ('rhodopsin','secretin') if c[x]]+[d(COL['ref'],f'Reference receptor ({c["ref"]})')]
    hs+=[d(GOOD,GOODTXT,'s')] if mini else [d(HI,f'Mapped to a family ({nm}), with SH-aLRT/UFBoot','s',11),d('k','Node with SH-aLRT ≥ 80 and UFBoot ≥ 95',ms=5)]
    if not mini: hs.append(d(GOOD,GOODTXT,'s'))
    if any(info[l.name]['mapped'] and not good(info[l.name]['sup']) for l in L if l.name in info): hs.append(d(LOW,LOWTXT,'s'))
    fig.legend(handles=hs,loc='upper left',bbox_to_anchor=(left/W-.004,1-.42/Ht),fontsize=FS,ncol=2,frameon=False)
    for e in ('png','pdf'): fig.savefig(f'{out}.{e}',dpi=300)
    plt.close(fig); print(os.path.basename(out),dict(c),'mapped',nm,f'{W} x {Ht:.1f} in')

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--tree',default=f'{H}/tree_det3/all.treefile'); p.add_argument('--out',default=f'{H}/results'); p.add_argument('--input',default=f'{H}/input/all_receptors.fasta'); p.add_argument('--confident-only',action='store_true'); p.add_argument('--manual'); p.add_argument('--fs',type=float,default=13); p.add_argument('--row',type=float,default=.25,help='inches per tip'); a=p.parse_args(); os.makedirs(a.out,exist_ok=True)
    s7={r[2]:(r[0],r[1]) for r in (l.rstrip('\n').split('\t') for l in open(f'{H}/input/tableS7.tsv'))}
    t=Tree(a.tree,format=1); tips=set(t.get_leaf_names())
    assert tips=={l[1:].split()[0] for l in open(a.input) if l[0]=='>'},'tips differ from input'
    cls,ss=split(t); M=mapping(t,cls,s7); adjust(M,a.confident_only,a.manual); info={q['tip']:q for q in M}
    assert set(s7)<={q['id'] for q in M},'Table S7 receptor missing from tree'
    for q in M:
        if q['s7'] and q['mapped']: assert q['family']==GROUP.get(q['s7'][1],q['s7'][1]),(q['id'],q['family'],q['s7'])
    print('class split branch',fmt(ss),'| class differs from Table S2 label:',[q['id'] for q in M if q['cls']!=q['label']])
    M.sort(key=lambda q:(not q['mapped'],q['cls'],q['family'],q['id']))
    with open(f'{a.out}/mapping.tsv','w') as f:
        f.write('receptor\tclass_in_tree\tTable_S2_label\tmapped\tfamily\tSH-aLRT/UFBoot\tsupport_category\tbasis\tTable_S7_no\tclosest_reference\tsupport_closest_reference\tfamilies_in_closest_clade\treason_not_mapped\n')
        for q in M: f.write('\t'.join([q['id'],q['cls'],q['label'],'yes' if q['mapped'] else 'no',q['family'],fmt(q['sup']) if q['mapped'] else '',q['cat'],q['basis'],q['s7'][0] if q['s7'] else '',ident(q['close']),fmt(q['csup']),','.join(q['fams']),q['why']])+'\n')
    draw(t,None,info,cls,'a  All receptors',f'{a.out}/a_full_tree',FS=a.fs,row=a.row)
    for c,x in (('rhodopsin','b'),('secretin','c')): draw(t,[n for n in tips if cls[n]==c],info,cls,f'{x}  {c.capitalize()}-type receptors',f'{a.out}/{x}_{c}_tree',FS=a.fs,row=a.row)
    pick={}
    for q in (x for x in M if x['mapped']):
        r=(q['s7'] is None,-q['sup'][1],-q['sup'][0],q['id'])
        if q['family'] not in pick or r<pick[q['family']][0]: pick[q['family']]=(r,q)
    keep=[]; seen=set()
    for _,q in sorted(pick.values(),key=lambda v:t.get_distance(v[1]['tip'],v[1]['close'])):
        keep.append(q['tip'])
        if not seen&set(q['refs']): keep.append(q['close']); seen.add(q['close'])
    print('figure d:',len(pick),'families, one receptor each')
    draw(t,keep,info,cls,'',f'{a.out}/d_mapped_tree',mini=True,FS=a.fs,row=a.row)
    for l in t:                                   # the exported tree carries the shown IDs too
        if not isref(l.name): l.name=l.name.split('__',1)[0]+'__'+ident(l.name)
    t.write(format=1,outfile=f'{a.out}/all_rooted.nwk')
