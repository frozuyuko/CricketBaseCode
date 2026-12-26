#usage: python 03_mappedtree.py [--tree ...] [--input ...] [--out DIR] [--name figuremapping]
import argparse, importlib.util, os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from ete3 import Tree
H=os.path.dirname(os.path.abspath(__file__))
_s=importlib.util.spec_from_file_location('m2',f'{H}/02_split_map_draw.py'); M2=importlib.util.module_from_spec(_s); _s.loader.exec_module(M2)

ORANGE='#D2601A'; GREY='#666666'; GREEN='#006400'; BROWN='#8B4513'; BRANCH='#8C8C8C'
def reflabel(n,dup=()):               # REF__AKH|NP_477387.1|Dmel -> "AKH (Dmel)"
    f,acc,sp=M2.ident(n).split('|'); base=f'{M2.rawfam(n)} ({sp})'
    return f'{M2.rawfam(n)} ({sp}, {acc})' if base in dup else base   # add accession only when ambiguous
def supfmt(s): return f'{s[0]:.1f}/{s[1]:g}'

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tree',default=f'{H}/tree_det3/all.treefile')
    p.add_argument('--input',default=f'{H}/input/all_receptors.fasta')
    p.add_argument('--out',default=f'{H}/results'); p.add_argument('--name',default='figure2_template')
    p.add_argument('--fs',type=float,default=13)
    p.add_argument('--all',action='store_true',help='draw EVERY phylogenetically mapped receptor, not one per family')
    p.add_argument('--keep-isoforms',action='store_true',help='keep every isoform; default collapses -RA/-RB of one gene')
    a=p.parse_args(); os.makedirs(a.out,exist_ok=True)
    s7={r[2]:(r[0],r[1]) for r in (l.rstrip('\n').split('\t') for l in open(f'{H}/input/tableS7.tsv'))}
    t=Tree(a.tree,format=1)
    assert set(t.get_leaf_names())=={l[1:].split()[0] for l in open(a.input) if l[0]=='>'},'tips differ from input'
    cls,ss=M2.split(t); M=M2.mapping(t,cls,s7); info={q['tip']:q for q in M}
    mapped=[x for x in M if x['mapped']]
    if not a.keep_isoforms:            # one entry per GENE: isoforms -RA/-RB of one locus are not separate hits
        import re as _re
        gene=lambda i: _re.sub(r'-R[A-Z]+$','',i)
        best={}
        for q in mapped:               # keep the most complete isoform (longest aligned sequence), then by ID
            g=gene(q['id']); key=(-len(q['tip']),q['id'])
            if g not in best or key<best[g][0]: best[g]=(key,q)
        dropped=[q['id'] for q in mapped if q not in [v[1] for v in best.values()]]
        mapped=[v[1] for v in best.values()]
        if dropped: print('  isoforms collapsed:',', '.join(sorted(dropped)))
    if a.all:
        chosen=mapped                     
    else:                                
        pick={}
        for q in mapped:
            k=(q['s7'] is None,-q['sup'][1],-q['sup'][0],q['id'])
            if q['family'] not in pick or k<pick[q['family']][0]: pick[q['family']]=(k,q)
        chosen=[v[1] for v in pick.values()]
    fams={q['family'] for q in chosen}
    keep=[];seen=set()
    for q in sorted(chosen,key=lambda q:(q['family'],t.get_distance(q['tip'],q['close']))):
        keep.append(q['tip'])
        if not seen&set(q['refs']): keep.append(q['close']); seen.add(q['close'])
    t.prune(keep,preserve_branch_length=True)
    while len(t.children)==1: t=t.children[0].detach()
    t.dist=0; t.ladderize(); L=t.get_leaves(); N=len(L)
    for i,l in enumerate(L): l.y=i
    for n in t.traverse('preorder'): n.x=0 if n.up is None else n.up.x+n.dist
    for n in t.traverse('postorder'):
        if not n.is_leaf(): n.y=(n.children[0].y+n.children[-1].y)/2
    from collections import Counter     # which reference labels would collide
    _c=Counter(reflabel(l.name) for l in L if info.get(l.name) is None)
    DUP={k for k,v in _c.items() if v>1}
    FS=a.fs; W,row,top,bot,left=12.0,0.30,2.4,0.9,0.25; Ht=top+N*row+bot
    fig=plt.figure(figsize=(W,Ht),facecolor='white'); r=fig.canvas.get_renderer()
    ax=fig.add_axes([0,0,1,1]); ax.axis('off'); ax.set_xlim(0,W); ax.set_ylim(Ht,0)
    Y=lambda y: top+(y+.5)*row; wid=lambda o: o.get_window_extent(r).width/fig.dpi
    lab={}
    for l in L:
        q=info.get(l.name)
        if q is None:
            o=ax.text(0,Y(l.y),reflabel(l.name,DUP),va='center',fontsize=FS,style='italic',color=GREY)
            lab[l]=(o,None,wid(o))
        else:
            o=ax.text(0,Y(l.y),q['id'],va='center',fontsize=FS,fontweight='bold',color=ORANGE)
            col=GREEN if M2.good(q['sup']) else BROWN
            b=ax.text(0,Y(l.y),supfmt(q['sup']),va='center',fontsize=FS,fontweight='bold',color=col)
            lab[l]=(o,b,wid(o)+0.22+wid(b))
    k=min((W-left-0.35-lab[l][2])/l.x for l in L if l.x>0)
    X=lambda x: left+x*k; ln=dict(color=BRANCH,lw=1.6,solid_capstyle='projecting',zorder=2)
    for n in t.traverse():
        if n.is_leaf(): continue
        ax.plot([X(n.x)]*2,[Y(n.children[0].y),Y(n.children[-1].y)],**ln)
        for h in n.children: ax.plot([X(n.x),X(h.x)],[Y(h.y)]*2,**ln)
    for l,(o,b,_) in lab.items():
        isref=info.get(l.name) is None
        ax.plot(X(l.x),Y(l.y),'o',ms=9,color=GREY if isref else ORANGE,zorder=5,
                markeredgecolor='white',markeredgewidth=0.6)
        o.set_x(X(l.x)+0.16)
        if b: b.set_x(X(l.x)+0.16+wid(o)+0.22)

    yb=Ht-0.45; ax.plot([left,left+0.5*k],[yb,yb],color='k',lw=2.2)
    ax.text(left,yb+0.14,'0.5 substitutions/site',va='top',fontsize=FS)
  
    hs=[Line2D([],[],marker='o',ls='',color=ORANGE,ms=10,label='Cricket candidate'),
        Line2D([],[],marker='o',ls='',color=GREY,ms=10,label='Reference receptor'),
        Line2D([],[],marker='s',ls='',color=GREEN,ms=10,label='SH-aLRT \u2265 80 and UFBoot \u2265 95'),
        Line2D([],[],marker='s',ls='',color=BROWN,ms=10,label='SH-aLRT < 80 or UFBoot < 95')]
    lg=fig.legend(handles=hs,loc='upper right',bbox_to_anchor=(1-0.03,1-0.03/Ht*10),fontsize=FS,
                  frameon=True,borderpad=0.9,labelspacing=0.75,handletextpad=0.8)
    lg.get_frame().set_edgecolor('black'); lg.get_frame().set_linewidth(1.0); lg.get_frame().set_boxstyle('square',pad=0.5)
    for e in ('png','pdf'): fig.savefig(f'{a.out}/{a.name}.{e}',dpi=300)
    plt.close(fig)
    nlow=sum(1 for q in chosen if not M2.good(q['sup']))
    print(f'{a.name}: {len(chosen)} receptors, {len(fams)} families, {N} tips, {nlow} below the 80/95 cutoff -> {a.out}/{a.name}.png  ({W} x {Ht:.1f} in)')
