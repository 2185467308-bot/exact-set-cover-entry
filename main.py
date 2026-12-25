"""Exact minimum set cover for a batch of instances (U <= 40, M <= 64).

Reads T instances and writes, per instance, the fewest subsets whose union
is the whole universe, or -1 when some element is in no subset.  On the
make.fun grader the batch is the single file in /input and the answer goes
to the matching file in /output; the local process driver passes those
directories as MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR instead, so they are
read first and /input, /output are the fallback.  With no input file in
either place it reads stdin and writes stdout, as the brief describes.

Method, per instance (sets are Python int bitmasks over the universe):
  * reductions: drop duplicate/empty sets, dominated elements (an element
    whose covering sets are a superset of another element's is covered
    whenever that other one is) and dominated sets (subset of another);
  * relabel elements by increasing degree, so the lowest set bit of the
    uncovered mask is a minimum-degree uncovered element to branch on;
  * upper bound from the greedy cover; lower bounds from a greedy packing
    (elements no two of which share a set), from the largest set sizes,
    and from dual weights w >= 0 with every set's weight sum <= 1, built
    by a primal-dual raising process and refined by a few Barzilai-Borwein
    projected-gradient steps on a penalised dual objective, then rescaled
    to feasibility;
  * exact decision search for k = lower bound, lower bound + 1, ... :
    depth-first branch and bound on a minimum-degree uncovered element,
    trying its covering sets in decreasing covered-weight order, dropping
    dominated candidates, and pruning by the remaining dual weight, by a
    packing bound on the uncovered elements, by the largest set size, and
    by memoised failed uncovered masks.  The first feasible k, or the
    greedy bound when none below it is feasible, is the exact optimum.
"""
import math
import sys
from operator import mul

sys.setrecursionlimit(10000)


def solve_one(U0, masks_in):
    if U0==0: return 0  # the empty universe needs no subsets
    full0=(1<<U0)-1
    masks=list({m for m in masks_in if m})
    union=0
    for m in masks: union|=m
    if union!=full0: return -1
    if full0 in masks: return 1
    # element domination
    setmask=[0]*U0; deg0=[0]*U0
    for i,m in enumerate(masks):
        mm=m
        while mm:
            b=mm&-mm;e=b.bit_length()-1;mm^=b;setmask[e]|=1<<i;deg0[e]+=1
    order=sorted(range(U0),key=deg0.__getitem__); kept=[]
    for e in order:
        se=setmask[e]; dom=False
        for b in kept:
            if setmask[b]&~se==0: dom=True;break
        if not dom: kept.append(e)
    if len(kept)<U0:
        remap={e:i for i,e in enumerate(kept)}
        newmasks=[]
        for m in masks:
            nm=0;mm=m
            while mm:
                b=mm&-mm;e=b.bit_length()-1;mm^=b
                j=remap.get(e)
                if j is not None: nm|=1<<j
            if nm: newmasks.append(nm)
        masks=list(set(newmasks)); U=len(kept)
    else:
        U=U0
    full=(1<<U)-1
    if full in masks: return 1
    # set domination
    masks.sort(key=lambda m:-m.bit_count())
    keptm=[]
    for m in masks:
        dom=False
        for km in keptm:
            if m&~km==0: dom=True;break
        if not dom: keptm.append(m)
    masks=keptm
    # relabel by degree ascending
    deg=[0]*U
    for m in masks:
        mm=m
        while mm:
            b=mm&-mm;deg[b.bit_length()-1]+=1;mm^=b
    order=sorted(range(U),key=deg.__getitem__)
    remap=[0]*U
    for i,e in enumerate(order): remap[e]=i
    nmasks=[]
    for m in masks:
        nm=0;mm=m
        while mm:
            b=mm&-mm;e=b.bit_length()-1;mm^=b;nm|=1<<remap[e]
        nmasks.append(nm)
    masks=nmasks
    sizes=[m.bit_count() for m in masks]; maxsize=max(sizes)
    elem_sets=[[] for _ in range(U)]; conflict=[0]*U
    for i,m in enumerate(masks):
        mm=m
        while mm:
            b=mm&-mm;e=b.bit_length()-1;mm^=b
            elem_sets[e].append(i); conflict[e]|=m
    degree=[len(x) for x in elem_sets]
    # upper bound: greedy cover (most newly covered elements first)
    unc=full; ub=0
    while unc:
        best=0; bg=-1
        for m in masks:
            g=(m&unc).bit_count()
            if g>bg: bg=g; best=m
        unc&=~best; ub+=1
    # packing bound root
    cand=full;pack=0
    while cand:
        b=cand&-cand;e=b.bit_length()-1;pack+=1;cand&=~conflict[e]
    ss=sorted(sizes,reverse=True);acc=0;lb_size=0
    for s in ss:
        acc+=s;lb_size+=1
        if acc>=U: break
    lb=max(lb_size,pack)
    if lb>=ub: return ub
    # dual weights by primal-dual raising (rates 1/sqrt(degree))
    rates=[1.0/math.sqrt(d) for d in degree]
    w=[0.0]*U; load=[0.0]*len(masks); active=full; t=0.0; ratesum=[]
    for m in masks:
        s=0.0;mm=m
        while mm:
            b=mm&-mm;e=b.bit_length()-1;mm^=b;s+=rates[e]
        ratesum.append(s)
    while active:
        bd=1e18;best=-1
        for i in range(len(masks)):
            rs=ratesum[i]
            if rs>1e-12 and masks[i]&active:
                d=(1.0-load[i])/rs
                if d<bd: bd=d;best=i
        t+=bd
        load=[l+rs*bd for l,rs in zip(load,ratesum)]
        deact=masks[best]&active; mm=deact
        while mm:
            b=mm&-mm;e=b.bit_length()-1;mm^=b
            w[e]=rates[e]*t; re=rates[e]
            for s in elem_sets[e]: ratesum[s]-=re
        active&=~deact
    wsum=sum(w)

    # refine the dual weights with Barzilai-Borwein steps
    set_elems=[]
    for m in masks:
        els=[];mm=m
        while mm:
            b=mm&-mm;els.append(b.bit_length()-1);mm^=b
        set_elems.append(tuple(els))
    rho=10.0
    def fg(wv):
        get=wv.__getitem__
        loads=[sum(map(get,s)) for s in set_elems]
        viol=[l-1.0 if l>1.0 else 0.0 for l in loads]
        f=-sum(wv)+rho*0.5*sum(map(mul,viol,viol))+0.005*sum(map(mul,wv,wv))
        vg=viol.__getitem__
        g=[-1.0+rho*sum(map(vg,es))+0.01*x for es,x in zip(elem_sets,wv)]
        return f,g,loads
    f,g,loads=fg(w); alpha=0.01
    for _ in range(10):
        wn=[x-alpha*gi if x-alpha*gi>0.0 else 0.0 for x,gi in zip(w,g)]
        fn,gn,loadsn=fg(wn)
        while fn>f+1e-9 and alpha>1e-6:
            alpha*=0.5
            wn=[x-alpha*gi if x-alpha*gi>0.0 else 0.0 for x,gi in zip(w,g)]
            fn,gn,loadsn=fg(wn)
        s=[a-b for a,b in zip(wn,w)]; y=[a-b for a,b in zip(gn,g)]
        sy=sum(map(mul,s,y))
        if sy>1e-12:
            alpha=min(1.0,max(1e-4,sum(map(mul,s,s))/sy))
        w,f,g,loads=wn,fn,gn,loadsn
    maxload=max(loads)
    if maxload>1.0:
        w=[x/maxload for x in w]
    wsum=sum(w)
    if math.ceil(wsum-1e-9)>lb:
        lb=math.ceil(wsum-1e-9)
        if lb>=ub: return ub

    elem_masks=[]
    for e in range(U):
        lst=[masks[i] for i in elem_sets[e]]
        lst.sort(key=lambda m:-m.bit_count())
        elem_masks.append(lst)
    # byte tables: weight of any mask in five lookups
    tabs=[]
    for shift in range(0,40,8):
        tt=[0.0]*256
        for v in range(1,256):
            b=v&-v;bit=b.bit_length()-1;e=shift+bit
            tt[v]=tt[v^b]+(w[e] if e<U else 0.0)
        tabs.append(tt)
    t0,t1,t2,t3,t4=tabs
    failed={}
    masks_by_size=sorted(masks,key=lambda m:-m.bit_count())
    def dfs(unc,k,ws,_failed=failed,_em=elem_masks,_conf=conflict,_masks=masks_by_size,
            _max=maxsize,_t0=t0,_t1=t1,_t2=t2,_t3=t3,_t4=t4):
        if not unc: return True
        if ws>k+1e-9: return False
        pc=unc.bit_count()
        if pc>k*_max: return False
        if k==1:
            for m in _masks:
                if m&unc==unc: return True
            return False
        prev=_failed.get(unc)
        if prev is not None and prev>=k: return False
        # packing bound
        cand=unc;c=0
        while cand:
            b=cand&-cand;c+=1
            if c>k:
                _failed[unc]=k; return False
            cand&=~_conf[b.bit_length()-1]
        be=(unc&-unc).bit_length()-1
        need_w=ws-k+1; need_c=pc-(k-1)*_max
        kept=[]
        for m in _em[be]:
            mu=m&unc
            if mu.bit_count()<need_c: continue
            gw=_t0[mu&255]+_t1[(mu>>8)&255]+_t2[(mu>>16)&255]+_t3[(mu>>24)&255]+_t4[mu>>32]
            if gw<need_w-1e-9: continue
            dom=False
            for km,_ in kept:
                if mu&~km==0: dom=True;break
            if not dom: kept.append((mu,gw))
        # try candidates covering the most dual weight first
        kept.sort(key=lambda x:-x[1])
        for mu,gw in kept:
            if dfs(unc&~mu,k-1,ws-gw): return True
        if _failed.get(unc,-1)<k: _failed[unc]=k
        return False
    for k in range(lb,ub):
        if dfs(full,k,wsum): return k
    return ub

def main():
    import os
    # The local process driver hands over the input/output directories as
    # MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR; on the grader (and in a
    # container) they are unset or already /input and /output.
    in_dir=os.environ.get('MAKEFUN_INPUT_DIR') or '/input'
    out_dir=os.environ.get('MAKEFUN_OUTPUT_DIR') or '/output'
    data=None; outpath=None
    try:
        names=[n for n in os.listdir(in_dir) if n.endswith('.in')]
    except OSError:
        names=[]
    if names:
        name=sorted(names)[0]
        with open(os.path.join(in_dir,name),'rb') as fh: data=fh.read()
        outpath=os.path.join(out_dir,name[:-3]+'.out')
    else:
        data=sys.stdin.buffer.read()
    nums=list(map(int,data.split()))
    if not nums: return
    T=nums[0]; i=1; out=[]
    for _ in range(T):
        U=nums[i]; M=nums[i+1]; i+=2; masks=[]
        for _ in range(M):
            k=nums[i]; i+=1; m=0
            for e in nums[i:i+k]: m|=1<<e
            i+=k; masks.append(m)
        out.append(str(solve_one(U,masks)))
    text="\n".join(out)+"\n" if out else ""
    if outpath:
        os.makedirs(out_dir,exist_ok=True)
        with open(outpath,'w') as fh: fh.write(text)
    else:
        sys.stdout.write(text)
if __name__=='__main__':
    main()
