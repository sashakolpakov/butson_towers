"""Independent complete replay of the newly exposed two-free C6 D pool.

All raw orbit words and every retained coordinate are checked by a direct
integer N-bitmask construction. A separate sample uses all714 cyclic shifts
of the literal length714 binary row. No matrix existence claim is made.
"""
from pathlib import Path
from itertools import product,islice
from collections import defaultdict
import argparse,hashlib,json,random,time
import numpy as np

def require(ok,message):
    if not ok:raise ValueError(message)
def rotate(mask,s,n):
    s%=n
    return ((mask<<s)&((1<<n)-1))|(mask>>(n-s))
def digest(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workdir',type=Path,default=Path.cwd(),help='directory with pools/, generate.cpp and match.cpp')
    parser.add_argument('--old-c-pool',type=Path,help='optional retained historical expanded C pool for byte comparison')
    parser.add_argument('--output',type=Path,help='report path; defaults to workdir/independent-D-replay.json')
    parser.add_argument('--literal-samples',type=int,default=1024)
    args=parser.parse_args();folder=args.workdir/'pools';start=time.perf_counter()
    p7={1,2,4};p17={pow(2,i,17)for i in range(8)}
    def cell(x):
        u,v=x%7,x%17
        return 3*(0 if u==0 else 1 if u in p7 else 2)+(0 if v==0 else 1 if v in p17 else 2)
    bases=[0]*9
    for x in range(119):bases[cell(x)]|=1<<x
    weights=[x.bit_count()for x in bases]
    require(weights==[1,8,8,3,24,24,3,24,24],'orbit weights differ')
    masks=[];choice=defaultdict(list)
    for word in range(512):
        mask=0
        for j,base in enumerate(bases):
            if(word>>j)&1:mask|=base
        masks.append(mask)
        choice[119-2*mask.bit_count()].append(word)
    beta=(-9,-9,-7,-7,-7,-5)
    used=sorted({word for c in beta for word in choice[c]})
    compact=np.full(512,-1,dtype=np.int16)
    for i,word in enumerate(used):compact[word]=i
    lookup119={(x%7,x%17):x for x in range(119)}
    # Positive N shifts, independent of the native generator's rotation sign.
    shifts=[lookup119[u,v]for u in(0,1,3)for v in(0,1,3)]
    cross=np.empty((len(used),len(used),9),dtype=np.int16)
    for i,a in enumerate(used):
        for j,b in enumerate(used):
            for k,s in enumerate(shifts):
                cross[i,j,k]=119-2*(masks[a]^rotate(masks[b],-s,119)).bit_count()
    dtype=np.dtype([('word','<u8'),('key','<i4',(20,)),('odd','<i2',(6,))])
    require(dtype.itemsize==100,'wrong packed layout')
    path=folder/'pool-3.bin';stored=np.fromfile(path,dtype=dtype)
    require(len(set(map(int,stored['word'])))==len(stored),'duplicate retained words')
    qcoef=np.array(((1,2,2,1),(1,1,-1,-1),(1,-1,-1,1),(1,-2,2,-1)),dtype=np.int64)
    def coordinates(paf):
        # Actual joint inversion makes shifts0,3 even separately in N.
        require(np.array_equal(paf[:,(0,3),3:6],paf[:,(0,3),6:9]),'forced endpoint PAF symmetry failed')
        average=paf[:,:,:3].astype(np.int64)
        pair=paf[:,:,3:6].astype(np.int64)+paf[:,:,6:9]
        require(not np.any(pair%2),'nonintegral PAF average')
        average=np.concatenate((average,pair//2),axis=2)
        pieces=[]
        for a in range(4):
            for b in range(2):
                g=np.einsum('q,nqj->nj',qcoef[a],average[:,:,:3]+(6 if b==0 else -1)*average[:,:,3:6])
                E=8*(2*g[:,0]-g[:,1]-g[:,2]);F=8*(g[:,1]-g[:,2])
                if b==0:pieces.extend((E,F))
                else:pieces.extend((16*(g[:,0]+8*g[:,1]+8*g[:,2]),E,F))
        keys=np.stack(pieces,axis=1)
        odd=np.concatenate((paf[:,1,6:9]-paf[:,1,3:6],paf[:,2,6:9]-paf[:,2,3:6]),axis=1)
        return keys,odd
    def accepted(keys):
        result=np.ones(len(keys),dtype=bool)
        for k in range(0,20,5):
            for e,f in((keys[:,k],keys[:,k+1]),(keys[:,k+2],np.zeros(len(keys),dtype=np.int64)),(keys[:,k+3],keys[:,k+4])):
                gap=46016-e
                result&=(gap>=0)&(gap*gap>=17*f*f)
        return result
    iterator=product(*(choice[c]for c in beta));raw=0;retained=0;zero_odd=0
    while True:
        batch=list(islice(iterator,4096))
        if not batch:break
        words=np.array(batch,dtype=np.int64);idx=compact[words]
        paf=np.zeros((len(batch),4,9),dtype=np.int32)
        for dq in range(4):
            for q in range(6):paf[:,dq,:]+=cross[idx[:,q],idx[:,(q+dq)%6],:]
        keys,odd=coordinates(paf);good=accepted(keys)
        packed=np.zeros(len(batch),dtype=np.uint64)
        for q in range(6):packed|=words[:,q].astype(np.uint64)<<(9*q)
        n=int(good.sum());part=stored[retained:retained+n]
        require(np.array_equal(packed[good],part['word']),'retained word stream differs')
        require(np.array_equal(keys[good],part['key']),'average spectral coordinate differs')
        require(np.array_equal(odd[good],part['odd']),'stored odd coordinate differs')
        zero_odd+=int(np.all(odd[good]==0,axis=1).sum())
        raw+=len(batch);retained+=n
    require(raw==746496 and retained==len(stored)==45232 and zero_odd==24,'reported counts differ')
    enumeration_seconds=time.perf_counter()-start
    # Separate literal714-bit geometry, rather than the fibre cross table.
    embed=[[0]*9 for _ in range(6)]
    for x in range(714):embed[x%6][cell(x)]|=1<<x
    lookup714={(x%6,x%7,x%17):x for x in range(714)}
    rng=random.Random(202611282876)
    indices=set((0,len(stored)-1))
    indices.update(rng.sample(range(len(stored)),min(args.literal_samples,len(stored))))
    for i in sorted(indices):
        record=stored[i];word=int(record['word']);mask=0
        for q in range(6):
            source=(word>>(9*q))&511
            for j in range(9):
                if(source>>j)&1:mask|=embed[q][j]
        actual=[714-2*(mask^rotate(mask,t,714)).bit_count()for t in range(714)]
        orbit=np.array([[[actual[lookup714[q,u,v]]for u in(0,1,3)for v in(0,1,3)]for q in range(4)]],dtype=np.int32)
        keys,odd=coordinates(orbit)
        require(np.array_equal(keys[0],record['key']),'literal714 spectral sample differs')
        require(np.array_equal(odd[0],record['odd']),'literal714 odd sample differs')
    old=args.old_c_pool
    same_C=None if old is None else old.is_file()and digest(old)==digest(folder/'pool-2.bin')
    result=dict(schema='new-nonreflective-C6-two-free-D-independent-replay-v1',success=True,
        scope='Complete raw and retained D-pool replay for its fixed N multipliers/coarse profile. Literal714-shift replay is the separately counted sample only. No source or matrix existence claim.',
        beta=beta,N_orbit_weights=weights,distinct_N_words=len(used),N_cross_entries_checked=int(cross.size),
        raw_D_words_checked=raw,retained_D_records_checked=retained,all20_even_and6_odd_coordinates_compared=True,
        zero_odd_retained_records=zero_odd,
        odd_convention='literal PAF(Qshift,C7NQR,C17class)-PAF(Qshift,C7QR,C17class); Qshifts1,2; C17classes0,QR,NQR',
        literal714_records_replayed=len(indices),all_cyclic_shifts_per_literal_record=714,
        retained_C_pool_byte_identical_to_prior_pool=same_C,
        prior_C_pool_hash=digest(old)if old is not None and old.is_file()else None,
        old_C_pool_comparison_requested=old is not None,
        pool_C_sha256=digest(folder/'pool-2.bin'),pool_D_sha256=digest(path),
        native_generator_source_sha256=digest(args.workdir/'generate.cpp'),
        matcher_source_sha256=digest(args.workdir/'match.cpp'),
        independent_checker_source_sha256=digest(Path(__file__)),
        complete_raw_enumeration_seconds=enumeration_seconds,total_seconds=time.perf_counter()-start)
    (args.output or args.workdir/'independent-D-replay.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
