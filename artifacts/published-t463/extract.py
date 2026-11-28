"""Recover and exactly verify public T463 from the Hadamard Matrix Explorer PNG.

Usage: python extract_T463_from_Explorer.py INPUT.png OUTPUT.json
Only the first row of the four GS blocks is needed. No project/search
modules are imported; integer cyclic correlations independently verify the
recovered source. Pixel indices0/1 encode+1/-1. This is source acquisition,
not a claim that the published ingredient is new.
"""
from pathlib import Path
import hashlib,json,struct,sys,zlib
import numpy as np


def extract(path,output):
 raw=Path(path).read_bytes();assert raw[:8]==b'\x89PNG\r\n\x1a\n'
 pos=8;idat=[];header=None
 while pos<len(raw):
  length=struct.unpack('>I',raw[pos:pos+4])[0];kind=raw[pos+4:pos+8];data=raw[pos+8:pos+8+length]
  crc=struct.unpack('>I',raw[pos+8+length:pos+12+length])[0]
  assert zlib.crc32(kind+data)&0xffffffff==crc
  if kind==b'IHDR':header=struct.unpack('>IIBBBBB',data)
  if kind==b'IDAT':idat.append(data)
  pos+=length+12
 assert header==(9260,9260,1,3,0,0,0)
 stride=(9260+7)//8+1;pixels=zlib.decompress(b''.join(idat))
 assert len(pixels)==9260*stride and set(pixels[::stride])=={0}
 first=np.unpackbits(np.frombuffer(pixels[1:stride],dtype=np.uint8))[:9260].astype(np.int64)
 p,w,L=463,5,2315;j=np.arange(L)
 core=np.array([first[:L],*[first[f*L:(f+1)*L][(-j-1)%L] for f in range(1,4)]])
 assert np.all(np.bitwise_xor.reduce(core,axis=0)==np.where(j%5==0,0,1))
 walsh=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]],dtype=np.int64)
 scaled=walsh.T@(1-2*core[:,w*np.arange(p)])
 assert np.all(scaled%4==0)
 t=(scaled//4)[[1,0,2,3]].copy();t[0]*=-1
 assert np.all(np.sum(abs(t),axis=0)==1) and t[:,0].tolist()==[1,0,0,0]
 correlations=[int(np.sum(t*np.roll(t,-s,axis=1))) for s in range(p)]
 assert correlations==[p]+[0]*(p-1)
 mu,m=15,11;used={0};states=[];representatives=[]
 for r in range(1,p):
  if r in used:continue
  axis=int(np.flatnonzero(t[:,r])[0]);negative=int(t[axis,r]<0);states.append(2*axis+negative);representatives.append(r)
  x=r
  for _ in range(m):
   assert x not in used;used.add(x)
   assert t[axis,x]==1-2*negative
   x=x*mu%p
  assert x==r
 assert len(states)==42 and len(used)==p and pow(mu,m,p)==1
 result=dict(schema='published-T463-Explorer-extraction-v1',p=p,m=m,mu=mu,coordinate_action='identity',
  orbit_representatives=representatives,states=states,origin_state=0,
  entry_alphabet=[-1,0,1],literal_rows=t.tolist(),row_sums=t.sum(axis=1).tolist(),
  all_integer_correlations=correlations,one_sign_per_position=True,all_shifts_verified=p,
  identity_multiplier_covariance_verified=True,
  state_encoding='2*axis+negative_bit; origin_state0 is separate from42nonoriginstates',
  source_url='https://www.math74.com/Hadamard/09/Hadamard_9260.png',
  source_formula='G(TM(463),W(5))',source_png_sha256=hashlib.sha256(raw).hexdigest(),
  decoder=dict(pixel_index0=1,pixel_index1=-1,GS_block_width=L,reflection='x+y=-1mod2315',
    CRT_slice='x=5*i, i=0..462',inverse_code='Walsh4.T/4',normalization='swapdecodedcoordinates0/1;negatecoordinate0'),
  extraction_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
  new_ingredient_claimed=False,new_order_claimed=False)
 Path(output).write_text(json.dumps(result,indent=2)+'\n')
 print(json.dumps({k:result[k] for k in ['p','m','mu','row_sums','all_shifts_verified','source_png_sha256']},indent=2))
if __name__=='__main__':extract(*sys.argv[1:])
