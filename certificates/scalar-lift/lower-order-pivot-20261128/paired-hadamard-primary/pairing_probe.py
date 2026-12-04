"""Independent PNG decoding, full Gram and fixed-column-pair diagnostics."""
from pathlib import Path
import collections,hashlib,json,struct,time,zlib
import numpy as np
BASE=Path('/tmp/paired-hadamard-primary')
def png1(path):
 data=path.read_bytes();i=8;compressed=b''
 assert data[:8]==b'\x89PNG\r\n\x1a\n'
 while i<len(data):
  n=struct.unpack('>I',data[i:i+4])[0];kind=data[i+4:i+8];payload=data[i+8:i+8+n]
  if kind==b'IHDR':w,h,depth,color,compression,filtration,interlace=struct.unpack('>IIBBBBB',payload)
  if kind==b'IDAT':compressed+=payload
  i+=n+12
 assert depth==1 and color==3 and interlace==0
 stride=(w+7)//8;raw=zlib.decompress(compressed);assert len(raw)==h*(stride+1)
 prev=bytearray(stride);lines=[]
 for y in range(h):
  off=y*(stride+1);f=raw[off];line=bytearray(raw[off+1:off+1+stride])
  for k in range(stride):
   a=line[k-1] if k else 0;b=prev[k];c=prev[k-1] if k else 0
   if f==0:p=0
   elif f==1:p=a
   elif f==2:p=b
   elif f==3:p=(a+b)//2
   elif f==4:
    p=a+b-c;pa=abs(p-a);pb=abs(p-b);pc=abs(p-c);p=a if pa<=pb and pa<=pc else b if pb<=pc else c
   else:raise ValueError(f)
   line[k]=(line[k]+p)&255
  lines.append(bytes(line));prev=line
 bits=np.unpackbits(np.frombuffer(b''.join(lines),dtype=np.uint8).reshape(h,stride),axis=1)[:,:w]
 return (1-2*bits.astype(np.int8)),bits

def pairing(bits,pairs,full=False):
 n=bits.shape[0];count=len(pairs);columns=np.asarray(pairs,dtype=np.int64)
 signatures=np.packbits(bits[:,columns[:,0]]^bits[:,columns[:,1]],axis=1,bitorder='little')
 keys=[int.from_bytes(row.tobytes(),'little') for row in signatures]
 classes={}
 for i,key in enumerate(keys):classes.setdefault(key,[]).append(i)
 mask=(1<<count)-1
 bad=sum(len(v) for k,v in classes.items() if len(v)!=len(classes.get(k^mask,[])))
 matched=sum(min(len(v),len(classes.get(k^mask,[]))) for k,v in classes.items())//2
 result=dict(column_pairs=count,signature_classes=len(classes),unmatched_row_count=bad,max_matched_row_pairs=matched,all_rows_pairable=(matched==n//2))
 if result['all_rows_pairable']:
  rowpairs=[(a,b) for k,rows in classes.items() if k<(k^mask) for a,b in zip(rows,classes[k^mask])]
  assert len(rowpairs)==n//2
  rr=np.asarray(rowpairs);quad=bits[rr[:,0,None],columns[None,:,0]]^bits[rr[:,1,None],columns[None,:,0]]^bits[rr[:,0,None],columns[None,:,1]]^bits[rr[:,1,None],columns[None,:,1]]
  assert np.all(quad==1)
  result.update(row_pairs=rowpairs,columns=pairs,literal_quadrilateral_parities_verified=True)
 return result
if __name__=='__main__':
 start=time.monotonic();H,bits=png1(BASE/'H1436.png');np.save(BASE/'H1436.npy',H)
 packed=[int.from_bytes(row.tobytes(),'little') for row in np.packbits(bits,axis=1,bitorder='little')]
 checked=0
 for i,a in enumerate(packed):
  for b in packed[:i]:assert(a^b).bit_count()==718;checked+=1
 report=dict(H1436_png_sha256=hashlib.sha256((BASE/'H1436.png').read_bytes()).hexdigest(),all_distinct_row_distances_checked=checked,full_integer_Gram_verified=True,entry_alphabet=[-1,1],order=1436)
 report['natural_consecutive']=pairing(bits,[(2*i,2*i+1) for i in range(718)])
 F=np.load(BASE/'F1196.npy');positive=pairing((F<0).astype(np.uint8),[(2*i,2*i+1) for i in range(598)])
 assert positive['all_rows_pairable'];report['positive1196']=dict(column_pairs=positive['column_pairs'],all_rows_pairable=True,literal_quadrilateral_parities_verified=True)
 report['seconds']=time.monotonic()-start;(BASE/'initial-pairing-proof.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2)[:2200])
