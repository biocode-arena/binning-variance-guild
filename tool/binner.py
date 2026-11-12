#!/usr/bin/env python3
"""Original length-aware composition and differential-coverage binner."""
import os
import sys
import time
import tempfile
import subprocess
import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))

def log(message):
    print('[binner] '+message, file=sys.stderr, flush=True)

def read_inputs(fasta, depth, threads, tmp, with_transform=False):
    meta, data = os.path.join(tmp,'contigs.tsv'), os.path.join(tmp,'tnf.f32')
    moments=os.path.join(tmp,'moments.bin')
    command=[os.path.join(ROOT,'features'),fasta,meta,data,str(threads)]
    pairs_path=os.path.join(tmp,'window-pairs.bin')
    if with_transform:command.extend([moments,pairs_path])
    subprocess.run(command,check=True)
    names=[]; sizes=[]
    with open(meta) as fh:
        for line in fh:
            a,b=line.rstrip().split('\t'); names.append(a);sizes.append(int(b))
    lengths=np.asarray(sizes,dtype=np.float64)
    tnf=np.fromfile(data,dtype=np.float32).reshape(len(names),136)
    ids={v:i for i,v in enumerate(names)}
    with open(depth) as fh:
        header=next(fh).rstrip().split('\t')
        cols=[j for j in range(3,len(header)) if not header[j].lower().endswith('-var')]
        if not cols: cols=[2]
        cov=np.zeros((len(names),len(cols)),dtype=np.float64)
        var=np.zeros_like(cov)
        for line in fh:
            a=line.rstrip().split('\t')
            i=ids.get(a[0])
            if i is None: continue
            for k,j in enumerate(cols):
                cov[i,k]=max(0,float(a[j]))
                var[i,k]=max(0,float(a[j+1])) if j+1<len(a) and j+1<len(header) and header[j+1].lower().endswith('-var') else cov[i,k]
    result=(names,lengths,tnf,np.nan_to_num(cov,nan=0,posinf=1e7),np.nan_to_num(var,nan=0,posinf=1e10))
    if not with_transform:return result
    transform=None
    with open(moments,'rb') as fh:
        count=int(np.fromfile(fh,dtype=np.uint64,count=1)[0])
        matrix=np.fromfile(fh,dtype=np.float64).reshape(136,136)
    if count>=272 and np.trace(matrix)>5:
        eig,vec=np.linalg.eigh(matrix)
        eig=np.maximum(eig,0)
        weight=np.clip(np.sqrt(.25/(eig+.10)),.30,2.0)
        weight*=np.clip(np.sqrt(34/max(np.sum(eig*weight**2),1e-6)),.5,2.)
        transform=((vec*weight[None,:])@vec.T).astype(np.float32)
        log(f'Calibrated composition distances from {count:,} within-contig pairs')
    dtype=np.dtype([('id','<u4'),('length','<f4'),('y','<f4',(2,136))])
    pairs=np.fromfile(pairs_path,dtype=dtype,offset=8)
    return result+(transform,pairs)

from model import cluster

def main():
    start=time.monotonic()
    fasta,depth,bams,out,threads=sys.argv[1:];threads=int(threads)
    with tempfile.TemporaryDirectory(prefix='binner-') as tmp:
        names,lengths,tnf,cov,var,transform,pairs=read_inputs(fasta,depth,threads,tmp,with_transform=True)
        if len(names)==0: raise ValueError('Assembly contains no contigs')
        log(f'Read {len(names):,} contigs, {lengths.sum()/1e6:.2f} Mb and {cov.shape[1]} samples')
        labels=cluster(lengths,tnf,cov,var,threads,names,bams,transform,pairs)
        with open(out,'w') as fh:
            for name,k in zip(names,labels):
                if k>=0: fh.write(f'{name}\tbin_{k+1:05d}\n')
        log(f'Wrote {len(set(labels[labels>=0]))} bins in {time.monotonic()-start:.2f} s')
if __name__=='__main__': main()
