"""Small indexed BAM end-window reader; only mate reference links are retained.

This is a BAM/BGZF/BAI format reader written for this tool. It does not invoke
alignment software and does not inspect alignment bases or reference genomes.
"""
import collections
import os
import struct
import zlib

U32=struct.Struct('<I');I32=struct.Struct('<i');U64=struct.Struct('<Q')

class BGZF:
    def __init__(self,path):
        self.f=open(path,'rb');self.block=b'';self.offset=0;self.next=0;self.at=0
    def load(self,offset):
        self.f.seek(offset);header=self.f.read(12)
        if len(header)!=12: self.block=b'';return False
        if header[:3]!=b'\x1f\x8b\x08':raise ValueError('Not a BGZF BAM')
        xlen=struct.unpack_from('<H',header,10)[0];extra=self.f.read(xlen)
        p=0;size=None
        while p+4<=len(extra):
            tag=extra[p:p+2];length=struct.unpack_from('<H',extra,p+2)[0]
            if tag==b'BC' and length==2:size=struct.unpack_from('<H',extra,p+4)[0]+1
            p+=4+length
        if size is None:raise ValueError('BGZF block has no size')
        raw=header+extra+self.f.read(size-12-xlen)
        self.block=zlib.decompress(raw,wbits=31);self.offset=offset;self.next=offset+size;self.at=0
        return bool(self.block)
    def seek(self,virtual):
        offset=virtual>>16
        if offset!=self.offset or not self.block:self.load(offset)
        self.at=virtual&65535
    def tell(self):
        if self.at==len(self.block):return self.next<<16
        return (self.offset<<16)|self.at
    def read(self,count):
        if self.at+count<=len(self.block):
            out=self.block[self.at:self.at+count];self.at+=count;return out
        out=bytearray()
        while count:
            if self.at>=len(self.block) and not self.load(self.next):break
            take=min(count,len(self.block)-self.at);out+=self.block[self.at:self.at+take];self.at+=take;count-=take
        return bytes(out)
    def close(self):self.f.close()

def read_header(reader):
    reader.seek(0)
    if reader.read(4)!=b'BAM\1':raise ValueError('Not a BAM file')
    size=I32.unpack(reader.read(4))[0];reader.read(size)
    n=I32.unpack(reader.read(4))[0];names=[];lengths=[]
    for _ in range(n):
        size=I32.unpack(reader.read(4))[0];names.append(reader.read(size)[:-1].decode('utf-8'))
        lengths.append(I32.unpack(reader.read(4))[0])
    return names,lengths

def overlap_bins(start,end):
    end=max(start,end-1)
    out=[0]
    for base,shift in ((1,26),(9,23),(73,20),(585,17),(4681,14)):
        out.extend(range(base+(start>>shift),base+(end>>shift)+1))
    return set(out)

def indexed_chunks(path,targets,lengths,window=1000):
    # Keep only bins overlapping one of the requested end windows.
    output=[]
    with open(path,'rb') as f:
        if f.read(4)!=b'BAI\1':raise ValueError('Unsupported BAM index')
        n=I32.unpack(f.read(4))[0]
        for ref in range(n):
            desired=None
            if ref in targets:
                size=lengths[ref]
                desired=overlap_bins(0,min(size,window))|overlap_bins(max(0,size-window),size)
            nb=I32.unpack(f.read(4))[0]
            for _ in range(nb):
                key,nchunk=struct.unpack('<II',f.read(8));raw=f.read(nchunk*16)
                if desired is not None and key in desired:
                    output.extend(struct.iter_unpack('<QQ',raw))
            intervals=I32.unpack(f.read(4))[0];f.seek(intervals*8,1)
    output.sort();merged=[]
    for lo,hi in output:
        if not hi>lo:continue
        if merged and (lo>>16)<=(merged[-1][1]>>16):merged[-1]=(merged[-1][0],max(hi,merged[-1][1]))
        else:merged.append((lo,hi))
    return merged

def extract_one(path,assembly_ids,target_ids,budget=128*1024*1024):
    reader=BGZF(path)
    try:
        names,lengths=read_header(reader)
        to_assembly=[assembly_ids.get(name,-1) for name in names]
        targets={r for r,a in enumerate(to_assembly) if a in target_ids}
        index=path+'.bai'
        if not os.path.isfile(index):index=os.path.splitext(path)[0]+'.bai'
        if not os.path.isfile(index):return {},0
        chunks=indexed_chunks(index,targets,lengths)
        links=collections.Counter();seen=set();used=0
        for lo,hi in chunks:
            cost=(hi>>16)-(lo>>16)+65536
            if used+cost>budget:continue
            used+=cost;reader.seek(lo)
            while reader.tell()<hi:
                rawsize=reader.read(4)
                if len(rawsize)<4:break
                size=I32.unpack(rawsize)[0]
                if size<32 or size>16*1024*1024:raise ValueError('Invalid BAM record size')
                rec=reader.read(size)
                if len(rec)!=size:break
                ref,pos,bmn,fn,lseq,mate,mpos,tlen=struct.unpack_from('<iiIIiiii',rec,0)
                flag=fn>>16;mapq=(bmn>>8)&255
                if ref not in targets or mate<0 or mate==ref or mate>=len(names):continue
                if mapq<20 or (flag&0xF0C) or not (flag&1):continue
                a=to_assembly[ref];b=to_assembly[mate]
                if a<0 or b<0 or a==b:continue
                # Both alignments point out of their respective contig ends.
                distance=pos if flag&16 else lengths[ref]-pos-lseq
                mdistance=mpos if flag&32 else lengths[mate]-mpos-lseq
                if distance< -200 or mdistance< -200 or distance>1200 or mdistance>1200:continue
                # Count an aligned pair once, even when both windows were fetched.
                key=(min(a,b),max(a,b),pos if a<b else mpos,mpos if a<b else pos)
                if key in seen:continue
                seen.add(key);links[key[:2]]+=1
        return links,used
    finally:reader.close()

def read_links(manifest,names,targets,budget=128*1024*1024,max_samples=2):
    if manifest=='-' or len(targets)==0:return {},0
    paths=[]
    try:
        with open(manifest) as f:
            for line in f:
                path=line.strip()
                if path and path!='-':paths.append(os.path.join(os.path.dirname(os.path.abspath(manifest)),path))
    except (OSError,ValueError):return {},0
    all_links=collections.Counter();used=0;ids={name:i for i,name in enumerate(names)}
    for path in paths[:max_samples]:
        if not os.path.isfile(path):continue
        try:
            links,cost=extract_one(path,ids,set(map(int,targets)),budget//max(1,min(max_samples,len(paths))))
            all_links.update(links);used+=cost
        except (OSError,ValueError,struct.error,zlib.error) as exc:
            print('[binner] Skipping unavailable BAM link evidence: '+str(exc),file=__import__('sys').stderr,flush=True)
    return dict(all_links),used
