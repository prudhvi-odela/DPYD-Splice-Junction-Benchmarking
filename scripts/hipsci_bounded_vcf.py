"""Bounded exact-site scan of the HipSci example VCF using its public TBI."""
import gzip
import io
import json
import re
import struct
import sys
import urllib.request
from pathlib import Path

BASE = ('https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ127/ERZ127270/'
        'HPSI0114i-joxm_1.wec.gtarray.HumanCoreExome-12_v1_0.imputed_phased.20150604.genotypes.vcf.gz')
CAP = 25_000_000
SITES = (97915614, 98045449)
used = 0
log = Path(sys.argv[1])
out = Path(sys.argv[2])
if log.exists():
    used = sum(json.loads(line)['bytes'] for line in log.read_text(encoding='utf-8').splitlines())
def fetch(url, first, last):
    global used
    length = last - first + 1
    entry = dict(url=url + '?range=' + str(first) + '-' + str(last), range=f'bytes={first}-{last}', bytes=0)
    try:
        if length > CAP - used:
            raise ValueError('Transfer cap would be exceeded')
        req = urllib.request.Request(url + '?range=' + str(first) + '-' + str(last), headers={'Range':entry['range'], 'Accept-Encoding':'identity', 'User-Agent':'DPYD-feasibility/1.0'})
        with urllib.request.urlopen(req, timeout=12) as response:
            entry.update(status=response.status, content_range=response.headers.get('Content-Range'))
            m = re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)', entry['content_range'] or '')
            if response.status != 206 or not m or int(m[1]) != first or int(m[2]) != min(last, int(m[3])-1):
                raise ValueError('Unexpected response; body not read')
            remaining = int(m[2])-first+1
            body = bytearray()
            entry['total_bytes'] = int(m[3])
            while remaining:
                chunk = response.read1(min(65536, remaining))
                if not chunk:
                    break
                body.extend(chunk)
                used += len(chunk)
                entry['bytes'] += len(chunk)
                remaining -= len(chunk)
            if len(body) != int(m[2])-first+1:
                raise ValueError('Short response')
            return body, int(m[3])
    except Exception as exc:
        entry['error'] = str(exc)
        if hasattr(exc, 'code'):
            entry['status'] = exc.code
        raise
    finally:
        with log.open('a', encoding='utf-8') as handle:
            handle.write(json.dumps(entry)+'\n')

def read_index(raw):
    f = io.BytesIO(gzip.decompress(raw))
    if f.read(4) != b'TBI\x01':
        raise ValueError('Incorrect index signature')
    n, fmt, seq, beg, end, meta, skip, size = struct.unpack('<8i', f.read(32))
    if (fmt,seq,beg) != (2,1,2):
        raise ValueError('Unexpected VCF index preset')
    names = f.read(size).decode().rstrip('\0').split('\0')
    if len(names)!=n or sum(x in ('1','chr1') for x in names)!=1:
        raise ValueError('Ambiguous target contig')
    genome = {}
    for name in names:
        bins = {}
        for _ in range(struct.unpack('<i',f.read(4))[0]):
            bin_id, count = struct.unpack('<Ii',f.read(8))
            bins[bin_id] = [struct.unpack('<QQ', f.read(16)) for _ in range(count)]
        count = struct.unpack('<i',f.read(4))[0]
        linear = struct.unpack(f'<{count}Q', f.read(count*8))
        genome[name] = bins, linear
    name = '1' if '1' in genome else 'chr1'
    return name, genome[name]

def blocks(raw, offset):
    i = 0
    while i+18 <= len(raw):
        if raw[i:i+4] != b'\x1f\x8b\x08\x04' or raw[i+12:i+16] != b'BC\x02\x00':
            raise ValueError('Invalid BGZF block')
        size = struct.unpack_from('<H',raw,i+16)[0]+1
        if i+size > len(raw):
            break
        yield (offset+i, gzip.decompress(raw[i:i+size]))
        i += size

def chunks_at(pos,bins,linear):
    p=pos-1
    ids=[0]+[base+(p>>shift) for base,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]]
    floor=linear[p>>14] if p>>14 < len(linear) else 0
    return sorted({(max(lo,floor),hi) for i in ids for lo,hi in bins.get(i,[]) if hi>max(lo,floor)})

def main():
    _, index_size = fetch(BASE+'.tbi', 0, 63)
    idx,_ = fetch(BASE+'.tbi',0,index_size-1)
    chrom,(bins,linear) = read_index(idx)
    raw,total = fetch(BASE,0,32767)
    header = b''.join(decoded for _,decoded in blocks(raw,0)).split(b'\n')
    if not any(line.startswith(b'#CHROM\t') for line in header):
        raise ValueError('Header incomplete in initial window')
    results={}
    cache={}
    for pos in SITES:
        found=set()
        selected=chunks_at(pos,bins,linear)
        for lo,hi in selected:
            a,b=lo>>16,hi>>16
            key=(a,b)
            if key not in cache:
                data,_=fetch(BASE,a,min(total-1,b+65535))
                cache[key]=dict(blocks(data,a))
            decoded=cache[key]
            if a not in decoded or (hi & 65535 and b not in decoded):
                raise ValueError('Incomplete indexed chunk')
            parts=[]
            for off, text in sorted(decoded.items()):
                if a<=off<=b:
                    parts.append(text[(lo&65535) if off==a else 0:(hi&65535) if off==b else len(text)])
            for line in b''.join(parts).decode().splitlines():
                fields=line.split('\t')
                if len(fields)>8 and fields[:2]==[chrom,str(pos)]:
                    found.add(line)
        results[pos]={'chunks':len(selected),'records':sorted(found)}
    out.write_text(json.dumps({'header':[l.decode() for l in header if l.startswith(b'#')],
                               'sites':results,'bytes':used},indent=2)+'\n',encoding='utf-8')

if __name__ == '__main__':
    main()
