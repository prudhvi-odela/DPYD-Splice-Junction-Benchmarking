"""Recover an indexed regional BAM stream using bounded HTTP ranges and a verified BAI."""
import argparse
import gzip
from pathlib import Path
import re
import struct
import subprocess

START, END = 97848016, 97981282  # zero-based half-open, with flanking bases


def unpack(f, fmt):
    return struct.unpack("<"+fmt, f.read(struct.calcsize("<"+fmt)))


def read_header(part):
    with gzip.open(part, "rb") as f:
        magic = f.read(4)
        if magic != b"BAM\1":
            raise ValueError("Not a BAM header")
        n, = unpack(f,"i")
        text = f.read(n)
        refs, = unpack(f,"i")
        out = bytearray(magic+struct.pack("<i",n)+text+struct.pack("<i",refs))
        chrom = None
        for i in range(refs):
            ln, = unpack(f,"i")
            name = f.read(ln)
            size, = unpack(f,"i")
            out.extend(struct.pack("<i",ln)+name+struct.pack("<i",size))
            if name == b"chr1\0" and size == 249250621:
                chrom = i
    if chrom is None:
        raise ValueError("GRCh37-compatible chr1 not found")
    return out, chrom


def chunks(index, chrom):
    bins = {0}
    for offset, shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
        bins.update(range(offset+(START>>shift),offset+((END-1)>>shift)+1))
    with index.open("rb") as f:
        if f.read(4) != b"BAI\1" or unpack(f,"i")[0] <= chrom:
            raise ValueError("Unexpected BAI header")
        pairs = []
        for j in range(chrom+1):
            count, = unpack(f,"i")
            for _ in range(count):
                bin_id,num = unpack(f,"Ii")
                for _ in range(num):
                    start,end = unpack(f,"QQ")
                    if j==chrom and bin_id in bins:
                        pairs.append((start,end))
            num, = unpack(f,"i")
            linear = unpack(f,"Q"*num)
        minimum = linear[START>>14] if START>>14<len(linear) else 0
    merged=[]
    for start,end in sorted((max(lo,minimum),hi) for lo,hi in pairs if hi>minimum and hi>lo):
        if merged and start<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(merged[-1][1],end))
        else:
            merged.append((start,end))
    return merged


def fetch(url, start, stop, path):
    if stop-start > 8_388_608:
        raise ValueError("Range exceeds bounded-transfer limit")
    header=path.with_suffix(".header")
    original=fr"content-range: bytes {start}-{stop}/[1-9]\d*\b"
    extent = path.with_suffix(".verified_extent")
    raw = (path.read_bytes() if path.exists() and header.exists()
           and re.search(original, header.read_text(), re.I) else b"")
    if path.exists() and extent.exists() and extent.read_text() == f"{start}:{stop}:{path.stat().st_size}":
        raw = path.read_bytes()
    while len(raw) < stop-start+1:
        offset = start+len(raw)
        end = min(offset+65535, stop)
        for _ in range(3):
            part=path.with_name(path.name+".next")
            receipt=part.with_suffix(".range")
            subprocess.run(["curl.exe","-fsSL","--max-time","22","--max-filesize",
                            str(end-offset+1),"-r",f"{offset}-{end}","-D",str(receipt),
                            "-o",str(part),url],check=False)
            if (receipt.exists() and part.exists() and
                    re.search(fr"content-range: bytes {offset}-{end}/\d+\b",receipt.read_text(),re.I)
                    and 0 < part.stat().st_size <= end-offset+1):
                raw += part.read_bytes()
                path.write_bytes(raw)
                extent.write_text(f"{start}:{stop}:{len(raw)}")
                break
        else:
            raise ValueError(f"Could not recover range starting at {offset}")
    if len(raw) != stop-start+1:
        raise ValueError("Recovered range length mismatch")
    return raw

def decode(data, origin, lo, hi):
    pos=0
    result=bytearray()
    while origin+pos <= hi>>16:
        address=origin+pos
        if address==hi>>16 and (hi&65535)==0:
            break
        if data[pos:pos+4] != b"\x1f\x8b\x08\x04" or data[pos+12:pos+16]!=b"BC\x02\0":
            raise ValueError("Unexpected BGZF block header")
        size=struct.unpack_from("<H",data,pos+16)[0]+1
        block=gzip.decompress(data[pos:pos+size])
        a=(lo&65535) if address==lo>>16 else 0
        b=(hi&65535) if address==hi>>16 else len(block)
        if not 0<=a<=b<=len(block):
            raise ValueError("Invalid virtual offsets")
        result.extend(block[a:b])
        pos+=size
        if address==hi>>16:
            break
    # Both virtual offsets must be BAM record boundaries.
    pos=0
    while pos<len(result):
        n=struct.unpack_from("<i",result,pos)[0]
        if n<32:
            raise ValueError("Invalid BAM record boundary")
        pos+=4+n
    if pos!=len(result):
        raise ValueError("Truncated BAM record")
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("url")
    p.add_argument("header",type=Path)
    p.add_argument("index",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--index-md5",required=True)
    args=p.parse_args()
    import hashlib
    if hashlib.md5(args.index.read_bytes()).hexdigest() != args.index_md5.lower():
        raise ValueError("BAI checksum does not match the archive manifest")
    header,chrom=read_header(args.header)
    offsets=chunks(args.index,chrom)
    raw=bytearray(header)
    for i,(lo,hi) in enumerate(offsets):
        start,stop=lo>>16,(hi>>16)+65535
        path=args.out.with_name(f"{args.out.stem}.{i}.bgzfpart")
        raw.extend(decode(fetch(args.url,start,stop,path),start,lo,hi))
    args.out.write_bytes(raw)
    print(f"Verified BAI chunks: {len(offsets)}; private uncompressed BAM bytes: {len(raw)}")


if __name__=="__main__":
    main()
