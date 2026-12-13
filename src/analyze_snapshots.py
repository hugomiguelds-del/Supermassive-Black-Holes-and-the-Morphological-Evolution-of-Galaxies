#!/usr/bin/env python3
"""Read the specific classic Gadget binary snapshot layout found in AGORA Paper II files.

Usage:
  python src/analyze_snapshots.py snapshot_temp_000 snapshot_temp_100 --out results

This parser deliberately validates record sizes against the AGORA low-resolution
particle counts before interpreting the records. It does not label the six gas
auxiliary arrays because their precise semantics depend on the GIZMO writer version.
"""
import argparse, csv, struct
from pathlib import Path
import numpy as np

COUNTS = [100000, 100000, 100000, 12500, 0, 0]
MASS_UNIT_MSUN = 1.0e10
TIME_UNIT_GYR = 0.9777922217

def read_records(path):
    data = Path(path).read_bytes()
    records=[]; off=0
    while off < len(data):
        if off+8 > len(data): raise ValueError("Truncated record marker")
        n=struct.unpack_from("<i",data,off)[0]
        if n < 0 or off+8+n > len(data): raise ValueError(f"Invalid record at byte {off}")
        payload=data[off+4:off+4+n]
        tail=struct.unpack_from("<i",data,off+4+n)[0]
        if tail != n: raise ValueError(f"Record marker mismatch at byte {off}")
        records.append(payload); off += n+8
    return records

def load(path):
    rec=read_records(path)
    if len(rec)!=11 or len(rec[0])!=256:
        raise ValueError("Unexpected record layout; expected 256-byte header + 10 data blocks")
    h=rec[0]
    npart=struct.unpack_from("<6I",h,0)
    if tuple(npart)!=tuple(COUNTS): raise ValueError(f"Unexpected particle counts: {npart}")
    time=struct.unpack_from("<d",h,72)[0]
    N=sum(npart)
    expected=[N*3*4,N*3*4,N*4,N*4]+[npart[0]*4]*6
    actual=[len(x) for x in rec[1:]]
    if actual!=expected: raise ValueError(f"Unexpected block sizes: {actual}")
    pos=np.frombuffer(rec[1],"<f4").reshape(N,3).astype(float)
    vel=np.frombuffer(rec[2],"<f4").reshape(N,3).astype(float)
    ids=np.frombuffer(rec[3],"<u4")
    mass=np.frombuffer(rec[4],"<f4").astype(float)*MASS_UNIT_MSUN
    typ=np.concatenate([np.full(n,t,dtype=int) for t,n in enumerate(npart) if n])
    return time,pos,vel,ids,mass,typ

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("snapshots",nargs="+")
    ap.add_argument("--out",default="results")
    a=ap.parse_args(); out=Path(a.out); out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for name in a.snapshots:
        time,pos,vel,ids,mass,typ=load(name)
        c=np.average(pos,axis=0,weights=mass); vc=np.average(vel,axis=0,weights=mass)
        J=np.sum(np.cross(pos-c,vel-vc)*mass[:,None],axis=0)
        row={"snapshot":Path(name).name,"time_code":time,"time_Myr":time*TIME_UNIT_GYR*1000,
             "N":len(ids),"total_mass_Msun":mass.sum(),"Jx":J[0],"Jy":J[1],"Jz":J[2],
             "Jnorm":np.linalg.norm(J)}
        for t,label in [(0,"gas"),(1,"dm"),(2,"stellar_disk"),(3,"bulge")]:
            m=typ==t; row[f"N_{label}"]=int(m.sum()); row[f"M_{label}_Msun"]=mass[m].sum()
        rows.append(row)
    with (out/"snapshot_header_diagnostics.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    print(f"Wrote {out/'snapshot_header_diagnostics.csv'}")

if __name__=="__main__": main()
