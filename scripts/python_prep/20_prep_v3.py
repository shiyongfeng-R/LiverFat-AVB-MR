# NOTE (reference only): data-preparation step (clumping, harmonisation). Needs the raw public GWAS files, which are NOT in this repository.
# <PROJECT_ROOT> must be set to a local working directory before running; the harmonised outputs are provided in data/.
#!/usr/bin/env python3
# v3 (final): ApoB/TG/T2D from Pan-UKB EUR (Karczewski 2025; GCST90691568, GCST90691583, GCST90691952 PheCode 250.2, SAIGE log-OR),
# selected genome-wide by chr:pos (GRCh37) -> rsID via PDFF file; BMI/SBP kept from Loh 2018 (v2). Strictly single-process streaming.
import os, json, pickle, subprocess, numpy as np, pandas as pd
R="<PROJECT_ROOT>"; MS=f"{R}/mvmr_subtype"; H=f"{R}/heart_rhythm_letter"; HD=f"{H}/data"
NEW={"ApoB":"GCST90691568.tsv.gz","TG":"GCST90691583.tsv.gz","T2D":"GCST90691952.tsv.gz"}
def log(*a): print(*a,flush=True)
def code(c,p): return pd.to_numeric(c,errors="coerce").fillna(0).astype(np.int64)*1_000_000_000+pd.to_numeric(p).astype(np.int64)
log("PDFF map")
P=pd.read_csv(f"{R}/data/GCST90994130/GCST90994130.tsv.gz",sep="\t",dtype={"chromosome":str},usecols=["chromosome","base_pair_location","effect_allele","other_allele","ID"])
P=P[P.effect_allele.str.len().eq(1)&P.other_allele.str.len().eq(1)&P.ID.astype(str).str.startswith("rs")]
P["code"]=code(P.chromosome,P.base_pair_location); P=P.drop_duplicates("code",keep=False)
P=P[["code","ID","effect_allele","other_allele"]].rename(columns={"ID":"rsid","effect_allele":"pea","other_allele":"poa"}).set_index("code")
e2=pickle.load(open(f"{MS}/exposure_effects_union_v2.pkl","rb")); oldrs=set(e2["PDFF"].rsid)
def scan(name,want_rs=None,thr=5e-8):
    out=[]; n=0
    for ch in pd.read_csv(f"{HD}/{NEW[name]}",sep="\t",chunksize=1_000_000,dtype={"chromosome":str}):
        n+=len(ch)
        if "low_confidence" in ch: ch=ch[~ch.low_confidence.astype(str).eq("True")]
        ch=ch[ch.effect_allele.str.len().eq(1)&ch.other_allele.str.len().eq(1)]
        ch["p"]=10**(-ch.neg_log_10_p_value.astype(float)); ch["code"]=code(ch.chromosome,ch.base_pair_location)
        j=ch.join(P,on="code",how="inner")
        j=j[((j.effect_allele==j.pea)&(j.other_allele==j.poa))|((j.effect_allele==j.poa)&(j.other_allele==j.pea))]
        maf=np.minimum(j.effect_allele_frequency,1-j.effect_allele_frequency)
        m=j.rsid.isin(want_rs) if want_rs is not None else (((j.p<thr)&(maf>=0.01))|j.rsid.isin(oldrs))
        out.append(j[m].rename(columns={"chromosome":"chr","base_pair_location":"pos","effect_allele":"ea","other_allele":"oa","standard_error":"se","effect_allele_frequency":"eaf"})[["rsid","chr","pos","ea","oa","beta","se","eaf","p"]])
    return pd.concat(out).drop_duplicates("rsid"),n
stats={}; sig=pickle.load(open(f"{MS}/cov_sig_prethinned_v2.pkl","rb")); effs={k:e2[k] for k in ["PDFF","BMI","SBP"]}
for name in NEW:
    d,n=scan(name); s=d[(d.p<5e-8)&(np.minimum(d.eaf,1-d.eaf)>=0.01)].sort_values("p")
    stats[name]={"rows_in_file":int(n),"P<5e-8_MAF>=0.01_mapped_rsID":int(len(s))}
    keep=[]
    for c,g in s.groupby("chr"):
        pos=g.pos.values; taken=np.zeros(len(g),bool); sel=[]
        for i in range(len(g)):
            if taken[i]: continue
            sel.append(i); taken|=np.abs(pos-pos[i])<=500_000
        keep.append(g.iloc[sel])
    sig[name]=pd.concat(keep); stats[name]["after_500kb_prethinning"]=len(sig[name]); effs[name]=d; log(name,stats[name])
allrs=oldrs.union(*[set(sig[k].rsid) for k in NEW]); newrs=allrs-oldrs; log("union",len(allrs),"new",len(newrs))
# effects at new SNPs in every file
if newrs:
    for name in NEW:
        d,_=scan(name,want_rs=newrs); effs[name]=pd.concat([effs[name],d]).drop_duplicates("rsid")
    rows=[]
    for ch in pd.read_csv(f"{R}/data/GCST90994130/GCST90994130.tsv.gz",sep="\t",chunksize=1_000_000,dtype={"chromosome":str},usecols=["chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value","ID"]):
        ch.columns=["chr","pos","ea","oa","beta","se","eaf","p","rsid"]; rows.append(ch[ch.rsid.isin(newrs)])
    effs["PDFF"]=pd.concat([effs["PDFF"]]+rows).drop_duplicates("rsid")
    for name,f in [("BMI","GCST90029007.tsv"),("SBP","GCST90029011.tsv")]:
        rows=[]
        for ch in pd.read_csv(f"{MS}/data/{f}",sep="\t",chunksize=1_000_000,usecols=["variant_id","chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","p_value","effect_allele_frequency"],dtype={"chromosome":str}):
            ch=ch.rename(columns={"variant_id":"rsid","chromosome":"chr","base_pair_location":"pos","effect_allele":"ea","other_allele":"oa","standard_error":"se","p_value":"p","effect_allele_frequency":"eaf"}); rows.append(ch[ch.rsid.isin(newrs)])
        effs[name]=pd.concat([effs[name]]+rows).drop_duplicates("rsid")
for k in effs: log("effects",k,len(effs[k]))
del P
pickle.dump(effs,open(f"{MS}/exposure_effects_union_v3.pkl","wb")); pickle.dump(sig,open(f"{MS}/cov_sig_prethinned_v3.pkl","wb")); json.dump(stats,open(f"{MS}/cov_extraction_summary_v3.json","w"),indent=1)
# genotypes
geno=pickle.load(open(f"{MS}/geno_union_v2.pkl","rb"))
pos=effs["PDFF"][effs["PDFF"].rsid.isin(allrs)][["rsid","chr","pos"]]
need=pos[~pos.rsid.isin(geno)]; log("need genotypes",len(need))
json.dump({c:[[r,int(p)] for r,p in zip(g.rsid,g.pos)] for c,g in need.groupby("chr")},open(f"{MS}/need_v3.json","w"))
todo=list(need.chr.unique())
for attempt in range(3):
    ps=[(c,subprocess.Popen(["timeout","400",f"{R}/venv/bin/python",f"{MS}/fetch_chr3.py",c])) for c in todo]
    for c,p in ps: p.wait()
    todo=[c for c in todo if not os.path.exists(f"{MS}/geno_v3_chr{c}.pkl")]; log("attempt",attempt,"failed",todo)
    if not todo: break
for c in need.chr.unique():
    f=f"{MS}/geno_v3_chr{c}.pkl"
    if os.path.exists(f): geno.update(pickle.load(open(f,"rb")))
pickle.dump({k:geno[k] for k in allrs if k in geno},open(f"{MS}/geno_union_v3.pkl","wb")); log("genotypes",sum(k in geno for k in allrs),"of",len(allrs)); log("PREP DONE")
